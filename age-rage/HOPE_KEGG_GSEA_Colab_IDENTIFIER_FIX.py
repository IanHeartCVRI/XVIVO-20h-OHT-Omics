# HOPE20h vs pooled clinical control | Pig KEGG preranked GSEA
# Run as ONE cell in Google Colab. Requires internet for KEGG REST and packages.
# Inputs: DESeq2_HOPE20h_vs_Clinical(1).csv and Porcine_Ensembl_to_Symbol_Mapping(2).csv
# Outputs: full CSV tables, PDF/SVG/600-dpi PNG figures, ZIP archive.
import sys, subprocess, os, re, io, zipfile, warnings
from pathlib import Path
subprocess.check_call([sys.executable,'-m','pip','-q','install','gseapy>=1.1.5','requests','pandas','numpy','matplotlib','scipy','networkx','adjustText'])
import numpy as np, pandas as pd, matplotlib.pyplot as plt, requests, networkx as nx
from scipy.stats import hypergeom
import gseapy as gp
warnings.filterwarnings('ignore', category=FutureWarning)
OUT=Path('HOPE_KEGG_GSEA_Results'); OUT.mkdir(exist_ok=True)
N_PERM=10000; MIN_SIZE=10; MAX_SIZE=500; SEED=42

def inputs():
    expected=['DESeq2_HOPE20h_vs_Clinical(1).csv','Porcine_Ensembl_to_Symbol_Mapping(2).csv']
    files=[Path(x) for x in expected]
    if all(f.exists() for f in files): return files
    try:
        from google.colab import files as cf
        print('Upload both DESeq2 and mapping CSV files:')
        uploaded=cf.upload(); files=[Path(k) for k in uploaded]
    except ImportError:
        files=list(Path('.').glob('*.csv'))
    des=next((f for f in files if 'deseq' in f.name.lower()),None)
    mapping=next((f for f in files if 'mapping' in f.name.lower()),None)
    if not des or not mapping: raise FileNotFoundError('Provide a DESeq2 CSV and Porcine_Ensembl_to_Symbol_Mapping CSV.')
    return des,mapping

def get_rest(endpoint):
    url='https://rest.kegg.jp/'+endpoint
    for i in range(3):
        try:
            r=requests.get(url,timeout=90); r.raise_for_status(); return r.text
        except requests.RequestException:
            if i==2: raise
            import time; time.sleep(2*(i+1))

def parse_tsv(s):
    return [line.split('\t',1) for line in s.splitlines() if '\t' in line]

def load_kegg():
    """Fetch porcine KEGG membership; validate endpoint orientation and identifiers."""
    print('Retrieving KEGG Sus scrofa pathways and gene annotations...')
    names={k.replace('path:',''):v for k,v in parse_tsv(get_rest('list/pathway/ssc'))}
    # KEGG REST syntax is link/<target>/<source>: genes (ssc) -> pathways.
    # The previous script used link/ssc/pathway, which is the opposite direction
    # and may return an unexpected/empty mapping depending on API behavior.
    links=parse_tsv(get_rest('link/pathway/ssc'))
    records=parse_tsv(get_rest('list/ssc'))
    symbols={}
    for k,v in records:
        pre=v.split(';',1)[0].strip()
        aliases=[x.strip().upper() for x in pre.split(',') if x.strip()]
        symbols[k.strip()]=aliases
    sets={}; membership=[]; missing_genes=set(); unknown_paths=set()
    for a,b in links:
        a=a.strip(); b=b.strip()
        if a.startswith('path:'):
            p=a.replace('path:','',1); g=b
        elif b.startswith('path:'):
            p=b.replace('path:','',1); g=a
        else:
            continue
        if p not in names:
            unknown_paths.add(p); continue
        genes=symbols.get(g,[])
        if not genes:
            missing_genes.add(g); continue
        sets.setdefault(p,set()).update(genes)
        membership.append((p,names[p],g,';'.join(genes)))
    pd.DataFrame(membership,columns=['KEGG_Pathway_ID','Pathway_Name','KEGG_Gene_ID','KEGG_Symbol_Aliases']).to_csv(OUT/'KEGG_Pig_Pathway_Membership.csv',index=False)
    print(f'KEGG audit: {len(names)} pathways; {len(links)} gene-pathway links; '
          f'{len(symbols)} gene descriptions; {len(sets)} populated pathways; '
          f'{len(missing_genes)} linked genes without description.')
    print('KEGG sample links:',links[:3]); print('KEGG sample genes:',list(symbols.items())[:3])
    if not sets:
        raise RuntimeError('No KEGG pig gene sets assembled. Inspect the KEGG audit output; '
                           'check KEGG REST response formats and identifier prefixes.')
    return names,sets

def save_fig(fig,name):
    fig.savefig(OUT/(name+'.pdf'),bbox_inches='tight')
    fig.savefig(OUT/(name+'.svg'),bbox_inches='tight')
    fig.savefig(OUT/(name+'.png'),dpi=600,bbox_inches='tight')
    plt.close(fig)

def tokenize(s):
    if pd.isna(s): return []
    return [x.strip().upper() for x in re.split(r'[;,|]',str(s)) if x.strip()]

des_file,map_file=inputs()
des=pd.read_csv(des_file); mapping=pd.read_csv(map_file)
for c in ['gene_id','stat','log2FoldChange','padj']:
    if c not in des: raise ValueError('DESeq2 file missing '+c)
for c in ['Ensembl_ID','Gene']:
    if c not in mapping: raise ValueError('Mapping file missing '+c)
des['gene_id']=des['gene_id'].astype(str).str.replace(r'\.\d+$','',regex=True)
mapping['Ensembl_ID']=mapping['Ensembl_ID'].astype(str).str.replace(r'\.\d+$','',regex=True)
# Explicitly exclude unresolved and ambiguous mappings; audit duplicate symbols.
map1=mapping[['Ensembl_ID','Gene']].dropna().copy()
map1['Gene']=map1['Gene'].astype(str).str.strip().str.upper()
map1=map1[(map1.Gene!='') & (~map1.Gene.str.contains(r'[,;/| ]',regex=True))]
map1=map1.drop_duplicates(['Ensembl_ID','Gene'])
ambig=map1.groupby('Ensembl_ID').Gene.nunique()
map1=map1[~map1.Ensembl_ID.isin(ambig[ambig>1].index)]
map1=map1.drop_duplicates('Ensembl_ID')
df=des.merge(map1,left_on='gene_id',right_on='Ensembl_ID',how='left')
df['stat']=pd.to_numeric(df['stat'],errors='coerce')
df['log2FoldChange']=pd.to_numeric(df['log2FoldChange'],errors='coerce')
df['padj']=pd.to_numeric(df['padj'],errors='coerce')
usable=df.dropna(subset=['Gene','stat']).copy()
# For many-to-one symbol mappings, retain the row with largest |Wald statistic| (documented).
usable=usable.sort_values('stat',key=lambda s:s.abs(),ascending=False).drop_duplicates('Gene')
rank=usable[['Gene','stat']].sort_values('stat',ascending=False).set_index('Gene')['stat']
rank=rank[~rank.index.duplicated()]
if len(rank)<100: raise RuntimeError('Too few mapped genes for meaningful GSEA.')
names,sets=load_kegg()
rank_genes=set(rank.index)
raw_sets=sets
sets={k:sorted(v & rank_genes) for k,v in raw_sets.items()}
valid={k:v for k,v in sets.items() if MIN_SIZE<=len(v)<=MAX_SIZE}
coverage=pd.DataFrame([{'KEGG_ID':k,'Pathway':names.get(k,k),
                        'KEGG_Annotated_Symbols':len(raw_sets[k]),
                        'Mapped_Analyzed_Genes':len(sets[k]),'Eligible':k in valid}
                       for k in raw_sets])
coverage.to_csv(OUT/'KEGG_Pathway_Coverage_Pig.csv',index=False)
print('Pig KEGG overlap audit:')
print('  DESeq2 symbol examples:',sorted(rank_genes)[:12])
print('  KEGG annotation examples:',list(raw_sets.items())[:2])
print('  Top overlaps:',coverage.nlargest(10,'Mapped_Analyzed_Genes')[['KEGG_ID','Mapped_Analyzed_Genes','KEGG_Annotated_Symbols']].to_string(index=False))

# Fail over to a clearly labeled HUMAN-ORTHOLOG-SYMBOL sensitivity analysis.
# This is NOT equivalent to a pig-specific KEGG result: symbols are not
# validated one-to-one ortholog mappings. We retain explicit provenance.
if not valid:
    print('WARNING: no pig KEGG gene symbols matched the porcine mapping. Attempting human KEGG symbol fallback.')
    import gseapy as gp
    libraries=gp.get_library_name(organism='Human')
    choices=[x for x in libraries if x.startswith('KEGG_') and ('2021' in x or '2026' in x or '2025' in x)]
    if not choices: choices=[x for x in libraries if x.startswith('KEGG_')]
    if not choices: raise RuntimeError('No human KEGG library available from Enrichr; inspect mapping audits.')
    lib=sorted(choices,reverse=True)[0]
    human_sets=gp.get_library(name=lib,organism='Human')
    print('Human KEGG fallback library:',lib)
    names={};raw_sets={}
    for label,genes in human_sets.items():
        match=re.search(r'\b(\d{5})\b',label)
        key='hsa'+match.group(1) if match else label
        names[key]=label
        raw_sets[key]=set(g.upper().strip() for g in genes)
    sets={k:sorted(v & rank_genes) for k,v in raw_sets.items()}
    valid={k:v for k,v in sets.items() if MIN_SIZE<=len(v)<=MAX_SIZE}
    coverage=pd.DataFrame([{'KEGG_ID':k,'Pathway':names[k],
                           'KEGG_Annotated_Symbols':len(raw_sets[k]),
                           'Mapped_Analyzed_Genes':len(sets[k]),'Eligible':k in valid}
                          for k in raw_sets])
    (OUT/'ANALYSIS_PROVENANCE.txt').write_text(
        'Human KEGG symbol-based fallback ('+lib+'). Porcine symbols were matched by exact name '
        'to human gene sets. This is exploratory and does not validate orthology. '
        'The pig KEGG pathway overlap audit is KEGG_Pathway_Coverage_Pig.csv.\n')
    print('Human fallback top overlaps:',coverage.nlargest(10,'Mapped_Analyzed_Genes')[['KEGG_ID','Mapped_Analyzed_Genes']].to_string(index=False))
else:
    (OUT/'ANALYSIS_PROVENANCE.txt').write_text('Porcine KEGG gene symbols; exact matches to supplied porcine mapping.\n')
coverage.to_csv(OUT/'KEGG_Pathway_Coverage.csv',index=False)
if not valid:
    raise RuntimeError('No KEGG gene sets matched even after fallback. Inspect audits and gene examples.')
df[['gene_id','Gene','stat','log2FoldChange','padj']].to_csv(OUT/'DESeq2_Symbol_Mapping_Audit.csv',index=False)
print(f'DESeq2 genes: {len(des):,}; mapped unique ranked symbols: {len(rank):,}; eligible KEGG pathways: {len(valid)}')
print('Running preranked GSEA; this may take several minutes...')
pre=gp.prerank(rnk=rank,gene_sets=valid,min_size=MIN_SIZE,max_size=MAX_SIZE,
               permutation_num=N_PERM,seed=SEED,threads=4,outdir=None,verbose=False)
res=pre.res2d.copy().reset_index(drop=True)
res['KEGG_ID']=res['Term'].astype(str)
res['Pathway']=res['KEGG_ID'].map(names)
for c in ['NES','ES','NOM p-val','FDR q-val','FWER p-val']:
    if c in res: res[c]=pd.to_numeric(res[c],errors='coerce')
res=res.sort_values('FDR q-val')
res.to_csv(OUT/'KEGG_GSEA_All_Pathways.csv',index=False)
res[res['FDR q-val']<0.05].to_csv(OUT/'KEGG_GSEA_Significant_FDR05.csv',index=False)
# AGE-RAGE pathway pig identifier: ssc04933
age_id=next((k for k,v in names.items() if ('AGE-RAGE' in str(v).upper() or 'AGE–RAGE' in str(v).upper())), None)
if age_id is None: age_id='ssc04933' if 'ssc04933' in sets else 'hsa04933'
age_genes=sets.get(age_id,[])
if age_id not in sets:
    print('WARNING: AGE-RAGE not present in retrieved KEGG library; no direct AGE-RAGE inference possible.')
ageres=res[res.KEGG_ID==age_id]
ageres.to_csv(OUT/'AGE_RAGE_GSEA_Result.csv',index=False)
leading=[]
for _,row in res.iterrows():
    ids=tokenize(row.get('Lead_genes',''))
    for g in ids:
        leading.append({'KEGG_ID':row.KEGG_ID,'Pathway':row.Pathway,'Gene':g,'NES':row.NES,'FDR':row['FDR q-val']})
ledf=pd.DataFrame(leading,columns=['KEGG_ID','Pathway','Gene','NES','FDR'])
ledf.to_csv(OUT/'KEGG_Leading_Edge_All.csv',index=False)
age=df[df.Gene.isin(age_genes)].copy()
age['AGE_RAGE_Leading_Edge']=age.Gene.isin(ledf.loc[ledf.KEGG_ID==age_id,'Gene'])
age.sort_values('stat',ascending=False).to_csv(OUT/'AGE_RAGE_Gene_Level_DESeq2.csv',index=False)
# Figure 1: KEGG top enriched pathways (both directions)
fig,ax=plt.subplots(figsize=(11,9))
sel=pd.concat([res[res.NES>0].nsmallest(12,'FDR q-val'),res[res.NES<0].nsmallest(12,'FDR q-val')]).drop_duplicates('KEGG_ID').sort_values('NES')
if len(sel):
    y=np.arange(len(sel)); color=['#B14D4D' if x>0 else '#416B91' for x in sel.NES]
    ax.barh(y,sel.NES,color=color);ax.set_yticks(y,[str(x)[:62] for x in sel.Pathway]);ax.axvline(0,color='#333',lw=.7)
    ax.set_xlabel('Normalized enrichment score (NES)');ax.set_title('Porcine KEGG GSEA | HOPE20h vs pooled clinical control')
    fig.tight_layout();save_fig(fig,'Figure1_KEGG_Top_Enrichment')
else: plt.close(fig)
# Figure 2: AGE-RAGE running enrichment curve, only if actually tested
if age_id in valid and len(ageres):
    row=ageres.iloc[0]; score=rank.to_numpy(); hit=np.isin(rank.index,valid[age_id]); Nh=hit.sum(); N=len(hit)
    # Weighted running sum, p=1, same general GSEA convention; illustrative curve, not recomputed p value.
    weight=np.abs(score); nr=weight[hit].sum()
    running=np.cumsum(np.where(hit,weight/max(nr,1e-12),-1/max(N-Nh,1)))
    fig,(ax,ax2)=plt.subplots(2,1,figsize=(10,5),sharex=True,gridspec_kw={'height_ratios':[3,1]})
    ax.plot(np.arange(N),running,color='#315B80',lw=1.8);ax.axhline(0,color='gray',lw=.7)
    ax.set_ylabel('Running enrichment score');ax.set_title(f'AGE–RAGE (ssc04933) | NES={row.NES:.2f}, FDR={row["FDR q-val"]:.3g}')
    ax2.vlines(np.where(hit)[0],0,1,color='#444',lw=.6);ax2.set_yticks([]);ax2.set_xlabel('Genes ranked by DESeq2 Wald statistic (HOPE20h high → control high)')
    fig.tight_layout();save_fig(fig,'Figure2_AGE_RAGE_Enrichment_Curve')
else:
    (OUT/'AGE_RAGE_NOT_TESTED.txt').write_text('ssc04933 was not eligible or absent in KEGG. Inspect KEGG_Pathway_Coverage.csv. No AGE-RAGE enrichment inference was made.\n')
# Figure 3: AGE-RAGE gene-level Wald statistics; mark FDR<0.05
ageplot=age.dropna(subset=['stat','Gene']).sort_values('stat').drop_duplicates('Gene')
if len(ageplot):
    fig,ax=plt.subplots(figsize=(10,max(6,.23*len(ageplot)+1)))
    ys=np.arange(len(ageplot)); col=['#B14D4D' if x>0 else '#416B91' for x in ageplot.stat]
    ax.barh(ys,ageplot.stat,color=col,alpha=.8)
    sig=(ageplot.padj<.05).fillna(False).to_numpy()
    ax.scatter(ageplot.stat.to_numpy()[sig],ys[sig],facecolors='none',edgecolors='black',s=42,lw=1.2,label='RNA FDR < 0.05')
    ax.set_yticks(ys,ageplot.Gene);ax.axvline(0,color='gray',lw=.7);ax.set_xlabel('DESeq2 Wald statistic');ax.set_title('AGE–RAGE pathway genes | transcript-level evidence')
    if sig.any():ax.legend(loc='lower right')
    fig.tight_layout();save_fig(fig,'Figure3_AGE_RAGE_Gene_Statistics')
# Figure 4: leading-edge overlap network of AGE-RAGE and other significantly enriched KEGG pathways
sigres=res[res['FDR q-val']<.05].copy(); age_le=set(ledf.loc[ledf.KEGG_ID==age_id,'Gene'])
rows=[]
for _,r in sigres.iterrows():
    if r.KEGG_ID==age_id:continue
    other=set(ledf.loc[ledf.KEGG_ID==r.KEGG_ID,'Gene']); inter=age_le & other
    union=age_le | other
    rows.append({'KEGG_ID':r.KEGG_ID,'Pathway':r.Pathway,'NES':r.NES,'FDR':r['FDR q-val'],
                 'Shared_Leading_Edge_Count':len(inter),'Jaccard':len(inter)/len(union) if union else 0,
                 'Shared_Genes':';'.join(sorted(inter))})
overlap=pd.DataFrame(rows,columns=['KEGG_ID','Pathway','NES','FDR','Shared_Leading_Edge_Count','Jaccard','Shared_Genes'])
overlap.sort_values('Jaccard',ascending=False).to_csv(OUT/'AGE_RAGE_Leading_Edge_Overlap.csv',index=False)
if len(overlap) and len(age_le):
    top=overlap[overlap.Shared_Leading_Edge_Count>0].nlargest(14,'Jaccard')
    if len(top):
        fig,ax=plt.subplots(figsize=(10,max(4,.36*len(top)+1)))
        top=top.sort_values('Jaccard');ax.barh(top.Pathway.str.slice(0,55),top.Jaccard,color='#537F9B')
        ax.set_xlabel('Jaccard similarity of leading-edge genes');ax.set_title('AGE–RAGE overlap with enriched KEGG pathways')
        fig.tight_layout();save_fig(fig,'Figure4_AGE_RAGE_Leading_Edge_Overlap')
# Summaries and interpretation safeguards
summary=[f'Comparison: HOPE20h vs pooled clinical control (SCS4h + HOPE4h)',
         f'Input DESeq2 rows: {len(des)}',f'Unique mapped symbols ranked: {len(rank)}',
         f'KEGG pathways tested: {len(res)}',f'FDR<0.05 pathways: {(res["FDR q-val"]<.05).sum()}',
         f'AGE–RAGE KEGG pathway genes matched to ranked data: {len(age_genes)}',
         'Ranking: signed DESeq2 Wald statistic; positive means higher HOPE20h.',
         'Preranked GSEA uses gene-set permutations; nominal p and FDR are exploratory with small n.',
         'Pathway transcriptional enrichment does not establish AGE accumulation, RAGE activation, or phosphorylation.',
         'Genes mapping to multiple pig Ensembl IDs are represented by largest absolute Wald statistic.',
         'KEGG gene symbol aliases are matched to porcine mapping symbols; review mapping audit for ambiguities.',
         'The AGE–RAGE curve is a descriptive weighted running sum; inferential statistics are from gseapy.']
if len(ageres):
    r=ageres.iloc[0];summary.append(f'AGE–RAGE: NES={r.NES:.4g}; FDR={r["FDR q-val"]:.4g}; nominal p={r["NOM p-val"]:.4g}')
else:summary.append('AGE–RAGE not tested; check coverage and eligibility.')
(OUT/'README_Analysis_and_Limitations.txt').write_text('\n'.join(summary)+'\n')
print('\n'.join(summary))
zipname=Path('HOPE_KEGG_GSEA_Results.zip')
with zipfile.ZipFile(zipname,'w',zipfile.ZIP_DEFLATED) as z:
    for f in OUT.iterdir(): z.write(f,arcname=f.name)
print('\nSaved:',zipname.resolve())
try:
    from google.colab import files as cf
    cf.download(str(zipname))
except ImportError: pass

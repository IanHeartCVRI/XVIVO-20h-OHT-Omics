# HOPE20h versus pooled clinical control: porcine KEGG preranked GSEA
# Paste this complete file into one Google Colab cell. Upload DESeq2 CSV only.
# Internet required for KEGG REST and MyGene.info; results are not precomputed.
import sys, subprocess, time, re, zipfile, warnings
from pathlib import Path
subprocess.check_call([sys.executable,'-m','pip','-q','install','gseapy>=1.1.5','mygene','requests','openpyxl','networkx'])
import numpy as np, pandas as pd, requests, matplotlib.pyplot as plt, networkx as nx
import gseapy as gp, mygene
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings('ignore',category=FutureWarning)
OUT=Path('HOPE_KEGG_GSEA_DESeq2_ONLY_Results'); OUT.mkdir(exist_ok=True)
PERMUTATIONS=10000; MIN_SIZE=10; MAX_SIZE=500; SEED=42

def get_input():
    found=sorted(Path('.').glob('*DESeq2*Clinical*.csv'))
    if found: return found[-1]
    try:
        from google.colab import files
        print('Upload DESeq2_HOPE20h_vs_Clinical CSV (only this file).')
        uploaded=files.upload()
        for name in uploaded:
            if name.lower().endswith('.csv'): return Path(name)
    except ImportError: pass
    raise FileNotFoundError('Put DESeq2 CSV in the working directory or run in Colab.')

def kegg(endpoint):
    url='https://rest.kegg.jp/'+endpoint
    for attempt in range(4):
        try:
            r=requests.get(url,timeout=90); r.raise_for_status(); return r.text
        except requests.RequestException:
            if attempt==3: raise
            time.sleep(2**attempt)

def pairs(txt):
    return [tuple(x.split('\t',1)) for x in txt.splitlines() if '\t' in x]

def savefig(fig,name):
    for ext in ['pdf','svg','png']:
        fig.savefig(OUT/f'{name}.{ext}',dpi=600 if ext=='png' else None,bbox_inches='tight')
    plt.close(fig)

src=get_input(); des=pd.read_csv(src)
required={'gene_id','stat','log2FoldChange','pvalue','padj'}
if not required.issubset(des): raise ValueError(f'Missing columns: {required-set(des)}')
des['gene_id']=des.gene_id.astype(str).str.replace(r'\.\d+$','',regex=True)
for c in ['stat','log2FoldChange','pvalue','padj']: des[c]=pd.to_numeric(des[c],errors='coerce')
des=des.drop_duplicates('gene_id').copy()
print('DESeq2 input:',len(des),'genes;',des.stat.notna().sum(),'with finite Wald statistics')

# 1. Resolve porcine Ensembl IDs to NCBI Entrez IDs, with explicit audit.
mg=mygene.MyGeneInfo(); ensembl=des.gene_id.tolist(); annotations=[]
for i in range(0,len(ensembl),750):
    batch=ensembl[i:i+750]
    try:
        res=mg.querymany(batch,scopes='ensembl.gene',fields='entrezgene,symbol,taxid',species=9823,
                         as_dataframe=False,verbose=False,returnall=False)
        annotations.extend(res)
    except Exception as e:
        print('MyGene batch',i//750,'failed:',str(e)[:150])
        # Keep missing records visible; do not silently fabricate identifiers.
        annotations.extend([{'query':q,'notfound':True} for q in batch])
    time.sleep(0.15)
ann=pd.DataFrame(annotations)
if ann.empty: raise RuntimeError('No MyGene results; check internet/API connectivity.')
ann=ann.rename(columns={'query':'gene_id','entrezgene':'Entrez_ID','symbol':'Gene_Symbol'})
for c in ['Entrez_ID','Gene_Symbol','taxid']: 
    if c not in ann: ann[c]=np.nan
ann['Entrez_ID']=pd.to_numeric(ann.Entrez_ID,errors='coerce').astype('Int64')
ann=ann[(ann.taxid.isna()) | (pd.to_numeric(ann.taxid,errors='coerce')==9823)]
ann=ann.dropna(subset=['Entrez_ID']).drop_duplicates(['gene_id','Entrez_ID'])
# Reject ambiguous Ensembl -> multiple Entrez mappings.
unique_count=ann.groupby('gene_id').Entrez_ID.nunique()
ann=ann[~ann.gene_id.isin(unique_count[unique_count>1].index)].drop_duplicates('gene_id')
merged=des.merge(ann[['gene_id','Entrez_ID','Gene_Symbol']],on='gene_id',how='left')
merged.to_csv(OUT/'Ensembl_Entrez_Mapping_Audit.csv',index=False)
print('Ensembl -> Entrez mapped:',merged.Entrez_ID.notna().sum(),'/',len(merged))

# 2. Retrieve KEGG native pig gene membership AND KEGG -> NCBI mappings.
print('Downloading KEGG pig gene identifiers and pathways...')
pathnames={a.replace('path:',''):b for a,b in pairs(kegg('list/pathway/ssc'))}
raw_links=pairs(kegg('link/pathway/ssc'))
# KEGG convention: conv/ncbi-geneid/ssc returns KEGG gene ID -> NCBI gene ID.
conv=pairs(kegg('conv/ncbi-geneid/ssc'))
kegg_to_entrez={}
for a,b in conv:
    ka=next((x for x in (a,b) if x.startswith('ssc:')),None)
    nb=next((x for x in (a,b) if x.startswith('ncbi-geneid:')),None)
    if ka and nb: kegg_to_entrez[ka]=nb.split(':',1)[1]
path_to_kegg={}
for a,b in raw_links:
    p=next((x.replace('path:','') for x in (a,b) if x.startswith('path:')),None)
    g=next((x for x in (a,b) if x.startswith('ssc:')),None)
    if p and g: path_to_kegg.setdefault(p,set()).add(g)
print('KEGG:',len(pathnames),'pathways;',len(path_to_kegg),'with membership;',len(kegg_to_entrez),'gene-to-Entrez mappings')
if not path_to_kegg or not kegg_to_entrez:
    raise RuntimeError('KEGG retrieval produced no usable memberships or NCBI mappings. Check KEGG API output.')

# 3. Rank by Wald statistic using NCBI IDs; preserve mapping audit.
rankdf=merged.dropna(subset=['stat','Entrez_ID']).copy()
rankdf['Entrez_ID']=rankdf.Entrez_ID.astype(str)
# Deterministic duplicate handling: strongest absolute Wald statistic per Entrez gene.
rankdf=rankdf.sort_values('stat',key=lambda s:s.abs(),ascending=False).drop_duplicates('Entrez_ID')
rankdf=rankdf.sort_values('stat',ascending=False)
rank=rankdf.set_index('Entrez_ID')['stat']
rank_ids=set(rank.index)
sets_all={p:{kegg_to_entrez[g] for g in gs if g in kegg_to_entrez} for p,gs in path_to_kegg.items()}
sets={p:sorted(gs & rank_ids) for p,gs in sets_all.items()}
coverage=pd.DataFrame([{'KEGG_ID':p,'Pathway':pathnames.get(p,p),'KEGG_Genes':len(path_to_kegg[p]),
                        'Entrez_Annotated_Genes':len(sets_all[p]),'Ranked_Overlap':len(sets[p]),
                        'Eligible':MIN_SIZE<=len(sets[p])<=MAX_SIZE} for p in sets])
coverage.sort_values('Ranked_Overlap',ascending=False).to_csv(OUT/'KEGG_Pathway_Coverage.csv',index=False)
print('Ranked NCBI genes:',len(rank)); print('Largest overlaps:')
print(coverage.nlargest(10,'Ranked_Overlap')[['KEGG_ID','Ranked_Overlap','Entrez_Annotated_Genes']].to_string(index=False))
valid={p:gs for p,gs in sets.items() if MIN_SIZE<=len(gs)<=MAX_SIZE}
if not valid:
    raise RuntimeError('No KEGG pathways overlap the ranked Entrez genes. Inspect Ensembl_Entrez_Mapping_Audit.csv and KEGG_Pathway_Coverage.csv.')

# 4. Preranked GSEA: gene-set permutations (not phenotype permutations).
print('Running preranked GSEA on',len(valid),'KEGG pathways...')
pre=gp.prerank(rnk=rank,gene_sets=valid,permutation_num=PERMUTATIONS,min_size=MIN_SIZE,
               max_size=MAX_SIZE,seed=SEED,threads=4,outdir=None,verbose=False)
results=pre.res2d.copy()
results['KEGG_ID']=results['Term'].astype(str)
results['Pathway']=results.KEGG_ID.map(pathnames)
results=results.rename(columns={'NES':'NES','FDR q-val':'FDR','NOM p-val':'Nominal_P'})
results.to_csv(OUT/'KEGG_GSEA_All_Pathways.csv',index=False)
results[pd.to_numeric(results.FDR,errors='coerce')<0.05].to_csv(OUT/'KEGG_GSEA_Significant_FDR05.csv',index=False)

# 5. AGE-RAGE-specific gene-level audit and leading-edge analysis.
age='ssc04933'; age_genes=sets.get(age,[])
lookup=rankdf.set_index('Entrez_ID')
age_df=lookup.reindex(age_genes).reset_index().rename(columns={'index':'Entrez_ID'})
age_df['KEGG_ID']=age; age_df['Is_Leading_Edge']=False
age_result=results[results.KEGG_ID==age]
lead=[]
if not age_result.empty:
    lead_field=age_result.iloc[0].get('Lead_genes','')
    lead=[x.strip() for x in re.split('[;,]',str(lead_field)) if x.strip()]
    age_df['Is_Leading_Edge']=age_df.Entrez_ID.isin(lead)
age_df.to_csv(OUT/'AGE_RAGE_Gene_Level_DESeq2.csv',index=False)
if age_result.empty:
    print('AGE-RAGE ssc04933 was not eligible; see coverage table. No NES/FDR assigned.')
else:
    print('AGE-RAGE:',age_result[['NES','FDR','Nominal_P']].to_string(index=False))

# 6. Figures.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
r=results.copy();r['NES']=pd.to_numeric(r.NES,errors='coerce');r['FDR']=pd.to_numeric(r.FDR,errors='coerce')
selected=pd.concat([r.nlargest(12,'NES'),r.nsmallest(12,'NES')]).drop_duplicates('KEGG_ID').sort_values('NES')
fig,ax=plt.subplots(figsize=(11,max(6,len(selected)*0.32)))
colors=['#B75B52' if x>0 else '#426D8B' for x in selected.NES]
ax.barh(range(len(selected)),selected.NES,color=colors)
ax.set_yticks(range(len(selected)),[re.sub(r' - Sus scrofa.*','',str(s))[:70] for s in selected.Pathway]);ax.set_xlabel('Normalized enrichment score (NES)')
ax.set_title('Porcine KEGG preranked GSEA | HOPE20h vs pooled clinical control');ax.axvline(0,color='black',lw=.8)
savefig(fig,'Figure1_KEGG_Top_Pathways')

if not age_result.empty:
    try:
        from gseapy.plot import gseaplot
        term=age_result.iloc[0]['Term']
        fig=gseaplot(rank_metric=pre.ranking,term=term,**pre.results[term],ofname=None)
        # gseaplot may return list of axes or figure depending on gseapy version.
        f=plt.gcf();savefig(f,'Figure2_AGE_RAGE_Enrichment_Curve')
    except Exception as e: print('GSEA curve plotting unavailable:',e)
if not age_df.empty:
    d=age_df.sort_values('stat').copy(); fig,ax=plt.subplots(figsize=(10,max(6,len(d)*.21)))
    ax.barh(range(len(d)),d.stat,color=['#B75B52' if x>0 else '#426D8B' for x in d.stat]);
    ax.set_yticks(range(len(d)),d.Gene_Symbol.fillna(d.Entrez_ID).astype(str),fontsize=7)
    ax.set_xlabel('DESeq2 Wald statistic');ax.set_title('AGE–RAGE (ssc04933): constituent genes');ax.axvline(0,color='black',lw=.7)
    savefig(fig,'Figure3_AGE_RAGE_Gene_Wald_Statistics')

# Leading-edge overlap with AGE-RAGE, not pathway membership overlap.
rows=[]; age_lead=set(lead)
for _,row in results.iterrows():
    if row.KEGG_ID==age:continue
    other=set(x.strip() for x in re.split('[;,]',str(row.get('Lead_genes',''))) if x.strip())
    shared=age_lead & other
    if shared:
        rows.append({'KEGG_ID':row.KEGG_ID,'Pathway':row.Pathway,'NES':row.NES,'FDR':row.FDR,
                     'AGE_RAGE_Leading_Edge_Overlap':len(shared),'Shared_Entrez_IDs':';'.join(sorted(shared))})
overlap=pd.DataFrame(rows,columns=['KEGG_ID','Pathway','NES','FDR','AGE_RAGE_Leading_Edge_Overlap','Shared_Entrez_IDs'])
overlap.sort_values('AGE_RAGE_Leading_Edge_Overlap',ascending=False).to_csv(OUT/'AGE_RAGE_Leading_Edge_Overlap.csv',index=False)
if len(overlap):
    top=overlap.nlargest(20,'AGE_RAGE_Leading_Edge_Overlap').sort_values('AGE_RAGE_Leading_Edge_Overlap')
    fig,ax=plt.subplots(figsize=(10,max(5,len(top)*.35)))
    ax.barh(top.Pathway.astype(str).str.slice(0,65),top.AGE_RAGE_Leading_Edge_Overlap,color='#426D8B')
    ax.set_xlabel('Shared leading-edge genes');ax.set_title('AGE–RAGE leading-edge overlap with other KEGG pathways')
    savefig(fig,'Figure4_AGE_RAGE_Leading_Edge_Overlap')

(OUT/'README.txt').write_text('HOPE20h vs pooled clinical control (SCS4h + HOPE4h). Positive NES: higher in HOPE20h. '
    'KEGG species: Sus scrofa (ssc). Ranked by DESeq2 Wald statistic. MyGene maps Ensembl to NCBI Entrez; '
    'KEGG conv/ncbi-geneid/ssc maps KEGG gene IDs to Entrez. Ambiguous Ensembl mappings excluded. '
    'Preranked GSEA uses gene-set permutations; pathway associations do not demonstrate AGE-RAGE receptor activation. '
    'The pooled comparator differs in both preservation duration and modality. '
    'Mapping audit and pathway coverage must be reviewed before biological interpretation.\n')
archive=Path('HOPE_KEGG_GSEA_DESeq2_ONLY_Results.zip')
with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
    for f in OUT.iterdir():
        if f.is_file(): z.write(f,arcname=f.name)
print('Complete:',archive.resolve())
try:
    from google.colab import files
    files.download(str(archive))
except ImportError: pass

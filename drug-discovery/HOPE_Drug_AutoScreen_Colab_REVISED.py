# Google Colab: HOPE20h vs pooled 4h drug screen
# Upload RNA_Gene_Mapping_Audit.csv and Drug_Associated_Gene_Set_Enrichment.csv
# Optional: DESeq2_HOPE20h_vs_Clinical.csv (for audit only)
!pip -q install pandas numpy scipy requests openpyxl matplotlib seaborn statsmodels

import io, re, time, json, zipfile, warnings
from pathlib import Path
from urllib.parse import urlparse
import numpy as np
import pandas as pd
import requests
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter
from google.colab import files

OUT=Path('/content/HOPE_Drug_AutoScreen'); OUT.mkdir(exist_ok=True)
# Clear only this pipeline's previous output files to avoid stale results.
for _old in OUT.glob('*'):
    if _old.is_file(): _old.unlink()
DRUGS=['iloprost','pantothenic acid']
SIGCOM='https://maayanlab.cloud/sigcom-lincs/metadata-api'
DGIDB='https://dgidb.org/api/graphql'
CHEMBL='https://www.ebi.ac.uk/chembl/api/data'
MAX_SIGNATURES_PER_DRUG=None  # None = retrieve all available signatures (84 iloprost in prior run)
MIN_MATCHED_GENES=30
FDR_CUTOFF=0.05
SESSION=requests.Session()
SESSION.headers.update({'User-Agent':'Academic HOPE transcriptomic research (Colab)', 'Accept':'application/json'})
LOG=[]
def log(source,drug,status,detail=''):
    LOG.append(dict(Source=source,Drug=drug,Status=status,Detail=str(detail)[:1000]))
    print(f'[{source}] {drug}: {status} {str(detail)[:160]}')
def req(method,url,**kwargs):
    for attempt in range(3):
        try:
            r=SESSION.request(method,url,timeout=45,**kwargs)
            r.raise_for_status()
            return r
        except requests.RequestException:
            if attempt==2: raise
            time.sleep(2**attempt)
def norm(x): return '' if pd.isna(x) else str(x).strip().upper()
def parse_genes(x): return set(re.split(r'[;,|]',str(x))) if pd.notna(x) else set()
def clean_genes(x): return {norm(g) for g in parse_genes(x) if norm(g)}
def as_csv(df,name): df.to_csv(OUT/name,index=False)

# Source-defined signed coefficients must not be relabeled log2FC.
# CD-coefficient is supported as a signed, rank-comparable value.
def canonical_col(x): return re.sub(r'[^a-z0-9]', '', str(x).lower())
def parse_lincs_profile(content):
    raw=pd.read_csv(io.BytesIO(content),sep='\t',comment='#')
    cols={canonical_col(c):c for c in raw.columns}
    gene_col=next((cols[k] for k in ['symbol','genesymbol','gene','genename'] if k in cols),None)
    score_col=next((cols[k] for k in ['cdcoefficient','zscore','score','coefficient','value'] if k in cols),None)
    if gene_col is None or score_col is None:
        return raw,None,None,None
    temp=raw[[gene_col,score_col]].copy()
    temp.columns=['Gene','Drug_Score']
    temp['Gene']=temp.Gene.map(norm)
    temp['Drug_Score']=pd.to_numeric(temp.Drug_Score,errors='coerce')
    temp=temp[(temp.Gene!='') & temp.Drug_Score.notna()].copy()
    temp=temp[temp.groupby('Gene')['Gene'].transform('size')==1]
    return raw,temp,gene_col,score_col
def empty(cols): return pd.DataFrame(columns=cols)

print('Upload RNA_Gene_Mapping_Audit.csv and Drug_Associated_Gene_Set_Enrichment.csv')
uploaded=files.upload(); names=list(uploaded)
def locate(fragment): return next((n for n in names if fragment.lower() in n.lower()),None)
rna_file=locate('RNA_Gene_Mapping_Audit')
assoc_file=locate('Drug_Associated_Gene_Set_Enrichment')
if not rna_file or not assoc_file:
    raise ValueError('Upload BOTH required CSVs. RNA mapping audit must contain Symbol, stat, log2FoldChange, padj.')
rna=pd.read_csv(rna_file); assoc=pd.read_csv(assoc_file)
for c in ['Symbol','stat','log2FoldChange','padj']:
    if c not in rna.columns: raise ValueError(f'RNA mapping file missing {c}; available: {list(rna.columns)}')
for c in ['Term','Direction','Overlap_Genes']:
    if c not in assoc.columns: raise ValueError(f'Drug enrichment file missing {c}')
rna['Gene']=rna['Symbol'].map(norm)
for c in ['stat','log2FoldChange','padj']: rna[c]=pd.to_numeric(rna[c],errors='coerce')
rna=rna[(rna.Gene!='') & rna['stat'].notna()].copy()
# Strictly exclude ambiguous symbol assignments; never select an arbitrary Ensembl gene.
rna=rna[rna.groupby('Gene')['Gene'].transform('size')==1].copy()
rna=rna.rename(columns={'stat':'RNA_Wald','log2FoldChange':'RNA_log2FC','padj':'RNA_FDR'})
rna=rna[['Gene','RNA_Wald','RNA_log2FC','RNA_FDR']]
as_csv(rna,'Mapped_RNA_Universe.csv')
print(f'Unique mapped RNA genes: {len(rna)}')

# Drug-associated genes (NOT necessarily direct targets)
assoc_rows=[]
for drug in DRUGS:
    hits=assoc[assoc.Term.astype(str).str.contains(re.escape(drug),case=False,na=False)].copy()
    for _,r in hits.iterrows():
        for gene in clean_genes(r.Overlap_Genes):
            assoc_rows.append(dict(Drug=drug,Gene=gene,Association_Term=r.Term,
                                   RNA_Subset=r.Direction,Association_Evidence='DSigDB gene-set overlap'))
    log('DSigDB',drug,'matched',f'{len(hits)} terms; {len(set(g for g in sum([list(clean_genes(v)) for v in hits.Overlap_Genes],[])))} genes')
associations=pd.DataFrame(assoc_rows,columns=['Drug','Gene','Association_Term','RNA_Subset','Association_Evidence']).drop_duplicates()
as_csv(associations,'Drug_Gene_Associations.csv')

# ---------------- DGIdb documented drug-gene interactions ----------------
query='''query($names:[String!]!){ drugs(names:$names){ nodes { name interactions { gene { name } interactionScore interactionTypes { type directionality } sources { sourceDbName } publications { pmid } } } } }'''
dgi=[]
try:
    payload=req('POST',DGIDB,json={'query':query,'variables':{'names':[d.upper() for d in DRUGS]}}).json()
    if payload.get('errors'): raise RuntimeError(str(payload['errors']))
    nodes=((payload.get('data') or {}).get('drugs') or {}).get('nodes') or []
    for node in nodes:
        if not node: continue
        drug=str(node.get('name') or '').lower()
        for inter in node.get('interactions') or []:
            if not inter: continue
            gene=norm((inter.get('gene') or {}).get('name'))
            types='; '.join(sorted({str(t.get('type')) for t in inter.get('interactionTypes') or [] if t and t.get('type')}))
            sources='; '.join(sorted({str(s.get('sourceDbName')) for s in inter.get('sources') or [] if s and s.get('sourceDbName')}))
            pmids='; '.join(sorted({str(p.get('pmid')) for p in inter.get('publications') or [] if p and p.get('pmid')}))
            if gene:
                dgi.append(dict(Drug=drug,Gene=gene,Interaction_Type=types,Source='DGIdb: '+sources,
                                Evidence_Class='Reported drug-gene interaction (verify directness)',
                                Score=inter.get('interactionScore'),PMIDs=pmids))
    log('DGIdb','both','success',f'{len(dgi)} interactions')
except Exception as exc:
    log('DGIdb','both','unavailable',repr(exc))
dgi_df=pd.DataFrame(dgi,columns=['Drug','Gene','Interaction_Type','Source','Evidence_Class','Score','PMIDs'])
as_csv(dgi_df,'DGIdb_Interactions.csv')

# ---------------- ChEMBL molecular mechanisms ----------------
def chembl_page(url,params=None,key=None,max_pages=12):
    out=[]; n=0
    while url and n<max_pages:
        data=req('GET',url,params=params).json()
        if key: out.extend(data.get(key,[]))
        else: return data
        nxt=(data.get('page_meta') or {}).get('next')
        url=('https://www.ebi.ac.uk'+nxt) if nxt and nxt.startswith('/') else nxt
        params=None; n+=1
    return out
chem_rows=[]; molecule_rows=[]
for drug in DRUGS:
    try:
        candidates=chembl_page(f'{CHEMBL}/molecule/search.json',params={'q':drug,'limit':50},key='molecules')
        # Only exact pref_name or synonym matches are accepted, not similar chemical names.
        exact=[]
        for m in candidates:
            names={norm(m.get('pref_name'))}
            names.update(norm(s.get('molecule_synonym')) for s in m.get('molecule_synonyms') or [])
            if norm(drug) in names: exact.append(m)
        ids=sorted({m.get('molecule_chembl_id') for m in exact if m.get('molecule_chembl_id')})
        if not ids:
            log('ChEMBL',drug,'no exact molecule match','No mechanism assigned')
            continue
        for chembl_id in ids[:5]:
            molecule_rows.append(dict(Drug=drug,Molecule_ChEMBL_ID=chembl_id,Pref_Name=next((m.get('pref_name') for m in exact if m.get('molecule_chembl_id')==chembl_id),'')))
            mechanisms=chembl_page(f'{CHEMBL}/mechanism.json',params={'molecule_chembl_id':chembl_id,'limit':100},key='mechanisms')
            for mech in mechanisms:
                target_id=mech.get('target_chembl_id')
                target_name=''; accessions=[]
                if target_id:
                    try:
                        target=req('GET',f'{CHEMBL}/target/{target_id}.json').json()
                        target_name=target.get('pref_name','')
                        for comp in target.get('target_components') or []:
                            acc=comp.get('accession')
                            if acc: accessions.append(acc)
                    except Exception: pass
                # UniProt accessions are NOT gene symbols. Do not invent a mapping.
                chem_rows.append(dict(Drug=drug,Molecule_ChEMBL_ID=chembl_id,
                    Target_ChEMBL_ID=target_id,Target_Name=target_name,
                    UniProt_Accessions='; '.join(sorted(set(accessions))),
                    Mechanism=mech.get('mechanism_of_action'),Action_Type=mech.get('action_type'),
                    Source='ChEMBL curated mechanism',Evidence_Class='Mechanism-of-action target; accession mapping required'))
        log('ChEMBL',drug,'success',f'{len(ids)} exact molecule IDs')
    except Exception as exc: log('ChEMBL',drug,'unavailable',repr(exc))
chem_df=pd.DataFrame(chem_rows,columns=['Drug','Molecule_ChEMBL_ID','Target_ChEMBL_ID','Target_Name','UniProt_Accessions','Mechanism','Action_Type','Source','Evidence_Class'])
as_csv(chem_df,'ChEMBL_Mechanisms.csv')
as_csv(pd.DataFrame(molecule_rows,columns=['Drug','Molecule_ChEMBL_ID','Pref_Name']),'ChEMBL_Molecules.csv')

# ---------------- SigCom LINCS Level 5 ----------------
# Retrieve individual per-condition signatures only. The response may use
# characteristic-direction coefficients, z-scores, or other signed scores;
# no score is called log2FC unless documented as such.
sig_metadata=[]; sig_rows=[]
try:
    libraries=req('POST',f'{SIGCOM}/libraries/find',json={'filter':{'where':{'meta':{'fullTextSearch':'Chemical Perturbation 2021'}}}}).json()
    libraries=[x for x in libraries if x.get('dataset')=='l1000_cp']
    if not libraries: raise RuntimeError('No L1000 chemical perturbation library returned')
    library_id=libraries[0]['id']
    for drug in DRUGS:
        try:
            records=req('POST',f'{SIGCOM}/signatures/find',json={'filter':{'where':{'library':library_id,'meta.pert_name':drug}}}).json()
            if not isinstance(records,list): raise RuntimeError('Unexpected signature metadata response')
            records=[x for x in records if norm((x.get('meta') or {}).get('pert_name'))==norm(drug)]
            log('SigCom LINCS',drug,'metadata found',f'{len(records)} signatures')
            for rec in records:
                meta=rec.get('meta') or {}
                sig_metadata.append(dict(Drug=drug,Signature_ID=rec.get('id'),Cell_Line=meta.get('cell_line'),
                    Dose=meta.get('pert_dose'),Time=meta.get('pert_time'),Data_Level=meta.get('data_level'),
                    URL=meta.get('persistent_id'),Score_Type='Source-defined; inspect raw file'))
            for rec in (records if MAX_SIGNATURES_PER_DRUG is None else records[:MAX_SIGNATURES_PER_DRUG]):
                meta=rec.get('meta') or {}; url=meta.get('persistent_id')
                if not url or urlparse(url).scheme!='https': continue
                try:
                    response=req('GET',url,headers={'Accept':'text/tab-separated-values, */*'})
                    # Normalize punctuation in column names, including 'CD-coefficient'.
                    raw,temp,gene_col,score_col=parse_lincs_profile(response.content)
                    sid=str(rec.get('id'))
                    raw.to_csv(OUT/f'LINCS_Raw_{sid}.csv',index=False)
                    if temp is None:
                        log('LINCS profile',drug,'schema requires review',f'{sid}: {list(raw.columns)[:10]}')
                        continue
                    # Store signed score with its original field name; not log2FC.
                    if len(temp)==0:
                        log('LINCS profile',drug,'empty after parsing',sid)
                        continue
                    for _,row in temp.iterrows():
                        sig_rows.append(dict(Drug=drug,Signature_ID=sid,Gene=row.Gene,Drug_Score=row.Drug_Score,
                            Score_Column=str(score_col),Cell_Line=meta.get('cell_line'),Dose=meta.get('pert_dose'),Time=meta.get('pert_time'),URL=url))
                    log('LINCS profile',drug,'parsed',f'{sid}: {len(temp)} genes')
                except Exception as exc:
                    log('LINCS profile',drug,'download/parse failed',f'{rec.get("id")}: {exc}')
        except Exception as exc: log('SigCom LINCS',drug,'unavailable',repr(exc))
except Exception as exc: log('SigCom LINCS','both','unavailable',repr(exc))
meta_df=pd.DataFrame(sig_metadata,columns=['Drug','Signature_ID','Cell_Line','Dose','Time','Data_Level','URL','Score_Type'])
as_csv(meta_df,'LINCS_Signature_Metadata.csv')
sig_df=pd.DataFrame(sig_rows,columns=['Drug','Signature_ID','Gene','Drug_Score','Score_Column','Cell_Line','Dose','Time','URL'])
as_csv(sig_df,'LINCS_Drug_Gene_Scores.csv')

# ---------------- Directional matching: all matched genes ----------------
match_rows=[]; per_gene=[]
if not sig_df.empty:
    for (drug,sid),g in sig_df.groupby(['Drug','Signature_ID']):
        m=g.merge(rna,on='Gene',how='inner').dropna(subset=['RNA_Wald','Drug_Score'])
        if len(m)<MIN_MATCHED_GENES or m.RNA_Wald.nunique()<3 or m.Drug_Score.nunique()<3:
            log('Matching',drug,'insufficient overlap',f'{sid}: {len(m)} genes'); continue
        rho,p=spearmanr(m.RNA_Wald,m.Drug_Score)
        match_rows.append(dict(Drug=drug,Signature_ID=sid,Cell_Line=g.Cell_Line.iloc[0],Dose=g.Dose.iloc[0],
                               Time=g.Time.iloc[0],Score_Column=g.Score_Column.iloc[0],Matched_Genes=len(m),
                               Spearman_Rho=rho,Nominal_P=p,
                               Interpretation='Mimicry' if rho>0 else 'Reversal' if rho<0 else 'No direction'))
        m['Drug']=drug; m['Signature_ID']=sid; per_gene.append(m)
match_df=pd.DataFrame(match_rows,columns=['Drug','Signature_ID','Cell_Line','Dose','Time','Score_Column','Matched_Genes','Spearman_Rho','Nominal_P','Interpretation'])
if not match_df.empty:
    match_df['BH_FDR']=multipletests(match_df.Nominal_P,method='fdr_bh')[1]
    match_df=match_df.sort_values('Spearman_Rho')
as_csv(match_df,'Directional_Matching_Results.csv')
as_csv(pd.concat(per_gene,ignore_index=True) if per_gene else empty(['Gene','RNA_Wald','Drug_Score','Drug','Signature_ID']),'Directional_Matching_Genes.csv')

# ---------------- Triangulation: keep evidence classes separate ----------------
assoc_pairs=associations[['Drug','Gene']].drop_duplicates().assign(DSigDB_Association=True)
dgi_pairs=dgi_df[['Drug','Gene']].drop_duplicates().assign(DGIdb_Interaction=True)
pert_pairs=sig_df[['Drug','Gene']].drop_duplicates().assign(LINCS_Measured=True)
all_pairs=pd.concat([assoc_pairs[['Drug','Gene']],dgi_pairs[['Drug','Gene']],pert_pairs[['Drug','Gene']]],ignore_index=True).drop_duplicates()
tri=all_pairs.merge(rna,on='Gene',how='left')
for extra,col in [(assoc_pairs,'DSigDB_Association'),(dgi_pairs,'DGIdb_Interaction'),(pert_pairs,'LINCS_Measured')]:
    tri=tri.merge(extra,on=['Drug','Gene'],how='left'); tri[col]=tri[col].fillna(False).astype(bool)
tri['RNA_FDR_Significant']=tri.RNA_FDR.lt(FDR_CUTOFF)
tri['Evidence_Layers']=tri[['DSigDB_Association','DGIdb_Interaction','LINCS_Measured']].sum(axis=1)
tri=tri.sort_values(['Drug','Evidence_Layers','RNA_FDR'],ascending=[True,False,True],na_position='last')
as_csv(tri,'Drug_Gene_Triangulation.csv')

# Figure: measured drug profiles only
if not match_df.empty:
    fig,ax=plt.subplots(figsize=(10,max(3,0.4*len(match_df)+1.5)))
    order=match_df.sort_values('Spearman_Rho')
    labels=order.apply(lambda r:f"{r.Drug} | {r.Cell_Line} | {r.Dose} | {r.Time} | {str(r.Signature_ID)[:8]}",axis=1)
    ax.barh(labels,order.Spearman_Rho,color=np.where(order.Spearman_Rho>=0,'#B65C5C','#487DA5'))
    ax.axvline(0,color='black',lw=.7); ax.set_xlabel('Spearman rho: HOPE20h Wald vs LINCS signed CD coefficient / score')
    ax.set_title('Positive = mimicry; negative = reversal (exploratory)')
    fig.tight_layout(); fig.savefig(OUT/'Directional_Matching.pdf',bbox_inches='tight'); fig.savefig(OUT/'Directional_Matching.png',dpi=400,bbox_inches='tight'); plt.close(fig)

# NEJM-inspired workbook, separate evidence sheets
wb=Workbook(); wb.remove(wb.active)
def sheet(df,title):
    ws=wb.create_sheet(title[:31]); ws.sheet_view.showGridLines=False
    if df.empty:
        ws['A1']='No data available; inspect Retrieval_Log sheet.'; return
    for j,c in enumerate(df.columns,1):
        x=ws.cell(1,j,str(c)); x.fill=PatternFill('solid',fgColor='17324D'); x.font=Font(name='Arial',bold=True,color='FFFFFF'); x.alignment=Alignment(wrap_text=True)
        ws.column_dimensions[get_column_letter(j)].width=min(45,max(14,len(str(c))+3))
    for i,row in enumerate(df.itertuples(index=False,name=None),2):
        for j,val in enumerate(row,1):
            if pd.isna(val): val=None
            elif isinstance(val,(np.integer,)): val=int(val)
            elif isinstance(val,(np.floating,)): val=float(val)
            elif isinstance(val,(np.bool_,)): val=bool(val)
            cell=ws.cell(i,j,val)
            cell.fill=PatternFill('solid',fgColor='FFFFFF' if i%2==0 else 'F2F6FA')
            cell.font=Font(name='Arial',size=10,bold=(str(df.columns[j-1])=='Gene' and bool(row[list(df.columns).index('RNA_FDR_Significant')]) if 'RNA_FDR_Significant' in df.columns else False),color='263746')
            cell.border=Border(bottom=Side(style='hair',color='D5DEE7'))
    ws.freeze_panes='A2'; ws.auto_filter.ref=f'A1:{get_column_letter(len(df.columns))}{len(df)+1}'
sheet(tri,'Gene Triangulation'); sheet(match_df,'Directional Matching'); sheet(dgi_df,'DGIdb Interactions'); sheet(chem_df,'ChEMBL Mechanisms'); sheet(meta_df,'LINCS Metadata'); sheet(associations,'DSigDB Associations')
log_df=pd.DataFrame(LOG,columns=['Source','Drug','Status','Detail']); as_csv(log_df,'Retrieval_Log.csv'); sheet(log_df,'Retrieval Log')
wb.save(OUT/'HOPE_Drug_Triangulation_NEJM.xlsx')
with zipfile.ZipFile('/content/HOPE_Drug_AutoScreen.zip','w',zipfile.ZIP_DEFLATED) as z:
    for p in OUT.iterdir():
        if p.is_file(): z.write(p,p.name)
print('\nCompleted. Directional signatures:',len(match_df),' LINCS gene-level rows:',len(sig_df),' DGIdb rows:',len(dgi_df),' ChEMBL mechanisms:',len(chem_df))
print('Review Retrieval_Log.csv for absent compounds, API failures, or unfamiliar LINCS schemas.')
print('NOTE: CD-coefficient is NOT a log2 fold change. Check score orientation against SigCom documentation before claiming mimicry/reversal.')
files.download('/content/HOPE_Drug_AutoScreen.zip')

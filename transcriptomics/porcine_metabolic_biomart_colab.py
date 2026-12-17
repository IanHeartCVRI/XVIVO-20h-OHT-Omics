# PORCINE MYOCARDIAL PRESERVATION: METABOLIC RNA-SEQ ANALYSIS
# Run in a FRESH Google Colab runtime, in one cell, or upload this .py file.
# Internet is needed for Ensembl BioMart and Enrichr gene-set libraries.

import sys, subprocess
subprocess.check_call([sys.executable, '-m', 'pip', 'install', '-q',
    'pandas==2.2.3', 'numpy>=1.26,<2.3', 'anndata>=0.11,<0.12',
    'pydeseq2>=0.5,<0.6', 'gseapy>=1.1,<2', 'openpyxl',
    'requests', 'matplotlib', 'seaborn', 'scikit-learn', 'statsmodels'])

import io, re, json, time, hashlib, itertools, zipfile, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.decomposition import PCA
from statsmodels.stats.multitest import multipletests
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import gseapy as gp

warnings.filterwarnings('ignore', category=FutureWarning)
try:
    from google.colab import files
except ImportError:
    files = None

# ============================================================
# 1. SETTINGS AND VERIFIED WORKBOOK HEADERS
# ============================================================
SAMPLE_COLUMNS = {
    'P45':'P45-IVS-SCS4h', 'P54':'P54-IVS-SCS4h',
    'P52':'P52-IVS-HOPE4h', 'P56':'P56-IVS-HOPE4h',
    'P48':'P48-IVS-HOPE20h', 'P60':'P60-IVS-HOPE20h',
    'P62':'P62-IVS-HOPE20h', 'P64':'P64-IVS-HOPE20h'}
GROUPS = {'P45':'SCS4h','P54':'SCS4h','P52':'HOPE4h','P56':'HOPE4h',
          'P48':'HOPE20h','P60':'HOPE20h','P62':'HOPE20h','P64':'HOPE20h'}
SAMPLES = list(SAMPLE_COLUMNS)
FDR = 0.05
LFC = 1.0
MIN_COUNTS = 10
MIN_MAPPED_GENES = 1000
MIN_PANEL_GENES = 5
PERMUTATIONS = 1000
SEED = 42
np.random.seed(SEED)
ROOT = Path('/content/Porcine_Metabolic_BioMart') if files else Path.cwd()/'Porcine_Metabolic_BioMart'
TABLES, FIGS, MAPDIR = [ROOT / p for p in ('Tables','Figures','Mapping')]
for p in (TABLES, FIGS, MAPDIR): p.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,
                     'ps.fonttype':42,'figure.facecolor':'white',
                     'savefig.facecolor':'white'})
sns.set_style('white')

# ============================================================
# 2. PRESPECIFIED CURATED METABOLIC PANELS
# ============================================================
PANELS = {
'Oxidative Phosphorylation': 'NDUFA1 NDUFA2 NDUFA4 NDUFA5 NDUFB3 NDUFB5 NDUFS1 NDUFS2 NDUFS3 NDUFV1 NDUFV2 SDHA SDHB SDHC SDHD UQCRC1 UQCRC2 UQCRB CYC1 COX4I1 COX5A COX5B COX6A2 COX7A1 ATP5F1A ATP5F1B ATP5F1C ATP5MC1 ATP5MC2',
'Fatty Acid Beta Oxidation': 'CPT1A CPT1B CPT2 SLC25A20 ACADVL ACADL ACADM ACADS HADHA HADHB ECHS1 ECI1 DECR1 ACAA2 ETFA ETFB ETFDH',
'Glycolysis': 'SLC2A1 SLC2A4 HK1 HK2 GPI PFKM PFKL PFKP ALDOA TPI1 GAPDH PGK1 PGAM1 ENO1 ENO3 PKM LDHA LDHB',
'TCA Cycle': 'CS ACO2 IDH2 IDH3A IDH3B IDH3G OGDH DLST DLD SUCLG1 SUCLG2 SUCLA2 SDHA SDHB FH MDH2',
'Pyruvate Oxidation': 'PDHA1 PDHB DLAT DLD PDHX PDP1 PDP2 PDK1 PDK2 PDK3 PDK4 MPC1 MPC2',
'Mitochondrial Biogenesis': 'PPARGC1A PPARGC1B NRF1 GABPA TFAM TFB1M TFB2M POLG POLG2 TWNK',
'Mitochondrial Dynamics': 'MFN1 MFN2 OPA1 DNM1L FIS1 MFF MIEF1 MIEF2 PINK1 PRKN',
'Oxidative Stress Defense': 'SOD1 SOD2 CAT GPX1 GPX4 PRDX1 PRDX2 PRDX3 PRDX5 TXN TXN2 TXNRD1 TXNRD2 GSR NFE2L2 HMOX1 NQO1',
'Hypoxia and HIF Signaling': 'HIF1A EPAS1 EGLN1 EGLN2 EGLN3 VHL VEGFA SLC2A1 LDHA PDK1 BNIP3 BNIP3L CA9',
'AMPK and Energy Sensing': 'PRKAA1 PRKAA2 PRKAB1 PRKAB2 PRKAG1 PRKAG2 STK11 CAMKK2 TSC1 TSC2 RPTOR MTOR ULK1 ACACA ACACB',
'Autophagy and Mitophagy': 'BECN1 ATG5 ATG7 ATG12 MAP1LC3A MAP1LC3B SQSTM1 ULK1 PINK1 PRKN BNIP3 BNIP3L OPTN FUNDC1'}
PANELS = {k:v.split() for k,v in PANELS.items()}
ALL_PANEL_GENES = set(g for genes in PANELS.values() for g in genes)
pd.DataFrame([(k,g) for k,v in PANELS.items() for g in v],
             columns=['Pathway','Human_Symbol']).to_csv(TABLES/'Curated_Panels.csv',index=False)

# ============================================================
# 3. UPLOAD AND VALIDATE RAW INTEGER COUNTS
# ============================================================
if files:
    print('Upload SCS4H-HOPE4H-vs-HOPE20H_raw_counts(2).xlsx')
    uploaded = files.upload()
    if not uploaded: raise RuntimeError('No file uploaded')
    source = io.BytesIO(next(iter(uploaded.values())))
else:
    candidates = sorted(Path.cwd().glob('*raw_counts*.xlsx'))
    if not candidates: raise FileNotFoundError('Place raw_counts.xlsx in working directory')
    source = candidates[0]
raw = pd.read_excel(source, sheet_name=0, engine='openpyxl')
missing = [c for c in SAMPLE_COLUMNS.values() if c not in raw.columns]
if missing: raise ValueError(f'Missing columns: {missing}; found: {raw.columns.tolist()}')
gene_col = raw.columns[0]  # Unnamed first column in supplied workbook
c = raw[[gene_col]+list(SAMPLE_COLUMNS.values())].copy()
c.columns = ['GeneID'] + SAMPLES
c['GeneID'] = c['GeneID'].astype(str).str.strip().str.replace(r'\.\d+$','',regex=True)
c = c[c['GeneID'].str.fullmatch(r'ENSSSCG\d+', na=False)].copy()
if c.empty: raise ValueError('No Sus scrofa Ensembl gene IDs in first column')
for s in SAMPLES: c[s] = pd.to_numeric(c[s],errors='coerce')
if c[SAMPLES].isna().any().any() or (c[SAMPLES]<0).any().any():
    raise ValueError('Missing, nonnumeric, or negative raw counts')
if not np.allclose(c[SAMPLES].to_numpy(), np.rint(c[SAMPLES].to_numpy())):
    raise ValueError('Non-integer values: use unnormalized raw counts')
c = c.groupby('GeneID',sort=False)[SAMPLES].sum().astype('int64')
before = len(c)
c = c.loc[c.sum(axis=1)>=MIN_COUNTS]
counts = c.T.copy()
counts.index = pd.Index(SAMPLES,dtype=object)
counts.columns = pd.Index(counts.columns.tolist(),dtype=object)
counts.to_csv(TABLES/'Filtered_Raw_Counts.csv')
print(f'Gene rows: {before}; after count filtering: {len(c)}; samples: {len(counts)}')

# ============================================================
# 4. NUMPY-BACKED METADATA (PANDAS / ANNDATA FIX)
# ============================================================
# Explicit NumPy object arrays prevent ArrowStringArray / pandas
# StringDtype failures in AnnData's pandas_as_str conversion.
metadata = pd.DataFrame(index=pd.Index(SAMPLES,dtype=object))
metadata['condition'] = np.asarray([GROUPS[s] for s in SAMPLES],dtype=object)
metadata['pooled_condition'] = np.asarray([
    'HOPE20h' if GROUPS[s]=='HOPE20h' else 'Control4h' for s in SAMPLES],dtype=object)
metadata.index.name='Sample'
assert metadata.index.equals(counts.index)
metadata.to_csv(TABLES/'Sample_Metadata.csv')

def clean_for_deseq(X, meta):
    X = pd.DataFrame(np.asarray(X,dtype=np.int64),
        index=pd.Index([str(x) for x in X.index],dtype=object),
        columns=pd.Index([str(x) for x in X.columns],dtype=object))
    meta = pd.DataFrame({k:np.asarray([str(v) for v in meta[k]],dtype=object)
                         for k in meta.columns},
                        index=pd.Index([str(x) for x in meta.index],dtype=object))
    return X,meta

def fit_deseq(design_col):
    X,M = clean_for_deseq(counts,metadata)
    try:
        dds = DeseqDataSet(counts=X,metadata=M,design=f'~ {design_col}',
                           refit_cooks=True,quiet=True)
    except (TypeError,ValueError) as e:
        raise RuntimeError('AnnData/PyDESeq2 initialization failed. Use a FRESH '
            'Colab runtime, run the install block before any pandas/anndata imports, '
            'then rerun. Original error: '+repr(e)) from e
    dds.deseq2()
    return dds

print('Fitting pooled 4h versus HOPE20h model...')
dds_pooled = fit_deseq('pooled_condition')
print('Fitting three-condition model...')
dds_three = fit_deseq('condition')

CONTRASTS = {
'HOPE20h_vs_Pooled4h':(dds_pooled,['pooled_condition','HOPE20h','Control4h']),
'HOPE20h_vs_HOPE4h':(dds_three,['condition','HOPE20h','HOPE4h']),
'HOPE20h_vs_SCS4h':(dds_three,['condition','HOPE20h','SCS4h']),
'HOPE4h_vs_SCS4h':(dds_three,['condition','HOPE4h','SCS4h'])}
results={}
for name,(dds,contrast) in CONTRASTS.items():
    print('DESeq2:',name)
    ds = DeseqStats(dds,contrast=contrast,quiet=True)
    ds.summary()
    res=ds.results_df.copy().rename_axis('GeneID').reset_index()
    results[name]=res
    res.to_csv(TABLES/f'DESeq2_{name}.csv',index=False)

norm = pd.DataFrame(dds_pooled.layers['normed_counts'],index=SAMPLES,columns=counts.columns).T
logexpr = np.log2(norm+1)
logexpr.index.name='GeneID'
logexpr.to_csv(TABLES/'Log2_Normalized_Counts.csv')

# ============================================================
# 5. ENSEMBL BIOMART HIGH-CONFIDENCE ONE-TO-ONE ORTHOLOGS
# ============================================================
# Uses current Ensembl. For a manuscript, match the Ensembl
# release used for the original porcine alignment/counting.
HOSTS=['https://www.ensembl.org/biomart/martservice',
       'https://useast.ensembl.org/biomart/martservice',
       'https://asia.ensembl.org/biomart/martservice']
ATTRS=['ensembl_gene_id','external_gene_name',
       'hsapiens_homolog_ensembl_gene',
       'hsapiens_homolog_associated_gene_name',
       'hsapiens_homolog_orthology_type',
       'hsapiens_homolog_orthology_confidence']
COLS=['GeneID','Pig_Symbol','Human_Ensembl','Human_Symbol',
      'Orthology_Type','Orthology_Confidence']
http=requests.Session()
http.headers.update({'User-Agent':'RNAseq-ortholog-research/1.0'})

def biomart_request(params, timeout=100):
    errors=[]
    for host in HOSTS:
        for attempt in range(2):
            try:
                r=http.get(host,params=params,timeout=timeout)
                r.raise_for_status()
                content=r.text.strip()
                if (not content or content.lower().startswith(('<html','<!doctype'))
                        or 'Query ERROR' in content[:150]
                        or 'BioMart::Exception' in content[:150]):
                    raise ValueError('BioMart returned an error/empty page')
                return content,host
            except Exception as e:
                errors.append(f'{host}: {str(e)[:120]}')
                time.sleep(attempt+1)
    raise RuntimeError('BioMart unavailable: '+' | '.join(errors))

# Validate current BioMart attribute names instead of assuming them.
attrs_text,used_host=biomart_request({'type':'attributes','dataset':'sscrofa_gene_ensembl'})
available={line.split('\t')[0] for line in attrs_text.splitlines() if '\t' in line}
missing_attrs=[a for a in ATTRS if a not in available]
if missing_attrs: raise RuntimeError('BioMart missing attributes: '+str(missing_attrs))
print('BioMart host:',used_host)

def biomart_xml(batch):
    from xml.etree.ElementTree import Element,SubElement,tostring
    root=Element('Query',virtualSchemaName='default',formatter='TSV',
                 header='0',uniqueRows='1',count='',datasetConfigVersion='0.6')
    dataset=SubElement(root,'Dataset',name='sscrofa_gene_ensembl',interface='default')
    SubElement(dataset,'Filter',name='ensembl_gene_id',value=','.join(batch))
    for a in ATTRS: SubElement(dataset,'Attribute',name=a)
    return tostring(root,encoding='unicode')

# Cache must correspond to EXACT filtered gene IDs and attributes.
ids=sorted(c.index.astype(str))
hash_input='\n'.join(ids)+'\n'+'\n'.join(ATTRS)+'\nsscrofa_gene_ensembl'
key=hashlib.sha256(hash_input.encode()).hexdigest()
cache=MAPDIR/f'BioMart_{key[:16]}.csv'
if cache.exists():
    print('Loading matching BioMart cache:',cache.name)
    mapping_raw=pd.read_csv(cache,dtype=str)
else:
    chunks=[]
    for i in range(0,len(ids),200):
        batch=ids[i:i+200]
        print(f'BioMart batch {i//200+1}/{(len(ids)+199)//200}',end='\r')
        response,_=biomart_request({'query':biomart_xml(batch)},timeout=120)
        chunk=pd.read_csv(io.StringIO(response),sep='\t',header=None,dtype=str)
        if chunk.shape[1]!=len(COLS):
            raise RuntimeError('Unexpected BioMart response: '+response[:300])
        chunk.columns=COLS
        chunks.append(chunk)
    mapping_raw=pd.concat(chunks,ignore_index=True)
    mapping_raw.to_csv(cache,index=False)
print('\nBioMart relationship rows:',len(mapping_raw))
mapping_raw.to_csv(MAPDIR/'All_BioMart_Relationships.csv',index=False)

mapping=mapping_raw.copy()
for k in COLS: mapping[k]=mapping[k].astype('string').str.strip()
mapping=mapping.dropna(subset=['GeneID','Human_Ensembl','Human_Symbol'])
mapping=mapping[(mapping['Human_Ensembl']!='') & (mapping['Human_Symbol']!='')]
mapping=mapping[(mapping['Orthology_Type']=='ortholog_one2one') &
                (pd.to_numeric(mapping['Orthology_Confidence'],errors='coerce')==1)]
mapping=mapping.drop_duplicates()
# Enforce unique porcine ID, human Ensembl ID, and human gene symbol.
for source,target in [('GeneID','Human_Ensembl'),('Human_Ensembl','GeneID'),
                      ('Human_Symbol','Human_Ensembl')]:
    unique=mapping.groupby(source)[target].nunique()
    mapping=mapping[mapping[source].isin(unique[unique==1].index)]
mapping=mapping.drop_duplicates(subset=['GeneID','Human_Ensembl'])
if mapping['GeneID'].duplicated().any() or mapping['Human_Symbol'].duplicated().any():
    raise RuntimeError('Unresolved duplicate ortholog relationships')
mapping.to_csv(MAPDIR/'High_Confidence_OneToOne.csv',index=False)
print(f'High-confidence 1:1 mapped: {len(mapping)} / {len(c)} ({len(mapping)/len(c):.1%})')
if len(mapping)<MIN_MAPPED_GENES:
    raise RuntimeError('Insufficient ortholog coverage; inspect All_BioMart_Relationships.csv')

annotation=mapping[['GeneID','Pig_Symbol','Human_Ensembl','Human_Symbol',
                    'Orthology_Type','Orthology_Confidence']].copy()
for name,res in results.items():
    results[name]=res.merge(annotation,on='GeneID',how='left',validate='one_to_one')
    results[name].to_csv(TABLES/f'Annotated_DESeq2_{name}.csv',index=False)

human_expr=(logexpr.reset_index()
            .merge(annotation[['GeneID','Human_Symbol']],on='GeneID',
                   how='inner',validate='one_to_one')
            .set_index('Human_Symbol')[SAMPLES])
if human_expr.index.duplicated().any():
    raise RuntimeError('Duplicate human gene symbols remain')
human_expr.to_csv(TABLES/'Human_Ortholog_Log2_Expression.csv')

# ============================================================
# 6. QC: LIBRARY SIZE AND PCA
# ============================================================
qc=pd.DataFrame({'Sample':SAMPLES,'Group':[GROUPS[s] for s in SAMPLES],
                 'Library_Size':counts.sum(axis=1).to_numpy(),
                 'Detected_Genes':(counts>0).sum(axis=1).to_numpy()})
qc.to_csv(TABLES/'Library_QC.csv',index=False)
fig,ax=plt.subplots(figsize=(8,4))
ax.bar(qc.Sample,qc.Library_Size/1e6,color='0.45')
ax.set(ylabel='Raw counts (millions)',title='Library size')
fig.tight_layout();fig.savefig(FIGS/'Library_Size.pdf');plt.close(fig)

pca_input=logexpr.loc[logexpr.var(axis=1).nlargest(min(2000,len(logexpr))).index].T
pca=PCA(n_components=2).fit(pca_input)
xy=pca.transform(pca_input)
pca_table=pd.DataFrame({'Sample':SAMPLES,'Group':[GROUPS[s] for s in SAMPLES],
                        'PC1':xy[:,0],'PC2':xy[:,1]})
pca_table.to_csv(TABLES/'PCA.csv',index=False)
fig,ax=plt.subplots(figsize=(7,6))
for group,mark in [('SCS4h','o'),('HOPE4h','s'),('HOPE20h','^')]:
    d=pca_table[pca_table.Group==group]
    ax.scatter(d.PC1,d.PC2,s=90,marker=mark,label=group)
    for _,r in d.iterrows(): ax.annotate(r.Sample,(r.PC1,r.PC2),xytext=(4,4),textcoords='offset points')
ax.set(xlabel=f'PC1 ({pca.explained_variance_ratio_[0]:.1%})',
       ylabel=f'PC2 ({pca.explained_variance_ratio_[1]:.1%})',title='RNA-seq PCA')
ax.legend(frameon=False);fig.tight_layout()
fig.savefig(FIGS/'PCA.pdf');fig.savefig(FIGS/'PCA.png',dpi=600);plt.close(fig)

# ============================================================
# 7. CURATED METABOLIC COVERAGE AND SAMPLE SCORES
# ============================================================
coverage=[]
for pathway,genes in PANELS.items():
    present=[g for g in genes if g in human_expr.index]
    coverage.append({'Pathway':pathway,'Intended':len(genes),'Mapped':len(present),
                     'Coverage':len(present)/len(genes),
                     'Mapped_Genes':', '.join(present),
                     'Missing_Genes':', '.join(g for g in genes if g not in present)})
coverage=pd.DataFrame(coverage)
coverage.to_csv(TABLES/'Metabolic_Panel_Coverage.csv',index=False)
print('\nPanel coverage:');print(coverage[['Pathway','Intended','Mapped','Coverage']].to_string(index=False))

# Z-score each gene ACROSS 8 samples, then average within a panel.
# This is an exploratory transcriptional signature, not flux.
sd=human_expr.std(axis=1,ddof=1).replace(0,np.nan)
z=human_expr.sub(human_expr.mean(axis=1),axis=0).div(sd,axis=0)
z=z.dropna(how='all')
scores={}
for pathway,genes in PANELS.items():
    valid=[g for g in genes if g in z.index]
    if len(valid)>=MIN_PANEL_GENES:
        scores[pathway]=z.loc[valid,SAMPLES].mean(axis=0)
score_df=pd.DataFrame(scores).reindex(SAMPLES)
score_df.insert(0,'Group',[GROUPS[s] for s in SAMPLES])
score_df.to_csv(TABLES/'Metabolic_Pathway_Scores.csv',index_label='Sample')

# ============================================================
# 8. EXACT SAMPLE-LABEL PERMUTATION TESTS
# ============================================================
def exact_test(values,labels,a,b):
    v=np.asarray(values,dtype=float);g=np.asarray(labels,dtype=object)
    keep=np.isin(g,[a,b]) & np.isfinite(v)
    v=v[keep];g=g[keep];na=sum(g==a);nb=sum(g==b)
    if na<2 or nb<2:return np.nan,np.nan
    observed=v[g==a].mean()-v[g==b].mean()
    perms=[]
    for inds in itertools.combinations(range(len(v)),na):
        mask=np.zeros(len(v),dtype=bool);mask[list(inds)]=True
        perms.append(v[mask].mean()-v[~mask].mean())
    return observed,float(np.mean(np.abs(perms)>=abs(observed)-1e-12))

group_labels=np.asarray([GROUPS[s] for s in SAMPLES],dtype=object)
pooled_labels=np.where(group_labels=='HOPE20h','HOPE20h','Control4h')
tests=[('HOPE20h_vs_Pooled4h',pooled_labels,'HOPE20h','Control4h'),
       ('HOPE20h_vs_HOPE4h',group_labels,'HOPE20h','HOPE4h'),
       ('HOPE20h_vs_SCS4h',group_labels,'HOPE20h','SCS4h'),
       ('HOPE4h_vs_SCS4h',group_labels,'HOPE4h','SCS4h')]
perms=[]
for comparison,labels,a,b in tests:
    for pathway in scores:
        effect,p=exact_test(score_df[pathway].to_numpy(),labels,a,b)
        perms.append({'Comparison':comparison,'Pathway':pathway,
                      'Score_Difference':effect,'P_Value':p})
perm_df=pd.DataFrame(perms)
perm_df['FDR']=np.nan
for comparison in perm_df.Comparison.unique():
    idx=(perm_df.Comparison==comparison)&perm_df.P_Value.notna()
    perm_df.loc[idx,'FDR']=multipletests(perm_df.loc[idx,'P_Value'],method='fdr_bh')[1]
perm_df.to_csv(TABLES/'Pathway_Score_Exact_Permutation_Tests.csv',index=False)

# ============================================================
# 9. HEATMAPS AND METABOLIC VOLCANO PLOTS
# ============================================================
if scores:
    fig,ax=plt.subplots(figsize=(11,max(6,len(scores)*0.5)))
    sns.heatmap(score_df[list(scores)].T,cmap='RdBu_r',center=0,annot=True,
                fmt='.2f',linewidths=.3,cbar_kws={'label':'Mean gene-wise z-score'},ax=ax)
    ax.set(title='Metabolic transcriptional signature scores',xlabel='Sample',ylabel='Panel')
    fig.tight_layout();fig.savefig(FIGS/'Metabolic_Panel_Scores.pdf')
    fig.savefig(FIGS/'Metabolic_Panel_Scores.png',dpi=600);plt.close(fig)

present=[g for g in ALL_PANEL_GENES if g in z.index]
if present:
    top=z.loc[present].var(axis=1).nlargest(min(60,len(present))).index
    fig,ax=plt.subplots(figsize=(10,max(8,len(top)*0.24)))
    sns.heatmap(z.loc[top,SAMPLES],cmap='RdBu_r',center=0,ax=ax,
                cbar_kws={'label':'Gene-wise z-score'})
    ax.tick_params(axis='y',labelsize=7)
    ax.set(title='Most variable curated metabolic genes',xlabel='Sample',ylabel='Human ortholog')
    fig.tight_layout();fig.savefig(FIGS/'Metabolic_Gene_Heatmap.pdf')
    fig.savefig(FIGS/'Metabolic_Gene_Heatmap.png',dpi=600);plt.close(fig)

metabolic_rows=[];deg_summary=[]
for comparison,df in results.items():
    d=df.dropna(subset=['log2FoldChange','padj']).copy()
    d['metabolic']=d.Human_Symbol.isin(ALL_PANEL_GENES)
    d['significant']=(d.padj<FDR)&(d.log2FoldChange.abs()>=LFC)
    d['neglog10FDR']=-np.log10(d.padj.clip(lower=1e-300))
    m=d[d.metabolic].copy();m['Comparison']=comparison;metabolic_rows.append(m)
    sig=m[m.significant]
    deg_summary.append({'Comparison':comparison,'Mapped_Metabolic_Gene_Rows':len(m),
        'Significant_Up':int((sig.log2FoldChange>0).sum()),
        'Significant_Down':int((sig.log2FoldChange<0).sum()),
        'Significant_Total':len(sig)})
    fig,ax=plt.subplots(figsize=(8,6))
    bg=d[~d.metabolic]
    ax.scatter(bg.log2FoldChange,bg.neglog10FDR,s=5,c='0.8',alpha=.35,rasterized=True)
    ax.scatter(m.log2FoldChange,m.neglog10FDR,s=16,c='0.4',alpha=.8,rasterized=True)
    ax.scatter(sig.log2FoldChange,sig.neglog10FDR,s=28,c='black',rasterized=True)
    for _,r in sig.sort_values('padj').drop_duplicates('Human_Symbol').head(10).iterrows():
        ax.annotate(str(r.Human_Symbol),(r.log2FoldChange,r.neglog10FDR),fontsize=7)
    ax.axvline(-LFC,ls='--',c='black',lw=.6);ax.axvline(LFC,ls='--',c='black',lw=.6)
    ax.axhline(-np.log10(FDR),ls=':',c='black',lw=.6)
    ax.set(xlabel='log2 fold change',ylabel='-log10 BH-adjusted p value',title=comparison)
    fig.tight_layout();fig.savefig(FIGS/f'Volcano_{comparison}.pdf')
    fig.savefig(FIGS/f'Volcano_{comparison}.png',dpi=600);plt.close(fig)

pd.concat(metabolic_rows,ignore_index=True).to_csv(TABLES/'Metabolic_Gene_DESeq2.csv',index=False)
summary=pd.DataFrame(deg_summary)
summary.to_csv(TABLES/'Metabolic_DEG_Summary.csv',index=False)
print('\nMetabolic DEG summary:');print(summary.to_string(index=False))

# ============================================================
# 10. HALLMARK, REACTOME, AND CURATED GSEA
# ============================================================
# Rank ALL mapped genes by DESeq2 Wald statistic (not only DEGs).
# Enrichr library downloads require internet; failures are logged.
lib_errors=[]
try:
    hallmark=gp.get_library(name='MSigDB_Hallmark_2020',organism='Human')
except Exception as e:
    hallmark={};lib_errors.append('Hallmark: '+str(e))
try:
    reactome=gp.get_library(name='Reactome_2022',organism='Human')
except Exception as e:
    reactome={};lib_errors.append('Reactome: '+str(e))
keywords=('metabol','mitochond','respiratory','electron transport',
          'oxidative phosphorylation','fatty acid','glycolysis','citric acid',
          'tca cycle','pyruvate','atp','hypoxi','peroxisom','amino acid',
          'lipid','cholesterol','glucose','insulin','reactive oxygen','autophagy')
reactome_metabolic={k:v for k,v in reactome.items() if any(t in k.lower() for t in keywords)}
libraries={'Hallmark':hallmark,'Reactome_Metabolic':reactome_metabolic,
           'Curated_Metabolic':PANELS}
gsea_tables=[]
for comparison,res in results.items():
    d=res.dropna(subset=['Human_Symbol','stat']).copy()
    d=d[np.isfinite(pd.to_numeric(d['stat'],errors='coerce'))]
    # Ortholog filtering already ensures unique human symbols.
    if d.Human_Symbol.duplicated().any():
        raise RuntimeError('Duplicate symbols in GSEA ranking')
    ranking=d.set_index('Human_Symbol')['stat'].astype(float).sort_values(ascending=False)
    ranking.to_csv(TABLES/f'GSEA_Ranking_{comparison}.csv',header=['Wald_Statistic'])
    for lib_name,sets in libraries.items():
        if not sets:
            lib_errors.append(f'{comparison}/{lib_name}: library empty');continue
        try:
            prerank=gp.prerank(rnk=ranking,gene_sets=sets,
                permutation_num=PERMUTATIONS,min_size=5 if lib_name=='Curated_Metabolic' else 10,
                max_size=500,seed=SEED,threads=4,outdir=None,no_plot=True,verbose=False)
            tab=prerank.res2d.copy()
            tab['Comparison']=comparison;tab['Library']=lib_name
            tab.to_csv(TABLES/f'GSEA_{comparison}_{lib_name}.csv',index=False)
            gsea_tables.append(tab)
            plot=tab.copy()
            for col in ('NES','FDR q-val'):
                plot[col]=pd.to_numeric(plot[col],errors='coerce')
            plot=plot.dropna(subset=['NES','FDR q-val']).sort_values('FDR q-val').head(18)
            if not plot.empty:
                plot=plot.sort_values('NES')
                fig,ax=plt.subplots(figsize=(10,max(5,len(plot)*.35)))
                ax.scatter(plot.NES,range(len(plot)),s=45,c='black')
                ax.set_yticks(range(len(plot)),labels=plot.Term,fontsize=8)
                ax.axvline(0,color='0.5',lw=.8)
                ax.set(xlabel='Normalized enrichment score',title=f'{comparison}: {lib_name}')
                fig.tight_layout();fig.savefig(FIGS/f'GSEA_{comparison}_{lib_name}.pdf')
                fig.savefig(FIGS/f'GSEA_{comparison}_{lib_name}.png',dpi=600);plt.close(fig)
        except Exception as e:
            lib_errors.append(f'{comparison}/{lib_name}: {e}')
            print('GSEA failed:',comparison,lib_name,str(e)[:180])
if gsea_tables:
    all_gsea=pd.concat(gsea_tables,ignore_index=True)
    all_gsea.to_csv(TABLES/'All_GSEA_Results.csv',index=False)
else:
    all_gsea=pd.DataFrame()
(TABLES/'GSEA_Errors.txt').write_text('\n'.join(lib_errors) if lib_errors else 'None')

# ============================================================
# 11. EXCEL SUMMARY, MANIFEST, AND ZIP
# ============================================================
# All CSVs are preserved independently, even if Excel exceeds limits.
with pd.ExcelWriter(ROOT/'Metabolic_Analysis_Summary.xlsx',engine='openpyxl') as writer:
    for name,df in [('Metadata',metadata.reset_index()),('Library_QC',qc),
        ('DEG_Summary',summary),('Panel_Coverage',coverage),
        ('Pathway_Scores',score_df.reset_index().rename(columns={'index':'Sample'})),
        ('Permutation_Tests',perm_df),
        ('Metabolic_DEGs',pd.concat(metabolic_rows,ignore_index=True)),
        ('GSEA',all_gsea)]:
        if not df.empty: df.to_excel(writer,sheet_name=name,index=False)

manifest={'input_sample_columns':SAMPLE_COLUMNS,'groups':GROUPS,
          'gene_filter_total_counts':MIN_COUNTS,
          'DESeq2_FDR':FDR,'DEG_effect_size_threshold_abs_log2FC':LFC,
          'ortholog_source':'Current Ensembl BioMart sscrofa_gene_ensembl',
          'ortholog_filter':'high-confidence one-to-one, unique human symbols',
          'mapped_orthologs':int(len(mapping)),
          'GSEA_permutations':PERMUTATIONS,'GSEA_errors':lib_errors,
          'limitations':['Pooled controls mix SCS4h and HOPE4h',
              'Small n limits secondary contrasts and permutation p-value resolution',
              'Transcriptional signatures do not measure metabolic flux',
              'Check Ensembl release used for original read quantification',
              'Gene-set FDR is calculated separately within each library and contrast']}
(ROOT/'Analysis_Manifest.json').write_text(json.dumps(manifest,indent=2))
zip_path=ROOT.parent/'Porcine_Metabolic_BioMart_All_Results.zip'
with zipfile.ZipFile(zip_path,'w',zipfile.ZIP_DEFLATED) as archive:
    for f in ROOT.rglob('*'):
        if f.is_file():archive.write(f,arcname=f.relative_to(ROOT))
print('\nANALYSIS COMPLETE')
print('Results folder:',ROOT)
print('ZIP:',zip_path)
print('GSEA issues:',lib_errors or 'None')
if files: files.download(str(zip_path))

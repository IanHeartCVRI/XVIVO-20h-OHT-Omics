# HOPE20h AGE–RAGE focused analysis — Google Colab / local Python
# Input required: ALL_GSEA_RESULTS.csv (uploaded with this script or prompted in Colab)
# Optional: DESeq2_HOPE20h_vs_Clinical.csv (gene symbol required for gene-level interpretation)
# Optional: DIA proteomics Excel/CSV (gene symbol + log2FC + FDR)
# IMPORTANT: This is an evidence map, NOT a direct AGE–RAGE activation test.
# KEGG hsa04933 gene membership can be supplied as AGE_RAGE_KEGG_genes.txt (one gene symbol/line).
# If no KEGG list is supplied, a manually defined hypothesis panel is used and explicitly labeled.
import sys, subprocess, os, re, zipfile, warnings
from pathlib import Path
for package, module in [('pandas','pandas'),('numpy','numpy'),('matplotlib','matplotlib'),('seaborn','seaborn'),('openpyxl','openpyxl'),('networkx','networkx')]:
    try: __import__(module)
    except ImportError: subprocess.check_call([sys.executable,'-m','pip','-q','install',package])
import pandas as pd, numpy as np, matplotlib.pyplot as plt, seaborn as sns, networkx as nx
from matplotlib.colors import TwoSlopeNorm
from matplotlib.backends.backend_pdf import PdfPages
OUT=Path('HOPE_AGE_RAGE_Results');OUT.mkdir(exist_ok=True)
INPUT=Path('ALL_GSEA_RESULTS.csv')
if not INPUT.exists():
    try:
        from google.colab import files
        print('Upload ALL_GSEA_RESULTS.csv, optionally DESeq2, proteomics, and AGE_RAGE_KEGG_genes.txt')
        files.upload()
    except ImportError: raise FileNotFoundError('Place ALL_GSEA_RESULTS.csv beside this script')
if not INPUT.exists(): raise FileNotFoundError('ALL_GSEA_RESULTS.csv missing')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none','savefig.bbox':'tight'})
G=pd.read_csv(INPUT)
required={'Term','NES','FDR q-val','Comparison','Library','Lead_genes'}
if not required.issubset(G): raise ValueError(f'GSEA missing columns: {required-set(G)}')
G=G[G.Comparison.astype(str).str.lower().eq('hope20h_vs_clinical')].copy()
if G.empty: raise ValueError('No HOPE20h_vs_Clinical rows')
G['NES']=pd.to_numeric(G['NES'],errors='coerce');G['FDR']=pd.to_numeric(G['FDR q-val'],errors='coerce')
G['LeadingEdge']=G.Lead_genes.fillna('').map(lambda s: set(re.split(r'\s*[;,|]\s*',str(s).upper()))-{''})
# Specific mechanisms are selected using transparent keywords, NOT post-hoc claims of direct AGE–RAGE enrichment.
FAMILIES={
 'NF-kB / TNF':r'NF[- ]?kappaB|NF[- ]?kB|I-kappaB|TNF[- ]?alpha|tumor necrosis factor',
 'MAPK / stress kinase':r'MAPK|p38MAPK|JNK|ERK cascade|mitogen.activated protein kinase',
 'Oxidative stress':r'oxidative stress|reactive oxygen|superoxide|glutathione|antioxidant',
 'Inflammation / cytokines':r'inflamm|cytokine|interleukin|chemokine|leukocyte',
 'Apoptosis / cell death':r'apoptos|programmed cell death|cell death',
 'Extracellular matrix':r'extracellular matrix|collagen|fibrosis|matrix organization',
 'Endothelial / vascular':r'endothel|vascular|angiogenesis|vasculature',
 'TLR / innate immunity':r'toll.like receptor|innate immune|MyD88',
 'PI3K / AKT / mTOR':r'PI3K|AKT|mTOR|phosphatidylinositol',
}
rows=[]
for family,pattern in FAMILIES.items():
    sub=G[G.Term.str.contains(pattern,case=False,regex=True,na=False)].copy()
    sub['Family']=family
    rows.append(sub)
A=pd.concat(rows,ignore_index=True).drop_duplicates(['Term','Library','Family'])
A['FDR_significant']=A.FDR.lt(0.05)
A.drop(columns=['LeadingEdge']).to_csv(OUT/'AGE_RAGE_Related_GSEA_All.csv',index=False)
# Avoid misleading FDR=0: retain raw values but show p< precision threshold in plots.
TOP=(A.sort_values(['Family','FDR','NES'],ascending=[True,True,False])
       .groupby('Family',group_keys=False).head(5).copy())
TOP.drop(columns=['LeadingEdge']).to_csv(OUT/'AGE_RAGE_Related_GSEA_Top.csv',index=False)
# Figure 1: pathway dot plot, significant and non-significant clearly distinguished
P=TOP.sort_values(['Family','NES']).copy();P['Label']=P.Family+' | '+P.Term.str.slice(0,72)
fig,ax=plt.subplots(figsize=(12,max(7,0.32*len(P)+1)))
color=np.where(P.FDR_significant,'#205D80','#B5BCC2')
sizes=np.clip(-np.log10(P.FDR.clip(lower=1e-5)),0,5)*23+35
ax.scatter(P.NES,np.arange(len(P)),c=color,s=sizes,edgecolors='white',linewidth=.5)
ax.axvline(0,color='#555',lw=.8);ax.set_yticks(np.arange(len(P)),P.Label,fontsize=8)
ax.set_xlabel('Normalized enrichment score (NES); positive = higher HOPE20h')
ax.set_title('AGE–RAGE-related downstream processes | HOPE20h vs clinical control',fontweight='bold')
ax.text(.01,-.07,'Blue: FDR < 0.05  |  Gray: FDR ≥ 0.05  |  Pathways selected by mechanistic keyword families',transform=ax.transAxes,fontsize=8)
fig.tight_layout();fig.savefig(OUT/'Figure1_Downstream_GSEA.pdf');fig.savefig(OUT/'Figure1_Downstream_GSEA.png',dpi=600);plt.close(fig)
# Figure 2: leading edge gene frequency among SIGNIFICANT downstream pathways only
sig=A[A.FDR_significant].drop_duplicates(['Term','Library']).copy()
from collections import Counter
counts=Counter(g for genes in sig.LeadingEdge for g in genes)
C=pd.DataFrame(counts.most_common(35),columns=['Gene','Significant_pathways_with_gene'])
C.to_csv(OUT/'LeadingEdge_Gene_Frequency.csv',index=False)
if not C.empty:
 fig,ax=plt.subplots(figsize=(8,max(5,.25*len(C))))
 ax.barh(C.Gene[::-1],C.Significant_pathways_with_gene[::-1],color='#205D80')
 ax.set_xlabel('Number of significant, distinct selected pathways containing gene in leading edge')
 ax.set_title('Shared leading-edge genes (not independent evidence)',fontweight='bold')
 fig.tight_layout();fig.savefig(OUT/'Figure2_LeadingEdge_Genes.pdf');fig.savefig(OUT/'Figure2_LeadingEdge_Genes.png',dpi=600);plt.close(fig)
# Curated *hypothesis* gene groups, not an exhaustive or official KEGG membership list.
GENE_GROUPS={
 'AGE receptor / ligands':['AGER','S100A8','S100A9','S100A12','HMGB1'],
 'NF-kB signaling':['RELA','NFKB1','NFKBIA','IKBKB','CHUK','TNF','IL6','IL1B'],
 'MAPK signaling':['MAPK1','MAPK3','MAPK8','MAPK14','MAP2K3','MAP2K6','JUN','FOS'],
 'Oxidative stress':['CYBB','NCF1','NCF2','NCF4','SOD1','SOD2','HMOX1','NFE2L2'],
 'ECM / endothelial':['VEGFA','ICAM1','VCAM1','SELE','TGFB1','COL1A1','COL3A1','MMP2','MMP9'],
 'PI3K / AKT':['PIK3CA','PIK3CB','AKT1','AKT2','MTOR'],
}
GSET={g:group for group,genes in GENE_GROUPS.items() for g in genes}
listfile=Path('AGE_RAGE_KEGG_genes.txt')
if listfile.exists():
    official={x.strip().upper() for x in listfile.read_text().splitlines() if x.strip() and not x.startswith('#')}
    GSET.update({g:'User-supplied KEGG membership' for g in official})
    membership_source='User-supplied KEGG membership + manually curated hypothesis panel'
else: membership_source='Manually curated hypothesis panel only; NOT full KEGG AGE–RAGE membership'
# Optional gene-level data: only symbol-resolved inputs; do not pretend Ensembl IDs are gene symbols.
def find_col(cols,patterns):
 for pat in patterns:
  for col in cols:
   if re.search(pat,str(col),re.I):return col
 return None
rna_files=[p for p in Path('.').glob('*.csv') if 'deseq2' in p.name.lower() and 'clinical' in p.name.lower()]
protein_files=[p for p in Path('.').glob('*') if p.suffix.lower() in ['.csv','.xlsx'] and ('proteom' in p.name.lower() or 'dia' in p.name.lower())]

def load_gene_data(path,modality):
 try: df=pd.read_excel(path) if path.suffix.lower()=='.xlsx' else pd.read_csv(path)
 except Exception as e:print('Could not read',path,e);return pd.DataFrame()
 sym=find_col(df.columns,[r'^symbol$',r'^gene.symbol$',r'^gene name$',r'^gene_name$',r'^gene$'])
 lfc=find_col(df.columns,[r'HOPE_20h_vs_Clinical.*log2',r'^log2FoldChange$',r'log2.*fold',r'log2fc'])
 fdr=find_col(df.columns,[r'HOPE_20h_vs_Clinical.*p.adj',r'^padj$',r'adj.*p',r'^FDR$'])
 if sym is None or lfc is None:
  print(f'SKIP {modality}: requires gene SYMBOL and log2FC. Found columns:',list(df.columns)[:15]);return pd.DataFrame()
 x=pd.DataFrame({'Gene':df[sym].astype(str).str.upper().str.strip(),'log2FC':pd.to_numeric(df[lfc],errors='coerce'), 'FDR':pd.to_numeric(df[fdr],errors='coerce') if fdr else np.nan})
 x=x[~x.Gene.str.startswith(('ENSSSCG','NAN')) & x.log2FC.notna()]
 x=x.sort_values('FDR',na_position='last').drop_duplicates('Gene');x['Modality']=modality
 return x
mods=[]
if rna_files:mods.append(load_gene_data(rna_files[0],'RNA'))
if protein_files:mods.append(load_gene_data(protein_files[0],'Protein'))
D=pd.concat([x for x in mods if not x.empty],ignore_index=True) if any(not x.empty for x in mods) else pd.DataFrame()
if not D.empty:
 D=D[D.Gene.isin(GSET)].copy();D['Group']=D.Gene.map(GSET)
 D['Significant']=D.FDR.lt(.05);D.to_csv(OUT/'AGE_RAGE_Gene_Level_Results.csv',index=False)
 for mod in D.Modality.unique():
  M=D[D.Modality.eq(mod)].copy();M['Label']=M.Group+' | '+M.Gene
  M=M.sort_values(['Group','log2FC']);fig,ax=plt.subplots(figsize=(10,max(5,.28*len(M))))
  ax.barh(M.Label,M.log2FC,color=np.where(M.Significant,'#205D80','#B5BCC2'))
  ax.axvline(0,color='#555',lw=.8);ax.set_xlabel('log2 fold change (HOPE20h / clinical control)')
  ax.set_title(f'AGE–RAGE hypothesis genes | {mod} (blue = FDR < 0.05)',fontweight='bold')
  ax.tick_params(axis='y',labelsize=8);fig.tight_layout()
  fig.savefig(OUT/f'Figure3_{mod}_Gene_Changes.pdf');fig.savefig(OUT/f'Figure3_{mod}_Gene_Changes.png',dpi=600);plt.close(fig)
# Leading edge overlap of hypothesis panel; not direct enrichment testing.
edge=set().union(*sig.LeadingEdge.tolist()) if len(sig) else set()
R=pd.DataFrame([{'Gene':g,'Hypothesis_Group':grp,'In_Significant_Downstream_Leading_Edge':g in edge,
                 'In_Any_Selected_Leading_Edge':any(g in x for x in A.LeadingEdge)} for g,grp in GSET.items()])
R.to_csv(OUT/'AGE_RAGE_Hypothesis_Gene_LeadingEdge_Audit.csv',index=False)
# family summary for interpretation
summary=[]
for fam,s in A.groupby('Family'):
 ss=s[s.FDR_significant]
 summary.append({'Family':fam,'Pathways_screened':len(s),'FDR_lt_0.05':len(ss),
                 'Positive_significant':int((ss.NES>0).sum()),'Negative_significant':int((ss.NES<0).sum()),
                 'Top_significant_term':ss.sort_values('FDR').Term.iloc[0] if len(ss) else 'None',
                 'Top_significant_NES':ss.sort_values('FDR').NES.iloc[0] if len(ss) else np.nan})
S=pd.DataFrame(summary).sort_values('Family');S.to_csv(OUT/'AGE_RAGE_Family_Summary.csv',index=False)
with pd.ExcelWriter(OUT/'AGE_RAGE_Analysis_Tables.xlsx',engine='openpyxl') as w:
 S.to_excel(w,'Family summary',index=False)
 TOP.drop(columns=['LeadingEdge']).to_excel(w,'Top GSEA pathways',index=False)
 R.to_excel(w,'Gene audit',index=False)
 if not D.empty:D.to_excel(w,'Gene expression',index=False)
 if not C.empty:C.to_excel(w,'Leading edge genes',index=False)
 from openpyxl.styles import Font,PatternFill
 for ws in w.book:
  ws.freeze_panes='A2';ws.auto_filter.ref=ws.dimensions
  for c in ws[1]:c.fill=PatternFill('solid',fgColor='17365D');c.font=Font(color='FFFFFF',bold=True)
  for col in ws.columns:
   from openpyxl.utils import get_column_letter
   ws.column_dimensions[get_column_letter(col[0].column)].width=min(60,max(13,max(len(str(c.value or '')) for c in list(col)[:200])+2))
readme=f'''HOPE20h versus pooled clinical control (SCS4h + HOPE4h)\nInput GSEA rows: {len(G)}\nSelected pathway rows (may repeat across mechanism families): {len(A)}\nDirect AGE–RAGE KEGG enrichment: NOT TESTED because uploaded GSEA contains GO_BP and Hallmark only.\nGene panel source: {membership_source}\nGSEA sign: positive NES means gene set enriched at HOPE20h-positive end of ranking (assuming original GSEA ranking was oriented HOPE20h minus control).\nReported FDR=0 is finite-permutation/precision output, NOT literal zero probability.\nA gene appearing in multiple GO terms is not independent replication.\nGene-level analyses are omitted when symbol-resolved RNA/protein files are absent. Porcine Ensembl IDs require validated ortholog mapping.\nPathway enrichment does not demonstrate RAGE receptor activation, AGE accumulation, oxidative damage, or protein phosphorylation.\nDo not infer metabolic flux or causal mechanism from these results.\nSuggested next step: supply a ranked, symbol-mapped full transcriptome and an authoritative KEGG hsa04933 membership file for direct preranked GSEA.\n'''
(OUT/'README_INTERPRETATION.txt').write_text(readme)
with zipfile.ZipFile('HOPE_AGE_RAGE_Results.zip','w',zipfile.ZIP_DEFLATED) as z:
 for p in OUT.iterdir():z.write(p,arcname=p.name)
print(S.to_string(index=False));print('\nCreated HOPE_AGE_RAGE_Results.zip')
try:
 from google.colab import files
 files.download('HOPE_AGE_RAGE_Results.zip')
except ImportError:pass

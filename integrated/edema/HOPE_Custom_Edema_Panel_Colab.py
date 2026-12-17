"""Colab-ready: upload porcine mapping, DESeq2 CSV, DIA XLSX.
Creates NEJM-inspired panel reference and separate RNA/protein result tables (PNG+CSV).
Run as one cell or upload/run this .py in Colab.
"""
import sys, subprocess, re, zipfile
from pathlib import Path
try:
 import pandas as pd
 import numpy as np
 import matplotlib.pyplot as plt
 from matplotlib.patches import Rectangle
except ImportError:
 subprocess.check_call([sys.executable,'-m','pip','install','pandas','numpy','matplotlib','openpyxl'])
 import pandas as pd
 import numpy as np
 import matplotlib.pyplot as plt
 from matplotlib.patches import Rectangle

ALPHA=0.05
OUT=Path('HOPE_Edema_Marker_Panel'); OUT.mkdir(exist_ok=True)
# Mechanism categories and literature anchors; exploratory markers, not a validated edema signature.
GROUPS={
 'Adherens junctions': ('Dejana et al., J Cell Sci 2008; doi:10.1242/jcs.017897', ['CDH5','CTNNB1','CTNND1']),
 'Tight junctions': ('Dejana et al., Dev Cell 2009; doi:10.1016/j.devcel.2009.01.004', ['CLDN5','OCLN','TJP1','F11R']),
 'VEGF / angiopoietin signaling': ('Claesson-Welsh, Ups J Med Sci 2015; doi:10.3109/03009734.2015.1064501', ['VEGFA','KDR','FLT1','ANGPT1','ANGPT2','TEK']),
 'Aquaporin water transport': ('Cardiac Aquaporins, PMID:24158693', ['AQP1','AQP4','AQP7']),
 'Endothelial glycocalyx': ('Curry & Adamson, Ann Biomed Eng 2012; doi:10.1007/s10439-011-0429-8', ['SDC1','SDC4','GPC1','HPSE']),
 'Inflammatory endothelial injury': ('Claesson-Welsh, Ups J Med Sci 2015; doi:10.3109/03009734.2015.1064501', ['TNF','IL1B','ICAM1','VCAM1']),
 'Cytoskeleton / matrix remodeling': ('Dejana et al., Dev Cell 2009; doi:10.1016/j.devcel.2009.01.004', ['RHOA','ROCK1','MYLK','MMP2','MMP9']),
}

def locate(fragment, ext):
 roots=[Path.cwd(),Path('/content'),Path('/mnt/data')]
 found=[p for root in roots if root.exists() for p in root.glob('*'+ext) if fragment.lower() in p.name.lower()]
 return sorted(set(found),key=lambda p:('(1)' not in p.name,str(p)))[0] if found else None

def inputs():
 specs=[('Porcine_Ensembl_to_Symbol_Mapping','.csv'),('DESeq2_HOPE20h_vs_Clinical','.csv'),('DIAproteomics','.xlsx')]
 paths=[locate(a,b) for a,b in specs]
 if any(x is None for x in paths):
  try:
   from google.colab import files
   print('Upload these three files: Porcine_Ensembl_to_Symbol_Mapping(1).csv, DESeq2_HOPE20h_vs_Clinical.csv, DIAproteomics(1).xlsx')
   files.upload()
  except ImportError: pass
  paths=[locate(a,b) for a,b in specs]
 if any(x is None for x in paths):
  raise FileNotFoundError('Missing input(s): '+', '.join(specs[i][0] for i,p in enumerate(paths) if p is None))
 return paths

def clean_id(x): return re.sub(r'\.\d+$','',str(x).strip().upper())
def symbols(x):
 if pd.isna(x): return []
 return [t.strip().upper() for t in re.split(r'[;,|]',str(x)) if t.strip()]

def val(v,kind='number'):
 if pd.isna(v): return '—'
 if kind=='p': return '<0.0001' if 0<float(v)<.0001 else f'{float(v):.4f}'
 return f'{float(v):+.2f}'

def draw_table(data, title, subtitle, cols, filename, color_by=None, widths=None):
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42})
 n=len(data); widths=widths or [1]*len(cols); total=sum(widths); left=.025; right=.975
 xs=np.cumsum([0]+[w/total for w in widths]); xs=left+(right-left)*xs
 fig_h=max(4.0,1.55+.34*n); fig,ax=plt.subplots(figsize=(15.8,fig_h)); ax.set_xlim(0,1); ax.set_ylim(0,1);ax.axis('off')
 fig.patch.set_facecolor('white'); ax.set_facecolor('white')
 ax.text(left,.977,title,fontsize=15,fontweight='bold',va='top',color='#202020')
 ax.text(left,.944,subtitle,fontsize=8.6,color='#626262',va='top')
 top=.907; row_h=.80/(n+1)
 ax.plot([left,right],[top,top],color='#252525',lw=1.4)
 ax.add_patch(Rectangle((left,top-row_h),right-left,row_h,facecolor='#f0f1f2',edgecolor='none'))
 for j,c in enumerate(cols): ax.text(xs[j]+.006,top-row_h/2,c,va='center',ha='left',weight='bold',fontsize=8.7)
 ax.plot([left,right],[top-row_h,top-row_h],color='#454545',lw=.9)
 for i,record in enumerate(data):
  y=top-row_h*(i+2)
  if i%2: ax.add_patch(Rectangle((left,y),right-left,row_h,facecolor='#fafafa',edgecolor='none'))
  if color_by and record.get('NES/log2FC') is not None and pd.notna(record.get('NES/log2FC')):
   fc=record['NES/log2FC']; j=color_by
   ax.add_patch(Rectangle((xs[j]+.002,y+.003),xs[j+1]-xs[j]-.004,row_h-.006,
              facecolor='#efd7d4' if fc>0 else '#dce8f1',edgecolor='none'))
  for j,c in enumerate(cols):
   t=str(record.get(c,'')); ax.text(xs[j]+.006,y+row_h/2,t,ha='left',va='center',fontsize=8.2)
  ax.plot([left,right],[y,y],color='#dedede',lw=.5)
 ax.plot([left,right],[top-row_h*(n+1),top-row_h*(n+1)],color='#252525',lw=1.2)
 fig.text(.025,.027,'Muted red = positive log2FC; muted blue = negative log2FC. Color does not indicate statistical significance.' if color_by else 'Literature-supported exploratory marker categories; not a validated myocardial edema signature.',fontsize=8,color='#626262')
 fig.savefig(OUT/filename,dpi=250,bbox_inches='tight',facecolor='white');plt.close(fig)

mapping_path,rna_path,dia_path=inputs()
mapdf=pd.read_csv(mapping_path,dtype=str)
if not {'Ensembl_ID','Gene'}.issubset(mapdf): raise ValueError('Mapping must contain Ensembl_ID and Gene columns')
mapdf['id_clean']=mapdf.Ensembl_ID.map(clean_id)
mapdf['Gene']=mapdf.Gene.fillna('').str.strip().str.upper()
mapdf=mapdf[mapdf.Gene.ne('')]
# Preserve all mappings; multiple IDs for a symbol are reported as separate rows.
map_by_gene={g:sorted(set(v.id_clean)) for g,v in mapdf.groupby('Gene')}

rna=pd.read_csv(rna_path)
for c in ['gene_id','log2FoldChange','padj']:
 if c not in rna: raise ValueError('DESeq2 missing '+c)
rna['id_clean']=rna.gene_id.map(clean_id)
rna['log2FoldChange']=pd.to_numeric(rna.log2FoldChange,errors='coerce')
rna['padj']=pd.to_numeric(rna.padj,errors='coerce')
rna_by_id={k:v for k,v in rna.groupby('id_clean',sort=False)}

dia=pd.read_excel(dia_path)
required=['Gene Name','Protein IDs','HOPE_20h_vs_Clinical_Ctrl_4h_log2 fold change','HOPE_20h_vs_Clinical_Ctrl_4h_p.adj']
for c in required:
 if c not in dia: raise ValueError('DIA missing '+c)
fc_col=required[2];padj_col=required[3]
dia[fc_col]=pd.to_numeric(dia[fc_col],errors='coerce');dia[padj_col]=pd.to_numeric(dia[padj_col],errors='coerce')
dia_by_symbol={}
for _,r in dia.iterrows():
 for s in symbols(r['Gene Name']): dia_by_symbol.setdefault(s,[]).append(r)

panel=[];rna_rows=[];protein_rows=[]
for group,(citation,genes) in GROUPS.items():
 for gene in genes:
  panel.append({'Group':group,'Gene / protein':gene,'Supporting citation':citation})
  ids=map_by_gene.get(gene,[])
  if not ids:
   rna_rows.append({'Group':group,'Marker':gene,'Identifier':'—','NES/log2FC':np.nan,'log2FC':'—','Adjusted P':'—','Significance':'Unmapped'})
  else:
   for ensembl in ids:
    hits=rna_by_id.get(ensembl)
    if hits is None:
     rna_rows.append({'Group':group,'Marker':gene,'Identifier':ensembl,'NES/log2FC':np.nan,'log2FC':'—','Adjusted P':'—','Significance':'Not in DESeq2'})
    else:
     for _,hit in hits.iterrows():
      fc,p=hit.log2FoldChange,hit.padj
      sig='Significant' if pd.notna(p) and p<ALPHA else ('Not significant' if pd.notna(p) else 'P not estimable')
      rna_rows.append({'Group':group,'Marker':gene,'Identifier':ensembl,'NES/log2FC':fc,'log2FC':val(fc),'Adjusted P':val(p,'p'),'Significance':sig})
  hits=dia_by_symbol.get(gene,[])
  if not hits:
   protein_rows.append({'Group':group,'Marker':gene,'Identifier':'—','NES/log2FC':np.nan,'log2FC':'—','Adjusted P':'—','Significance':'Not detected / unmatched'})
  else:
   for hit in hits:
    fc,p=hit[fc_col],hit[padj_col]
    sig='Significant' if pd.notna(p) and p<ALPHA else ('Not significant' if pd.notna(p) else 'P not estimable')
    protein_rows.append({'Group':group,'Marker':gene,'Identifier':str(hit['Protein IDs']),'NES/log2FC':fc,'log2FC':val(fc),'Adjusted P':val(p,'p'),'Significance':sig})

pd.DataFrame(panel).to_csv(OUT/'01_Literature_Marker_Panel.csv',index=False)
pd.DataFrame(rna_rows).drop(columns=['NES/log2FC']).to_csv(OUT/'02_RNA_Results.csv',index=False)
pd.DataFrame(protein_rows).drop(columns=['NES/log2FC']).to_csv(OUT/'03_Protein_Results.csv',index=False)
# Panel has long citations: show compact group summaries in figure; complete citations in CSV.
refrows=[{'Group':g,'Markers':', '.join(markers),'Reference':ref.split(';')[0]} for g,(ref,markers) in GROUPS.items()]
draw_table(refrows,'Table 1. Literature-informed myocardial edema / permeability panel',
           'Porcine HOPE preservation | biological categories and candidate markers',
           ['Group','Markers','Reference'],'01_Literature_Marker_Panel.png',widths=[2.2,5.4,3.4])
for omics,rows,filename in [('RNA-seq',rna_rows,'02_RNA_Results.png'),('DIA proteomics',protein_rows,'03_Protein_Results.png')]:
 # Avoid overly tall unreadable figure: paginate at 19 rows.
 for page,start in enumerate(range(0,len(rows),19),1):
  subset=rows[start:start+19]
  outname=filename.replace('.png',f'_page{page}.png')
  draw_table(subset,f'Table 2. {omics}: edema / permeability markers',
             'HOPE 20 h vs Clinical 4 h | FDR-adjusted P < 0.05 | missing ≠ nonsignificant',
             ['Group','Marker','Identifier','log2FC','Adjusted P','Significance'],outname,
             color_by=3,widths=[2.5,1.0,2.4,.8,1.1,1.7])
zip_path=Path('HOPE_Edema_Marker_Panel_Tables.zip')
with zipfile.ZipFile(zip_path,'w',zipfile.ZIP_DEFLATED) as z:
 for p in OUT.iterdir(): z.write(p,arcname=p.name)
print('Files saved in',OUT.resolve(),'and',zip_path.resolve())
print('RNA significance counts:',pd.Series([r['Significance'] for r in rna_rows]).value_counts().to_dict())
print('Protein significance counts:',pd.Series([r['Significance'] for r in protein_rows]).value_counts().to_dict())
try:
 from google.colab import files
 files.download(str(zip_path))
except ImportError: pass

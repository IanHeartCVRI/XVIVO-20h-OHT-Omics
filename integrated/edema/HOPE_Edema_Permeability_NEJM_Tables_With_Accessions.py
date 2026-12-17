#!/usr/bin/env python3
"""NEJM-inspired pathway tables from RNA and protein GSEA CSVs.

Colab: upload RNA_All_GSEA_Results(1).csv and Prot_GSEA_All_Libraries(1).csv.
Exports independent RNA and protein tables as PDF, SVG, PNG and CSV.
The tables display pathway GO/Reactome accession identifiers alongside names.
Requires: pandas, matplotlib, numpy.
"""
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ALPHA = 0.05
OUTPUT = Path('HOPE_Edema_Permeability_NEJM_With_Accessions')
OUTPUT.mkdir(exist_ok=True)
# Stable identifiers ensure an exact pathway match across libraries.
SELECTED = {
 'Transcriptomic': [
  ('Regulation of blood vessel endothelial cell migration','GO:0043535'),
  ('Gap junction trafficking','R-HSA-190828'),
  ('Gap junction trafficking and regulation','R-HSA-157858'),
  ('Regulation of establishment of endothelial barrier','GO:1903140'),
 ],
 'Proteomic': [
  ('Cell–cell junction organization','R-HSA-421270'),
  ('Aquaporin-mediated transport','R-HSA-445717'),
  ('Establishment of endothelial barrier','GO:0061028'),
  ('VEGFR2-mediated vascular permeability','R-HSA-5218920'),
 ]
}

def locate(fragment):
    for folder in (Path.cwd(),Path('/content'),Path('/mnt/data')):
        if folder.exists():
            matches = sorted(folder.glob('*'+fragment+'*.csv'))
            if matches:
                return next((p for p in matches if '(1)' in p.name), matches[0])
    return None

rna_file = locate('RNA_All_GSEA_Results')
protein_file = locate('Prot_GSEA_All_Libraries')
if rna_file is None or protein_file is None:
    try:
        from google.colab import files
        print('Upload BOTH GSEA source CSVs.')
        files.upload()
    except ImportError:
        pass
    rna_file = locate('RNA_All_GSEA_Results')
    protein_file = locate('Prot_GSEA_All_Libraries')
if rna_file is None or protein_file is None:
    raise FileNotFoundError('Need RNA_All_GSEA_Results(1).csv and Prot_GSEA_All_Libraries(1).csv')

plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'svg.fonttype':'none'})
RED = '#F1D7D4'
BLUE = '#D9E7F2'
WHITE = '#FFFFFF'
INK = '#222222'
GRAY = '#707070'

def extract(path, omics):
    df = pd.read_csv(path)
    for col in ('Term','NES','FDR q-val'):
        if col not in df.columns:
            raise ValueError(f'Missing {col!r} in {path}')
    df['NES'] = pd.to_numeric(df['NES'], errors='coerce')
    df['FDR q-val'] = pd.to_numeric(df['FDR q-val'], errors='coerce')
    records = []
    for label, identifier in SELECTED[omics]:
        # GO/Reactome IDs occur at end of Term; do not match other IDs accidentally.
        hits = df.loc[df['Term'].astype(str).str.contains(identifier + r'\)?$', regex=True, na=False)]
        if len(hits) != 1:
            raise ValueError(f'{omics}: expected 1 match for {identifier}, found {len(hits)}')
        row = hits.iloc[0]
        nes, fdr = float(row['NES']), float(row['FDR q-val'])
        if not np.isfinite(nes) or not np.isfinite(fdr) or not 0 <= fdr <= 1:
            raise ValueError(f'Invalid NES/FDR for {identifier}')
        records.append({'Pathway':label, 'Identifier':identifier,
                        'Library':str(row['Term']).split('::')[0] if '::' in str(row['Term']) else str(row.get('Library','')),
                        'NES':nes,'FDR q-value':fdr,'Significant (FDR < 0.05)': 'Yes' if fdr < ALPHA else 'No',
                        'Direction':'Positive' if nes > 0 else 'Negative' if nes < 0 else 'Neutral',
                        'Source term':str(row['Term'])})
    result = pd.DataFrame(records)
    result.to_csv(OUTPUT / f'{omics}_Edema_GSEA.csv',index=False)
    return result

def make_table(data, omics):
    n=len(data)
    fig,ax=plt.subplots(figsize=(15.8, 5.1))
    ax.set_xlim(0,1); ax.set_ylim(0,1); ax.axis('off')
    fig.patch.set_facecolor('white')
    ax.text(.03,.92, f'{omics} GSEA | Vascular permeability and tissue edema',
            fontsize=17,weight='bold',color=INK,ha='left',va='center')
    ax.text(.03,.845,'Extended Preservation (HOPE 20 h) vs. Clinical (SCS 4 h + HOPE 4 h)',
            fontsize=10.5,color=GRAY,ha='left',va='center')
    left,right=.03,.97
    header_y=.733
    cols={'Pathway':.045,'Accession':.585,'NES':.735,'FDR q-value':.845,'Significant':.94}
    ax.plot([left,right],[.795,.795],color=INK,lw=1.4)
    for label,x in cols.items():
        ax.text(x,header_y,label,fontsize=10.5,weight='bold',va='center',ha='left' if label=='Pathway' else 'center',color=INK)
    ax.plot([left,right],[.687,.687],color=INK,lw=.95)
    top=.682
    row_h=.115
    for i,r in data.iterrows():
        ytop=top-i*row_h
        ybottom=ytop-row_h
        yc=(ytop+ybottom)/2
        if r['NES'] > 0: color=RED
        elif r['NES'] < 0: color=BLUE
        else: color=WHITE
        ax.add_patch(Rectangle((left,ybottom+.006),right-left,row_h-.012,facecolor=color,edgecolor='none'))
        ax.text(cols['Pathway'],yc,r['Pathway'],fontsize=10.0,va='center',ha='left',color=INK)
        ax.text(cols['Accession'],yc,r['Identifier'],fontsize=10,va='center',ha='center',color=INK)
        ax.text(cols['NES'],yc,f"{r['NES']:+.2f}",fontsize=10.5,va='center',ha='center',color=INK)
        fdr=r['FDR q-value']
        ax.text(cols['FDR q-value'],yc,'0 (reported)' if fdr == 0 else f'{fdr:.4f}',fontsize=10,va='center',ha='center',color=INK)
        sig=r['Significant (FDR < 0.05)'] == 'Yes'
        ax.text(cols['Significant'],yc,'Yes' if sig else 'No',fontsize=10.5,
                weight='bold' if sig else 'normal',va='center',ha='center',color=INK if sig else GRAY)
        ax.plot([left,right],[ybottom,ybottom],color='#D1D1D1',lw=.65)
    ax.plot([left,right],[top-n*row_h,top-n*row_h],color=INK,lw=1.2)
    ax.text(.03,.113,'Muted red: positive NES    |    Muted blue: negative NES    |    Significance: FDR q-value < 0.05',
            fontsize=9.1,color=GRAY,va='center')
    ax.text(.03,.063,'Reported FDR = 0 reflects estimation/reporting resolution; it does not imply zero false-discovery probability.',
            fontsize=8.6,color=GRAY,va='center')
    stem=OUTPUT/f'{omics}_Edema_GSEA_NEJM_Table'
    for extension in ('pdf','svg','png'):
        fig.savefig(f'{stem}.{extension}',dpi=600 if extension=='png' else None,
                    facecolor='white',bbox_inches='tight',pad_inches=.12)
    plt.close(fig)

rna=extract(rna_file,'Transcriptomic')
protein=extract(protein_file,'Proteomic')
make_table(rna,'Transcriptomic')
make_table(protein,'Proteomic')
pd.concat([rna.assign(Omics='Transcriptomic'),protein.assign(Omics='Proteomic')]).to_csv(OUTPUT/'Combined_Edema_GSEA.csv',index=False)
zip_path=Path('HOPE_Edema_Permeability_NEJM_With_Accessions.zip')
with zipfile.ZipFile(zip_path,'w',zipfile.ZIP_DEFLATED) as z:
    for f in OUTPUT.iterdir():
        z.write(f,arcname=f.name)
print('Created:',zip_path.resolve())
print(rna[['Pathway','Identifier','NES','FDR q-value','Significant (FDR < 0.05)']].to_string(index=False))
print(protein[['Pathway','Identifier','NES','FDR q-value','Significant (FDR < 0.05)']].to_string(index=False))
try:
    from google.colab import files
    files.download(str(zip_path))
except ImportError:
    pass

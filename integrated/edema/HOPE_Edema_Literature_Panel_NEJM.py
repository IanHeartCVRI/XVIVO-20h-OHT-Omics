#!/usr/bin/env python3
"""Literature-based myocardial edema/permeability panel, NEJM-inspired tables.

INPUTS (in same folder, /content, or /mnt/data):
  DESeq2_HOPE20h_vs_Clinical.csv
  DIAproteomics(1).xlsx
  pig_gene_mapping.csv / .xlsx (two columns: gene_id, gene_symbol)

OUTPUTS: reference panel, separate RNA/protein results, combined results;
PDF, SVG, 600-dpi PNG, CSV; bundled ZIP.

Requires: pip install pandas numpy matplotlib openpyxl
NOTE: Gene annotation mapping is essential to identify RNA hits. Missing
mapping is explicitly reported as 'Unresolved: annotation required'.
"""
from pathlib import Path
import re, zipfile, sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

OUT=Path('HOPE_Edema_Literature_Panel_NEJM'); OUT.mkdir(exist_ok=True)
FDR_CUTOFF=0.05
# References are literature supporting inclusion in the candidate panel,
# not evidence that any candidate is significant in these experimental data.
REFS={
 'R1':'https://pmc.ncbi.nlm.nih.gov/articles/PMC4278616/',
 'R2':'https://pmc.ncbi.nlm.nih.gov/articles/PMC8005435/',
 'R3':'https://pubmed.ncbi.nlm.nih.gov/24158693/',
 'R4':'https://pubmed.ncbi.nlm.nih.gov/37555800/',
 'R5':'https://pubmed.ncbi.nlm.nih.gov/12162724/',
 'R6':'https://www.nature.com/articles/ncb1752',
}
PANEL={
 'Adherens junctions': [('CDH5','R1; R2; R6'),('CTNNB1','R1; R2'),('CTNND1','R2')],
 'Tight junctions': [('CLDN5','R1; R2; R6'),('OCLN','R1; R2'),('TJP1','R1; R2'),('F11R','R1; R2')],
 'Permeability signaling': [('VEGFA','R2'),('KDR','R2'),('FLT1','R2'),('ANGPT1','R2'),('ANGPT2','R2'),('TEK','R2')],
 'Water transport': [('AQP1','R3'),('AQP4','R3'),('AQP7','R3')],
 'Endothelial glycocalyx': [('SDC1','R4'),('SDC4','R4'),('GPC1','R4'),('HPSE','R4')],
 'Inflammatory barrier disruption': [('TNF','R2'),('IL1B','R2'),('ICAM1','R2'),('VCAM1','R2')],
 'Cytoskeletal / matrix remodeling': [('RHOA','R1; R2'),('ROCK1','R1; R2'),('MYLK','R1; R2'),('MMP2','R5'),('MMP9','R5')],
}
# Group-level sources are provided as biological context, not gene-specific
# evidence for each candidate. Validate individual citations before publication.

def locate(part):
    found=[]
    for root in (Path.cwd(),Path('/content'),Path('/mnt/data')):
        if root.exists(): found.extend(p for p in root.iterdir() if p.is_file() and part.lower() in p.name.lower())
    return sorted(set(found),key=lambda p:(len(p.name),str(p)))[0] if found else None

def upload_if_missing():
    if locate('DESeq2_HOPE20h_vs_Clinical') and locate('DIAproteomics'):
        return
    try:
        from google.colab import files
        print('Upload RNA DESeq2 CSV, DIA proteomics XLSX, and gene mapping CSV/XLSX.')
        files.upload()
    except ImportError: pass

def find_mapping():
    for hint in ['pig_gene_mapping','ensembl_gene_mapping','gene_id_to_symbol','gene_annotation']:
        p=locate(hint)
        if p and p.suffix.lower() in ('.csv','.xlsx','.xls'): return p
    return None

def read_any(p):
    return pd.read_excel(p) if p.suffix.lower() in ('.xlsx','.xls') else pd.read_csv(p)

def clean_symbol(s):
    if pd.isna(s): return ''
    return str(s).strip().upper()

def get_map(path):
    if path is None: return {}
    df=read_any(path)
    norm={str(c).lower().replace(' ','').replace('_',''):c for c in df.columns}
    idcol=next((norm[k] for k in ['geneid','ensemblgeneid','ensemblid','ensembl'] if k in norm),None)
    symcol=next((norm[k] for k in ['genesymbol','genename','symbol','externalgenename','hgncsymbol'] if k in norm),None)
    if not idcol or not symcol:
        raise ValueError(f'Mapping needs gene_id and gene_symbol columns. Found: {list(df.columns)}')
    df=df[[idcol,symcol]].dropna()
    df[idcol]=df[idcol].astype(str).str.replace(r'\.\d+$','',regex=True).str.strip()
    df[symcol]=df[symcol].map(clean_symbol)
    ambiguous=df.groupby(idcol)[symcol].nunique()
    if (ambiguous>1).any():
        print('WARNING: conflicting symbols for',int((ambiguous>1).sum()),'Ensembl IDs; excluding those IDs.')
        df=df[~df[idcol].isin(ambiguous[ambiguous>1].index)]
    return dict(zip(df[idcol],df[symcol]))

def p_fmt(p):
    if pd.isna(p): return '—'
    if p==0: return '0 (reported)'
    return f'{p:.4f}' if p>=0.0001 else f'{p:.2e}'

def base_panel():
    rows=[]
    for group,entries in PANEL.items():
        for gene,refs in entries:
            rows.append({'Biological grouping':group,'Gene / protein':gene,'Literature references':refs})
    return pd.DataFrame(rows)

def extract_rna(panel,source,mapping):
    df=pd.read_csv(source)
    needed={'gene_id','log2FoldChange','padj'}
    if not needed.issubset(df.columns): raise ValueError(f'RNA columns missing: {needed-set(df.columns)}')
    df['gene_id']=df['gene_id'].astype(str).str.replace(r'\.\d+$','',regex=True)
    df['gene_symbol']=df['gene_id'].map(mapping)
    df['log2FoldChange']=pd.to_numeric(df['log2FoldChange'],errors='coerce')
    df['padj']=pd.to_numeric(df['padj'],errors='coerce')
    rows=[]
    for row in panel.to_dict('records'):
        gene=row['Gene / protein']; hits=df.loc[df['gene_symbol']==gene]
        if hits.empty:
            status='Unresolved: annotation required' if not mapping else 'Not detected / unmapped'
            rows.append({**row,'Omics':'RNA','Source ID':'—','log2FC':np.nan,'Adjusted P':np.nan,'Status':status})
        else:
            for _,r in hits.iterrows():
                p=r['padj']; fc=r['log2FoldChange']
                status='Significant' if pd.notna(p) and p<FDR_CUTOFF else ('Not significant' if pd.notna(p) else 'Adjusted P unavailable')
                rows.append({**row,'Omics':'RNA','Source ID':r['gene_id'],'log2FC':fc,'Adjusted P':p,'Status':status})
    return pd.DataFrame(rows)

def extract_protein(panel,source):
    df=pd.read_excel(source)
    needed=['Gene Name','Protein IDs']
    if any(x not in df.columns for x in needed): raise ValueError(f'Proteomics needs {needed}')
    fc_col=next((c for c in df if 'log2 fold change' in str(c).lower() and 'hope_20h' in str(c).lower()),None)
    p_col=next((c for c in df if 'p.adj' in str(c).lower() and 'hope_20h' in str(c).lower()),None)
    if not fc_col or not p_col: raise ValueError('Cannot find HOPE_20h log2 fold change and adjusted p columns.')
    df['_fc']=pd.to_numeric(df[fc_col],errors='coerce'); df['_p']=pd.to_numeric(df[p_col],errors='coerce')
    # Exact token matching avoids false matches such as AQP1 vs AQP10.
    def tokens(v): return {clean_symbol(x) for x in re.split(r'[;,|\s]+',str(v)) if x.strip()}
    df['_genes']=df['Gene Name'].map(tokens)
    rows=[]
    for row in panel.to_dict('records'):
        gene=row['Gene / protein']; hits=df.loc[df['_genes'].map(lambda s:gene in s)]
        if hits.empty:
            rows.append({**row,'Omics':'Protein','Source ID':'—','log2FC':np.nan,'Adjusted P':np.nan,'Status':'Not detected'})
        else:
            for _,r in hits.iterrows():
                p=r['_p']; fc=r['_fc']
                status='Significant' if pd.notna(p) and p<FDR_CUTOFF else ('Not significant' if pd.notna(p) else 'Adjusted P unavailable')
                rows.append({**row,'Omics':'Protein','Source ID':str(r['Protein IDs']),'log2FC':fc,'Adjusted P':p,'Status':status})
    return pd.DataFrame(rows)

BG_RED='#F5DFDE'; BG_BLUE='#DFE9F3'; WHITE='#FFFFFF'; INK='#202A32'; GRAY='#63717C'

def render(df,kind,stem):
    """Publication-style table, muted fill ONLY for numeric direction of log2FC."""
    if kind=='Panel':
        cols=['Biological grouping','Gene / protein','Literature references']
        widths=[0.38,0.26,0.36]
        note='References describe biological context; inclusion does not imply differential expression.'
    else:
        cols=['Biological grouping','Gene / protein','log2FC','Adjusted P','Status']
        widths=[0.36,0.18,0.13,0.15,0.18]
        note='Muted red: positive log2FC; muted blue: negative log2FC. Significance: adjusted P < 0.05.'
    groups=list(df['Biological grouping'].drop_duplicates())
    n=len(df)
    fig_h=max(5.8,2.2+0.36*n)
    fig,ax=plt.subplots(figsize=(15,fig_h))
    ax.set_xlim(0,1);ax.set_ylim(0,n+2.6);ax.axis('off')
    fig.patch.set_facecolor('white')
    fig.subplots_adjust(left=.035,right=.965,top=.94,bottom=.065)
    ax.text(0,n+2.25, 'MYOCARDIAL EDEMA AND VASCULAR PERMEABILITY',fontsize=15,fontweight='bold',color=INK,va='center')
    ax.text(0,n+1.75, f'{kind} | Extended HOPE (20 h) vs. Clinical (SCS 4 h + HOPE 4 h)' if kind!='Panel' else 'Literature-informed candidate marker panel',fontsize=11,color=GRAY,va='center')
    edges=np.cumsum([0]+widths)
    y=n+0.75
    ax.add_patch(Rectangle((0,y-.38),1,.72,facecolor='#F0F2F4',edgecolor='none'))
    for j,c in enumerate(cols):
        ax.text(edges[j]+.012,y,c,fontsize=10,fontweight='bold',color=INK,va='center')
    ax.plot([0,1],[y-.4,y-.4],color='#374957',lw=1.25)
    previous=None
    for i,r in enumerate(df.to_dict('records')):
        yy=n-i-.04
        if i%2==1: ax.add_patch(Rectangle((0,yy-.39),1,.8,facecolor='#FAFAFB',edgecolor='none'))
        if r['Biological grouping']!=previous:
            ax.plot([0,1],[yy+.4,yy+.4],color='#A5AFB6',lw=.8)
        previous=r['Biological grouping']
        for j,c in enumerate(cols):
            val=r[c]
            if c=='log2FC':
                if pd.notna(val):
                    ax.add_patch(Rectangle((edges[j]+.004,yy-.36),widths[j]-.008,.72,
                       facecolor=BG_RED if val>0 else (BG_BLUE if val<0 else WHITE),edgecolor='none'))
                    val=f'{val:+.2f}'
                else: val='—'
            elif c=='Adjusted P': val=p_fmt(val)
            elif pd.isna(val): val='—'
            ax.text(edges[j]+.012,yy,str(val),fontsize=9.1,color=INK,va='center')
        ax.plot([0,1],[yy-.4,yy-.4],color='#E0E5E8',lw=.45)
    ax.text(0,-.7,note,fontsize=8.5,color=GRAY)
    if kind!='Panel':
        ax.text(0,-1.1,'Not detected and unmapped are not equivalent to nonsignificant. No fold-change cutoff applied.',fontsize=8,color=GRAY)
    for ext in ('pdf','svg','png'):
        fig.savefig(OUT/f'{stem}.{ext}',dpi=600 if ext=='png' else None,bbox_inches='tight',facecolor='white')
    plt.close(fig)

def main():
    upload_if_missing()
    rna_file=locate('DESeq2_HOPE20h_vs_Clinical')
    prot_file=locate('DIAproteomics')
    if not rna_file or not prot_file:
        raise FileNotFoundError('Upload DESeq2_HOPE20h_vs_Clinical.csv and DIAproteomics(1).xlsx')
    map_file=find_mapping(); mapping=get_map(map_file)
    print('RNA:',rna_file,'\nProtein:',prot_file,'\nAnnotation:',map_file or 'NOT PROVIDED — RNA unresolved')
    panel=base_panel()
    rna=extract_rna(panel,rna_file,mapping)
    prot=extract_protein(panel,prot_file)
    combined=pd.concat([rna,prot],ignore_index=True)
    for stem,df,kind in [
      ('01_Literature_Panel',panel,'Panel'),
      ('02_RNA_Results',rna,'RNA'),
      ('03_Protein_Results',prot,'Protein'),
    ]:
        df.to_csv(OUT/f'{stem}.csv',index=False)
        render(df,kind,stem)
    combined.to_csv(OUT/'04_Combined_Results.csv',index=False)
    pd.DataFrame([{'Reference':k,'URL':v} for k,v in REFS.items()]).to_csv(OUT/'05_References.csv',index=False)
    print('\nResults by omics/status:')
    print(combined.groupby(['Omics','Status']).size().to_string())
    if not mapping: print('\nWARNING: Supply pig_gene_mapping.csv with gene_id,gene_symbol to resolve RNA.')
    dest=Path('HOPE_Edema_Literature_Panel_NEJM.zip')
    with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED) as z:
        for f in sorted(OUT.iterdir()):
            if f.is_file():z.write(f,arcname=f.name)
    print('\nOutput:',dest.resolve())
    try:
        from google.colab import files
        files.download(str(dest))
    except ImportError: pass

if __name__=='__main__':main()

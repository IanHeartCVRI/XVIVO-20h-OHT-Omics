#!/usr/bin/env python3
"""Annotate ALL significant GSEA leading-edge genes with gene-level DESeq2 results.
Inputs (upload in Colab): GSEA_LEADING_EDGE_GENES.csv, DESeq2_HOPE20h_vs_Clinical.csv,
Porcine_Ensembl_to_Symbol_Mapping.csv. No genes/pathways/results are preselected.
Comparisons lacking a matching DESeq2 file are NOT labeled non-significant.
"""
from pathlib import Path
from itertools import combinations
import re, zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

PATHWAY_FDR = 0.05
GENE_FDR = 0.05
# Optional stricter DEG definition. Set to 1 for FDR<0.05 AND |log2FC|>=1.
MIN_ABS_LOG2FC = 0.0
TOP_PLOT_GENES = 30   # visual display only
TOP_PLOT_PATHWAYS = 25  # visual display only
OUT = Path('HOPE_Leading_Edge_DEG_Annotation')
OUT.mkdir(exist_ok=True)

def get_inputs():
    locations = [Path.cwd(), Path('/content'), Path('/mnt/data')]
    def discover():
        found = {}
        for root in locations:
            if not root.exists(): continue
            for p in root.iterdir():
                if not p.is_file() or p.suffix.lower() not in ('.csv', '.xlsx'): continue
                n = p.name.lower()
                if 'gsea_leading_edge_genes' in n: found.setdefault('leading', p)
                elif 'porcine_ensembl_to_symbol_mapping' in n: found.setdefault('mapping', p)
                elif n.startswith('deseq2_') and '_vs_' in n: found.setdefault('deseq_'+p.stem.lower(), p)
        return found
    found = discover()
    if not ('leading' in found and 'mapping' in found and any(k.startswith('deseq_') for k in found)):
        try:
            from google.colab import files
            print('Upload leading-edge CSV, porcine symbol mapping CSV, and all matching DESeq2 CSVs.')
            files.upload()
            found = discover()
        except ImportError: pass
    if 'leading' not in found or 'mapping' not in found or not any(k.startswith('deseq_') for k in found):
        raise FileNotFoundError('Need leading-edge CSV, Ensembl-to-symbol mapping, and at least one DESeq2 CSV.')
    return found

def load(p):
    return pd.read_excel(p) if p.suffix.lower()=='.xlsx' else pd.read_csv(p)

def normalize_comparison(s):
    return re.sub(r'[^a-z0-9]', '', str(s).lower())

def infer_comparison(p):
    # Filename must contain explicit contrast name, e.g. DESeq2_HOPE20h_vs_Clinical.csv
    m = re.search(r'(hope\w+_vs_\w+)', p.stem, flags=re.I)
    return m.group(1) if m else None

def main():
    inputs = get_inputs()
    le = load(inputs['leading'])
    needed = {'Comparison','Library','Pathway','Gene','NES','FDR'}
    if not needed.issubset(le.columns): raise ValueError(f'Leading-edge CSV missing: {needed-set(le.columns)}')
    le = le.copy()
    le['Gene'] = le['Gene'].astype('string').str.strip().str.upper()
    le['FDR'] = pd.to_numeric(le['FDR'], errors='coerce')
    le['NES'] = pd.to_numeric(le['NES'], errors='coerce')
    le = le.loc[le['FDR'].lt(PATHWAY_FDR) & le['Gene'].notna() & le['Gene'].ne('')].copy()
    le = le.drop_duplicates(['Comparison','Library','Pathway','Gene'])

    mapping = load(inputs['mapping'])
    if not {'Ensembl_ID','Gene'}.issubset(mapping): raise ValueError('Mapping requires Ensembl_ID and Gene columns')
    mapping = mapping[['Ensembl_ID','Gene']].dropna().copy()
    mapping['Gene'] = mapping['Gene'].astype(str).str.strip().str.upper()
    mapping['Ensembl_ID'] = mapping['Ensembl_ID'].astype(str).str.replace(r'\.\d+$','',regex=True)
    # Retain only unambiguous symbol -> Ensembl mappings; ambiguity is reported rather than silently resolved.
    mapping = mapping.drop_duplicates()
    ambiguous_symbols = set(mapping.groupby('Gene')['Ensembl_ID'].nunique().loc[lambda s:s>1].index)
    mapping_good = mapping[~mapping['Gene'].isin(ambiguous_symbols)].drop_duplicates('Gene')
    symbol_to_id = mapping_good.set_index('Gene')['Ensembl_ID']
    le['Ensembl_ID'] = le['Gene'].map(symbol_to_id)
    le['Mapping_Status'] = np.where(le['Gene'].isin(ambiguous_symbols),'Ambiguous symbol',np.where(le['Ensembl_ID'].isna(),'Unmapped','Mapped'))

    deseq_files = [v for k,v in inputs.items() if k.startswith('deseq_')]
    deseq_by_contrast = {}
    for path in deseq_files:
        contrast = infer_comparison(path)
        if not contrast:
            print(f'SKIPPING {path.name}: cannot infer comparison from filename');continue
        key = normalize_comparison(contrast)
        if key in deseq_by_contrast: raise ValueError(f'Duplicate DESeq2 comparison: {contrast}')
        d = load(path)
        req = {'gene_id','padj','log2FoldChange'}
        if not req.issubset(d.columns): raise ValueError(f'{path.name} missing {req-set(d.columns)}')
        d = d[['gene_id','padj','log2FoldChange']].copy()
        d['gene_id'] = d['gene_id'].astype(str).str.replace(r'\.\d+$','',regex=True)
        d['padj'] = pd.to_numeric(d['padj'],errors='coerce')
        d['log2FoldChange'] = pd.to_numeric(d['log2FoldChange'],errors='coerce')
        if d['gene_id'].duplicated().any(): raise ValueError(f'{path.name} has duplicate gene IDs; resolve before merging')
        deseq_by_contrast[key] = (contrast, d.set_index('gene_id'))

    annotated = []
    for comparison, part in le.groupby('Comparison',sort=False):
        key = normalize_comparison(comparison)
        part = part.copy()
        if key not in deseq_by_contrast:
            part['DESeq2_Comparison_Available'] = False
            part['DESeq2_padj'] = np.nan
            part['DESeq2_log2FC'] = np.nan
            part['DEG_Status'] = 'Not assessed: matching DESeq2 contrast unavailable'
            part['Significant_DEG'] = pd.Series(pd.NA,index=part.index,dtype='boolean')
        else:
            _, d = deseq_by_contrast[key]
            part['DESeq2_Comparison_Available'] = True
            part['DESeq2_padj'] = part['Ensembl_ID'].map(d['padj'])
            part['DESeq2_log2FC'] = part['Ensembl_ID'].map(d['log2FoldChange'])
            has_id = part['Ensembl_ID'].isin(d.index)
            valid = has_id & part['DESeq2_padj'].notna() & part['DESeq2_log2FC'].notna()
            significant = part['DESeq2_padj'].lt(GENE_FDR) & part['DESeq2_log2FC'].abs().ge(MIN_ABS_LOG2FC)
            part['Significant_DEG'] = pd.Series(pd.NA,index=part.index,dtype='boolean')
            part.loc[valid,'Significant_DEG'] = significant.loc[valid].astype(bool)
            part['DEG_Status'] = np.select(
                [part['Mapping_Status'].eq('Ambiguous symbol'),part['Mapping_Status'].eq('Unmapped'),~has_id,~valid,valid & significant],
                ['Ambiguous symbol mapping','Unmapped symbol','Gene absent from DESeq2','DESeq2 padj/log2FC unavailable','Significant DEG'],
                default='Not significant DEG')
        annotated.append(part)
    a = pd.concat(annotated,ignore_index=True)
    a.to_csv(OUT/'All_Significant_Leading_Edge_Genes_DEG_Annotated.csv',index=False)

    # Each distinct comparison-library-pathway is one pathway membership.
    pathway_cols = ['Comparison','Library','Pathway']
    rec = a.groupby(['Comparison','Gene'],dropna=False).agg(
        N_Distinct_Pathways=('Pathway','nunique'),
        N_Library_Pathway_Memberships=('Library','size'),
        Significant_DEG=('Significant_DEG',lambda x: bool(x.eq(True).any()) if x.notna().any() else pd.NA),
        DEG_Status=('DEG_Status','first'),
        DESeq2_padj=('DESeq2_padj','first'),
        DESeq2_log2FC=('DESeq2_log2FC','first'),
        Mapping_Status=('Mapping_Status','first'),
    ).reset_index().sort_values(['Comparison','N_Library_Pathway_Memberships','Gene'],ascending=[True,False,True])
    rec.to_csv(OUT/'Gene_Recurrence_With_DEG_Status.csv',index=False)

    summaries=[]
    pairs=[]
    for (comp,lib,path), g in a.groupby(pathway_cols,sort=False):
        summaries.append({'Comparison':comp,'Library':lib,'Pathway':path,'NES':g['NES'].iloc[0],
            'GSEA_FDR':g['FDR'].iloc[0],'N_Leading_Edge_Genes':len(g),
            'N_Significant_DEGs':int(g['Significant_DEG'].eq(True).sum()),
            'N_Assessed_Genes':int(g['Significant_DEG'].notna().sum()),
            'N_Unassessed_Genes':int(g['Significant_DEG'].isna().sum()),
            'Significant_DEG_Symbols':'; '.join(sorted(g.loc[g['Significant_DEG'].eq(True),'Gene'].unique()))})
    pd.DataFrame(summaries).to_csv(OUT/'Pathway_DEG_Enrichment_Summary.csv',index=False)

    # Exhaustive pairwise pathway overlap per comparison, including zero-overlap pairs.
    # Count DEG overlap only for genes assessed by DESeq2, never treat NA as False.
    for comp,g in a.groupby('Comparison',sort=False):
        groups={ (lib,path):set(sub['Gene']) for (lib,path),sub in g.groupby(['Library','Pathway']) }
        degs=set(g.loc[g['Significant_DEG'].eq(True),'Gene'])
        assessed=set(g.loc[g['Significant_DEG'].notna(),'Gene'])
        for (lib1,p1),(lib2,p2) in combinations(groups,2):
            s1,s2=groups[(lib1,p1)],groups[(lib2,p2)]
            shared=s1&s2
            pairs.append({'Comparison':comp,'Library_A':lib1,'Pathway_A':p1,'Library_B':lib2,'Pathway_B':p2,
                'N_A':len(s1),'N_B':len(s2),'N_Shared':len(shared),
                'Jaccard_All':len(shared)/len(s1|s2),
                'N_Shared_Assessed':len(shared&assessed),
                'N_Shared_Significant_DEGs':len(shared&degs),
                'Shared_Genes':'; '.join(sorted(shared)),
                'Shared_Significant_DEGs':'; '.join(sorted(shared&degs))})
    pd.DataFrame(pairs).to_csv(OUT/'All_Pairwise_Pathway_Overlaps_DEG_Annotated.csv',index=False)

    # Visualization: descriptive gene-by-pathway membership, colored by DEG annotation.
    for comp,g in a.groupby('Comparison',sort=False):
        if not g['Significant_DEG'].notna().any(): continue
        topgenes = (g.groupby('Gene').size().sort_values(ascending=False).head(TOP_PLOT_GENES).index)
        top_paths = (g.groupby(['Library','Pathway']).size().sort_values(ascending=False).head(TOP_PLOT_PATHWAYS).index)
        subset=g[g['Gene'].isin(topgenes)].copy()
        subset['Pathway_Label']=subset['Library']+' | '+subset['Pathway']
        labels=[f'{lib} | {path}' for lib,path in top_paths]
        mat=pd.DataFrame(0,index=list(topgenes),columns=labels,dtype=int)
        for r in subset.itertuples():
            label=f'{r.Library} | {r.Pathway}'
            if label in mat.columns:
                mat.loc[r.Gene,label]=2 if pd.notna(r.Significant_DEG) and bool(r.Significant_DEG) else 1
        if not mat.values.any():continue
        from matplotlib.colors import ListedColormap,BoundaryNorm
        fig,ax=plt.subplots(figsize=(max(11,len(labels)*.45),max(7,len(mat)*.31)))
        cmap=ListedColormap(['#ffffff','#a6b5c5','#b56560'])
        ax.imshow(mat.values,aspect='auto',interpolation='nearest',cmap=cmap,norm=BoundaryNorm([-.5,.5,1.5,2.5],3))
        ax.set_xticks(range(len(labels)),labels,rotation=65,ha='right',fontsize=7)
        ax.set_yticks(range(len(mat)),mat.index,fontsize=8)
        ax.set_title(f'{comp}: Leading-edge membership and DESeq2 significance')
        from matplotlib.patches import Patch
        ax.legend(handles=[Patch(facecolor='#a6b5c5',label='Leading edge (not significant or unassessed)'),
                           Patch(facecolor='#b56560',label='Leading edge + significant DEG')],
                  loc='upper left',bbox_to_anchor=(1.01,1),frameon=False,fontsize=8)
        fig.tight_layout()
        safe=re.sub('[^A-Za-z0-9_-]','_',comp)
        fig.savefig(OUT/f'{safe}_Leading_Edge_DEG_Heatmap.png',dpi=600,bbox_inches='tight')
        fig.savefig(OUT/f'{safe}_Leading_Edge_DEG_Heatmap.pdf',bbox_inches='tight')
        plt.close(fig)

    notes=f'''LEADING-EDGE DEG ANNOTATION METHODS\nPathway inclusion: GSEA FDR < {PATHWAY_FDR}.\nGene significance: DESeq2 padj < {GENE_FDR} and absolute log2FC >= {MIN_ABS_LOG2FC}.\nGSEA FDR is pathway-level; DESeq2 padj is gene-level.\nOnly comparison-matched DESeq2 contrasts are assessed. Unavailable comparisons remain NA.\nSymbol mapping: only unique porcine Ensembl ID per gene symbol; ambiguous/unmapped are not assessed.\nPairwise Jaccard = intersection / union of all leading-edge genes; calculated for ALL significant pathway pairs, including zero-overlap.\nN_Shared_Significant_DEGs counts shared genes meeting gene-level significance.\nPlot limits: {TOP_PLOT_GENES} genes, {TOP_PLOT_PATHWAYS} pathways; CSV outputs are complete.\nA non-significant DEG is not proof of no biological effect.\nInput files: {', '.join(p.name for p in inputs.values())}.\n'''
    (OUT/'METHODS_README.txt').write_text(notes)
    archive=Path('HOPE_Leading_Edge_DEG_Annotation_Results.zip')
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in OUT.iterdir():z.write(p,arcname=p.name)
    print('Saved',archive.resolve())
    print(pd.DataFrame(summaries).groupby('Comparison')[['N_Leading_Edge_Genes','N_Significant_DEGs']].sum().to_string())
    try:
        from google.colab import files
        files.download(str(archive))
    except ImportError:pass

if __name__=='__main__':main()

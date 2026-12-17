#!/usr/bin/env python3
"""Comprehensive, data-driven leading-edge GSEA analysis.

INPUT: GSEA_LEADING_EDGE_GENES(1).csv, columns:
Comparison, Library, Pathway, Gene, NES, FDR.

No genes/pathways or biological themes are preselected. All significant pathways
and ALL pathway pairs are analyzed. Plotting limits do not restrict CSV outputs.

Outputs: complete significant pathway table; all leading-edge records; complete
pairwise overlap (including zero overlap); per-gene recurrence and redundancy-
adjusted ranking; pathway clusters; summary; figures; ZIP.

Requires: numpy, pandas, matplotlib. Optional scipy for faster clustering
(not required). Colab upload prompt is included.
"""
from pathlib import Path
from collections import defaultdict
from itertools import combinations
import zipfile
import re
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

# ---- Explicit, reproducible settings (NOT data/results) ----
FDR_CUTOFF = 0.05
OVERLAP_CLUSTER_JACCARD = 0.25  # exploratory pathway-redundancy definition
PLOT_TOP_PATHWAYS = 25          # VISUALIZATION ONLY
PLOT_TOP_GENES = 30             # VISUALIZATION ONLY
OUTPUT_DIR = Path('HOPE_Leading_Edge_Comprehensive')
OUTPUT_DIR.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans', 'pdf.fonttype':42,
                     'svg.fonttype':'none', 'font.size':10})


def locate_input():
    for directory in (Path.cwd(), Path('/content'), Path('/mnt/data')):
        if directory.exists():
            matches = sorted(directory.glob('GSEA_LEADING_EDGE_GENES*.csv'))
            if matches:
                return matches[0]
    try:
        from google.colab import files
        print('Upload GSEA_LEADING_EDGE_GENES(1).csv')
        uploaded = files.upload()
        for name in uploaded:
            if 'GSEA_LEADING_EDGE_GENES' in name and name.lower().endswith('.csv'):
                return Path(name)
    except ImportError:
        pass
    raise FileNotFoundError('Upload GSEA_LEADING_EDGE_GENES(1).csv')


def safe_name(name):
    return re.sub(r'[^a-zA-Z0-9_.-]+', '_', str(name))[:95]


def save_figure(fig, basename):
    for extension in ('png', 'pdf'):
        fig.savefig(OUTPUT_DIR / f'{basename}.{extension}',
                    dpi=350 if extension == 'png' else None,
                    bbox_inches='tight', facecolor='white')
    plt.close(fig)


def union_find_components(keys, edges):
    parent = {key: key for key in keys}
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    def join(a,b):
        a,b = find(a),find(b)
        if a != b:
            parent[max(a,b)] = min(a,b)
    for a,b in edges:
        join(a,b)
    groups = defaultdict(list)
    for k in keys:
        groups[find(k)].append(k)
    # Stable labels assigned by sorted representative key.
    return {k: f'Cluster_{i:03d}' for i, (_, members) in enumerate(
        sorted(groups.items(), key=lambda item: min(item[1])), 1)
        for k in members}


def analyze_comparison(comp, data):
    prefix = safe_name(comp)
    folder = OUTPUT_DIR / prefix
    folder.mkdir(exist_ok=True)
    keycols = ['Library','Pathway']

    # Pathway NES/FDR should be identical across gene-level records.
    values = data.groupby(keycols, dropna=False)[['NES','FDR']].agg(['min','max'])
    if ((values[('NES','max')] - values[('NES','min')]).abs() > 1e-8).any() or \
       ((values[('FDR','max')] - values[('FDR','min')]).abs() > 1e-10).any():
        raise ValueError(f'{comp}: conflicting NES/FDR values for same pathway')
    pathway = data.groupby(keycols, as_index=False).agg(
        NES=('NES','first'), FDR=('FDR','first'),
        Leading_Edge_Gene_Count=('Gene','nunique'))
    pathway['Significant'] = pathway['FDR'] < FDR_CUTOFF
    pathway['Pathway_Key'] = pathway['Library'] + '::' + pathway['Pathway']
    pathway.sort_values(['FDR','Pathway_Key']).to_csv(
        folder/'ALL_Pathways_with_Significance.csv',index=False)
    sig_pathway = pathway[pathway['Significant']].copy()
    sig_keys = set(sig_pathway['Pathway_Key'])
    sig = data.copy()
    sig['Pathway_Key'] = sig['Library'] + '::' + sig['Pathway']
    sig = sig[sig['Pathway_Key'].isin(sig_keys)].copy()
    sig = sig.drop_duplicates(['Pathway_Key','Gene'])
    sig.sort_values(['Pathway_Key','Gene']).to_csv(
        folder/'ALL_Significant_Leading_Edge_Gene_Pathway_Records.csv',index=False)

    keys = sorted(sig_keys)
    sets = {key: set(g['Gene']) for key,g in sig.groupby('Pathway_Key')}
    # Include every unordered pair, including zero-overlap pairs.
    pairs = []
    edges = []
    for a,b in combinations(keys,2):
        x,y = sets[a],sets[b]
        shared = len(x & y)
        union = len(x | y)
        jac = shared/union if union else 0.0
        overlap_coef = shared/min(len(x),len(y)) if min(len(x),len(y)) else 0.0
        pairs.append((a,b,len(x),len(y),shared,union,jac,overlap_coef))
        if jac >= OVERLAP_CLUSTER_JACCARD:
            edges.append((a,b))
    pair_cols = ['Pathway_A','Pathway_B','N_A','N_B','N_Shared',
                 'N_Union','Jaccard','Overlap_Coefficient']
    pair_df = pd.DataFrame.from_records(pairs,columns=pair_cols)
    pair_df.to_csv(folder/'ALL_Pathway_Pairs_Jaccard.csv',index=False)

    # Graph components of pathways with Jaccard >= chosen threshold.
    # These are heuristic redundancy clusters, NOT validated biological modules.
    clusters = union_find_components(keys, edges)
    cluster_sizes = pd.Series(list(clusters.values())).value_counts().to_dict()
    sig_pathway['Redundancy_Cluster'] = sig_pathway['Pathway_Key'].map(clusters)
    sig_pathway['Cluster_Pathway_Count'] = sig_pathway['Redundancy_Cluster'].map(cluster_sizes)
    sig_pathway.to_csv(folder/'Significant_Pathways_and_Redundancy_Clusters.csv',index=False)

    sig['Redundancy_Cluster'] = sig['Pathway_Key'].map(clusters)
    sig['Cluster_Pathway_Count'] = sig['Redundancy_Cluster'].map(cluster_sizes)
    sig['Inverse_Cluster_Size_Weight'] = 1.0/sig['Cluster_Pathway_Count']
    # Distinct cluster count: counts how many non-overlapping pathway groups
    # contain a gene. Weighted recurrence discounts highly redundant clusters.
    genes = sig.groupby('Gene',as_index=False).agg(
        Significant_Comparison_Pathways=('Pathway_Key','nunique'),
        Distinct_Libraries=('Library','nunique'),
        Distinct_Redundancy_Clusters=('Redundancy_Cluster','nunique'),
        Redundancy_Weighted_Recurrence=('Inverse_Cluster_Size_Weight','sum'),
        Max_Abs_Pathway_NES=('NES',lambda x: float(x.abs().max())),
        Positive_NES_Pathways=('NES',lambda x: int((x>0).sum())),
        Negative_NES_Pathways=('NES',lambda x: int((x<0).sum())))
    genes = genes.sort_values(
        ['Distinct_Redundancy_Clusters','Redundancy_Weighted_Recurrence',
         'Significant_Comparison_Pathways','Gene'],
        ascending=[False,False,False,True]).reset_index(drop=True)
    genes.insert(0,'Rank_Exploratory',np.arange(1,len(genes)+1))
    genes.to_csv(folder/'ALL_Genes_Redundancy_Aware_Ranking.csv',index=False)
    sig.sort_values(['Gene','Pathway_Key']).to_csv(
        folder/'ALL_Gene_Pathway_Cluster_Membership.csv',index=False)

    # Visualization only: highest recurrence genes and most significant pathways.
    if not sig_pathway.empty:
        chosen = sig_pathway.sort_values(['FDR','Pathway_Key']).head(PLOT_TOP_PATHWAYS)
        labels = chosen['Pathway_Key'].tolist()
        matrix = pd.DataFrame(np.eye(len(labels)),index=labels,columns=labels)
        pair_lookup = {(a,b):v for a,b,v in pair_df[
            ['Pathway_A','Pathway_B','Jaccard']].itertuples(index=False,name=None)}
        for i,a in enumerate(labels):
            for j in range(i+1,len(labels)):
                b = labels[j]
                v = pair_lookup.get((min(a,b),max(a,b)),0.0)
                matrix.iloc[i,j] = matrix.iloc[j,i] = v
        fig,ax = plt.subplots(figsize=(max(9,len(labels)*0.5),max(7,len(labels)*0.45)))
        im = ax.imshow(matrix.values,cmap='Blues',vmin=0,vmax=1,aspect='auto')
        ax.set_xticks(range(len(labels)),labels,rotation=90,fontsize=7)
        ax.set_yticks(range(len(labels)),labels,fontsize=7)
        ax.set_title(f'{comp}: leading-edge overlap (top {len(labels)} by FDR)')
        fig.colorbar(im,ax=ax,label='Jaccard similarity',shrink=.65)
        save_figure(fig,f'{prefix}/Top_Pathway_Overlap_Heatmap')

        selected_genes = genes.head(PLOT_TOP_GENES)['Gene'].tolist()
        display_keys = chosen['Pathway_Key'].tolist()
        presence = pd.crosstab(sig['Gene'],sig['Pathway_Key'])
        presence = presence.reindex(index=selected_genes,columns=display_keys,fill_value=0)
        fig,ax=plt.subplots(figsize=(max(10,len(display_keys)*0.45),
                                     max(6,len(selected_genes)*0.30)))
        im=ax.imshow(presence.values,cmap='Blues',vmin=0,vmax=1,aspect='auto')
        ax.set_xticks(range(len(display_keys)),display_keys,rotation=90,fontsize=7)
        ax.set_yticks(range(len(selected_genes)),selected_genes,fontsize=8)
        ax.set_title(f'{comp}: top genes by redundancy-aware ranking')
        fig.colorbar(im,ax=ax,label='Leading-edge membership',ticks=[0,1],shrink=.65)
        save_figure(fig,f'{prefix}/Top_Gene_Pathway_Membership')

        top = genes.head(PLOT_TOP_GENES).iloc[::-1]
        fig,ax=plt.subplots(figsize=(9,max(5,len(top)*0.32)))
        ax.barh(top['Gene'],top['Distinct_Redundancy_Clusters'],color='#6689a3')
        ax.set_xlabel('Distinct pathway redundancy clusters containing gene')
        ax.set_title(f'{comp}: leading-edge gene recurrence (exploratory)')
        save_figure(fig,f'{prefix}/Top_Genes_Distinct_Clusters')

    summary = {'Comparison':comp,'Total_Pathways':len(pathway),
               'Significant_Pathways':len(sig_pathway),
               'Unique_Leading_Edge_Genes':len(genes),
               'All_Pairs_Evaluated':len(pair_df),
               'Redundancy_Clusters':len(set(clusters.values())),
               'Pairs_Above_Cluster_Threshold':len(edges)}
    print(summary)
    return summary, genes.assign(Comparison=comp), sig_pathway.assign(Comparison=comp)


def main():
    source = locate_input()
    print('Reading:',source)
    df = pd.read_csv(source)
    needed = {'Comparison','Library','Pathway','Gene','NES','FDR'}
    missing = needed-set(df.columns)
    if missing:
        raise ValueError(f'Missing columns: {sorted(missing)}')
    df = df[list(needed)].copy()
    for col in ['Comparison','Library','Pathway','Gene']:
        df[col] = df[col].astype('string').str.strip()
    df['NES'] = pd.to_numeric(df['NES'],errors='coerce')
    df['FDR'] = pd.to_numeric(df['FDR'],errors='coerce')
    bad = df.isna().any(axis=1) | ~df['FDR'].between(0,1) | ~np.isfinite(df['NES'])
    if bad.any():
        print(f'WARNING: excluded {bad.sum()} incomplete/invalid rows')
        df.loc[bad].to_csv(OUTPUT_DIR/'Excluded_Invalid_Rows.csv',index=False)
        df = df.loc[~bad].copy()
    # A gene's multiple occurrences in one pathway do not count as multiple memberships.
    duplicates = df.duplicated(['Comparison','Library','Pathway','Gene']).sum()
    print(f'Input records: {len(df)}; duplicate memberships removed: {duplicates}')
    df = df.drop_duplicates(['Comparison','Library','Pathway','Gene'])
    summaries=[]; rankings=[]; significant=[]
    for comp,sub in df.groupby('Comparison',sort=True):
        summary,rank,paths=analyze_comparison(str(comp),sub)
        summaries.append(summary); rankings.append(rank); significant.append(paths)
    pd.DataFrame(summaries).to_csv(OUTPUT_DIR/'Analysis_Summary.csv',index=False)
    if significant:
        pd.concat(significant,ignore_index=True).to_csv(
            OUTPUT_DIR/'ALL_Comparisons_Significant_Pathways.csv',index=False)
    if rankings:
        combined=pd.concat(rankings,ignore_index=True)
        combined.to_csv(OUTPUT_DIR/'ALL_Comparisons_Gene_Rankings.csv',index=False)
        # Corrected cross-comparison gene counts; distinct comparison-pathway
        # memberships, not accidental repeated rows.
        cross=combined.groupby('Gene',as_index=False).agg(
            Comparisons_With_Significant_Pathway_Membership=('Comparison','nunique'),
            Total_Distinct_Comparison_Pathway_Memberships=('Significant_Comparison_Pathways','sum'),
            Sum_Distinct_Clusters_Across_Comparisons=('Distinct_Redundancy_Clusters','sum'),
            Sum_Redundancy_Weighted_Recurrence=('Redundancy_Weighted_Recurrence','sum'))
        cross.sort_values(['Comparisons_With_Significant_Pathway_Membership',
                           'Sum_Distinct_Clusters_Across_Comparisons',
                           'Sum_Redundancy_Weighted_Recurrence'],
                          ascending=False).to_csv(
            OUTPUT_DIR/'Cross_Comparison_Gene_Recurrence.csv',index=False)

    (OUTPUT_DIR/'README_Methods.txt').write_text(
        'Input: leading-edge gene membership records from supplied GSEA CSV.\n'
        'Significance: original pathway FDR < 0.05; FDR=0 retained as reported.\n'
        'Pathway identity: comparison + library + exact pathway name.\n'
        'All unordered significant pathway pairs are analyzed, including zero overlap.\n'
        'Jaccard = |leading edge A intersection B| / |A union B|.\n'
        'Redundancy clusters: connected components of graph with Jaccard >= '
        f'{OVERLAP_CLUSTER_JACCARD}. This is an exploratory heuristic, not '
        'a validated biological classification. Transitive connections can group '
        'pathways whose direct pairwise Jaccard is below the threshold.\n'
        'Gene ranking: number of distinct redundancy clusters (primary), '
        'sum of 1 / cluster pathway count for each membership (secondary), '
        'then raw unique pathway count. These are descriptive rankings, not '
        'gene-level statistical significance or causal hub scores.\n'
        f'Figures show at most {PLOT_TOP_PATHWAYS} pathways and '
        f'{PLOT_TOP_GENES} genes; COMPLETE results are exported to CSV.\n'
        'No narrative-driven keyword filtering, hard-coded genes, or pathway lists.\n'
        'No DESeq2 gene-level adjusted P-values or protein measurements are '
        'inferred from pathway-level FDR.\n')
    zip_path=Path('HOPE_Leading_Edge_Comprehensive_Results.zip')
    with zipfile.ZipFile(zip_path,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for file in sorted(OUTPUT_DIR.rglob('*')):
            if file.is_file():
                z.write(file,arcname=str(file.relative_to(OUTPUT_DIR)))
    print('Done:',zip_path.resolve())
    try:
        from google.colab import files
        files.download(str(zip_path))
    except ImportError:
        pass

if __name__ == '__main__':
    main()

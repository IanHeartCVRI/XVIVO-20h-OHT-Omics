#!/usr/bin/env python3
"""Leading-edge GSEA analysis for HOPE cardiac preservation.

Google Colab: run this entire script and upload GSEA_LEADING_EDGE_GENES(1).csv.
Local: place CSV in working directory or /mnt/data, then run Python script.

Outputs per comparison: significant pathway summary, gene recurrence ranking,
focused inflammatory/metabolic pathway results, pathway-pair overlap/Jaccard,
gene-by-pathway heatmap, overlap heatmap, recurrent gene chart, and ZIP.

IMPORTANT: FDR here is PATHWAY-level. Gene recurrence is NOT gene-level
statistical significance; no DEG inference is made from this CSV.
"""
from pathlib import Path
import re, sys, zipfile
try:
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
except ImportError:
    import subprocess
    subprocess.check_call([sys.executable, '-m', 'pip', 'install', 'numpy', 'pandas', 'matplotlib'])
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt

FDR_CUTOFF = 0.05
MAX_PATHWAYS_FOR_OVERLAP = 20  # prevents quadratic explosion in large GO collections
MAX_GENES_HEATMAP = 30
MAX_PATHWAYS_HEATMAP = 20
OUT = Path('HOPE_Leading_Edge_Results')
OUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'svg.fonttype':'none','font.size':10})

# Narrative themes are matched to pathway names, not individual gene symbols.
THEMES = {
    'Inflammation / immune': [r'inflamm', r'tnf', r'nf.?kb', r'interferon',
                             r'cytokine', r'chemokine', r'leukocyte',
                             r'neutrophil', r'complement', r'immune response'],
    'Metabolism / mitochondria': [r'fatty acid', r'beta.?oxidation',
                                  r'oxidative phosphorylation', r'tca cycle',
                                  r'citric acid', r'mitochondri', r'lipid metab',
                                  r'electron transport', r'glycolysis'],
    'Barrier / vascular': [r'endothelial', r'vascular permeab', r'cell.?cell junction',
                           r'gap junction', r'aquaporin', r'angiogen',
                           r'blood vessel', r'adhesion'],
    'Stress / protein synthesis': [r'unfolded protein', r'ribosom', r'translation',
                                   r'protein folding', r'proteostasis', r'hypoxi'],
}

def find_input():
    patterns = ['GSEA_LEADING_EDGE_GENES*.csv', '*LEADING_EDGE_GENES*.csv']
    for root in (Path.cwd(), Path('/content'), Path('/mnt/data')):
        if root.exists():
            for pat in patterns:
                hits = sorted(root.glob(pat))
                if hits: return hits[0]
    try:
        from google.colab import files
        print('Upload GSEA_LEADING_EDGE_GENES(1).csv')
        uploaded = files.upload()
        if uploaded:
            matches = [Path(k) for k in uploaded if k.lower().endswith('.csv')]
            if matches: return matches[0]
    except ImportError:
        pass
    raise FileNotFoundError('Upload GSEA_LEADING_EDGE_GENES(1).csv')

def theme_for(pathway):
    matched = [theme for theme, patterns in THEMES.items()
               if any(re.search(p, str(pathway), re.I) for p in patterns)]
    return '; '.join(matched) if matched else 'Other'

def safe_name(s):
    return re.sub(r'[^A-Za-z0-9_-]+', '_', str(s))[:75]

def savefig(fig, stem):
    for ext in ('png','pdf'):
        fig.savefig(str(stem)+'.'+ext, dpi=450 if ext=='png' else None,
                    bbox_inches='tight', facecolor='white')
    plt.close(fig)

source = find_input()
df = pd.read_csv(source)
required = {'Comparison','Library','Pathway','Gene','NES','FDR'}
if not required.issubset(df.columns):
    raise ValueError(f'Missing columns: {sorted(required-set(df.columns))}. Found {list(df.columns)}')
df = df.copy()
for col in ['Comparison','Library','Pathway','Gene']:
    df[col] = df[col].astype('string').str.strip()
for col in ['NES','FDR']:
    df[col] = pd.to_numeric(df[col], errors='coerce')
df = df.dropna(subset=list(required))
df = df[(df.Gene != '') & df.FDR.between(0,1)]
# Repeated gene rows for a given pathway must not inflate recurrence.
df = df.drop_duplicates(['Comparison','Library','Pathway','Gene'])
df['Theme'] = df['Pathway'].map(theme_for)
df['Pathway_Key'] = df['Library'].astype(str) + ' :: ' + df['Pathway'].astype(str)
df.to_csv(OUT/'00_Input_Cleaned.csv',index=False)

all_summaries = []
for comp, sub in df.groupby('Comparison', sort=True):
    folder = OUT / safe_name(comp)
    folder.mkdir(exist_ok=True)
    print('\nAnalyzing:',comp)
    # Pathway-level NES/FDR is duplicated over leading-edge gene rows.
    inconsistency = sub.groupby('Pathway_Key').agg(n_nes=('NES','nunique'), n_fdr=('FDR','nunique'))
    if (inconsistency[['n_nes','n_fdr']]>1).any().any():
        raise ValueError(f'Conflicting NES/FDR within one pathway in {comp}; inspect input.')
    pathway = sub.groupby(['Pathway_Key','Library','Pathway','Theme'],as_index=False).agg(
        NES=('NES','first'), FDR=('FDR','first'), Leading_Edge_Gene_Count=('Gene','nunique'))
    pathway['Significant_FDR05'] = pathway.FDR < FDR_CUTOFF
    pathway = pathway.sort_values(['FDR','Leading_Edge_Gene_Count'], ascending=[True,False])
    pathway.to_csv(folder/'01_All_Pathway_Summary.csv',index=False)
    sigpath = pathway[pathway.Significant_FDR05].copy()
    sigpath.to_csv(folder/'02_Significant_Pathways.csv',index=False)
    all_summaries.append(pathway.assign(Comparison=comp))
    sig = sub[sub.Pathway_Key.isin(sigpath.Pathway_Key)].copy()
    sig.to_csv(folder/'03_All_Significant_Leading_Edge_Genes.csv',index=False)
    focus = sig[sig.Theme!='Other'].copy()
    focus.to_csv(folder/'04_Narrative_Leading_Edge_Genes.csv',index=False)
    sigpath[sigpath.Theme!='Other'].to_csv(folder/'05_Narrative_Significant_Pathways.csv',index=False)

    # Each gene is counted once per distinct significant pathway; this is
    # descriptive recurrence, NOT a gene-level p-value.
    if sig.empty:
        print('No pathways meeting FDR <',FDR_CUTOFF)
        continue
    recurrence = sig.groupby('Gene',as_index=False).agg(
        Significant_Pathways=('Pathway_Key','nunique'),
        Libraries=('Library',lambda v:'; '.join(sorted(set(v)))),
        Themes=('Theme',lambda v:'; '.join(sorted(set(v)-{'Other'})) or 'Other'),
        Positive_NES_Pathways=('NES',lambda v:int((v>0).sum())),
        Negative_NES_Pathways=('NES',lambda v:int((v<0).sum())),
        Best_Pathway_FDR=('FDR','min'))
    # Count number of distinct pathway memberships by sign (deduped above).
    recurrence = recurrence.sort_values(['Significant_Pathways','Gene'],ascending=[False,True])
    recurrence.to_csv(folder/'06_Leading_Edge_Gene_Recurrence_All.csv',index=False)
    focused_recurrence = focus.groupby('Gene',as_index=False).agg(
        Narrative_Pathways=('Pathway_Key','nunique'),
        Narrative_Themes=('Theme',lambda v:'; '.join(sorted(set(v)))),
        Best_Pathway_FDR=('FDR','min'))
    focused_recurrence = focused_recurrence.sort_values('Narrative_Pathways',ascending=False)
    focused_recurrence.to_csv(folder/'07_Narrative_Gene_Recurrence.csv',index=False)

    # Choose the most significant pathways, while reserving spots for
    # significant narrative-relevant pathways when available.
    narrative_keys = sigpath[sigpath.Theme!='Other'].Pathway_Key.tolist()
    top_keys = sigpath.Pathway_Key.tolist()
    selected = list(dict.fromkeys(narrative_keys[:min(20,MAX_PATHWAYS_FOR_OVERLAP)] + top_keys))[:MAX_PATHWAYS_FOR_OVERLAP]
    sets = {k:set(sig.loc[sig.Pathway_Key==k,'Gene']) for k in selected}
    pairs=[]
    for i,a in enumerate(selected):
        for b in selected[i+1:]:
            overlap = sets[a] & sets[b]
            union = sets[a] | sets[b]
            pairs.append({'Pathway_A':a,'Pathway_B':b,
                          'Shared_Leading_Edge_Genes':len(overlap),
                          'Jaccard':len(overlap)/len(union) if union else np.nan,
                          'Overlap_Coefficient':len(overlap)/min(len(sets[a]),len(sets[b])) if min(len(sets[a]),len(sets[b])) else np.nan,
                          'Shared_Genes':'; '.join(sorted(overlap))})
    pairdf=pd.DataFrame(pairs).sort_values(['Jaccard','Shared_Leading_Edge_Genes'],ascending=False)
    pairdf.to_csv(folder/'08_Pathway_Pair_Overlap.csv',index=False)
    if len(selected)>=2:
        jacc=np.array([[len(sets[a]&sets[b])/len(sets[a]|sets[b]) if sets[a]|sets[b] else 0
                        for b in selected] for a in selected])
        labels=[x.split(' :: ',1)[-1] for x in selected]
        labels=[s if len(s)<=48 else s[:45]+'...' for s in labels]
        fig,ax=plt.subplots(figsize=(max(9,len(selected)*0.48+5),max(7,len(selected)*0.43+3)))
        im=ax.imshow(jacc,cmap='Blues',vmin=0,vmax=1,aspect='auto')
        ax.set_xticks(range(len(labels)),labels,rotation=75,ha='right',fontsize=7)
        ax.set_yticks(range(len(labels)),labels,fontsize=7)
        ax.set_title(f'Leading-edge overlap (Jaccard) | {comp}',pad=15)
        cb=fig.colorbar(im,ax=ax,shrink=.65);cb.set_label('Jaccard similarity')
        savefig(fig,folder/'09_Pathway_Overlap_Heatmap')

    # Binary heatmap: gene is/is not in pathway leading edge. NOT expression.
    hkeys=selected[:MAX_PATHWAYS_HEATMAP]
    hsig=sig[sig.Pathway_Key.isin(hkeys)]
    gene_rank=hsig.groupby('Gene').Pathway_Key.nunique().sort_values(ascending=False)
    genes=gene_rank.head(MAX_GENES_HEATMAP).index.tolist()
    matrix=pd.crosstab(hsig.Gene,hsig.Pathway_Key).reindex(index=genes,columns=hkeys,fill_value=0)
    matrix=(matrix>0).astype(int)
    matrix.to_csv(folder/'10_Gene_Pathway_Membership_Matrix.csv')
    if not matrix.empty:
        fig,ax=plt.subplots(figsize=(max(10,len(hkeys)*0.7),max(8,len(genes)*0.23)))
        im=ax.imshow(matrix.values,aspect='auto',cmap='Blues',vmin=0,vmax=1,interpolation='nearest')
        ax.set_yticks(range(len(genes)),genes,fontsize=8)
        lab=[k.split(' :: ',1)[-1] for k in hkeys]
        ax.set_xticks(range(len(hkeys)),lab,rotation=65,ha='right',fontsize=8)
        ax.set_title(f'Leading-edge membership (not expression) | {comp}')
        cb=fig.colorbar(im,ax=ax,shrink=.5,ticks=[0,1]);cb.ax.set_yticklabels(['Absent','Present'])
        savefig(fig,folder/'11_Gene_Pathway_Membership_Heatmap')

    top=recurrence.head(20).iloc[::-1]
    fig,ax=plt.subplots(figsize=(10,7))
    ax.barh(top.Gene,top.Significant_Pathways,color='#648BA3')
    ax.set_xlabel('Number of significant pathways containing gene in leading edge')
    ax.set_title(f'Recurrent leading-edge genes | {comp}')
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='x',alpha=.2);ax.set_axisbelow(True)
    savefig(fig,folder/'12_Top_Recurring_Leading_Edge_Genes')
    print('Significant pathways:',len(sigpath),'| Significant pathway leading-edge genes:',sig.Gene.nunique(),
          '| Narrative pathways:',sigpath.Theme.ne('Other').sum())

if all_summaries:
    pd.concat(all_summaries,ignore_index=True).to_csv(OUT/'00_All_Comparisons_Pathway_Summary.csv',index=False)

# Across-comparison recurrence; identifies genes repeatedly appearing in
# significant leading edges, not significant individual gene differences.
sigall=df[df.FDR<FDR_CUTOFF]
if not sigall.empty:
    cross=sigall.groupby('Gene',as_index=False).agg(
        Comparisons=('Comparison','nunique'),
        Significant_Comparison_Pathways=('Pathway_Key', 'count'),
        Comparison_Names=('Comparison',lambda v:'; '.join(sorted(set(v)))))
    cross.sort_values(['Comparisons','Significant_Comparison_Pathways'],ascending=False).to_csv(
        OUT/'00_Cross_Comparison_Gene_Recurrence.csv',index=False)

(OUT/'README_Interpretation.txt').write_text(
    'FDR in this file is pathway-level GSEA FDR, not gene-level DESeq2 FDR.\n'
    'A gene appearing in many leading edges is a recurring contributor to pathway enrichment,\n'
    'not automatically a significant DEG or a causal regulator.\n'
    'Jaccard = intersection / union of leading-edge gene sets.\n'
    'Overlap coefficient = intersection / smaller leading-edge gene-set size.\n'
    'Binary heatmap indicates membership only, not gene expression.\n'
    'NES direction is defined by the original ranking and comparison contrast.\n'
    'FDR=0 is retained as reported and should not be interpreted as literal zero risk.\n'
    'The selected overlap subset is capped for legibility and speed. Full significant\n'
    'leading-edge data are exported without this cap.\n')

zipfile_path=Path('HOPE_Leading_Edge_Analysis_Results.zip')
with zipfile.ZipFile(zipfile_path,'w',zipfile.ZIP_DEFLATED) as z:
    for f in OUT.rglob('*'):
        if f.is_file(): z.write(f,arcname=f.relative_to(OUT.parent))
print('\nSaved:',zipfile_path.resolve())
try:
    from google.colab import files
    files.download(str(zipfile_path))
except ImportError:
    pass

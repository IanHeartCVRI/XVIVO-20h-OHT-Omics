# HOPE20h vs pooled SCS4h + HOPE4h | Significance-annotated integrated GSEA
# Google Colab: paste this entire script into ONE cell and run.
# Required: Integrated_Pathway_GSEA.csv (from Integrated_Pooled4h_vs_HOPE20h_Colab.py)
# Alternative: BOTH RNA_GSEA.csv and Protein_GSEA.csv from that same analysis.
# A ZIP containing either input combination is also accepted.
# This script does not recalculate GSEA or infer significance from NES.

import sys, subprocess, importlib.util
for package in ['pandas', 'numpy', 'matplotlib', 'seaborn']:
    if importlib.util.find_spec(package) is None:
        subprocess.check_call([sys.executable, '-m', 'pip', '-q', 'install', package])

import io, zipfile, re
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

try:
    from google.colab import files
    IN_COLAB = True
except ImportError:
    IN_COLAB = False

OUTPUT = Path('/content/HOPE_GSEA_Significance' if IN_COLAB else 'HOPE_GSEA_Significance')
OUTPUT.mkdir(parents=True, exist_ok=True)
FDR_THRESHOLD = 0.05
TOP_N = 35  # same number as the original integrated GSEA heatmap
MAX_LABEL_LENGTH = 73

print('Upload Integrated_Pathway_GSEA.csv, OR both RNA_GSEA.csv and Protein_GSEA.csv.')
print('You can also upload the original analysis ZIP containing these files.')
if IN_COLAB:
    uploaded = files.upload()
    sources = {name: content for name, content in uploaded.items()}
else:
    print('Running locally: place the files or ZIP in the current directory.')
    sources = {p.name: p.read_bytes() for p in Path('.').iterdir() if p.is_file() and p.suffix.lower() in ('.csv', '.zip')}

# Expand ZIP files in memory, without needing a specific ZIP filename.
for filename, content in list(sources.items()):
    if filename.lower().endswith('.zip'):
        with zipfile.ZipFile(io.BytesIO(content)) as archive:
            for member in archive.namelist():
                if member.lower().endswith('.csv') and not member.endswith('/'):
                    sources[member] = archive.read(member)

def load_named(name):
    matches = [(p, raw) for p, raw in sources.items() if Path(p).name.lower() == name.lower()]
    if not matches:
        return None
    if len(matches) > 1:
        print(f'WARNING: multiple copies of {name}; using {matches[0][0]}')
    return pd.read_csv(io.BytesIO(matches[0][1]))

integrated = load_named('Integrated_Pathway_GSEA.csv')
if integrated is not None:
    print('Using original Integrated_Pathway_GSEA.csv')
    needed = ['Term', 'RNA_NES', 'Protein_NES', 'RNA_FDR', 'Protein_FDR']
    missing = [c for c in needed if c not in integrated.columns]
    if missing:
        raise ValueError(f'Integrated file is missing {missing}. Available: {list(integrated.columns)}')
    df = integrated.copy()
else:
    rna = load_named('RNA_GSEA.csv')
    prot = load_named('Protein_GSEA.csv')
    if rna is None or prot is None:
        raise FileNotFoundError('Need Integrated_Pathway_GSEA.csv OR both RNA_GSEA.csv and Protein_GSEA.csv. A heatmap PDF alone cannot provide FDR values.')
    print('Rebuilding integrated table from the original RNA_GSEA.csv and Protein_GSEA.csv')
    def tidy(t, label):
        for c in ['Term', 'NES', 'FDR q-val']:
            if c not in t.columns:
                raise ValueError(f'{label}_GSEA.csv is missing {c}. Available: {list(t.columns)}')
        out = t[['Term', 'NES', 'FDR q-val']].rename(columns={'NES': f'{label}_NES', 'FDR q-val': f'{label}_FDR'})
        if out.Term.duplicated().any():
            raise ValueError(f'{label}_GSEA.csv contains duplicate Term names. Review input before merging.')
        return out
    df = tidy(rna, 'RNA').merge(tidy(prot, 'Protein'), on='Term', how='inner', validate='one_to_one')

if df.Term.duplicated().any():
    raise ValueError('Duplicate pathway names found in integrated table; cannot annotate unambiguously.')
for c in ['RNA_NES', 'Protein_NES', 'RNA_FDR', 'Protein_FDR']:
    df[c] = pd.to_numeric(df[c], errors='coerce')
for c in ['RNA_FDR', 'Protein_FDR']:
    bad = df[c].notna() & ~df[c].between(0, 1)
    if bad.any():
        raise ValueError(f'{c} has {bad.sum()} values outside [0, 1].')

# Missing FDR means NOT ASSESSABLE, not nonsignificant.
df['RNA_Significant'] = df.RNA_FDR.notna() & df.RNA_FDR.lt(FDR_THRESHOLD)
df['Protein_Significant'] = df.Protein_FDR.notna() & df.Protein_FDR.lt(FDR_THRESHOLD)
df['Either_FDR05'] = df.RNA_Significant | df.Protein_Significant
df['Both_FDR05'] = df.RNA_Significant & df.Protein_Significant

def classify(row):
    if row.RNA_Significant and row.Protein_Significant:
        if pd.isna(row.RNA_NES) or pd.isna(row.Protein_NES):
            return 'Both significant; NES missing'
        if row.RNA_NES * row.Protein_NES > 0:
            return 'Both significant — concordant'
        if row.RNA_NES * row.Protein_NES < 0:
            return 'Both significant — discordant'
        return 'Both significant — direction indeterminate'
    if row.RNA_Significant: return 'RNA only significant'
    if row.Protein_Significant: return 'Protein only significant'
    if pd.isna(row.RNA_FDR) or pd.isna(row.Protein_FDR):
        return 'Neither confirmed; missing FDR'
    return 'Neither significant'

df['Significance_Class'] = df.apply(classify, axis=1)
df['Minimum_Available_FDR'] = df[['RNA_FDR', 'Protein_FDR']].min(axis=1)

def stars(fdr):
    if pd.isna(fdr): return 'NA'
    if fdr < 0.001: return '***'
    if fdr < 0.01: return '**'
    if fdr < 0.05: return '*'
    return ''

for layer in ['RNA', 'Protein']:
    df[f'{layer}_Stars'] = df[f'{layer}_FDR'].map(stars)

df.to_csv(OUTPUT / 'Integrated_Pathway_GSEA_Annotated_All.csv', index=False)
selected = df[df.Either_FDR05].copy()
selected = selected.sort_values('Minimum_Available_FDR', kind='stable').head(TOP_N)
selected.to_csv(OUTPUT / 'Integrated_Pathway_GSEA_Annotated_Top35.csv', index=False)
summary = df.Significance_Class.value_counts().rename_axis('Class').reset_index(name='Number_of_Pathways')
summary.to_csv(OUTPUT / 'Pathway_Significance_Summary.csv', index=False)
print('\nSignificance summary (FDR < 0.05):')
print(summary.to_string(index=False))
print(f'\nPathways in annotated heatmap: {len(selected)}')

# Match the original integrated-analysis typography exactly (DejaVu Sans).
# Do not call seaborn.set_theme(): it resets several matplotlib font settings.
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.sans-serif': ['DejaVu Sans'],
                     'font.weight': 'normal', 'axes.titleweight': 'normal',
                     'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
                     'figure.dpi': 120})
sns.set_style('white')

def save(fig, stem):
    for ext in ('pdf', 'svg', 'png'):
        fig.savefig(OUTPUT / f'{stem}.{ext}', bbox_inches='tight', dpi=600 if ext == 'png' else None, facecolor='white')
    plt.close(fig)

if not selected.empty:
    # Preserve the original ordering and original color scale concept.
    names = [str(x).split('::')[-1] for x in selected.Term]
    names = [x if len(x) <= MAX_LABEL_LENGTH else x[:MAX_LABEL_LENGTH - 1] + '…' for x in names]
    # Duplicate truncated labels can be confusing; append a short ordinal if necessary.
    counts = {}
    labels = []
    for name in names:
        counts[name] = counts.get(name, 0) + 1
        labels.append(f'{name} [{counts[name]}]' if names.count(name) > 1 else name)

    heat = selected[['RNA_NES', 'Protein_NES']].copy()
    heat.index = labels
    height = max(5, 0.34 * len(heat))
    fig, ax = plt.subplots(figsize=(8, height))
    max_abs = max(2.5, float(np.nanmax(np.abs(heat.to_numpy(dtype=float)))))
    sns.heatmap(heat, ax=ax, cmap='RdBu_r', center=0, vmin=-max_abs, vmax=max_abs,
                annot=False, linewidths=0.45, linecolor='#E6E9ED',
                cbar_kws={'label': 'Normalized enrichment score (NES)', 'shrink': 0.55},
                xticklabels=['RNA_NES', 'Protein_NES'], yticklabels=True)
    for i, (_, row) in enumerate(selected.iterrows()):
        for j, layer in enumerate(['RNA', 'Protein']):
            nes = row[f'{layer}_NES']
            symbol = row[f'{layer}_Stars']
            label = 'NA' if pd.isna(nes) else f'{nes:+.2f}{symbol}'
            fg = 'white' if pd.notna(nes) and abs(nes) > max_abs * 0.57 else '#182A3A'
            ax.text(j + 0.5, i + 0.5, label, ha='center', va='center',
                    color=fg, fontsize=10, fontweight='normal')
    ax.set_xlabel('')
    ax.set_ylabel('')
    ax.set_title('Integrated GSEA | pathways significant in ≥1 omics layer',
                 fontsize=12, weight='normal', pad=12)
    ax.tick_params(axis='both', length=0, labelsize=10)
    fig.text(0.5, 0.005, '* FDR < 0.05    ** FDR < 0.01    *** FDR < 0.001    NA = unavailable FDR/NES\n'
             'Each omics layer tested independently; NES without stars is not statistically significant.',
             ha='center', va='bottom', fontsize=9)
    fig.tight_layout(rect=[0, 0.035, 1, 1])
    save(fig, '03_Integrated_Pathway_NES_Heatmap_SIGNIFICANCE')

    # Separate significance-status heatmap: exact adjusted p-values annotated.
    fdr_mat = selected[['RNA_FDR', 'Protein_FDR']].copy()
    fdr_mat.index = labels
    fig, ax = plt.subplots(figsize=(8, height))
    # -log10(FDR), clipping zero only for visualization; original FDR retained in labels and CSV.
    vals = -np.log10(fdr_mat.clip(lower=1e-300))
    sns.heatmap(vals, ax=ax, cmap='Blues', mask=fdr_mat.isna(), vmin=0, vmax=4,
                linewidths=.45, linecolor='#E6E9ED', annot=False,
                cbar_kws={'label': '−log10(FDR), capped at 4', 'shrink': .55},
                xticklabels=['RNA-seq', 'Proteomics'])
    for i in range(len(fdr_mat)):
        for j in range(2):
            value = fdr_mat.iloc[i, j]
            label = 'NA' if pd.isna(value) else ('<1e-300' if value == 0 else f'{value:.2g}')
            color = 'white' if pd.notna(value) and vals.iloc[i, j] > 2.5 else '#182A3A'
            ax.text(j+.5, i+.5, label, ha='center', va='center', fontsize=8.4,
                    fontweight='bold' if pd.notna(value) and value < FDR_THRESHOLD else 'normal', color=color)
    ax.set_title('Adjusted P values (FDR) for pathways in the integrated NES heatmap', fontsize=12, weight='normal', pad=14)
    ax.set_xlabel(''); ax.set_ylabel(''); ax.tick_params(axis='both', length=0, labelsize=10)
    fig.tight_layout()
    save(fig, '04_Integrated_Pathway_FDR_Heatmap')

# A compact significance summary plot, based on the full integrated pathway table.
counts = df.Significance_Class.value_counts()
order = ['Both significant — concordant', 'Both significant — discordant',
         'Both significant — direction indeterminate', 'RNA only significant',
         'Protein only significant', 'Neither confirmed; missing FDR', 'Neither significant']
order = [x for x in order if x in counts]
fig, ax = plt.subplots(figsize=(10, max(3.4, .58*len(order)+1)))
colors = ['#315D77' if 'concordant' in x else '#A94C4C' if 'discordant' in x else
          '#5D83A1' if x == 'RNA only significant' else '#B77D5A' if x == 'Protein only significant' else '#9BA4AA'
          for x in order]
bars = ax.barh(order[::-1], [int(counts[x]) for x in order[::-1]], color=colors[::-1])
ax.bar_label(bars, padding=4)
ax.set_xlabel('Number of pathways'); ax.set_title('Integrated GSEA: statistical support by omics layer', weight='bold')
ax.spines[['top', 'right']].set_visible(False)
fig.tight_layout(); save(fig, '05_Pathway_Significance_Counts')

readme = '''HOPE integrated GSEA significance-annotation pipeline\n\nInput: Integrated_Pathway_GSEA.csv (preferred) or RNA_GSEA.csv + Protein_GSEA.csv.\nOutput: annotated full and top-35 CSVs; NES heatmap with stars; FDR heatmap; pathway counts.\n\nStars refer to the ORIGINAL GSEA FDR q-values independently for RNA and protein:\n* <0.05, ** <0.01, *** <0.001. No stars: FDR >=0.05. NA: unavailable.\nTop 35 pathways reproduce the original script's selection: significant in either layer, sorted by smallest available FDR.\nBoth-layer support requires both RNA and protein FDR <0.05; matching NES signs identify concordance.\nGSEA results are not combined p-values. Significant enrichment does not establish pathway activity or flux.\nPositive NES means enriched at the positive end of the ORIGINAL ranked list. Confirm original contrast direction.\n''' 
(OUTPUT / 'README.txt').write_text(readme)
zip_path = OUTPUT.parent / 'HOPE_GSEA_Significance_Annotated.zip'
with zipfile.ZipFile(zip_path, 'w', zipfile.ZIP_DEFLATED) as z:
    for p in sorted(OUTPUT.iterdir()):
        if p.is_file(): z.write(p, p.name)
print('\nSaved outputs:', zip_path)
if IN_COLAB:
    files.download(str(zip_path))

# Google Colab — Integrated RNA/protein GSEA heatmap with FDR annotations
# Input: Integrated_Pathway_GSEA.csv (or a ZIP containing it)
# Compatible with the original integrated GSEA output columns.
# Run the entire script in one Colab cell. In local Python, place the CSV beside this script.

import os, io, zipfile, shutil
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

ROOT = Path('/content') if Path('/content').exists() else Path.cwd()
OUT = ROOT / 'HOPE_GSEA_Significance_Figures'
OUT.mkdir(parents=True, exist_ok=True)
TOP_N = 35
FDR_THRESHOLD = 0.05
# Preserve the original figure's typeface, without global bold styling.
mpl.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.sans-serif': ['DejaVu Sans'],
    'font.weight': 'normal', 'axes.titleweight': 'normal',
    'axes.labelweight': 'normal', 'pdf.fonttype': 42, 'ps.fonttype': 42,
    'svg.fonttype': 'none', 'figure.dpi': 130,
})

REQUIRED = {'Term','RNA_NES','RNA_FDR','Protein_NES','Protein_FDR'}

def read_candidate(path):
    try:
        df = pd.read_csv(path)
        return df if REQUIRED.issubset(df.columns) else None
    except Exception:
        return None

def find_input():
    # Prefer explicit uploaded filename in the working directory.
    exact = ROOT / 'Integrated_Pathway_GSEA.csv'
    if exact.is_file():
        df = read_candidate(exact)
        if df is not None: return df, str(exact)
    # Search any nested CSV, irrespective of its filename.
    for path in sorted(ROOT.rglob('*.csv')):
        if OUT in path.parents: continue
        df = read_candidate(path)
        if df is not None: return df, str(path)
    # Read ZIP contents in memory; no extraction required.
    for path in sorted(ROOT.rglob('*.zip')):
        if OUT in path.parents: continue
        try:
            with zipfile.ZipFile(path) as z:
                for member in z.namelist():
                    if not member.lower().endswith('.csv'): continue
                    with z.open(member) as f:
                        df = read_candidate(f)
                    if df is not None: return df, f'{path} :: {member}'
        except (zipfile.BadZipFile, OSError):
            continue
    return None, None

df, source = find_input()
if df is None:
    try:
        from google.colab import files
        print('Upload Integrated_Pathway_GSEA.csv or your original analysis ZIP.')
        uploaded = files.upload()
        for name, content in uploaded.items():
            if name.lower().endswith('.csv'):
                candidate = read_candidate(io.BytesIO(content))
                if candidate is not None:
                    df, source = candidate, name; break
            if name.lower().endswith('.zip'):
                with zipfile.ZipFile(io.BytesIO(content)) as z:
                    for member in z.namelist():
                        if member.lower().endswith('.csv'):
                            candidate = read_candidate(z.open(member))
                            if candidate is not None:
                                df, source = candidate, f'{name} :: {member}'; break
                    if df is not None: break
    except ImportError:
        pass
if df is None:
    raise FileNotFoundError('No CSV with Term, RNA_NES, RNA_FDR, Protein_NES, Protein_FDR found. Upload Integrated_Pathway_GSEA.csv.')
print(f'Loaded {len(df):,} pathways from {source}')

for c in ['RNA_NES','RNA_FDR','Protein_NES','Protein_FDR']:
    df[c] = pd.to_numeric(df[c], errors='coerce')
# An FDR printed as 0 can arise from finite permutation resolution/underflow;
# treat as <0.001 for annotation, not as a literally zero probability.
for layer in ['RNA','Protein']:
    df[f'{layer}_Significant'] = df[f'{layer}_FDR'].lt(FDR_THRESHOLD) & df[f'{layer}_FDR'].notna()

def classify(row):
    a, b = bool(row['RNA_Significant']), bool(row['Protein_Significant'])
    if a and b:
        if pd.notna(row['RNA_NES']) and pd.notna(row['Protein_NES']):
            return 'Both — concordant' if np.sign(row['RNA_NES']) == np.sign(row['Protein_NES']) else 'Both — discordant'
        return 'Both — direction unknown'
    if a: return 'RNA only'
    if b: return 'Protein only'
    return 'Neither'

df['Significance_Class'] = df.apply(classify, axis=1)
df['Significant_in_Either'] = df['RNA_Significant'] | df['Protein_Significant']
df['Significant_in_Both'] = df['RNA_Significant'] & df['Protein_Significant']
# Preserve original pathway order, as in the uploaded original heatmap.
selected = df.loc[df['Significant_in_Either']].head(TOP_N).copy()
if selected.empty:
    raise ValueError('No pathways have FDR < 0.05 in either layer. Verify FDR columns.')

def short_term(x):
    # The original plot omitted source prefixes such as Reactome_2022::.
    s = str(x).split('::', 1)[-1]
    return s[:67] + '…' if len(s) > 68 else s

selected['Display_Term'] = selected['Term'].map(short_term)

def stars(fdr):
    if pd.isna(fdr): return 'NA'
    if fdr < 0.001: return '***'
    if fdr < 0.01: return '**'
    if fdr < 0.05: return '*'
    return ''

for layer in ['RNA','Protein']:
    df[f'{layer}_Stars'] = df[f'{layer}_FDR'].map(stars)
    selected[f'{layer}_Stars'] = selected[f'{layer}_FDR'].map(stars)

def save_all(fig, stem):
    for ext in ['pdf','svg','png']:
        fig.savefig(OUT / f'{stem}.{ext}', dpi=600 if ext == 'png' else None,
                    bbox_inches='tight', facecolor='white')
    plt.close(fig)

# Figure 1: annotated NES heatmap, matching original font and orientation.
values = selected.set_index('Display_Term')[['RNA_NES','Protein_NES']]
fig_h = max(9.5, len(values)*0.36 + 2.2)
fig, ax = plt.subplots(figsize=(11.5, fig_h))
# Centered diverging palette; positive enrichment red, negative blue.
sns.heatmap(values, ax=ax, cmap='RdBu_r', center=0, vmin=-3.5, vmax=3.5,
            annot=False, linewidths=0, cbar_kws={'label':'NES','shrink':0.55},
            xticklabels=['RNA_NES','Protein_NES'], yticklabels=True)
for i, (_, row) in enumerate(selected.iterrows()):
    for j, layer in enumerate(['RNA','Protein']):
        nes = row[f'{layer}_NES']; fdr = row[f'{layer}_FDR']
        if pd.isna(nes):
            label = 'NA'
        else:
            label = f'{nes:.2f}{stars(fdr)}'
        # White type on dark fills; dark type on light fills.
        color = 'white' if pd.notna(nes) and abs(nes) >= 2.05 else '#1B2838'
        ax.text(j+0.5, i+0.5, label, ha='center', va='center',
                fontsize=9, color=color, fontweight='normal', family='DejaVu Sans')
ax.set_xlabel(''); ax.set_ylabel('')
ax.tick_params(axis='x', labelsize=10, length=0, rotation=0)
ax.tick_params(axis='y', labelsize=9, length=0)
ax.set_title('Integrated GSEA | pathways significant in ≥1 omics layer',
             fontsize=13, pad=14, fontweight='normal')
fig.text(0.5, 0.015, '* FDR < 0.05   ** FDR < 0.01   *** FDR < 0.001   |   No star = FDR ≥ 0.05',
         ha='center', fontsize=9, family='DejaVu Sans')
fig.tight_layout(rect=(0,0.035,1,1))
save_all(fig, '03_Integrated_Pathway_NES_Heatmap_SIGNIFICANCE')

# Figure 2: FDR magnitude heatmap; capped so zeros and tiny values remain legible.
fdrmat = selected.set_index('Display_Term')[['RNA_FDR','Protein_FDR']]
neglog = -np.log10(fdrmat.clip(lower=1e-6))
fig, ax = plt.subplots(figsize=(11.5, fig_h))
sns.heatmap(neglog, ax=ax, cmap='Blues', vmin=0, vmax=6,
            annot=False, linewidths=0, cbar_kws={'label':'−log10(FDR), capped at 6','shrink':0.55},
            xticklabels=['RNA_FDR','Protein_FDR'])
for i, (_, row) in enumerate(selected.iterrows()):
    for j, layer in enumerate(['RNA','Protein']):
        fdr = row[f'{layer}_FDR']
        label = 'NA' if pd.isna(fdr) else ('<0.001' if fdr < 0.001 else f'{fdr:.3f}')
        ax.text(j+0.5, i+0.5, label, ha='center', va='center', fontsize=8.5,
                color='white' if pd.notna(fdr) and fdr < 0.003 else '#172A3A',
                fontweight='normal')
ax.set_xlabel(''); ax.set_ylabel('')
ax.tick_params(axis='x', labelsize=10, length=0, rotation=0)
ax.tick_params(axis='y', labelsize=9, length=0)
ax.set_title('Integrated GSEA | adjusted P values (FDR)', fontsize=13, pad=14)
fig.tight_layout()
save_all(fig, '04_Integrated_Pathway_FDR_Heatmap')

# Figure 3: counts across all tested pathways (not just plotted top 35).
classes = ['Both — concordant','Both — discordant','RNA only','Protein only','Neither']
counts = df['Significance_Class'].value_counts().reindex(classes, fill_value=0)
fig, ax = plt.subplots(figsize=(9,4.5))
bars = ax.barh(classes[::-1], counts.reindex(classes[::-1]).values,
               color=['#9EAAB6','#447EA5','#447EA5','#A85555','#244A6C'])
for bar in bars:
    ax.text(bar.get_width()+max(counts)*0.008, bar.get_y()+bar.get_height()/2,
            f'{int(bar.get_width()):,}', va='center', fontsize=10)
ax.set_xlim(0, max(counts)*1.15 if max(counts)>0 else 1)
ax.set_xlabel('Number of pathways')
ax.set_title('Integrated GSEA | significance by omics layer', pad=12)
ax.spines[['top','right']].set_visible(False)
fig.tight_layout()
save_all(fig, '05_Pathway_Significance_Counts')

# Machine-readable tables, including original unrounded FDR values.
df.to_csv(OUT/'Integrated_Pathway_GSEA_Annotated_All.csv', index=False)
selected.to_csv(OUT/'Integrated_Pathway_GSEA_Annotated_Top35.csv', index=False)
counts.rename_axis('Category').reset_index(name='Pathway_Count').to_csv(
    OUT/'Integrated_Pathway_Significance_Counts.csv', index=False)
with open(OUT/'README.txt','w') as f:
    f.write('Integrated GSEA significance annotations\n')
    f.write(f'Source: {source}\nPathways: {len(df)}\n')
    f.write('FDR significance evaluated separately for RNA and protein.\n')
    f.write('NES is an effect-direction/enrichment score, NOT a significance statistic.\n')
    f.write('FDR reported as 0 in source may be due to numerical precision; do not interpret as exact P=0.\n')
    f.write('Top pathways retain the original input CSV row order.\n')
    f.write('Significance stars: * <.05, ** <.01, *** <.001.\n')

zip_path = ROOT/'HOPE_Integrated_GSEA_Significance_Annotated.zip'
with zipfile.ZipFile(zip_path, 'w', zipfile.ZIP_DEFLATED) as z:
    for p in sorted(OUT.iterdir()):
        if p.is_file(): z.write(p, arcname=p.name)
print('\nSignificance breakdown (all pathways):')
print(counts.to_string())
print(f'\nOutputs: {OUT}\nZIP: {zip_path}')
try:
    from google.colab import files
    files.download(str(zip_path))
except ImportError:
    pass

# Extended Preservation (HOPE 20h) vs. Clinical (SCS 4h + HOPE4h) — top 25 significant GSEA pathways per omics layer
# Works in Google Colab (upload both CSVs) or locally (files in working folder).
# Requires: pandas, numpy, matplotlib. No GSEA recalculation is performed.
from pathlib import Path
import re, zipfile
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

FDR_THRESHOLD = 0.05
TOP_N = 25
MAX_COLOR_SCORE = 300    # Display cap for -log10(FDR); exact values retained in CSV
FDR_FLOOR = 1e-300       # GSEA reports 0 for finite-permutation estimates; NOT a true zero p-value
OUTPUT = Path('HOPE_Top25_GSEA_Figures')
OUTPUT.mkdir(exist_ok=True)

try:
    from google.colab import files
    print('Upload Prot_GSEA_All_Libraries.csv and RNA_All_GSEA_Results.csv (or a ZIP containing both).')
    uploaded = files.upload()
    for name, data in uploaded.items():
        p = Path(name)
        if p.suffix.lower() == '.zip':
            with zipfile.ZipFile(p) as z:
                # Extract CSVs only, ignoring folder paths to avoid unsafe ZIP traversal
                for member in z.infolist():
                    if member.filename.lower().endswith('.csv') and not member.is_dir():
                        dest = Path(member.filename).name
                        Path(dest).write_bytes(z.read(member))
except ImportError:
    print('Not running in Colab; searching current directory and subfolders.')


def find_csv(name):
    direct = Path(name)
    if direct.is_file():
        return direct
    matches = list(Path('.').rglob(name))
    if not matches:
        raise FileNotFoundError(f'Could not find {name}. Upload both original GSEA CSVs.')
    return matches[0]


def source_library(term, library=None):
    if library is not None and pd.notna(library) and str(library).strip():
        return str(library).strip()
    text = str(term)
    if '::' in text:
        return text.split('::', 1)[0]
    return 'Unspecified'


def short_name(term):
    term = str(term).split('::', 1)[-1]
    # Preserve GO / Reactome identifiers so similarly named pathways remain distinguishable.
    return term.replace('_', ' ')


def load_select(path, omics):
    df = pd.read_csv(path)
    required = {'Term', 'NES', 'FDR q-val'}
    missing = required.difference(df.columns)
    if missing:
        raise ValueError(f'{path} missing columns: {sorted(missing)}; found {list(df.columns)}')
    df['NES'] = pd.to_numeric(df['NES'], errors='coerce')
    df['FDR q-val'] = pd.to_numeric(df['FDR q-val'], errors='coerce')
    df = df.dropna(subset=['Term', 'NES', 'FDR q-val']).copy()
    df = df[(df['FDR q-val'] >= 0) & (df['FDR q-val'] < FDR_THRESHOLD)].copy()
    df['Library_Label'] = [source_library(t, l) for t, l in zip(df['Term'], df['Library'] if 'Library' in df else [None]*len(df))]
    df['Display_Pathway'] = df['Term'].map(short_name)
    df['Absolute_NES'] = df['NES'].abs()
    # Rank by smallest FDR, then largest absolute NES for ties (common for reported FDR=0).
    df = df.sort_values(['FDR q-val', 'Absolute_NES', 'Term'], ascending=[True, False, True])
    df = df.drop_duplicates(subset=['Term'], keep='first').head(TOP_N).copy()
    df['Omics'] = omics
    df['FDR_Display'] = df['FDR q-val'].map(lambda v: '<1e-300 (reported 0)' if v == 0 else f'{v:.3g}')
    df['Minus_Log10_FDR_Plot'] = np.minimum(-np.log10(df['FDR q-val'].clip(lower=FDR_FLOOR)), MAX_COLOR_SCORE)
    df['FDR_Reported_Zero'] = df['FDR q-val'].eq(0)
    return df


def plot_one(df, omics, stem):
    if df.empty:
        raise ValueError(f'No pathways with FDR < {FDR_THRESHOLD} in {omics}.')
    # Plot highest-ranked pathway at the top.
    ordered = df.iloc[::-1].reset_index(drop=True)
    plt.rcParams.update({
        'font.family': 'DejaVu Sans', 'font.size': 10,
        'axes.titlesize': 13, 'axes.labelsize': 11,
        'pdf.fonttype': 42, 'ps.fonttype': 42,
        'svg.fonttype': 'none'
    })
    max_len = max(len(x) for x in ordered['Display_Pathway'])
    left = min(0.76, max(0.43, 0.43 + (max_len-48)*0.004))
    fig, ax = plt.subplots(figsize=(15.5, 10.5))
    fig.subplots_adjust(left=left, right=0.87, top=0.91, bottom=0.10)
    y = np.arange(len(ordered))
    colors = ordered['Minus_Log10_FDR_Plot'].to_numpy()
    norm = Normalize(vmin=0, vmax=MAX_COLOR_SCORE)
    scatter = ax.scatter(ordered['NES'], y, c=colors, cmap='coolwarm', norm=norm,
                         s=95, edgecolors='#252525', linewidths=0.5, zorder=3)
    ax.set_yticks(y, labels=ordered['Display_Pathway'])
    ax.set_ylim(-0.7, len(ordered)-0.3)
    ax.axvline(0, color='#777777', linestyle='--', linewidth=1.2)
    ax.grid(True, axis='both', color='#D0D0D0', linewidth=0.8)
    ax.set_axisbelow(True)
    ax.set_xlabel('Normalized Enrichment Score (NES)')
    ax.set_title(f'{omics} GSEA | Top {len(df)} significant pathways across all libraries\nExtended Preservation (HOPE 20h) vs. Clinical (SCS 4h + HOPE4h)', pad=13)
    lo, hi = float(df['NES'].min()), float(df['NES'].max())
    pad = max(0.25, (hi-lo)*0.09)
    ax.set_xlim(min(lo-pad, -0.2), max(hi+pad, 0.2))
    cb = fig.colorbar(scatter, ax=ax, pad=0.055, fraction=0.05)
    cb.set_label('−log10(GSEA FDR), capped at 300')
    fig.text(0.5, 0.035,
        'Pathways ranked by FDR, then |NES|. FDR < 0.05 required.\n'
        'Reported FDR = 0 reflects finite numerical/permutation resolution, not proof of zero probability.',
        ha='center', fontsize=8, color='#555555')
    for ext in ('pdf', 'svg', 'png'):
        fig.savefig(OUTPUT/f'{stem}.{ext}', dpi=600 if ext=='png' else None, facecolor='white')
    plt.close(fig)

rna = load_select(find_csv('RNA_All_GSEA_Results.csv'), 'Transcriptomic')
prot = load_select(find_csv('Prot_GSEA_All_Libraries.csv'), 'Proteomic')

for df, label, stem in [
    (rna, 'Transcriptomic', 'RNA_Top25_AllLibraries_GSEA_Dotplot'),
    (prot, 'Proteomic', 'Protein_Top25_AllLibraries_GSEA_Dotplot')
]:
    print(f'{label}: {len(df)} significant pathways plotted; FDR range {df["FDR q-val"].min():.3g} to {df["FDR q-val"].max():.3g}')
    df.to_csv(OUTPUT/f'{stem}_Data.csv', index=False)
    plot_one(df, label, stem)

with zipfile.ZipFile('HOPE_Top25_GSEA_Dotplots.zip', 'w', compression=zipfile.ZIP_DEFLATED) as z:
    for p in OUTPUT.iterdir():
        if p.is_file():
            z.write(p, arcname=p.name)
print('Saved HOPE_Top25_GSEA_Dotplots.zip')
try:
    files.download('HOPE_Top25_GSEA_Dotplots.zip')
except NameError:
    pass

# Google Colab / local Python: 5 selected significant GSEA pathways per omics layer
# Upload: RNA_All_GSEA_Results(1).csv and Prot_GSEA_All_Libraries(1).csv
# Both input datasets are used directly; no re-running GSEA.
import sys, subprocess, zipfile
from pathlib import Path
try:
    import pandas as pd
    import numpy as np
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
except ImportError:
    subprocess.check_call([sys.executable, '-m', 'pip', 'install', 'pandas', 'numpy', 'matplotlib'])
    import pandas as pd
    import numpy as np
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize

OUT = (Path('/content') if Path('/content').exists() else Path('/mnt/data') if Path('/mnt/data').exists() else Path.cwd()) / 'HOPE_Selected_5x5_GSEA'
OUT.mkdir(parents=True, exist_ok=True)
COMPARISON = 'Extended Preservation (HOPE 20h) vs. Clinical (SCS 4h + HOPE4h)'
FDR_LIMIT = 0.05
COLOR_CAP = 5.0
# Exact source terms, not fuzzy matches. RNA includes a library prefix separated by ::.
RNA_PATHWAYS = [
    ('TNF-α signaling via NF-κB', 'MSigDB_Hallmark_2020::TNF-alpha Signaling via NF-kB'),
    ('Inflammatory response', 'MSigDB_Hallmark_2020::Inflammatory Response'),
    ('Interferon-α response', 'MSigDB_Hallmark_2020::Interferon Alpha Response'),
    ('Fatty acid β-oxidation', 'GO_Biological_Process_2023::Fatty Acid Beta-Oxidation (GO:0006635)'),
    ('Oxidative phosphorylation', 'MSigDB_Hallmark_2020::Oxidative Phosphorylation'),
]
PROTEIN_PATHWAYS = [
    ('Coagulation', 'Coagulation'),
    ('Complement cascade', 'Complement Cascade R-HSA-166658'),
    ('Platelet degranulation', 'Platelet Degranulation R-HSA-114608'),
    ('Mitochondrial translation elongation', 'Mitochondrial Translation Elongation R-HSA-5389840'),
    ('Neutrophil migration', 'Neutrophil Migration (GO:1990266)'),
]

def identify_files():
    paths = []
    for root in ['/content', '/mnt/data', '.']:
        base = Path(root)
        if base.exists():
            paths += [p for p in base.glob('*.csv') if OUT not in p.parents]
    # Prefer specifically named uploaded files.
    def choose(pattern):
        found = [p for p in paths if pattern in p.name.lower()]
        if found:
            return sorted(found, key=lambda p: ('(1)' not in p.name, len(p.name)))[0]
        return None
    rna, protein = choose('rna_all_gsea_results'), choose('prot_gsea_all_libraries')
    if rna is None or protein is None:
        try:
            from google.colab import files
            print('Upload BOTH RNA_All_GSEA_Results.csv and Prot_GSEA_All_Libraries.csv:')
            files.upload()
        except ImportError:
            pass
        paths = list(Path('/content').glob('*.csv')) if Path('/content').exists() else list(Path('.').glob('*.csv'))
        rna, protein = choose('rna_all_gsea_results'), choose('prot_gsea_all_libraries')
        # Refresh paths explicitly (choose closes over paths).
        if rna is None: rna = next((p for p in paths if 'rna_all_gsea_results' in p.name.lower()), None)
        if protein is None: protein = next((p for p in paths if 'prot_gsea_all_libraries' in p.name.lower()), None)
    if rna is None or protein is None:
        raise FileNotFoundError('Upload RNA_All_GSEA_Results.csv AND Prot_GSEA_All_Libraries.csv.')
    print('RNA input:', rna, '\nProtein input:', protein)
    return rna, protein

def extract(path, selections, layer):
    df = pd.read_csv(path)
    required = {'Term', 'NES', 'FDR q-val'}
    if not required.issubset(df.columns):
        raise ValueError(f'{path.name}: missing columns {required - set(df.columns)}')
    df['NES'] = pd.to_numeric(df['NES'], errors='coerce')
    df['FDR q-val'] = pd.to_numeric(df['FDR q-val'], errors='coerce')
    rows = []
    for label, term in selections:
        hit = df.loc[df['Term'].astype(str).str.strip() == term]
        if len(hit) != 1:
            raise ValueError(f'{layer}: expected exactly one match for {term!r}, found {len(hit)}. Check input file.')
        r = hit.iloc[0]
        if not np.isfinite(r['NES']) or not np.isfinite(r['FDR q-val']) or not 0 <= r['FDR q-val'] < FDR_LIMIT:
            raise ValueError(f'{layer}: {label} does not meet FDR < {FDR_LIMIT}; FDR={r["FDR q-val"]}')
        fdr = float(r['FDR q-val'])
        rows.append({'Layer': layer, 'Pathway': label, 'Source_Term': term,
                     'NES': float(r['NES']), 'FDR': fdr,
                     'FDR_Reported_Zero': fdr == 0,
                     'Plot_Minus_Log10_FDR': COLOR_CAP if fdr == 0 else min(-np.log10(fdr), COLOR_CAP),
                     'Plot_Capped': fdr == 0 or -np.log10(fdr) >= COLOR_CAP})
    result = pd.DataFrame(rows)
    result.to_csv(OUT / f'{layer}_Selected_5_GSEA.csv', index=False)
    return result

def draw(table, layer):
    plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':11,
                         'pdf.fonttype':42, 'ps.fonttype':42, 'svg.fonttype':'none'})
    fig, ax = plt.subplots(figsize=(11.5, 5.8))
    # Reverse selected order so first requested pathway is at top.
    data = table.iloc[::-1].reset_index(drop=True)
    ys = np.arange(len(data))
    norm = Normalize(vmin=-np.log10(FDR_LIMIT), vmax=COLOR_CAP)
    points = ax.scatter(data['NES'], ys, c=data['Plot_Minus_Log10_FDR'], cmap='viridis', norm=norm,
                        s=190, edgecolors='white', linewidths=0.85, zorder=3)
    ax.set_yticks(ys, data['Pathway'])
    ax.axvline(0, linestyle='--', linewidth=1, color='#777777', zorder=1)
    ax.grid(axis='x', alpha=0.20)
    ax.set_axisbelow(True)
    ax.set_xlabel('Normalized enrichment score (NES)')
    ax.set_title(f'{layer} GSEA | Selected significant pathways', fontsize=14, fontweight='bold', pad=26)
    fig.text(0.50, 0.89, COMPARISON, ha='center', fontsize=10)
    ax.set_xlim(-3.0, 3.0)  # Shared x-axis scale for directly comparable figures
    cbar = fig.colorbar(points, ax=ax, pad=0.035, shrink=0.85)
    cbar.set_label('−log₁₀(FDR), capped at 5')
    cbar.set_ticks([1.3, 2, 3, 4, 5])
    cbar.set_ticklabels(['1.3', '2', '3', '4', '≥5'])
    fig.text(0.50, 0.035, 'All pathways FDR < 0.05; reported FDR = 0 shown at display cap (not an exact value).',
             ha='center', fontsize=8.5, color='#555555')
    fig.subplots_adjust(left=0.34, right=0.88, top=0.78, bottom=0.18)
    stem = OUT / f'{layer}_Selected_5_GSEA_Dotplot'
    for ext in ['pdf', 'svg', 'png']:
        fig.savefig(stem.with_suffix('.'+ext), dpi=600 if ext=='png' else None, bbox_inches='tight')
    plt.close(fig)

rna_path, protein_path = identify_files()
rna = extract(rna_path, RNA_PATHWAYS, 'Transcriptomic')
protein = extract(protein_path, PROTEIN_PATHWAYS, 'Proteomic')
draw(rna, 'Transcriptomic')
draw(protein, 'Proteomic')
combined = pd.concat([rna, protein], ignore_index=True)
combined.to_csv(OUT / 'Combined_Selected_10_GSEA.csv', index=False)
(OUT / 'Figure_Legend.txt').write_text(
    f'{COMPARISON}\nTwo preselected five-pathway GSEA dot plots. Each pathway met FDR < 0.05 '
    'in its respective omics layer. Horizontal position represents NES; color represents '
    '−log10(FDR) truncated at 5 for display only. Reported zero FDR values are plotted at '
    'the cap; their precise magnitude is not known. Positive NES indicates enrichment toward '
    'HOPE20h assuming the input rank direction uses HOPE20h as positive. '
    'These are selected pathways, not a comprehensive ranking.\n')
zip_path = OUT.parent / 'HOPE_Selected_5x5_GSEA_Dotplots.zip'
with zipfile.ZipFile(zip_path, 'w', zipfile.ZIP_DEFLATED) as z:
    for f in OUT.iterdir():
        if f.is_file(): z.write(f, f.name)
print('\nCompleted. Outputs:', zip_path)
print(combined[['Layer','Pathway','NES','FDR']].to_string(index=False))
try:
    from google.colab import files
    files.download(str(zip_path))
except ImportError:
    pass

"""Descriptive RNA/protein discordance; Google Colab or local Python.
Install: pip install pandas numpy matplotlib scipy openpyxl requests
"""
from pathlib import Path
import importlib.util
import subprocess
import sys
import site

for module in ['pandas', 'numpy', 'matplotlib', 'scipy', 'openpyxl', 'requests']:
    if importlib.util.find_spec(module) is None:
        subprocess.check_call([sys.executable, '-m', 'pip', 'install', '-q', module])
        site.addsitedir(site.getusersitepackages())
        importlib.invalidate_caches()

import json
import re
import zipfile
from datetime import datetime, timezone
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

# ---------------- SETTINGS ----------------
RNA_FILE = ''                 # Blank: upload/select interactively
PROTEIN_FILE = ''
MAPPING_FILE = ''             # Optional CSV/XLSX: gene_id, gene_symbol
RNA_SHEET = 0
PROTEIN_SHEET = 0
RNA_SIGN = 1                 # Change to -1 ONLY if that file has reversed contrast
PROTEIN_SIGN = 1
FDR = 0.05
DIRECTION_FLOOR = 0.25        # Descriptive cutoff; NOT a statistical threshold
LARGE_EFFECT = 1.0            # Strict abs(log2FC) > 1, as previously requested
TOP_N = 25
DPI = 1200
ENSEMBL_SERVER = 'https://rest.ensembl.org'
CONTRAST = 'HOPE20h vs pooled SCS4h + HOPE4h'
RNA_FDR_METHOD = 'DESeq2 exported adjusted P value'
PROTEIN_FDR_METHOD = 'DIA exported t-statistics-based adjusted P value'
# Edit these labels if your input files used different methods.

SYMBOLS = ['gene_symbol', 'Gene.name', 'GeneName', 'Gene Name', 'symbol', 'Gene', 'Genes']
IDS = ['gene_id', 'GeneID', 'ensembl_gene_id', 'ID', 'Unnamed: 0']
PREFIX = 'HOPE_20h_vs_Clinical_Ctrl_4h_'
COLORS = {'Both up': '#B54B4B', 'Both down': '#4576A2',
          'RNA up / protein down': '#7B5398',
          'RNA down / protein up': '#C48935',
          'Below direction floor': '#C8CDD2'}


def read_table(path, sheet=0):
    path = Path(path)
    if path.suffix.lower() in ['.xlsx', '.xls']:
        return pd.read_excel(path, sheet_name=sheet)
    return pd.read_csv(path, sep='\t' if path.suffix.lower() == '.tsv' else ',')


def column(df, choices, required=True):
    lookup = {str(c).strip().lower(): c for c in df.columns}
    for name in choices:
        if name.lower() in lookup:
            return lookup[name.lower()]
    if required:
        raise ValueError(f'Missing {choices}. Available columns: {list(df.columns)}')
    return None


def symbol(value):
    if pd.isna(value):
        return ''
    value = str(value).strip().upper()
    if value in ['', 'NA', 'NAN', 'NONE', '-'] or value.startswith('ENS'):
        return ''
    # Never assign a multi-gene protein group to its first member.
    if re.search(r'[;,/|\s]', value):
        return ''
    return value


def gene_id(value):
    return '' if pd.isna(value) else re.sub(r'\.\d+$', '', str(value).strip())


def get_mapping(ids, out):
    if MAPPING_FILE:
        raw = read_table(MAPPING_FILE)
        ic = column(raw, IDS)
        sc = column(raw, SYMBOLS)
        mapping = pd.DataFrame({'gene_id': raw[ic].map(gene_id),
                                'gene_symbol': raw[sc].map(symbol)})
        mapping = mapping.query("gene_id != '' and gene_symbol != ''").drop_duplicates()
        ambiguous = mapping.gene_id.duplicated(keep=False)
        mapping.loc[ambiguous].to_csv(out / 'ambiguous_mapping.csv', index=False)
        mapping = mapping.loc[~ambiguous]
    else:
        session = requests.Session()
        session.mount('https://', HTTPAdapter(max_retries=Retry(
            total=4, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504],
            allowed_methods=['POST'], respect_retry_after_header=True)))
        records = []
        ids = sorted(set(i for i in ids if i.startswith('ENSSSCG')))
        print(f'Mapping {len(ids):,} porcine Ensembl IDs. This may take several minutes.')
        for start in range(0, len(ids), 500):
            response = session.post(ENSEMBL_SERVER + '/lookup/id',
                                    json={'ids': ids[start:start + 500]},
                                    headers={'Accept': 'application/json'}, timeout=90)
            response.raise_for_status()
            payload = response.json()
            for identifier in ids[start:start + 500]:
                item = payload.get(identifier) or {}
                valid = item.get('species') == 'sus_scrofa' and item.get('object_type') == 'Gene'
                records.append({'gene_id': identifier,
                                'gene_symbol': symbol(item.get('display_name')) if valid else '',
                                'assembly': item.get('assembly_name', ''),
                                'version': item.get('version', '')})
            print(f'  {min(start + 500, len(ids)):,}/{len(ids):,}')
        mapping = pd.DataFrame(records, columns=['gene_id', 'gene_symbol', 'assembly', 'version'])
    mapping.to_csv(out / 'gene_mapping_used.csv', index=False)
    return dict(zip(mapping.gene_id, mapping.gene_symbol))


def prepare(raw, layer, sign, out):
    if sign not in [-1, 1]:
        raise ValueError('Direction multipliers must be +1 or -1.')
    sc = column(raw, SYMBOLS, False)
    ic = column(raw, IDS, False)
    fc = column(raw, ['log2FoldChange', PREFIX + 'log2 fold change', 'log2FC'])
    qc = column(raw, ['padj', PREFIX + 'p.adj', 'Adjusted P value', 'FDR'])
    pc = column(raw, ['pvalue', PREFIX + 'p.val', 'P value'], False)
    d = pd.DataFrame(index=raw.index)
    d['source_row'] = np.arange(len(raw)) + 2
    d['source_gene'] = raw[sc] if sc else (raw[ic] if ic else '')
    d['gene_id'] = raw[ic].map(gene_id) if ic else ''
    d['gene'] = raw[sc].map(symbol) if sc else ''
    if layer == 'RNA' and (d.gene == '').any() and ic:
        mapping = get_mapping(d.loc[d.gene == '', 'gene_id'], out)
        missing = d.gene == ''
        d.loc[missing, 'gene'] = d.loc[missing, 'gene_id'].map(mapping).fillna('')
    d['log2FC'] = pd.to_numeric(raw[fc], errors='coerce') * sign
    d['FDR'] = pd.to_numeric(raw[qc], errors='coerce')
    d['pvalue'] = pd.to_numeric(raw[pc], errors='coerce') if pc else np.nan
    for field in ['FDR', 'pvalue']:
        invalid = d[field].notna() & (~np.isfinite(d[field]) | ~d[field].between(0, 1))
        if invalid.any():
            raise ValueError(f'{layer}: invalid {field} values; inspect original file.')
    # Retain uncertainty and imputation metadata without deriving new tests.
    for field in ['lfcSE', 'baseMean', 'Protein IDs', 'imputed', 'num_NAs', 'mean_abundance']:
        if field in raw:
            d[field] = raw[field]
    d['exclusion_reason'] = ''
    d.loc[d.gene == '', 'exclusion_reason'] = 'Missing/unmapped/ambiguous gene symbol'
    d.loc[~np.isfinite(d.log2FC), 'exclusion_reason'] = 'Missing/nonfinite log2FC'
    duplicate = d.gene.ne('') & d.gene.duplicated(keep=False)
    d.loc[duplicate, 'exclusion_reason'] = 'Multiple rows per symbol; excluded without choosing by P value'
    d.loc[d.exclusion_reason.ne('')].to_csv(out / f'{layer}_excluded_rows.csv', index=False)
    d = d.loc[d.exclusion_reason.eq('')].drop(columns='exclusion_reason')
    d = d.rename(columns={c: f'{layer}_{c}' for c in d if c != 'gene'})
    print(f'{layer}: {len(raw):,} input rows; {len(d):,} unambiguous usable genes.')
    return d


def classify(d):
    d = d.copy()
    x, y = d.RNA_log2FC, d.Protein_log2FC
    d['opposite_sign'] = x * y < 0
    d['direction_class'] = np.select([
        (x > DIRECTION_FLOOR) & (y > DIRECTION_FLOOR),
        (x < -DIRECTION_FLOOR) & (y < -DIRECTION_FLOOR),
        (x > DIRECTION_FLOOR) & (y < -DIRECTION_FLOOR),
        (x < -DIRECTION_FLOOR) & (y > DIRECTION_FLOOR)],
        list(COLORS)[:4], default='Below direction floor')
    d['directional_discordance'] = d.direction_class.isin(list(COLORS)[2:4])
    for layer in ['RNA', 'Protein']:
        q = d[f'{layer}_FDR']
        d[f'{layer}_FDR_available'] = q.notna()
        d[f'{layer}_FDR05'] = q.lt(FDR)  # NA is not evidence of nonsignificance.
        d[f'{layer}_FDR05_absLFC1'] = q.lt(FDR) & d[f'{layer}_log2FC'].abs().gt(LARGE_EFFECT)
    r, p = d.RNA_FDR05, d.Protein_FDR05
    available = d.RNA_FDR_available & d.Protein_FDR_available
    d['FDR_evidence'] = np.select([
        ~available, r & p, r & ~p, ~r & p],
        ['FDR unavailable in one/both', 'Both FDR < cutoff',
         'RNA only FDR < cutoff', 'Protein only FDR < cutoff'],
        default='Neither FDR < cutoff')
    d['both_FDR05'] = r & p
    d['either_FDR05'] = r | p
    d['delta_log2FC_protein_minus_RNA'] = y - x
    d['abs_delta_log2FC'] = (y - x).abs()
    # Effect-size gap only: no uncertainty-aware difference test is available.
    return d.sort_values('abs_delta_log2FC', ascending=False)


def savefig(fig, out, name):
    fig.savefig(out / f'{name}.png', dpi=DPI, bbox_inches='tight', facecolor='white')
    fig.savefig(out / f'{name}.pdf', bbox_inches='tight', facecolor='white')
    plt.close(fig)


def figures(d, candidates, out):
    plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 10,
                         'axes.spines.top': False, 'axes.spines.right': False,
                         'pdf.fonttype': 42})
    fig, ax = plt.subplots(figsize=(7, 6))
    for category in reversed(list(COLORS)):
        s = d[d.direction_class.eq(category)]
        ax.scatter(s.RNA_log2FC, s.Protein_log2FC, s=12, alpha=0.5,
                   color=COLORS[category], label=f'{category} (n={len(s)})', rasterized=True)
    both = d[d.both_FDR05]
    ax.scatter(both.RNA_log2FC, both.Protein_log2FC, s=38, facecolors='none',
               edgecolors='black', linewidths=0.8, label='Both FDR < cutoff')
    limit = max(1, np.abs(d[['RNA_log2FC', 'Protein_log2FC']].to_numpy()).max() * 1.12)
    ax.plot([-limit, limit], [-limit, limit], '--', color='#999999', lw=0.8)
    ax.axhline(0, color='#666666', lw=0.6)
    ax.axvline(0, color='#666666', lw=0.6)
    ax.set(xlim=(-limit, limit), ylim=(-limit, limit), xlabel='RNA log2 fold change',
           ylabel='Protein log2 fold change', title=CONTRAST)
    ax.set_aspect('equal')
    for _, row in candidates.head(8).iterrows():
        ax.annotate(row.gene, (row.RNA_log2FC, row.Protein_log2FC),
                    xytext=(4, 4), textcoords='offset points', fontsize=8)
    ax.legend(fontsize=7, loc='best', frameon=False)
    fig.tight_layout()
    savefig(fig, out, '01_RNA_protein_scatter')

    top = candidates.head(TOP_N)
    if top.empty:
        (out / 'NO_DISCORDANT_CANDIDATES.txt').write_text(
            'No opposite-direction candidates met the direction floor and either-layer FDR criterion.\n')
        return
    a = top[['RNA_log2FC', 'Protein_log2FC']].to_numpy()
    fig, ax = plt.subplots(figsize=(5.5, max(3, len(top) * 0.25 + 1.5)))
    vmax = max(0.5, np.abs(a).max())
    im = ax.imshow(a, cmap='RdBu_r', vmin=-vmax, vmax=vmax, aspect='auto')
    ax.set_xticks([0, 1], ['RNA', 'Protein'])
    ax.set_yticks(range(len(top)), top.gene)
    for i, (_, row) in enumerate(top.iterrows()):
        for j, layer in enumerate(['RNA', 'Protein']):
            q = row[f'{layer}_FDR']
            mark = '?' if pd.isna(q) else ('*' if q < FDR else '')
            ax.text(j, i, f'{a[i, j]:.2f}{mark}', ha='center', va='center', fontsize=8,
                    color='white' if abs(a[i, j]) > 0.65 * vmax else '#202020')
    ax.set_title('Opposite-direction candidates\nAt least one layer FDR < cutoff')
    fig.colorbar(im, ax=ax, label='log2 fold change')
    fig.text(0.03, 0.01, '* Layer FDR < cutoff; ? FDR unavailable. Not a difference test.', fontsize=7)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    savefig(fig, out, '02_Discordant_candidates_heatmap')


def choose_files():
    global RNA_FILE, PROTEIN_FILE
    if RNA_FILE and PROTEIN_FILE:
        return
    try:
        from google.colab import files
    except ImportError:
        if not RNA_FILE:
            RNA_FILE = input('Full DESeq2 results path: ').strip()
        if not PROTEIN_FILE:
            PROTEIN_FILE = input('Full DIA results path: ').strip()
        return
    print('Upload the FULL DESeq2 and FULL DIA result files (not significant-only lists).')
    uploaded = list(files.upload())
    for i, name in enumerate(uploaded, 1):
        print(i, name)
    if not RNA_FILE:
        RNA_FILE = uploaded[int(input('Number of DESeq2 file: ')) - 1]
    if not PROTEIN_FILE:
        PROTEIN_FILE = uploaded[int(input('Number of DIA file: ')) - 1]
    if RNA_FILE == PROTEIN_FILE:
        raise ValueError('Choose two different result files.')


def main():
    choose_files()
    out = Path('Discordance_' + datetime.now().strftime('%Y%m%d_%H%M%S'))
    out.mkdir(exist_ok=False)
    r = prepare(read_table(RNA_FILE, RNA_SHEET), 'RNA', RNA_SIGN, out)
    p = prepare(read_table(PROTEIN_FILE, PROTEIN_SHEET), 'Protein', PROTEIN_SIGN, out)
    r.loc[~r.gene.isin(p.gene)].to_csv(out / 'RNA_unmatched.csv', index=False)
    p.loc[~p.gene.isin(r.gene)].to_csv(out / 'Protein_unmatched.csv', index=False)
    d = r.merge(p, on='gene', how='inner', validate='one_to_one')
    if d.empty:
        raise ValueError(f'No matched genes. Inspect mapping/exclusion reports in {out}.')
    d = classify(d)
    candidates = d[d.directional_discordance & d.either_FDR05].copy()
    # Both significant is an evidence tier, not a joint discordance FDR.
    both = candidates[candidates.both_FDR05]
    rho = float(spearmanr(d.RNA_log2FC, d.Protein_log2FC).statistic) if (
        len(d) >= 3 and d.RNA_log2FC.nunique() > 1 and d.Protein_log2FC.nunique() > 1) else None
    summary = {
        'Matched genes': len(d), 'Opposite signs without effect floor': int(d.opposite_sign.sum()),
        'Opposite directions above effect floor': int(d.directional_discordance.sum()),
        'Opposite directions; either layer FDR < cutoff': len(candidates),
        'Opposite directions; both layers FDR < cutoff': len(both),
        'Spearman rho across genes (descriptive)': rho}
    tables = {'All_matched': d, 'Discordant_candidates': candidates,
              'Discordant_both_FDR': both,
              'Direction_counts': d.direction_class.value_counts().rename_axis('Category').reset_index(name='N'),
              'Evidence_counts': d.FDR_evidence.value_counts().rename_axis('Category').reset_index(name='N'),
              'Summary': pd.DataFrame(summary.items(), columns=['Metric', 'Value'])}
    for name, table in tables.items():
        table.to_csv(out / f'{name}.csv', index=False)
    with pd.ExcelWriter(out / 'RNA_protein_discordance.xlsx', engine='openpyxl') as writer:
        for name, table in tables.items():
            table.to_excel(writer, sheet_name=name, index=False)
            ws = writer.sheets[name]
            ws.freeze_panes = 'B2'
            ws.auto_filter.ref = ws.dimensions
    metadata = {'contrast': CONTRAST, 'RNA_file': str(RNA_FILE), 'Protein_file': str(PROTEIN_FILE),
                'RNA_sign': RNA_SIGN, 'Protein_sign': PROTEIN_SIGN,
                'RNA_FDR_method': RNA_FDR_METHOD, 'Protein_FDR_method': PROTEIN_FDR_METHOD,
                'FDR_cutoff': FDR, 'direction_floor': DIRECTION_FLOOR,
                'large_effect_cutoff': LARGE_EFFECT, 'Ensembl_server': ENSEMBL_SERVER,
                'mapping_file': MAPPING_FILE or 'Live Ensembl lookup; mapping snapshot exported',
                'timestamp_UTC': datetime.now(timezone.utc).isoformat()}
    (out / 'settings.json').write_text(json.dumps(metadata, indent=2))
    (out / 'README.txt').write_text(
        'DESCRIPTIVE RNA-PROTEIN DISCORDANCE\n'
        'Positive log2FC = higher in HOPE20h. Both files must encode the same contrast.\n'
        'All unambiguously matched finite effect estimates are retained, including missing FDR.\n'
        'Original adjusted P values are preserved; no FDR is recomputed on the matched subset.\n'
        'Missing FDR is unavailable, not nonsignificant. Zero FDR values remain as exported.\n'
        'Duplicate gene-symbol rows and ambiguous groups are excluded and reported.\n'
        'Prefer an annotation mapping from the original RNA reference release. Live mapping may differ.\n'
        'No human orthology conversion is performed. Exact normalized pig symbols are matched.\n'
        'Direction floor is a descriptive filter, not evidence of significance.\n'
        'Candidates have opposite directions above the floor and at least one layer below FDR cutoff.\n'
        'Both-layer FDR is not a joint FDR for discordance. RNA-only significance does not prove buffering.\n'
        'Protein-minus-RNA log2FC is an effect gap, not a translation-efficiency or protein-activity measure.\n'
        'No formal RNA-protein difference P value is calculated: protein uncertainty and cross-layer\n'
        'covariance are not available here. Sample-level joint modeling would be needed.\n'
        'Spearman correlation is descriptive across genes; genes are not biological replicates.\n'
        'Imputation metadata, where present, is retained; imputation sensitivity is not tested.\n')
    figures(d, candidates, out)
    archive = out.with_suffix('.zip')
    with zipfile.ZipFile(archive, 'w', zipfile.ZIP_DEFLATED) as z:
        for path in out.iterdir():
            z.write(path, arcname=path.name)
    print(pd.DataFrame(summary.items(), columns=['Metric', 'Value']).to_string(index=False))
    print('\nSaved:', archive.resolve())
    try:
        from google.colab import files
        files.download(str(archive))
    except ImportError:
        pass
    return out


if __name__ == '__main__':
    main()

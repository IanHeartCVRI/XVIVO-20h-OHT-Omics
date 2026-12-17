"""Single uninterrupted NEJM-style RNA/protein table, one portrait PDF page.
Google Colab: run this file in a cell or paste its contents; upload XLSX when prompted.
"""
import sys, subprocess, importlib.util
for package in ('openpyxl', 'reportlab', 'pymupdf'):
    if importlib.util.find_spec(package) is None:
        subprocess.check_call([sys.executable, '-m', 'pip', 'install', '-q', package])
from pathlib import Path
from openpyxl import load_workbook
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
import pymupdf

PNG_DPI = 300  # 1200 works too, but produces a very large image
PDF_NAME = 'Paired_RNA_Protein_NEJM_Single_Long_Table.pdf'
PNG_NAME = f'Paired_RNA_Protein_NEJM_Single_Long_Table_{PNG_DPI}dpi.png'
try:
    from google.colab import files
    print('Upload Paired_RNA_Protein_NEJM_Table.xlsx')
    uploads = files.upload()
    xlsx_files = [Path(k) for k in uploads if k.lower().endswith('.xlsx')]
    if not xlsx_files: raise ValueError('No XLSX file uploaded.')
    INPUT = xlsx_files[0]
except ImportError:
    INPUT = Path('/mnt/data/Paired_RNA_Protein_NEJM_Table(1).xlsx')
    if not INPUT.exists(): INPUT = Path('Paired_RNA_Protein_NEJM_Table.xlsx')
    if not INPUT.exists(): raise FileNotFoundError('Place the workbook beside this script.')

wb = load_workbook(INPUT, read_only=True, data_only=True)
ws = wb['RNA Protein Comparison'] if 'RNA Protein Comparison' in wb.sheetnames else wb.active
records = []
for row in ws.iter_rows(min_row=6, values_only=True):
    gene = row[0]
    if not isinstance(gene, str) or not gene.strip(): continue
    records.append((gene.strip(), row[1], row[2], row[4], row[5]))
if not records: raise ValueError('No gene rows found starting at Excel row 6.')

# Tall, narrow single-page portrait layout: approximately 8.5 x 17 inches.
# Height adapts to the number of gene rows. Never breaks into columns/pages.
W = 612
MARGIN_X = 43
ROW_H = 18.0
TOP_RESERVED = 133
BOTTOM_RESERVED = 95
H = max(950, TOP_RESERVED + BOTTOM_RESERVED + len(records) * ROW_H)
c = canvas.Canvas(PDF_NAME, pagesize=(W, H), pageCompression=1)
c.setTitle('Paired RNA–Protein Expression | Single Long Table')
INK, MUTED = HexColor('#202020'), HexColor('#555555')
LEFT, RIGHT = MARGIN_X, W-MARGIN_X
# Right-aligned numeric columns, same ordering as original PDF
X = [LEFT, 250, 328, 447, RIGHT]

def write(x, y, value, bold=False, size=9, right=False, color=INK):
    c.setFillColor(color)
    c.setFont('Helvetica-Bold' if bold else 'Helvetica', size)
    if right: c.drawRightString(x, y, str(value))
    else: c.drawString(x, y, str(value))

def rule(y, thick=0.7):
    c.setStrokeColor(INK); c.setLineWidth(thick)
    c.line(LEFT, y, RIGHT, y)

def is_sig(value):
    try: return float(value) < .05
    except (ValueError, TypeError): return False

def fmt_fc(value):
    try: return f'{float(value):+.2f}'
    except (ValueError, TypeError): return '—'

def fmt_fdr(value):
    try:
        n = float(value)
        if n < .001: return '<0.001'
        return f'{n:.4f}' if n < .01 else f'{n:.3f}'
    except (ValueError, TypeError): return '—'

write(LEFT, H-48, 'Paired RNA–Protein Expression', True, 17)
write(LEFT, H-70, 'HOPE20h vs. pooled 4h preservation (SCS4h + HOPE4h)', size=10, color=MUTED)
write(LEFT, H-89, 'Genes with FDR < 0.05 in at least one omics layer', size=9, color=MUTED)
rule(H-107, 1.15)
header_y = H-125
for x, label, right in zip(X, ['Gene','RNA log2FC','RNA FDR','Protein log2FC','Protein FDR'], [False, True, True, True, True]):
    write(x, header_y, label, True, 8.7, right)
rule(header_y-10, 0.7)

first_y = header_y-29
for i, (gene, rfc, rfdr, pfc, pfdr) in enumerate(records):
    y = first_y - i*ROW_H
    r_sig, p_sig = is_sig(rfdr), is_sig(pfdr)
    write(X[0], y, gene, r_sig or p_sig, 9.2)
    for x, val, sig in [(X[1], fmt_fc(rfc), r_sig), (X[2], fmt_fdr(rfdr), r_sig),
                        (X[3], fmt_fc(pfc), p_sig), (X[4], fmt_fdr(pfdr), p_sig)]:
        write(x, y, val, sig, 9.0, True)
last_y = first_y - (len(records)-1)*ROW_H
rule(last_y-13, 0.9)
foot_y = last_y-37
write(LEFT, foot_y, 'Bold indicates FDR < 0.05 in the corresponding layer; gene names bold if either layer is significant.', size=7.4, color=MUTED)
write(LEFT, foot_y-15, '— indicates unavailable FDR; values <0.001 are shown at the reporting limit.', size=7.4, color=MUTED)
write(LEFT, foot_y-30, 'Positive log2FC indicates greater abundance in HOPE20h, assuming the input contrast has that orientation.', size=7.4, color=MUTED)
write(LEFT, foot_y-45, 'Significance in one layer does not imply significance in the other.', size=7.4, color=MUTED)
c.showPage(); c.save()

with pymupdf.open(PDF_NAME) as doc:
    assert len(doc) == 1, 'Unexpected page count'
    pix = doc[0].get_pixmap(matrix=pymupdf.Matrix(PNG_DPI/72, PNG_DPI/72), alpha=False)
    pix.save(PNG_NAME)
print(f'Exported {len(records)} genes as ONE uninterrupted table on ONE PDF page.')
print(PDF_NAME, '\n', PNG_NAME)
try:
    from google.colab import files
    files.download(PDF_NAME)
    files.download(PNG_NAME)
except ImportError:
    pass

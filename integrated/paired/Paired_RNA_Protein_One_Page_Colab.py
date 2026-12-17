# Google Colab: single-page NEJM-style paired RNA–protein table
# Upload the original XLSX when prompted. No artifact_tool required.
import sys, subprocess, importlib.util
for package in ("openpyxl", "reportlab", "pymupdf"):
    if importlib.util.find_spec(package) is None:
        subprocess.check_call([sys.executable, "-m", "pip", "install", "-q", package])
from pathlib import Path
from math import ceil
from openpyxl import load_workbook
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase.pdfmetrics import stringWidth
import fitz

try:
    from google.colab import files
    uploaded = files.upload()
    candidates = [Path(k) for k in uploaded if k.lower().endswith(".xlsx")]
    if not candidates:
        raise ValueError("Upload the paired RNA–protein .xlsx file.")
    INPUT = candidates[0]
except ImportError:
    INPUT = Path("/mnt/data/Paired_RNA_Protein_NEJM_Table(1).xlsx")
    if not INPUT.exists():
        INPUT = Path("Paired_RNA_Protein_NEJM_Table(1).xlsx")
    if not INPUT.exists():
        raise FileNotFoundError("Place the XLSX in the current directory.")

OUTPUT_PDF = Path("Paired_RNA_Protein_NEJM_One_Page.pdf")
OUTPUT_PNG = Path(f"Paired_RNA_Protein_NEJM_One_Page_{PNG_DPI}dpi.png")
PNG_DPI = 300  # Set to 1200 if required; A3 at 1200 dpi uses substantial memory

wb = load_workbook(INPUT, read_only=True, data_only=True)
ws = wb["RNA Protein Comparison"] if "RNA Protein Comparison" in wb.sheetnames else wb.active
rows = []
for values in ws.iter_rows(min_row=6, values_only=True):
    gene, rna_fc, rna_fdr, _, prot_fc, prot_fdr, *_ = list(values) + [None]*8
    if gene is None or not isinstance(gene, str) or not gene.strip():
        continue
    rows.append((gene.strip(), rna_fc, rna_fdr, prot_fc, prot_fdr))
if not rows:
    raise ValueError("No data rows found in the workbook.")

# A3 landscape: generous width and adequate height for ~25 rows per half.
PAGE_W, PAGE_H = 1190.55, 841.89
c = canvas.Canvas(str(OUTPUT_PDF), pagesize=(PAGE_W, PAGE_H))
c.setTitle("Paired RNA–Protein Expression | One-Page Table")
INK = HexColor("#222222")
MUTED = HexColor("#555555")
RULE = HexColor("#242424")
LEFT, RIGHT = 42, PAGE_W - 42
GAP = 38
HALF = (RIGHT - LEFT - GAP)/2
TOP = PAGE_H - 45
BOTTOM = 100
nleft = ceil(len(rows)/2)
blocks = [rows[:nleft], rows[nleft:]]
COL_FRACS = (0.00, 0.37, 0.55, 0.72, 0.90)
def txt(x, y, s, font="Helvetica", size=9, color=INK, align="left"):
    c.setFillColor(color)
    c.setFont(font, size)
    if align == "right": c.drawRightString(x, y, str(s))
    elif align == "center": c.drawCentredString(x, y, str(s))
    else: c.drawString(x, y, str(s))
def line(x1, y, x2, thickness=0.8):
    c.setStrokeColor(RULE); c.setLineWidth(thickness)
    c.line(x1, y, x2, y)
def significant(fdr):
    try: return float(fdr) < 0.05
    except (ValueError, TypeError): return False
def fcstr(x):
    try: return f"{float(x):+.2f}"
    except (ValueError, TypeError): return "—"
def fdrstr(x):
    try:
        x = float(x)
        return "<0.001" if x < 0.001 else f"{x:.3f}" if x < 0.1 else f"{x:.3f}"
    except (ValueError, TypeError): return "—"

txt(LEFT, TOP, "Paired RNA–Protein Expression", "Helvetica-Bold", 18)
txt(LEFT, TOP-24, "HOPE20h vs. pooled 4h preservation (SCS4h + HOPE4h)", size=11, color=MUTED)
txt(LEFT, TOP-44, "Genes with FDR < 0.05 in at least one omics layer", size=9.5, color=MUTED)

HEADER_TOP = TOP-72
HEADER_Y = HEADER_TOP-18
START_Y = HEADER_Y-28
ROW_H = min(23.0, (START_Y-BOTTOM)/max(len(b) for b in blocks))
if ROW_H < 12:
    raise ValueError("Too many genes for this fixed one-page format; increase page height.")

for block_idx, block in enumerate(blocks):
    x0 = LEFT + block_idx*(HALF+GAP)
    x1 = x0+HALF
    xs = [x0+f*HALF for f in COL_FRACS]
    line(x0, HEADER_TOP, x1, 1.15)
    for x, header, align in zip(xs, ["Gene","RNA log2FC","RNA FDR","Protein log2FC","Protein FDR"],
                                ["left","right","right","right","right"]):
        txt(x, HEADER_Y, header, "Helvetica-Bold", 8.5, align=align)
    line(x0, HEADER_Y-11, x1, 0.65)
    for i, (gene, rfc, rfdr, pfc, pfdr) in enumerate(block):
        y = START_Y - i*ROW_H
        r_sig, p_sig = significant(rfdr), significant(pfdr)
        txt(xs[0], y, gene, "Helvetica-Bold" if (r_sig or p_sig) else "Helvetica", 9.1)
        for x, value, is_sig in [(xs[1],fcstr(rfc),r_sig),
                                  (xs[2],fdrstr(rfdr),r_sig),
                                  (xs[3],fcstr(pfc),p_sig),
                                  (xs[4],fdrstr(pfdr),p_sig)]:
            txt(x, y, value, "Helvetica-Bold" if is_sig else "Helvetica", 8.8, align="right")
    line(x0, START_Y-(len(block)-1)*ROW_H-11, x1, 0.85)

line(LEFT, 75, RIGHT, 0.8)
txt(LEFT, 60, "Bold indicates FDR < 0.05 in the corresponding layer; gene names are bold when either layer is significant.", size=8.2)
txt(LEFT, 45, "— indicates unavailable FDR. Values <0.001 are shown at the reporting limit.", size=8.2)
txt(LEFT, 30, "Positive log2FC indicates higher abundance in HOPE20h, assuming the input contrast uses this orientation.", size=8.2)
txt(LEFT, 15, "Significance in one layer does not imply significance in the other.", size=8.2)
c.showPage()
c.save()

# Render at high resolution. Note: 1200 dpi A3 PNG can be >100 MB in memory.
doc = fitz.open(str(OUTPUT_PDF))
page = doc[0]
pix = page.get_pixmap(matrix=fitz.Matrix(PNG_DPI/72, PNG_DPI/72), alpha=False)
pix.save(str(OUTPUT_PNG))
doc.close()
print(f"Rows: {len(rows)} | PDF pages: 1")
print(f"Saved {OUTPUT_PDF} and {OUTPUT_PNG}")
try:
    from google.colab import files
    files.download(str(OUTPUT_PDF))
    files.download(str(OUTPUT_PNG))
except ImportError:
    pass

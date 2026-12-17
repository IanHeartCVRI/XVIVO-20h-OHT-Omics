# ============================================================
# CARDIAC CELL-TYPE TRANSCRIPTIONAL MARKER PANEL
# NEJM-style table with corrected vertical spacing
#
# Google Colab compatible
# No artifact_tool required
#
# INPUT:
#   Cardiac_Cell_Type_Marker_Panel_NEJM.xlsx
#
# OUTPUT:
#   Cardiac_Cell_Type_Marker_Panel_NEJM_Spaced_1200dpi.png
#   Cardiac_Cell_Type_Marker_Panel_NEJM_Spaced.pdf
# ============================================================

import sys
import subprocess
import importlib.util
from pathlib import Path
import textwrap
import zipfile

# ------------------------------------------------------------
# 1. INSTALL REQUIRED PACKAGES
# ------------------------------------------------------------

for package in ["openpyxl", "matplotlib"]:
    if importlib.util.find_spec(package) is None:
        subprocess.check_call([
            sys.executable, "-m", "pip", "install", "-q", package
        ])

import openpyxl
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D

# ------------------------------------------------------------
# 2. UPLOAD EXCEL WORKBOOK
# ------------------------------------------------------------

try:
    from google.colab import files

    print("Upload Cardiac_Cell_Type_Marker_Panel_NEJM.xlsx")
    uploaded = files.upload()

    if not uploaded:
        raise RuntimeError("No workbook uploaded.")

    filenames = [
        name for name in uploaded
        if name.lower().endswith(".xlsx")
    ]

    if not filenames:
        raise ValueError("Please upload an .xlsx workbook.")

    INPUT = Path(filenames[0])

except ImportError:
    # Local Python/Jupyter fallback
    INPUT = Path("Cardiac_Cell_Type_Marker_Panel_NEJM.xlsx")

    if not INPUT.exists():
        raise FileNotFoundError(
            f"Workbook not found: {INPUT.resolve()}"
        )

print(f"\nReading workbook: {INPUT}")

# ------------------------------------------------------------
# 3. LOAD WORKBOOK
# ------------------------------------------------------------

wb = openpyxl.load_workbook(INPUT, data_only=True)
ws = wb.active

TITLE = str(ws["A1"].value or
    "Supplementary Table S1. Cardiac Cell-Type Transcriptional Marker Panel")

SUBTITLE = (
    "Exploratory bulk RNA-seq cell-type-associated "
    "transcriptional signatures"
)

HEADERS = [
    "Cell Population",
    "Mapped Marker Genes",
    "No.",
    "Unmapped Genes",
    "No."
]

# Original workbook:
# Row 3: headers
# Rows 4-11: eight cell populations
# Row 12: total
# Row 14: footnote

DATA = []

for row in range(4, 12):
    values = [
        ws.cell(row=row, column=col).value
        for col in range(1, 6)
    ]

    DATA.append([
        "" if v is None else str(v)
        for v in values
    ])

TOTAL = [
    ws.cell(row=12, column=col).value
    for col in range(1, 6)
]

FOOTNOTE = str(ws["A14"].value or "")

print(f"Loaded {len(DATA)} cell populations.")

# ------------------------------------------------------------
# 4. APPEARANCE SETTINGS
# ------------------------------------------------------------

DPI = 1200

FIG_WIDTH = 16.5
FIG_HEIGHT = 8.5

TITLE_SIZE = 15.5
SUBTITLE_SIZE = 10.0
HEADER_SIZE = 10.0
BODY_SIZE = 9.5
FOOTNOTE_SIZE = 8.2

FONT_FAMILY = "DejaVu Sans"

# Vertical spacing controls
# Increase ROW_PADDING to add more space between populations.
ROW_PADDING = 0.26
LINE_SPACING = 0.19

# Gene wrapping
MAPPED_WRAP_WIDTH = 54
UNMAPPED_WRAP_WIDTH = 29
POPULATION_WRAP_WIDTH = 23

# Column boundaries (normalized figure coordinates)
X_LEFT = 0.035
X_RIGHT = 0.965

X_POP = 0.035
X_MAPPED = 0.245
X_MAPPED_COUNT = 0.710
X_UNMAPPED = 0.765
X_UNMAPPED_COUNT = 0.945

# Column positions
X_COLUMNS = [
    X_POP,
    X_MAPPED,
    X_MAPPED_COUNT,
    X_UNMAPPED,
    X_UNMAPPED_COUNT
]

COLOR_TEXT = "#202020"
COLOR_SECONDARY = "#555555"
COLOR_LINE = "#222222"

mpl.rcParams.update({
    "font.family": FONT_FAMILY,
    "font.size": BODY_SIZE,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.unicode_minus": False
})

# ------------------------------------------------------------
# 5. TEXT WRAPPING
# ------------------------------------------------------------

def wrap_genes(value, width):
    """
    Wrap marker lists at comma boundaries while preserving
    every gene name and the original gene order.
    """
    value = str(value).strip()

    if value in ["", "—", "-", "None", "nan"]:
        return "—" if value in ["—", "-"] else value

    genes = [g.strip() for g in value.split(",")]

    lines = []
    current = ""

    for gene in genes:
        candidate = f"{current}, {gene}" if current else gene

        if len(candidate) > width and current:
            lines.append(current)
            current = gene
        else:
            current = candidate

    if current:
        lines.append(current)

    return "\n".join(lines)


def wrap_population(value):
    return textwrap.fill(
        str(value),
        width=POPULATION_WRAP_WIDTH,
        break_long_words=False
    )


def prepare_row(row):
    return [
        wrap_population(row[0]),
        wrap_genes(row[1], MAPPED_WRAP_WIDTH),
        row[2],
        wrap_genes(row[3], UNMAPPED_WRAP_WIDTH),
        row[4]
    ]


FORMATTED_ROWS = [prepare_row(row) for row in DATA]

# ------------------------------------------------------------
# 6. CALCULATE DYNAMIC ROW HEIGHTS
# ------------------------------------------------------------

def number_of_lines(value):
    return str(value).count("\n") + 1


row_heights = []

for row in FORMATTED_ROWS:

    max_lines = max(
        number_of_lines(row[0]),
        number_of_lines(row[1]),
        number_of_lines(row[3])
    )

    height = ROW_PADDING + LINE_SPACING * max_lines

    row_heights.append(height)

# Normalize heights to fit the body region.
BODY_TOP = 0.785
BODY_BOTTOM = 0.195

available_height = BODY_TOP - BODY_BOTTOM
total_height = sum(row_heights)

scaled_heights = [
    height / total_height * available_height
    for height in row_heights
]

# ------------------------------------------------------------
# 7. CREATE FIGURE
# ------------------------------------------------------------

fig = plt.figure(
    figsize=(FIG_WIDTH, FIG_HEIGHT),
    facecolor="white"
)

ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")

# ------------------------------------------------------------
# 8. TITLE AND SUBTITLE
# ------------------------------------------------------------

ax.text(
    X_LEFT,
    0.955,
    TITLE,
    fontsize=TITLE_SIZE,
    fontweight="bold",
    color=COLOR_TEXT,
    ha="left",
    va="top"
)

ax.text(
    X_LEFT,
    0.907,
    SUBTITLE,
    fontsize=SUBTITLE_SIZE,
    color=COLOR_SECONDARY,
    ha="left",
    va="top"
)

# ------------------------------------------------------------
# 9. NEJM-STYLE HORIZONTAL RULES
# ------------------------------------------------------------

def horizontal_rule(y, linewidth=1.0):
    ax.add_line(
        Line2D(
            [X_LEFT, X_RIGHT],
            [y, y],
            transform=ax.transData,
            color=COLOR_LINE,
            linewidth=linewidth
        )
    )

horizontal_rule(0.858, 1.2)

# ------------------------------------------------------------
# 10. COLUMN HEADERS
# ------------------------------------------------------------

HEADER_Y = 0.825

for i, header in enumerate(HEADERS):

    ax.text(
        X_COLUMNS[i],
        HEADER_Y,
        header,
        fontsize=HEADER_SIZE,
        fontweight="bold",
        color=COLOR_TEXT,
        ha="center" if i in [2, 4] else "left",
        va="center"
    )

horizontal_rule(0.794, 0.9)

# ------------------------------------------------------------
# 11. DRAW BODY ROWS WITH CORRECTED SPACING
# ------------------------------------------------------------

current_y = BODY_TOP

for row, row_height in zip(
    FORMATTED_ROWS,
    scaled_heights
):

    center_y = current_y - row_height / 2

    for col_idx, value in enumerate(row):

        ax.text(
            X_COLUMNS[col_idx],
            center_y,
            value,
            fontsize=BODY_SIZE,
            color=COLOR_TEXT,
            ha="center" if col_idx in [2, 4] else "left",
            va="center",
            linespacing=1.25
        )

    current_y -= row_height

# ------------------------------------------------------------
# 12. TOTAL ROW
# ------------------------------------------------------------

TOTAL_TOP = BODY_BOTTOM - 0.006

horizontal_rule(TOTAL_TOP, 1.0)

TOTAL_Y = TOTAL_TOP - 0.037

ax.text(
    X_POP,
    TOTAL_Y,
    "Total",
    fontsize=BODY_SIZE + 0.3,
    fontweight="bold",
    ha="left",
    va="center",
    color=COLOR_TEXT
)

ax.text(
    X_MAPPED_COUNT,
    TOTAL_Y,
    str(TOTAL[2]),
    fontsize=BODY_SIZE + 0.3,
    fontweight="bold",
    ha="center",
    va="center",
    color=COLOR_TEXT
)

ax.text(
    X_UNMAPPED_COUNT,
    TOTAL_Y,
    str(TOTAL[4]),
    fontsize=BODY_SIZE + 0.3,
    fontweight="bold",
    ha="center",
    va="center",
    color=COLOR_TEXT
)

horizontal_rule(TOTAL_Y - 0.032, 1.0)

# ------------------------------------------------------------
# 13. FOOTNOTE
# ------------------------------------------------------------

FOOTNOTE_WRAPPED = textwrap.fill(
    FOOTNOTE,
    width=225,
    break_long_words=False
)

ax.text(
    X_LEFT,
    0.075,
    FOOTNOTE_WRAPPED,
    fontsize=FOOTNOTE_SIZE,
    color=COLOR_SECONDARY,
    ha="left",
    va="top",
    linespacing=1.25
)

# ------------------------------------------------------------
# 14. EXPORT FILES
# ------------------------------------------------------------

OUTPUT_PNG = Path(
    "Cardiac_Cell_Type_Marker_Panel_NEJM_Spaced_1200dpi.png"
)

OUTPUT_PDF = Path(
    "Cardiac_Cell_Type_Marker_Panel_NEJM_Spaced.pdf"
)

print("\nSaving 1200-dpi PNG...")

fig.savefig(
    OUTPUT_PNG,
    dpi=DPI,
    facecolor="white",
    bbox_inches="tight",
    pad_inches=0.12
)

print("Saving vector PDF...")

fig.savefig(
    OUTPUT_PDF,
    format="pdf",
    facecolor="white",
    bbox_inches="tight",
    pad_inches=0.12
)

plt.show()
plt.close(fig)

# ------------------------------------------------------------
# 15. AUTOMATIC DOWNLOAD IN GOOGLE COLAB
# ------------------------------------------------------------

print("\nCOMPLETE")
print(f"PNG: {OUTPUT_PNG}")
print(f"PDF: {OUTPUT_PDF}")

try:
    from google.colab import files

    files.download(str(OUTPUT_PNG))
    files.download(str(OUTPUT_PDF))

except ImportError:
    print("Files saved in the current working directory.")

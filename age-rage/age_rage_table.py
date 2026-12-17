# ================================================================
# AGE–RAGE SUPPLEMENTARY TABLES
# NEJM-STYLE | BLACK & WHITE | NO OVERLAPPING COLUMNS
#
# HOPE20h vs Pooled Clinical Control
#
# INPUT:
#   AGE_RAGE_Gene_Level_DESeq2.csv
#
# OUTPUT:
#   Supplementary_Table_S1_AGE_RAGE_Panel.pdf
#   Supplementary_Table_S1_AGE_RAGE_Panel_Page_1.png
#
#   Supplementary_Table_S2_AGE_RAGE_DEGs.pdf
#   Supplementary_Table_S2_AGE_RAGE_DEGs_Page_1.png ...
#
#   Supplementary_Table_S3_AGE_RAGE_Module_Summary.pdf
#   Supplementary_Table_S3_AGE_RAGE_Module_Summary_Page_1.png
#
#   AGE_RAGE_NEJM_Tables.zip
#
# ================================================================

# ================================================================
# 0. INSTALL DEPENDENCIES
# ================================================================

%pip -q install reportlab pymupdf pandas numpy

# ================================================================
# 1. IMPORT LIBRARIES
# ================================================================

import os
import math
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import fitz

from google.colab import files

from reportlab.platypus import (
    SimpleDocTemplate,
    Table,
    TableStyle,
    Paragraph,
    Spacer,
    KeepTogether,
    PageBreak
)

from reportlab.lib import colors
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.enums import (
    TA_LEFT,
    TA_CENTER,
    TA_RIGHT
)
from reportlab.lib.units import inch
from reportlab.lib.pagesizes import A3, landscape
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase import pdfmetrics

# ================================================================
# 2. SETTINGS
# ================================================================

OUT = Path("/content/AGE_RAGE_NEJM_Tables")
OUT.mkdir(parents=True, exist_ok=True)

DPI = 600

BLACK = colors.HexColor("#111111")
GRAY = colors.HexColor("#555555")
WHITE = colors.white

PAGE_SIZE = landscape(A3)

PAGE_WIDTH, PAGE_HEIGHT = PAGE_SIZE

LEFT_MARGIN = 32
RIGHT_MARGIN = 32
TOP_MARGIN = 34
BOTTOM_MARGIN = 36

CONTENT_WIDTH = (
    PAGE_WIDTH - LEFT_MARGIN - RIGHT_MARGIN
)

# ================================================================
# 3. FONT CONFIGURATION
# ================================================================

FONT = "Helvetica"
FONT_BOLD = "Helvetica-Bold"

font_candidates = [
    "/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf",
    "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"
]

bold_candidates = [
    "/usr/share/fonts/truetype/liberation2/LiberationSans-Bold.ttf",
    "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"
]

for regular, bold in zip(
    font_candidates,
    bold_candidates
):

    if os.path.exists(regular) and os.path.exists(bold):

        pdfmetrics.registerFont(
            TTFont("TableRegular", regular)
        )

        pdfmetrics.registerFont(
            TTFont("TableBold", bold)
        )

        FONT = "TableRegular"
        FONT_BOLD = "TableBold"

        break

# ================================================================
# 4. PARAGRAPH STYLES
# ================================================================

TITLE_STYLE = ParagraphStyle(
    "TitleStyle",
    fontName=FONT_BOLD,
    fontSize=16,
    leading=20,
    textColor=BLACK,
    spaceAfter=9
)

SUBTITLE_STYLE = ParagraphStyle(
    "SubtitleStyle",
    fontName=FONT,
    fontSize=10,
    leading=14,
    textColor=GRAY,
    spaceAfter=15
)

HEADER_STYLE = ParagraphStyle(
    "HeaderStyle",
    fontName=FONT_BOLD,
    fontSize=9,
    leading=12,
    textColor=BLACK
)

CELL_STYLE = ParagraphStyle(
    "CellStyle",
    fontName=FONT,
    fontSize=8.5,
    leading=12,
    textColor=BLACK
)

CELL_BOLD_STYLE = ParagraphStyle(
    "CellBoldStyle",
    fontName=FONT_BOLD,
    fontSize=8.5,
    leading=12,
    textColor=BLACK
)

FOOTNOTE_STYLE = ParagraphStyle(
    "FootnoteStyle",
    fontName=FONT,
    fontSize=8.5,
    leading=12,
    textColor=GRAY
)

# ================================================================
# 5. UPLOAD FILE
# ================================================================

print("=" * 75)
print("AGE–RAGE NEJM-STYLE TABLE GENERATOR")
print("=" * 75)

print("\nUpload AGE_RAGE_Gene_Level_DESeq2.csv")

uploaded = files.upload()

df = None

for filename in uploaded:

    if filename.lower().endswith(".csv"):

        candidate = pd.read_csv(filename)

        required = {
            "Gene",
            "Module",
            "RNA_log2FC"
        }

        if required.issubset(candidate.columns):

            df = candidate.copy()

            print("\nIdentified:", filename)

            break

if df is None:

    raise RuntimeError(
        "Could not identify AGE–RAGE gene-level CSV. "
        "Required columns: Gene, Module, RNA_log2FC."
    )

# ================================================================
# 6. STANDARDIZE DATA
# ================================================================

optional_columns = [
    "Evidence_Tier",
    "Wald_Statistic",
    "RNA_PValue",
    "RNA_FDR",
    "Interpretation_Note",
    "Source_Basis"
]

for col in optional_columns:

    if col not in df.columns:
        df[col] = np.nan

numeric_columns = [
    "RNA_log2FC",
    "Wald_Statistic",
    "RNA_PValue",
    "RNA_FDR"
]

for col in numeric_columns:

    df[col] = pd.to_numeric(
        df[col],
        errors="coerce"
    )

df["Gene"] = (
    df["Gene"]
    .astype(str)
    .str.upper()
    .str.strip()
)

df["Module"] = (
    df["Module"]
    .astype(str)
    .str.strip()
)

df["Mapped"] = df["Wald_Statistic"].notna()

df["Significant"] = df["RNA_FDR"] < 0.05

df = df.drop_duplicates(
    subset=["Gene", "Module"]
)

df = df.sort_values(
    ["Module", "Gene"]
).reset_index(drop=True)

print("\nPanel summary:")
print("Genes:", df["Gene"].nunique())
print("Modules:", df["Module"].nunique())
print("Mapped:", int(df["Mapped"].sum()))
print("Unmapped:", int((~df["Mapped"]).sum()))
print("Significant:", int(df["Significant"].sum()))

# ================================================================
# 7. FORMATTING HELPERS
# ================================================================

def safe_text(value):

    if pd.isna(value):
        return "—"

    return str(value).strip()


def fmt_number(value, decimals=2):

    if pd.isna(value):
        return "—"

    return f"{value:.{decimals}f}"


def fmt_p(value):

    if pd.isna(value):
        return "—"

    if value < 0.0001:
        return "<0.0001"

    return f"{value:.4f}"


def paragraph(value, style=CELL_STYLE):

    return Paragraph(
        safe_text(value),
        style
    )


def make_doc(filename):

    return SimpleDocTemplate(
        str(OUT / filename),
        pagesize=PAGE_SIZE,
        leftMargin=LEFT_MARGIN,
        rightMargin=RIGHT_MARGIN,
        topMargin=TOP_MARGIN,
        bottomMargin=BOTTOM_MARGIN
    )


def make_header(headers):

    return [
        paragraph(h, HEADER_STYLE)
        for h in headers
    ]


def style_table(
    table,
    nrows,
    ncols,
    module_breaks=None,
    bold_rows=None
):

    commands = [
        (
            "VALIGN",
            (0, 0),
            (-1, -1),
            "MIDDLE"
        ),
        (
            "LINEABOVE",
            (0, 0),
            (-1, 0),
            1.2,
            BLACK
        ),
        (
            "LINEBELOW",
            (0, 0),
            (-1, 0),
            0.9,
            BLACK
        ),
        (
            "LEFTPADDING",
            (0, 0),
            (-1, -1),
            4
        ),
        (
            "RIGHTPADDING",
            (0, 0),
            (-1, -1),
            6
        ),
        (
            "TOPPADDING",
            (0, 0),
            (-1, 0),
            10
        ),
        (
            "BOTTOMPADDING",
            (0, 0),
            (-1, 0),
            10
        ),
        (
            "TOPPADDING",
            (0, 1),
            (-1, -1),
            7
        ),
        (
            "BOTTOMPADDING",
            (0, 1),
            (-1, -1),
            7
        ),
        (
            "LINEBELOW",
            (0, -1),
            (-1, -1),
            0.9,
            BLACK
        )
    ]

    if module_breaks:

        for row_idx in module_breaks:

            if row_idx > 1:

                commands.append(
                    (
                        "LINEABOVE",
                        (0, row_idx),
                        (-1, row_idx),
                        0.5,
                        BLACK
                    )
                )

    table.setStyle(
        TableStyle(commands)
    )

    return table


def save_pdf_as_png(pdf_filename):

    pdf_path = OUT / pdf_filename

    document = fitz.open(pdf_path)

    for page_idx in range(len(document)):

        page = document[page_idx]

        # 600 dpi
        pix = page.get_pixmap(
            matrix=fitz.Matrix(
                DPI / 72,
                DPI / 72
            ),
            alpha=False
        )

        png_filename = (
            pdf_path.stem
            + f"_Page_{page_idx + 1}.png"
        )

        pix.save(
            str(OUT / png_filename)
        )

    print(
        f"Exported {len(document)} PNG page(s):",
        pdf_filename
    )

    document.close()

# ================================================================
# 8. TABLE S1 — CURATED AGE–RAGE PANEL
# ================================================================

print("\nCreating Supplementary Table S1...")

s1_rows = []

for module, sub in df.groupby(
    "Module",
    sort=False
):

    mapped = sorted(
        sub.loc[
            sub["Mapped"],
            "Gene"
        ].unique()
    )

    unmapped = sorted(
        sub.loc[
            ~sub["Mapped"],
            "Gene"
        ].unique()
    )

    s1_rows.append([
        module,
        ", ".join(mapped) if mapped else "—",
        str(len(mapped)),
        ", ".join(unmapped) if unmapped else "—",
        str(len(unmapped))
    ])

s1_rows.append([
    "Total",
    "",
    str(int(df["Mapped"].sum())),
    "",
    str(int((~df["Mapped"]).sum()))
])

s1_data = [
    make_header([
        "Functional Module",
        "Mapped Genes",
        "No.",
        "Unmapped Genes",
        "No."
    ])
]

for i, row in enumerate(s1_rows):

    is_total = i == len(s1_rows) - 1

    style = (
        CELL_BOLD_STYLE
        if is_total
        else CELL_STYLE
    )

    s1_data.append([
        paragraph(value, style)
        for value in row
    ])

s1_widths = [
    CONTENT_WIDTH * 0.19,
    CONTENT_WIDTH * 0.48,
    CONTENT_WIDTH * 0.055,
    CONTENT_WIDTH * 0.22,
    CONTENT_WIDTH * 0.055
]

s1_table = Table(
    s1_data,
    colWidths=s1_widths,
    repeatRows=1,
    hAlign="LEFT"
)

s1_table = style_table(
    s1_table,
    len(s1_data),
    5
)

s1_story = [
    Paragraph(
        "Supplementary Table S1. "
        "Curated AGE–RAGE Gene Panel",
        TITLE_STYLE
    ),
    Paragraph(
        "Exploratory AGE–RAGE-associated "
        "transcriptional signature",
        SUBTITLE_STYLE
    ),
    s1_table,
    Spacer(1, 35),
    Paragraph(
        (
            f"The curated panel comprised "
            f"{df['Gene'].nunique()} unique genes "
            f"across {df['Module'].nunique()} functional "
            f"modules. Of these, "
            f"{int(df['Mapped'].sum())} panel entries "
            f"were mapped to the porcine transcriptomic "
            f"dataset, and "
            f"{int((~df['Mapped']).sum())} were unmapped. "
            "Genes are grouped according to their "
            "investigator-curated functional annotations. "
            "Transcriptomic enrichment should not be "
            "interpreted as direct evidence of RAGE "
            "receptor activation."
        ),
        FOOTNOTE_STYLE
    )
]

make_doc(
    "Supplementary_Table_S1_AGE_RAGE_Panel.pdf"
).build(s1_story)

# ================================================================
# 9. TABLE S2 — GENE-LEVEL DIFFERENTIAL EXPRESSION
# ================================================================

print("Creating Supplementary Table S2...")

s2_data = [
    make_header([
        "Functional Module",
        "Gene",
        "Evidence Tier",
        "RNA log₂FC",
        "Wald Statistic",
        "P Value",
        "FDR"
    ])
]

module_breaks = []

previous_module = None

for idx, row in df.iterrows():

    module = row["Module"]

    if module != previous_module:

        module_breaks.append(
            len(s2_data)
        )

        previous_module = module

    style = (
        CELL_BOLD_STYLE
        if row["Significant"]
        else CELL_STYLE
    )

    s2_data.append([
        paragraph(row["Module"], style),
        paragraph(row["Gene"], style),
        paragraph(row["Evidence_Tier"], style),
        paragraph(
            fmt_number(row["RNA_log2FC"]),
            style
        ),
        paragraph(
            fmt_number(row["Wald_Statistic"]),
            style
        ),
        paragraph(
            fmt_p(row["RNA_PValue"]),
            style
        ),
        paragraph(
            fmt_p(row["RNA_FDR"]),
            style
        )
    ])

s2_widths = [
    CONTENT_WIDTH * 0.28,
    CONTENT_WIDTH * 0.11,
    CONTENT_WIDTH * 0.16,
    CONTENT_WIDTH * 0.11,
    CONTENT_WIDTH * 0.13,
    CONTENT_WIDTH * 0.105,
    CONTENT_WIDTH * 0.105
]

s2_table = Table(
    s2_data,
    colWidths=s2_widths,
    repeatRows=1,
    hAlign="LEFT"
)

s2_table = style_table(
    s2_table,
    len(s2_data),
    7,
    module_breaks=module_breaks
)

s2_story = [
    Paragraph(
        "Supplementary Table S2. "
        "Differential Expression of Curated "
        "AGE–RAGE-Associated Genes",
        TITLE_STYLE
    ),
    Paragraph(
        "HOPE20h versus pooled clinical control",
        SUBTITLE_STYLE
    ),
    s2_table,
    Spacer(1, 22),
    Paragraph(
        (
            "Positive log₂ fold change indicates "
            "higher expression in HOPE20h. "
            "P values and false discovery rates "
            "(FDR) were obtained from DESeq2. "
            "Bold indicates FDR < 0.05. "
            "A dash indicates unavailable data. "
            "The clinical control group comprises "
            "pooled SCS4h and HOPE4h samples."
        ),
        FOOTNOTE_STYLE
    )
]

make_doc(
    "Supplementary_Table_S2_AGE_RAGE_DEGs.pdf"
).build(s2_story)

# ================================================================
# 10. TABLE S3 — MODULE SUMMARY
# ================================================================

print("Creating Supplementary Table S3...")

summary = (
    df.groupby("Module", sort=False)
    .agg(
        Curated_Genes=("Gene", "nunique"),
        Mapped_Genes=("Mapped", "sum"),
        Significant_Genes=("Significant", "sum"),
        Median_Log2FC=("RNA_log2FC", "median"),
        Median_Wald=("Wald_Statistic", "median")
    )
    .reset_index()
)

summary["Percent_Significant"] = (
    100
    * summary["Significant_Genes"]
    / summary["Mapped_Genes"].replace(0, np.nan)
)

s3_data = [
    make_header([
        "Functional Module",
        "Curated",
        "Mapped",
        "FDR < 0.05",
        "Significant (%)",
        "Median log₂FC",
        "Median Wald"
    ])
]

for _, row in summary.iterrows():

    s3_data.append([
        paragraph(row["Module"]),
        paragraph(int(row["Curated_Genes"])),
        paragraph(int(row["Mapped_Genes"])),
        paragraph(int(row["Significant_Genes"])),
        paragraph(
            fmt_number(
                row["Percent_Significant"],
                1
            )
        ),
        paragraph(
            fmt_number(row["Median_Log2FC"])
        ),
        paragraph(
            fmt_number(row["Median_Wald"])
        )
    ])

s3_widths = [
    CONTENT_WIDTH * 0.34,
    CONTENT_WIDTH * 0.09,
    CONTENT_WIDTH * 0.09,
    CONTENT_WIDTH * 0.11,
    CONTENT_WIDTH * 0.14,
    CONTENT_WIDTH * 0.12,
    CONTENT_WIDTH * 0.11
]

s3_table = Table(
    s3_data,
    colWidths=s3_widths,
    repeatRows=1,
    hAlign="LEFT"
)

s3_table = style_table(
    s3_table,
    len(s3_data),
    7
)

s3_story = [
    Paragraph(
        "Supplementary Table S3. "
        "AGE–RAGE Functional Module Summary",
        TITLE_STYLE
    ),
    Paragraph(
        "HOPE20h versus pooled clinical control",
        SUBTITLE_STYLE
    ),
    s3_table,
    Spacer(1, 30),
    Paragraph(
        (
            "Significant genes were defined by "
            "DESeq2 FDR < 0.05. Percentages were "
            "calculated using mapped genes as "
            "the denominator. Module summaries "
            "are descriptive and do not represent "
            "module-level GSEA significance."
        ),
        FOOTNOTE_STYLE
    )
]

make_doc(
    "Supplementary_Table_S3_AGE_RAGE_Module_Summary.pdf"
).build(s3_story)

# ================================================================
# 11. CONVERT ALL PDF TABLES TO PNG
# ================================================================

print("\nConverting PDFs to 600-dpi PNGs...")

pdf_files = sorted(
    OUT.glob("*.pdf")
)

for pdf_path in pdf_files:

    save_pdf_as_png(
        pdf_path.name
    )

# ================================================================
# 12. PACKAGE RESULTS
# ================================================================

zip_path = Path(
    "/content/AGE_RAGE_NEJM_Tables.zip"
)

with zipfile.ZipFile(
    zip_path,
    "w",
    zipfile.ZIP_DEFLATED
) as z:

    for path in sorted(OUT.iterdir()):

        if path.is_file():

            z.write(
                path,
                arcname=path.name
            )

# ================================================================
# 13. FINAL SUMMARY
# ================================================================

print("\n" + "=" * 75)
print("AGE–RAGE TABLE GENERATION COMPLETE")
print("=" * 75)

print("\nGenerated files:")

for path in sorted(OUT.iterdir()):

    print(" ", path.name)

print("\nZIP archive:")
print(zip_path)

print("\nDownloading results...")

files.download(str(zip_path))

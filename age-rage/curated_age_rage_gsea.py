# ================================================================
# HOPE20h vs POOLED CLINICAL CONTROL
# CURATED AGE–RAGE GENE PANEL
# PRERANKED GENE SET ENRICHMENT ANALYSIS
#
# Required uploads:
# 1. DESeq2_HOPE20h_vs_Clinical(1).csv
# 2. Porcine_Ensembl_to_Symbol_Mapping(2).csv
# 3. AGE_RAGE_Curated_Gene_Panel(1).csv
#
# This version uses the ACTUAL column names of your files.
#
# Positive NES = enrichment toward higher expression in HOPE20h
# Negative NES = enrichment toward higher expression in control
#
# Outputs:
# - Complete-panel GSEA
# - Functional-module GSEA
# - Leading-edge genes
# - Gene-level DESeq2 results
# - Evidence-tier annotations
# - Mapping coverage and duplicate-mapping audits
# - Publication-quality PDF, SVG, PNG figures
# - Formatted Excel workbook
# - Downloadable ZIP archive
# ================================================================

!pip -q install gseapy openpyxl scipy matplotlib seaborn

import re
import zipfile
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import gseapy as gp

from google.colab import files
from openpyxl import load_workbook
from openpyxl.styles import Font, PatternFill, Alignment
from openpyxl.utils import get_column_letter

warnings.filterwarnings("ignore", category=FutureWarning)

# ================================================================
# 1. SETTINGS
# ================================================================

OUT = Path("/content/HOPE_AGE_RAGE_Curated_GSEA")
OUT.mkdir(parents=True, exist_ok=True)

SEED = 42
PERMUTATIONS = 10000

# Minimum of 5 mapped genes for module-level GSEA.
# Smaller modules are retained in descriptive gene-level tables.
MIN_SIZE = 5
MAX_SIZE = 500

FDR_THRESHOLD = 0.05
DPI = 600

NAVY = "#17324D"
RED = "#B84A48"
BLUE = "#4477AA"
GRAY = "#777777"
PALE = "#F1F5F9"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 13,
    "axes.labelsize": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.dpi": DPI
})

def save_figure(fig, filename):
    for ext in ["pdf", "svg", "png"]:
        fig.savefig(
            OUT / f"{filename}.{ext}",
            dpi=DPI,
            bbox_inches="tight",
            facecolor="white"
        )
    plt.show()
    plt.close(fig)

def clean_symbol(series):
    return (
        series.astype("string")
        .str.strip()
        .str.upper()
        .replace({
            "": pd.NA,
            "NAN": pd.NA,
            "NONE": pd.NA,
            "NA": pd.NA
        })
    )

def clean_ensembl(series):
    return (
        series.astype("string")
        .str.strip()
        .str.replace(r"\.\d+$", "", regex=True)
    )

print("=" * 75)
print("CURATED AGE–RAGE GSEA")
print("HOPE20h vs Pooled Clinical Control")
print("=" * 75)

# ================================================================
# 2. UPLOAD THREE FILES
# ================================================================

print("\nUpload all THREE CSV files together:")
print("1. DESeq2 results")
print("2. Porcine Ensembl-to-symbol mapping")
print("3. AGE–RAGE curated gene panel")

uploaded = files.upload()

csv_files = [
    name for name in uploaded
    if name.lower().endswith(".csv")
]

if len(csv_files) < 3:
    raise RuntimeError(
        "Three CSV files are required."
    )

dataframes = {}

for filename in csv_files:
    try:
        df = pd.read_csv(filename)
    except UnicodeDecodeError:
        df = pd.read_csv(
            filename,
            encoding="latin1"
        )

    dataframes[filename] = df

    print(
        f"\n{filename}: {df.shape[0]:,} rows"
    )
    print("Columns:", list(df.columns))

# ================================================================
# 3. IDENTIFY FILES BY ACTUAL COLUMN STRUCTURE
# ================================================================

DESEQ = None
MAPPING = None
PANEL = None

for filename, df in dataframes.items():

    cols = {
        str(c).strip().lower()
        for c in df.columns
    }

    if {
        "gene_id",
        "stat",
        "log2foldchange"
    }.issubset(cols):

        DESEQ = df.copy()
        print("\nDESeq2 identified:", filename)

    elif {
        "ensembl_id",
        "gene"
    }.issubset(cols):

        MAPPING = df.copy()
        print("Mapping identified:", filename)

    elif {
        "gene_symbol_human",
        "module"
    }.issubset(cols):

        PANEL = df.copy()
        print("AGE–RAGE panel identified:", filename)

if DESEQ is None:
    raise RuntimeError(
        "DESeq2 file not identified. "
        "Expected gene_id, stat, log2FoldChange."
    )

if MAPPING is None:
    raise RuntimeError(
        "Mapping file not identified. "
        "Expected Ensembl_ID and Gene."
    )

if PANEL is None:
    raise RuntimeError(
        "AGE–RAGE panel not identified. "
        "Expected gene_symbol_human and module."
    )

# ================================================================
# 4. STANDARDIZE DESEQ2
# ================================================================

rna = DESEQ.copy()

rna = rna.rename(columns={
    "gene_id": "Ensembl_ID",
    "log2FoldChange": "RNA_log2FC",
    "stat": "Wald_Statistic",
    "pvalue": "RNA_PValue",
    "padj": "RNA_FDR"
})

rna["Ensembl_ID"] = clean_ensembl(
    rna["Ensembl_ID"]
)

for col in [
    "Wald_Statistic",
    "RNA_log2FC",
    "RNA_PValue",
    "RNA_FDR",
    "baseMean"
]:
    if col in rna.columns:
        rna[col] = pd.to_numeric(
            rna[col],
            errors="coerce"
        )

rna = rna.dropna(
    subset=["Ensembl_ID", "Wald_Statistic"]
)

rna = rna[
    np.isfinite(rna["Wald_Statistic"])
].copy()

print(
    "\nValid DESeq2 genes:",
    len(rna)
)

# ================================================================
# 5. STANDARDIZE PORCINE MAPPING
# ================================================================

mapping = MAPPING[
    ["Ensembl_ID", "Gene"]
].copy()

mapping["Ensembl_ID"] = clean_ensembl(
    mapping["Ensembl_ID"]
)

mapping["Gene"] = clean_symbol(
    mapping["Gene"]
)

mapping = mapping.dropna(
    subset=["Ensembl_ID", "Gene"]
)

mapping = mapping.drop_duplicates()

# Identify Ensembl IDs associated with multiple symbols.
id_symbol_counts = (
    mapping.groupby("Ensembl_ID")["Gene"]
    .nunique()
)

ambiguous_ids = set(
    id_symbol_counts[
        id_symbol_counts > 1
    ].index
)

ambiguous_mapping = mapping[
    mapping["Ensembl_ID"].isin(ambiguous_ids)
].copy()

ambiguous_mapping.to_csv(
    OUT / "Ambiguous_Ensembl_Mappings.csv",
    index=False
)

# Exclude ambiguous Ensembl-to-symbol assignments.
mapping = mapping[
    ~mapping["Ensembl_ID"].isin(ambiguous_ids)
].copy()

mapping = mapping.drop_duplicates(
    subset=["Ensembl_ID"]
)

print(
    "Unique Ensembl mappings:",
    len(mapping)
)

print(
    "Ambiguous Ensembl IDs excluded:",
    len(ambiguous_ids)
)

# ================================================================
# 6. MERGE RNA AND MAPPING
# ================================================================

rna = rna.merge(
    mapping,
    on="Ensembl_ID",
    how="left",
    validate="many_to_one"
)

mapped = rna["Gene"].notna().sum()

print(
    f"\nMapped RNA genes: "
    f"{mapped:,}/{len(rna):,} "
    f"({100*mapped/len(rna):.1f}%)"
)

# ================================================================
# 7. RESOLVE MULTIPLE ENSEMBL IDS PER SYMBOL
# ================================================================

# Important:
# Do NOT choose the transcript with the largest absolute
# Wald statistic, as that can inflate enrichment.
#
# Instead, choose the row with the highest baseMean.
# Ties are resolved by Ensembl ID.

ranked = rna.dropna(
    subset=["Gene", "Wald_Statistic"]
).copy()

if "baseMean" not in ranked.columns:
    ranked["baseMean"] = 0

ranked["baseMean"] = (
    ranked["baseMean"]
    .fillna(-1)
)

symbol_counts = (
    ranked.groupby("Gene")["Ensembl_ID"]
    .nunique()
)

duplicate_symbols = set(
    symbol_counts[symbol_counts > 1].index
)

duplicate_audit = ranked[
    ranked["Gene"].isin(duplicate_symbols)
].copy()

duplicate_audit.to_csv(
    OUT / "Duplicate_Symbol_Mapping_Audit.csv",
    index=False
)

ranked = ranked.sort_values(
    ["baseMean", "Ensembl_ID"],
    ascending=[False, True]
)

ranked = ranked.drop_duplicates(
    subset=["Gene"],
    keep="first"
)

ranked = ranked.sort_values(
    "Wald_Statistic",
    ascending=False
)

rank = (
    ranked.set_index("Gene")["Wald_Statistic"]
    .astype(float)
)

rank = rank[
    np.isfinite(rank)
]

rank = rank.sort_values(
    ascending=False
)

print(
    "\nUnique ranked gene symbols:",
    len(rank)
)

if len(rank) < 1000:
    raise RuntimeError(
        "Insufficient mapped genes. "
        "Inspect the mapping audit."
    )

ranked.to_csv(
    OUT / "Ranked_Transcriptome.csv",
    index=False
)

# ================================================================
# 8. STANDARDIZE THE ACTUAL CURATED PANEL
# ================================================================

panel = PANEL.copy()

panel = panel.rename(columns={
    "gene_symbol_human": "Gene",
    "module": "Module",
    "evidence_tier": "Evidence_Tier",
    "interpretation_note": "Interpretation_Note",
    "source_basis": "Source_Basis"
})

panel["Gene"] = clean_symbol(
    panel["Gene"]
)

panel["Module"] = (
    panel["Module"]
    .astype("string")
    .str.strip()
)

panel = panel.dropna(
    subset=["Gene", "Module"]
)

panel = panel.drop_duplicates(
    subset=["Gene", "Module"]
)

all_genes = sorted(
    panel["Gene"].unique()
)

print("\nCurated genes:", len(all_genes))
print("Modules:", panel["Module"].nunique())

print("\nFunctional modules:")

for module, sub in panel.groupby("Module"):
    print(
        f"{module}: {sub['Gene'].nunique()} genes"
    )

# ================================================================
# 9. CONSTRUCT GENE SETS
# ================================================================

gene_sets = {
    "AGE_RAGE_COMPLETE_PANEL": all_genes
}

for module, sub in panel.groupby("Module"):

    gene_sets[
        f"MODULE | {module}"
    ] = sorted(
        sub["Gene"].unique()
    )

# ================================================================
# 10. MAPPING COVERAGE
# ================================================================

rank_symbols = set(rank.index)

coverage_rows = []
valid_sets = {}

for name, genes in gene_sets.items():

    genes = set(genes)

    found = sorted(
        genes.intersection(rank_symbols)
    )

    missing = sorted(
        genes.difference(rank_symbols)
    )

    eligible = (
        MIN_SIZE <= len(found) <= MAX_SIZE
    )

    coverage_rows.append({
        "Gene_Set": name,
        "Curated_Genes": len(genes),
        "Mapped_Genes": len(found),
        "Coverage_Percent": (
            100 * len(found) / len(genes)
            if genes else np.nan
        ),
        "Eligible_for_GSEA": eligible,
        "Mapped_Gene_List": "; ".join(found),
        "Missing_Gene_List": "; ".join(missing)
    })

    if eligible:
        valid_sets[name] = found

coverage = pd.DataFrame(
    coverage_rows
)

coverage.to_csv(
    OUT / "AGE_RAGE_Gene_Set_Coverage.csv",
    index=False
)

print("\n" + "=" * 75)
print("GENE SET COVERAGE")
print("=" * 75)

print(
    coverage[
        [
            "Gene_Set",
            "Curated_Genes",
            "Mapped_Genes",
            "Coverage_Percent",
            "Eligible_for_GSEA"
        ]
    ].to_string(index=False)
)

if "AGE_RAGE_COMPLETE_PANEL" not in valid_sets:
    raise RuntimeError(
        "Complete panel has fewer than "
        f"{MIN_SIZE} mapped genes."
    )

print(
    "\nEligible gene sets:",
    len(valid_sets)
)

# ================================================================
# 11. PRERANKED GSEA
# ================================================================

print("\n" + "=" * 75)
print("RUNNING PRERANKED GSEA")
print("=" * 75)

print("Ranked genes:", len(rank))
print("Permutations:", PERMUTATIONS)
print("Eligible sets:", len(valid_sets))

gsea = gp.prerank(
    rnk=rank,
    gene_sets=valid_sets,
    permutation_num=PERMUTATIONS,
    min_size=MIN_SIZE,
    max_size=MAX_SIZE,
    weight=1.0,
    ascending=False,
    seed=SEED,
    threads=4,
    outdir=None,
    verbose=False
)

results = gsea.res2d.copy()

results = results.rename(columns={
    "Term": "Gene_Set",
    "NOM p-val": "Nominal_P",
    "FDR q-val": "FDR",
    "FWER p-val": "FWER",
    "Lead_genes": "Leading_Edge_Genes",
    "Tag %": "Tag_Percent",
    "Gene %": "Gene_Percent"
})

for col in [
    "ES",
    "NES",
    "Nominal_P",
    "FDR",
    "FWER"
]:
    if col in results.columns:
        results[col] = pd.to_numeric(
            results[col],
            errors="coerce"
        )

results["Direction"] = np.where(
    results["NES"] > 0,
    "Enriched in HOPE20h",
    "Enriched in Clinical Control"
)

results["Significant_FDR05"] = (
    results["FDR"] < FDR_THRESHOLD
)

results = results.merge(
    coverage[
        [
            "Gene_Set",
            "Curated_Genes",
            "Mapped_Genes",
            "Coverage_Percent"
        ]
    ],
    on="Gene_Set",
    how="left"
)

results = results.sort_values(
    ["FDR", "Nominal_P"]
)

results.to_csv(
    OUT / "AGE_RAGE_Curated_GSEA_All.csv",
    index=False
)

results[
    results["Significant_FDR05"]
].to_csv(
    OUT / "AGE_RAGE_Curated_GSEA_Significant.csv",
    index=False
)

print("\nGSEA RESULTS")

print(
    results[
        [
            "Gene_Set",
            "NES",
            "Nominal_P",
            "FDR",
            "Mapped_Genes",
            "Direction"
        ]
    ].to_string(index=False)
)

# ================================================================
# 12. LEADING-EDGE GENES
# ================================================================

leading_rows = []

for _, row in results.iterrows():

    raw = row.get(
        "Leading_Edge_Genes",
        ""
    )

    if pd.isna(raw):
        continue

    genes = [
        g.strip().upper()
        for g in str(raw).split(";")
        if g.strip()
    ]

    for gene in genes:

        leading_rows.append({
            "Gene_Set": row["Gene_Set"],
            "Gene": gene,
            "NES": row["NES"],
            "FDR": row["FDR"],
            "Direction": row["Direction"]
        })

leading_edge = pd.DataFrame(
    leading_rows,
    columns=[
        "Gene_Set",
        "Gene",
        "NES",
        "FDR",
        "Direction"
    ]
)

leading_edge.to_csv(
    OUT / "AGE_RAGE_Leading_Edge_Genes.csv",
    index=False
)

# ================================================================
# 13. GENE-LEVEL DESEQ2 TABLE
# ================================================================

rna_columns = [
    "Gene",
    "Ensembl_ID",
    "Wald_Statistic",
    "RNA_log2FC",
    "RNA_PValue",
    "RNA_FDR"
]

gene_level = panel.merge(
    ranked[rna_columns],
    on="Gene",
    how="left",
    validate="many_to_one"
)

gene_level["Mapped"] = (
    gene_level["Wald_Statistic"].notna()
)

gene_level["RNA_FDR05"] = (
    gene_level["RNA_FDR"] < 0.05
)

complete_leading = set(
    leading_edge.loc[
        leading_edge["Gene_Set"]
        == "AGE_RAGE_COMPLETE_PANEL",
        "Gene"
    ]
)

gene_level["Complete_Panel_Leading_Edge"] = (
    gene_level["Gene"].isin(complete_leading)
)

gene_level["Expression_Direction"] = np.select(
    [
        gene_level["RNA_log2FC"] > 0,
        gene_level["RNA_log2FC"] < 0
    ],
    [
        "Higher in HOPE20h",
        "Higher in Clinical Control"
    ],
    default="Unavailable"
)

gene_level = gene_level.sort_values(
    ["Module", "Wald_Statistic"],
    ascending=[True, False]
)

gene_level.to_csv(
    OUT / "AGE_RAGE_Gene_Level_DESeq2.csv",
    index=False
)

# ================================================================
# 14. MODULE SUMMARY
# ================================================================

module_summary = (
    gene_level.groupby("Module")
    .agg(
        Curated_Genes=("Gene", "nunique"),
        Mapped_Genes=("Mapped", "sum"),
        Median_Wald=("Wald_Statistic", "median"),
        Median_Log2FC=("RNA_log2FC", "median"),
        Significant_RNA_Genes=("RNA_FDR05", "sum"),
        Complete_Panel_Leading_Edge_Genes=(
            "Complete_Panel_Leading_Edge",
            "sum"
        )
    )
    .reset_index()
)

module_summary.to_csv(
    OUT / "AGE_RAGE_Module_Summary.csv",
    index=False
)

# ================================================================
# 15. FIGURE 1 — COMPLETE-PANEL GSEA CURVE
# ================================================================

print("\nGenerating Figure 1...")

complete_name = "AGE_RAGE_COMPLETE_PANEL"

try:
    from gseapy.plot import gseaplot

    term_result = gsea.results[complete_name]

    gseaplot(
        rank_metric=rank,
        term=complete_name,
        **term_result
    )

    fig = plt.gcf()

    fig.suptitle(
        "Curated AGE–RAGE Panel\n"
        "HOPE20h vs Pooled Clinical Control",
        fontsize=14,
        fontweight="bold",
        y=1.02
    )

    save_figure(
        fig,
        "Figure1_AGE_RAGE_GSEA_Curve"
    )

except Exception as e:
    print(
        "Figure 1 plotting issue:",
        repr(e)
    )

# ================================================================
# 16. FIGURE 2 — MODULE ENRICHMENT
# ================================================================

print("\nGenerating Figure 2...")

plot_df = results[
    results["Gene_Set"] != complete_name
].copy()

plot_df["Label"] = (
    plot_df["Gene_Set"]
    .str.replace(
        "MODULE | ",
        "",
        regex=False
    )
)

plot_df = plot_df.sort_values("NES")

if len(plot_df):

    fig, ax = plt.subplots(
        figsize=(
            11,
            max(5, 0.65 * len(plot_df))
        )
    )

    colors = [
        RED if x > 0 else BLUE
        for x in plot_df["NES"]
    ]

    bars = ax.barh(
        plot_df["Label"],
        plot_df["NES"],
        color=colors
    )

    ax.axvline(
        0,
        color="black",
        linewidth=0.8
    )

    for bar, (_, row) in zip(
        bars,
        plot_df.iterrows()
    ):

        x = row["NES"]

        label = (
            f"FDR={row['FDR']:.3g}"
        )

        ax.annotate(
            label,
            (x, bar.get_y() + bar.get_height()/2),
            xytext=(
                5 if x >= 0 else -5,
                0
            ),
            textcoords="offset points",
            ha="left" if x >= 0 else "right",
            va="center",
            fontsize=8
        )

    ax.margins(x=0.25)

    ax.set_xlabel(
        "Normalized Enrichment Score"
    )

    ax.set_title(
        "AGE–RAGE Functional Module Enrichment",
        fontweight="bold"
    )

    fig.tight_layout()

    save_figure(
        fig,
        "Figure2_AGE_RAGE_Module_NES"
    )

# ================================================================
# 17. FIGURE 3 — GENE-LEVEL LOG2FC
# ================================================================

print("\nGenerating Figure 3...")

plot_genes = gene_level.dropna(
    subset=["RNA_log2FC"]
).copy()

plot_genes = plot_genes.sort_values(
    ["Module", "RNA_log2FC"]
)

if len(plot_genes):

    fig, ax = plt.subplots(
        figsize=(
            12,
            max(10, 0.26 * len(plot_genes))
        )
    )

    y = np.arange(len(plot_genes))

    colors = [
        RED if x > 0 else BLUE
        for x in plot_genes["RNA_log2FC"]
    ]

    ax.barh(
        y,
        plot_genes["RNA_log2FC"],
        color=colors
    )

    labels = [
        f"{gene} *" if sig else gene
        for gene, sig in zip(
            plot_genes["Gene"],
            plot_genes["RNA_FDR05"]
        )
    ]

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8)

    ax.axvline(
        0,
        color="black",
        linewidth=0.8
    )

    ax.invert_yaxis()

    ax.set_xlabel(
        "DESeq2 log2 Fold Change"
    )

    ax.set_title(
        "Curated AGE–RAGE Genes\n"
        "* RNA FDR < 0.05",
        fontweight="bold"
    )

    fig.tight_layout()

    save_figure(
        fig,
        "Figure3_AGE_RAGE_Gene_Log2FC"
    )

# ================================================================
# 18. FIGURE 4 — WALD STATISTIC HEATMAP
# ================================================================

print("\nGenerating Figure 4...")

heat = (
    gene_level
    .dropna(subset=["Wald_Statistic"])
    .drop_duplicates(subset=["Gene"])
    .set_index("Gene")[["Wald_Statistic"]]
)

if len(heat):

    fig, ax = plt.subplots(
        figsize=(
            5,
            max(9, 0.25 * len(heat))
        )
    )

    sns.heatmap(
        heat,
        cmap="RdBu_r",
        center=0,
        linewidths=0.3,
        linecolor="white",
        cbar_kws={
            "label": "DESeq2 Wald Statistic"
        },
        ax=ax
    )

    ax.set_title(
        "AGE–RAGE Gene-Level Wald Statistics",
        fontweight="bold"
    )

    ax.set_xlabel("")
    ax.set_ylabel("")

    fig.tight_layout()

    save_figure(
        fig,
        "Figure4_AGE_RAGE_Wald_Heatmap"
    )

# ================================================================
# 19. FIGURE 5 — CURATED GENE VOLCANO
# ================================================================

print("\nGenerating Figure 5...")

volcano = gene_level.dropna(
    subset=[
        "RNA_log2FC",
        "RNA_FDR"
    ]
).copy()

if len(volcano):

    volcano["minus_log10_FDR"] = (
        -np.log10(
            volcano["RNA_FDR"].clip(
                lower=1e-300
            )
        )
    )

    sig = volcano["RNA_FDR"] < 0.05

    fig, ax = plt.subplots(
        figsize=(10, 7)
    )

    ax.scatter(
        volcano.loc[~sig, "RNA_log2FC"],
        volcano.loc[~sig, "minus_log10_FDR"],
        color=GRAY,
        s=40,
        alpha=0.7,
        label="FDR ≥ 0.05"
    )

    ax.scatter(
        volcano.loc[sig, "RNA_log2FC"],
        volcano.loc[sig, "minus_log10_FDR"],
        color=RED,
        s=60,
        alpha=0.9,
        label="FDR < 0.05"
    )

    ax.axhline(
        -np.log10(0.05),
        color="black",
        linestyle="--",
        linewidth=0.8
    )

    ax.axvline(
        0,
        color="black",
        linewidth=0.8
    )

    for _, row in volcano[sig].iterrows():

        ax.annotate(
            row["Gene"],
            (
                row["RNA_log2FC"],
                row["minus_log10_FDR"]
            ),
            xytext=(4, 4),
            textcoords="offset points",
            fontsize=8
        )

    ax.set_xlabel(
        "log2 Fold Change (HOPE20h / Control)"
    )

    ax.set_ylabel(
        "−log10 RNA FDR"
    )

    ax.set_title(
        "Curated AGE–RAGE Gene Panel",
        fontweight="bold"
    )

    ax.legend(frameon=False)

    fig.tight_layout()

    save_figure(
        fig,
        "Figure5_AGE_RAGE_Volcano"
    )

# ================================================================
# 20. MAPPING AUDIT
# ================================================================

mapping_audit = rna[
    [
        "Ensembl_ID",
        "Gene",
        "Wald_Statistic",
        "RNA_log2FC",
        "RNA_PValue",
        "RNA_FDR"
    ]
].copy()

mapping_audit["Mapped"] = (
    mapping_audit["Gene"].notna()
)

mapping_audit["Retained_In_Ranking"] = (
    mapping_audit["Ensembl_ID"].isin(
        ranked["Ensembl_ID"]
    )
)

mapping_audit.to_csv(
    OUT / "DESeq2_Mapping_Audit.csv",
    index=False
)

# ================================================================
# 21. FORMATTED EXCEL WORKBOOK
# ================================================================

print("\nCreating Excel workbook...")

excel_path = (
    OUT / "AGE_RAGE_Curated_GSEA_NEJM.xlsx"
)

sheets = {
    "GSEA Results": results,
    "Gene Level": gene_level,
    "Leading Edge": leading_edge,
    "Module Summary": module_summary,
    "Coverage": coverage,
    "Mapping Audit": mapping_audit,
    "Curated Panel": panel
}

with pd.ExcelWriter(
    excel_path,
    engine="openpyxl"
) as writer:

    for name, df in sheets.items():

        df.to_excel(
            writer,
            sheet_name=name,
            index=False
        )

wb = load_workbook(excel_path)

header_fill = PatternFill(
    "solid",
    fgColor="17324D"
)

alternate_fill = PatternFill(
    "solid",
    fgColor="F1F5F9"
)

for ws in wb.worksheets:

    ws.freeze_panes = "A2"
    ws.auto_filter.ref = ws.dimensions

    for cell in ws[1]:

        cell.fill = header_fill

        cell.font = Font(
            color="FFFFFF",
            bold=True
        )

        cell.alignment = Alignment(
            horizontal="center",
            vertical="center"
        )

    for row in ws.iter_rows(min_row=2):

        for cell in row:

            if cell.row % 2 == 0:
                cell.fill = alternate_fill

            if isinstance(cell.value, float):
                cell.number_format = "0.0000"

    for column in ws.columns:

        letter = get_column_letter(
            column[0].column
        )

        max_len = max(
            len(str(cell.value))
            if cell.value is not None
            else 0
            for cell in column
        )

        ws.column_dimensions[
            letter
        ].width = min(
            max(max_len + 2, 12),
            55
        )

wb.save(excel_path)

# ================================================================
# 22. ANALYSIS METADATA
# ================================================================

metadata = pd.DataFrame([
    {
        "Parameter": "Comparison",
        "Value": "HOPE20h vs pooled SCS4h + HOPE4h"
    },
    {
        "Parameter": "Method",
        "Value": "Preranked GSEA"
    },
    {
        "Parameter": "Ranking",
        "Value": "DESeq2 Wald statistic"
    },
    {
        "Parameter": "Permutations",
        "Value": PERMUTATIONS
    },
    {
        "Parameter": "Minimum mapped genes",
        "Value": MIN_SIZE
    },
    {
        "Parameter": "Ranked genes",
        "Value": len(rank)
    },
    {
        "Parameter": "Curated genes",
        "Value": len(all_genes)
    },
    {
        "Parameter": "Eligible gene sets",
        "Value": len(valid_sets)
    },
    {
        "Parameter": "Multiple testing",
        "Value": "GSEA FDR across eligible curated sets"
    },
    {
        "Parameter": "Gene mapping",
        "Value": (
            "Porcine Ensembl to supplied gene symbols; "
            "ambiguous IDs excluded; duplicate symbols "
            "resolved by highest baseMean"
        )
    },
    {
        "Parameter": "Interpretation",
        "Value": (
            "Transcriptomic enrichment does not establish "
            "RAGE receptor activation"
        )
    }
])

metadata.to_csv(
    OUT / "Analysis_Metadata.csv",
    index=False
)

# ================================================================
# 23. ZIP AND DOWNLOAD
# ================================================================

zip_path = Path(
    "/content/HOPE_AGE_RAGE_Curated_GSEA_Results.zip"
)

with zipfile.ZipFile(
    zip_path,
    "w",
    zipfile.ZIP_DEFLATED
) as z:

    for path in OUT.rglob("*"):

        if path.is_file():

            z.write(
                path,
                arcname=path.relative_to(OUT)
            )

# ================================================================
# 24. FINAL SUMMARY
# ================================================================

print("\n" + "=" * 75)
print("ANALYSIS COMPLETE")
print("=" * 75)

complete = results[
    results["Gene_Set"]
    == "AGE_RAGE_COMPLETE_PANEL"
]

if len(complete):

    row = complete.iloc[0]

    print("\nCOMPLETE AGE–RAGE PANEL")
    print("------------------------")

    print(
        f"NES: {row['NES']:.3f}"
    )

    print(
        f"Nominal P: {row['Nominal_P']:.5g}"
    )

    print(
        f"FDR: {row['FDR']:.5g}"
    )

    print(
        f"Mapped genes: {row['Mapped_Genes']}"
    )

    print(
        f"Direction: {row['Direction']}"
    )

print("\nResults saved to:")
print(OUT)

print("\nZIP archive:")
print(zip_path)

files.download(str(zip_path))

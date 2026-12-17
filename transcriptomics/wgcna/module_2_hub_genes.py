# ============================================================
# WGCNA MODULE HUB GENE ANALYSIS
# Google Colab | Upload-driven | No hardcoded gene results
#
# Outputs:
# 1. Annotated module membership table
# 2. Ranked candidate hub gene table
# 3. Top hub gene bar plot
# 4. kME vs membership significance plot
# 5. Module-trait association summary, if available
# 6. Excel workbook + PDF/PNG figures + ZIP
#
# Gene annotation:
# MyGene.info, using Sus scrofa Ensembl gene IDs
#
# No gene names or statistical values are assumed.
# ============================================================

%pip install -q pandas numpy openpyxl matplotlib seaborn mygene requests adjustText

import io
import re
import zipfile
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import mygene

from adjustText import adjust_text
from google.colab import files
from IPython.display import display

warnings.filterwarnings("ignore", category=FutureWarning)

# ============================================================
# 1. USER PARAMETERS
# ============================================================

# Module 2 is the requested module.
# The code discovers its representation in the workbook.
TARGET_MODULE_NUMBER = 2

# Number of candidate hubs displayed.
# Set to None to display all module genes.
TOP_N = 20

# Significance threshold for module membership.
ALPHA = 0.05

# Figure resolution.
DPI = 600

OUTPUT_DIR = Path("/content/WGCNA_Module_Hubs")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.facecolor": "white",
    "savefig.facecolor": "white"
})

sns.set_style("white")

# ============================================================
# 2. UPLOAD WORKBOOK
# ============================================================

print("Upload your WGCNA results workbook.")

uploaded = files.upload()

if not uploaded:
    raise RuntimeError("No workbook uploaded.")

filename = next(iter(uploaded))
file_bytes = uploaded[filename]

excel = pd.ExcelFile(io.BytesIO(file_bytes))

print("\nWorksheets discovered:")
for sheet in excel.sheet_names:
    print(" -", sheet)

sheets = {
    name: pd.read_excel(
        io.BytesIO(file_bytes),
        sheet_name=name
    )
    for name in excel.sheet_names
}

# ============================================================
# 3. COLUMN DISCOVERY
# ============================================================

def normalize_name(value):
    return re.sub(
        r"[^a-z0-9]",
        "",
        str(value).lower()
    )


def find_column(df, aliases, required=True):

    normalized = {
        normalize_name(col): col
        for col in df.columns
    }

    # Exact normalized matches first.
    for alias in aliases:
        key = normalize_name(alias)
        if key in normalized:
            return normalized[key]

    if required:
        raise ValueError(
            f"Could not identify column from {aliases}. "
            f"Available columns: {list(df.columns)}"
        )

    return None


def find_membership_sheet(sheets):

    candidates = []

    for sheet_name, df in sheets.items():

        names = {
            normalize_name(c)
            for c in df.columns
        }

        has_gene = bool(
            names.intersection({
                "geneid",
                "ensemblgeneid",
                "ensemblid"
            })
        )

        has_module = "module" in names

        has_kme = bool(
            names.intersection({
                "kme",
                "modulemembership",
                "signedkme"
            })
        )

        if has_gene and has_module and has_kme:
            candidates.append(
                (sheet_name, len(df))
            )

    if not candidates:
        raise RuntimeError(
            "No gene-level WGCNA module-membership "
            "worksheet could be identified."
        )

    # Prefer the most complete gene-level table.
    candidates.sort(
        key=lambda x: x[1],
        reverse=True
    )

    return candidates[0][0]


membership_sheet = find_membership_sheet(sheets)

print("\nSelected membership sheet:", membership_sheet)

df = sheets[membership_sheet].copy()

gene_col = find_column(
    df,
    ["Gene_ID", "Ensembl_Gene_ID", "Ensembl_ID"]
)

module_col = find_column(
    df,
    ["Module"]
)

kme_col = find_column(
    df,
    ["kME", "Module_Membership", "Signed_kME"]
)

p_col = find_column(
    df,
    ["P_Value", "PValue", "p_value"],
    required=False
)

rank_col = find_column(
    df,
    ["Rank_Within_Module", "Rank"],
    required=False
)

print("\nDetected columns:")
print("Gene ID:", gene_col)
print("Module:", module_col)
print("kME:", kme_col)
print("P-value:", p_col)
print("Rank:", rank_col)

# ============================================================
# 4. EXTRACT MODULE 2
# ============================================================

def parse_module_number(value):

    if pd.isna(value):
        return None

    text = str(value).strip()

    match = re.fullmatch(
        r"(?:module[\s_-]*)?(\d+)(?:\.0+)?",
        text,
        flags=re.IGNORECASE
    )

    if match:
        return int(match.group(1))

    return None


df["_Module_Number"] = (
    df[module_col].map(parse_module_number)
)

available_modules = sorted(
    df["_Module_Number"].dropna().unique()
)

print("\nModules discovered:", available_modules)

if TARGET_MODULE_NUMBER not in available_modules:
    raise ValueError(
        f"Module {TARGET_MODULE_NUMBER} not found."
    )

module_df = df[
    df["_Module_Number"] == TARGET_MODULE_NUMBER
].copy()

module_df = module_df.rename(
    columns={
        gene_col: "Gene_ID",
        kme_col: "kME"
    }
)

module_df["Gene_ID"] = (
    module_df["Gene_ID"]
    .astype(str)
    .str.strip()
    .str.replace(r"\.\d+$", "", regex=True)
)

module_df["kME"] = pd.to_numeric(
    module_df["kME"],
    errors="coerce"
)

if p_col:
    module_df["Membership_P"] = pd.to_numeric(
        module_df[p_col],
        errors="coerce"
    )
else:
    module_df["Membership_P"] = np.nan

module_df = module_df.dropna(
    subset=["Gene_ID", "kME"]
)

module_df = module_df[
    module_df["Gene_ID"].str.match(
        r"^ENSSSCG\d+$"
    )
]

module_df["Absolute_kME"] = (
    module_df["kME"].abs()
)

module_df = (
    module_df
    .sort_values(
        "Absolute_kME",
        ascending=False
    )
    .drop_duplicates("Gene_ID")
    .reset_index(drop=True)
)

module_df["Hub_Rank"] = (
    np.arange(len(module_df)) + 1
)

print(
    f"\nModule {TARGET_MODULE_NUMBER} contains "
    f"{len(module_df)} genes with valid membership values."
)

if module_df.empty:
    raise RuntimeError(
        "No valid porcine Ensembl gene IDs "
        "were found in the selected module."
    )

# ============================================================
# 5. GENE ANNOTATION
# ============================================================

# Query actual porcine gene annotations.
# No manually assigned gene symbols.
#
# Annotation failures remain explicitly unmapped.

mg = mygene.MyGeneInfo()

gene_ids = module_df["Gene_ID"].tolist()

annotation_records = []

BATCH_SIZE = 200

print("\nAnnotating porcine Ensembl IDs...")

for start in range(0, len(gene_ids), BATCH_SIZE):

    batch = gene_ids[
        start:start + BATCH_SIZE
    ]

    print(
        f"Querying genes "
        f"{start+1}–{min(start+BATCH_SIZE, len(gene_ids))}"
    )

    try:
        response = mg.querymany(
            batch,
            scopes="ensembl.gene",
            fields="symbol,name,taxid,ensembl.gene",
            species="pig",
            as_dataframe=False,
            verbose=False
        )

        annotation_records.extend(response)

    except Exception as exc:

        print(
            "Annotation request failed:",
            str(exc)
        )

        annotation_records.extend([
            {
                "query": gene,
                "notfound": True
            }
            for gene in batch
        ])


def extract_annotation(record):

    return {
        "Gene_ID": str(record.get("query", "")),
        "Gene_Symbol": record.get("symbol"),
        "Gene_Name": record.get("name"),
        "TaxID": record.get("taxid"),
        "Annotation_Found": not record.get(
            "notfound", False
        )
    }


annotation = pd.DataFrame([
    extract_annotation(r)
    for r in annotation_records
])

# Retain only records that correspond
# to the porcine species (taxid 9823).
# Missing or ambiguous mappings are not invented.

annotation["TaxID"] = pd.to_numeric(
    annotation["TaxID"],
    errors="coerce"
)

annotation.loc[
    annotation["TaxID"] != 9823,
    ["Gene_Symbol", "Gene_Name"]
] = np.nan

# Remove ambiguous annotations.
annotation = annotation.drop_duplicates()

ambiguous = annotation[
    annotation.duplicated(
        "Gene_ID",
        keep=False
    )
]["Gene_ID"].unique()

annotation = annotation[
    ~annotation["Gene_ID"].isin(ambiguous)
]

module_df = module_df.merge(
    annotation[
        ["Gene_ID", "Gene_Symbol", "Gene_Name"]
    ],
    on="Gene_ID",
    how="left",
    validate="one_to_one"
)

module_df["Display_Label"] = (
    module_df["Gene_Symbol"]
    .fillna(module_df["Gene_ID"])
)

# Make labels unique when multiple genes
# share the same symbol.
duplicated_labels = module_df[
    "Display_Label"
].duplicated(keep=False)

module_df.loc[
    duplicated_labels,
    "Display_Label"
] = (
    module_df.loc[
        duplicated_labels,
        "Display_Label"
    ]
    + " ("
    + module_df.loc[
        duplicated_labels,
        "Gene_ID"
    ]
    + ")"
)

mapped = module_df[
    "Gene_Symbol"
].notna().sum()

print(
    f"\nAnnotated {mapped}/{len(module_df)} "
    "module genes."
)

module_df.to_csv(
    OUTPUT_DIR / "Module_All_Genes_Annotated.csv",
    index=False
)

# ============================================================
# 6. SELECT TOP CANDIDATE HUBS
# ============================================================

if TOP_N is None:
    top_hubs = module_df.copy()
else:
    top_hubs = module_df.head(TOP_N).copy()

top_hubs.to_csv(
    OUTPUT_DIR / "Top_Candidate_Hubs.csv",
    index=False
)

print("\nTop candidate hubs:")

display(
    top_hubs[
        [
            "Hub_Rank",
            "Gene_ID",
            "Gene_Symbol",
            "Gene_Name",
            "kME",
            "Membership_P"
        ]
    ]
)

# ============================================================
# 7. FIGURE 1 — RANKED HUB GENES
# ============================================================

plot_df = (
    top_hubs
    .sort_values("Absolute_kME")
    .copy()
)

fig_height = max(
    5,
    0.35 * len(plot_df) + 1.8
)

fig, ax = plt.subplots(
    figsize=(10, fig_height)
)

bar_colors = [
    "#B54B50" if value >= 0
    else "#477BA8"
    for value in plot_df["kME"]
]

ax.barh(
    plot_df["Display_Label"],
    plot_df["Absolute_kME"],
    color=bar_colors,
    height=0.72
)

ax.set_xlabel(
    "Absolute Module Membership (|kME|)"
)

ax.set_ylabel("")

ax.set_title(
    f"Module {TARGET_MODULE_NUMBER}: "
    f"Top {len(plot_df)} Candidate Hub Genes",
    loc="left",
    fontweight="bold",
    pad=15
)

ax.set_xlim(
    0,
    max(
        1.02,
        plot_df["Absolute_kME"].max() * 1.08
    )
)

for i, value in enumerate(
    plot_df["Absolute_kME"]
):
    ax.text(
        value + 0.008,
        i,
        f"{value:.3f}",
        va="center",
        fontsize=8
    )

sns.despine(
    ax=ax,
    left=True
)

ax.grid(
    axis="x",
    alpha=0.15
)

ax.set_axisbelow(True)

fig.tight_layout()

fig.savefig(
    OUTPUT_DIR / "Module_Top_Hubs.pdf",
    bbox_inches="tight"
)

fig.savefig(
    OUTPUT_DIR / "Module_Top_Hubs.png",
    dpi=DPI,
    bbox_inches="tight"
)

plt.show()

# ============================================================
# 8. FIGURE 2 — MODULE MEMBERSHIP VS SIGNIFICANCE
# ============================================================

if module_df["Membership_P"].notna().any():

    plot_all = module_df.dropna(
        subset=["Membership_P"]
    ).copy()

    plot_all["MinusLog10P"] = (
        -np.log10(
            plot_all["Membership_P"].clip(
                lower=1e-300
            )
        )
    )

    fig, ax = plt.subplots(
        figsize=(9, 7)
    )

    ax.scatter(
        plot_all["kME"],
        plot_all["MinusLog10P"],
        s=18,
        alpha=0.35,
        color="#888888",
        rasterized=True
    )

    top_plot = plot_all[
        plot_all["Gene_ID"].isin(
            top_hubs["Gene_ID"]
        )
    ]

    ax.scatter(
        top_plot["kME"],
        top_plot["MinusLog10P"],
        s=65,
        color="#B54B50",
        edgecolor="black",
        linewidth=0.4,
        zorder=3
    )

    labels = []

    for _, row in top_plot.iterrows():

        labels.append(
            ax.text(
                row["kME"],
                row["MinusLog10P"],
                row["Display_Label"],
                fontsize=8
            )
        )

    if labels:
        adjust_text(
            labels,
            ax=ax,
            arrowprops={
                "arrowstyle": "-",
                "color": "gray",
                "lw": 0.5
            }
        )

    ax.axhline(
        -np.log10(ALPHA),
        color="black",
        linestyle="--",
        linewidth=0.8,
        label=f"Nominal p = {ALPHA}"
    )

    ax.set_xlabel(
        "Signed Module Membership (kME)"
    )

    ax.set_ylabel(
        "-Log10 Module Membership P-value"
    )

    ax.set_title(
        f"Module {TARGET_MODULE_NUMBER}: "
        "Hub Membership and Statistical Evidence",
        loc="left",
        fontweight="bold"
    )

    ax.legend(frameon=False)

    sns.despine()
    fig.tight_layout()

    fig.savefig(
        OUTPUT_DIR / "Module_Membership_Significance.pdf",
        bbox_inches="tight"
    )

    fig.savefig(
        OUTPUT_DIR / "Module_Membership_Significance.png",
        dpi=DPI,
        bbox_inches="tight"
    )

    plt.show()

else:

    print(
        "No module-membership p-values found; "
        "significance plot skipped."
    )

# ============================================================
# 9. MODULE-TRAIT ASSOCIATION
# ============================================================

trait_tables = []

for sheet_name, sheet_df in sheets.items():

    normalized_columns = {
        normalize_name(c)
        for c in sheet_df.columns
    }

    if {
        "module",
        "trait",
        "correlation"
    }.issubset(normalized_columns):

        trait_tables.append(
            (sheet_name, sheet_df)
        )

if trait_tables:

    trait_sheet, traits = trait_tables[0]

    trait_module_col = find_column(
        traits,
        ["Module"]
    )

    traits = traits.copy()

    traits["_Module_Number"] = (
        traits[trait_module_col]
        .map(parse_module_number)
    )

    module_traits = traits[
        traits["_Module_Number"]
        == TARGET_MODULE_NUMBER
    ].drop(
        columns=["_Module_Number"]
    )

    module_traits.to_csv(
        OUTPUT_DIR / "Module_Trait_Associations.csv",
        index=False
    )

    print("\nModule-trait associations:")
    display(module_traits)

else:

    print(
        "\nNo module-trait association table found."
    )

# ============================================================
# 10. EXCEL EXPORT
# ============================================================

excel_output = (
    OUTPUT_DIR / "Module_Hub_Analysis.xlsx"
)

with pd.ExcelWriter(
    excel_output,
    engine="openpyxl"
) as writer:

    module_df.to_excel(
        writer,
        sheet_name="All_Module_Genes",
        index=False
    )

    top_hubs.to_excel(
        writer,
        sheet_name="Top_Hubs",
        index=False
    )

    annotation.to_excel(
        writer,
        sheet_name="Gene_Annotation",
        index=False
    )

    if trait_tables:

        module_traits.to_excel(
            writer,
            sheet_name="Module_Trait",
            index=False
        )

# ============================================================
# 11. ZIP ALL OUTPUTS
# ============================================================

zip_path = Path(
    "/content/WGCNA_Module_Hub_Results.zip"
)

with zipfile.ZipFile(
    zip_path,
    "w",
    zipfile.ZIP_DEFLATED
) as archive:

    for path in OUTPUT_DIR.rglob("*"):

        if path.is_file():

            archive.write(
                path,
                arcname=path.relative_to(
                    OUTPUT_DIR
                )
            )

print("\n" + "=" * 60)
print("WGCNA HUB ANALYSIS COMPLETE")
print("=" * 60)

print("Module:", TARGET_MODULE_NUMBER)
print("Module genes:", len(module_df))
print("Annotated genes:", mapped)
print("Top candidate hubs:", len(top_hubs))
print("Output:", zip_path)

files.download(str(zip_path))

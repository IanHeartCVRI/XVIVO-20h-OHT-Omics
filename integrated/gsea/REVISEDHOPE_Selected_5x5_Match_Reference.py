# Google Colab / local Python
# Recreates the supplied Top-25 GSEA dotplot styling, but with 5 selected
# transcriptomic pathways and 5 selected proteomic pathways.
# Inputs: RNA_All_GSEA_Results(1).csv and Prot_GSEA_All_Libraries(1).csv
import sys
import subprocess
import zipfile
from pathlib import Path

try:
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
except ImportError:
    subprocess.check_call([sys.executable, "-m", "pip", "install", "numpy", "pandas", "matplotlib"])
    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize

FDR_THRESHOLD = 0.05
COLOR_CAP = 5.0
COMPARISON = "Extended Preservation (HOPE 20h) vs. Clinical (SCS 4h + HOPE4h)"
OUT = Path("HOPE_Selected_5x5_Reference_Style")
OUT.mkdir(exist_ok=True)

# Exact identifiers in the supplied CSVs; the displayed labels preserve
# source pathway identifiers, matching the original Top-25 figure.
RNA_TERMS = [
    "MSigDB_Hallmark_2020::TNF-alpha Signaling via NF-kB",
    "MSigDB_Hallmark_2020::Inflammatory Response",
    "MSigDB_Hallmark_2020::Interferon Alpha Response",
    "GO_Biological_Process_2023::Fatty Acid Beta-Oxidation (GO:0006635)",
    "MSigDB_Hallmark_2020::Oxidative Phosphorylation",
]
PROTEIN_TERMS = [
    "Coagulation",
    "Complement Cascade R-HSA-166658",
    "Platelet Degranulation R-HSA-114608",
    "Mitochondrial Translation Elongation R-HSA-5389840",
    "Neutrophil Migration (GO:1990266)",
]

def find_input(partial_name):
    roots = [Path.cwd(), Path("/content"), Path("/mnt/data")]
    candidates = []
    for root in roots:
        if root.exists():
            candidates += [f for f in root.glob("*.csv") if partial_name.lower() in f.name.lower()]
    if not candidates:
        return None
    # Prefer the "(1)" source filenames, then otherwise use first match.
    return sorted(set(candidates), key=lambda f: ("(1)" not in f.name, str(f)))[0]

rna_file = find_input("RNA_All_GSEA_Results")
protein_file = find_input("Prot_GSEA_All_Libraries")
if rna_file is None or protein_file is None:
    try:
        from google.colab import files
        print("Upload BOTH original GSEA CSV files.")
        files.upload()
    except ImportError:
        pass
    rna_file = find_input("RNA_All_GSEA_Results")
    protein_file = find_input("Prot_GSEA_All_Libraries")
if rna_file is None or protein_file is None:
    raise FileNotFoundError(
        "Missing GSEA inputs: upload RNA_All_GSEA_Results(1).csv "
        "and Prot_GSEA_All_Libraries(1).csv."
    )
print("RNA source:", rna_file)
print("Protein source:", protein_file)

def extract(path, terms, omics):
    df = pd.read_csv(path)
    required = {"Term", "NES", "FDR q-val"}
    if not required.issubset(df.columns):
        raise ValueError(f"{path}: missing columns {sorted(required - set(df.columns))}")
    df["NES"] = pd.to_numeric(df["NES"], errors="coerce")
    df["FDR q-val"] = pd.to_numeric(df["FDR q-val"], errors="coerce")
    rows = []
    for term in terms:
        hits = df.loc[df["Term"].astype(str).str.strip().eq(term)]
        if len(hits) != 1:
            raise ValueError(f"{omics}: expected one exact match for {term!r}; found {len(hits)}.")
        row = hits.iloc[0]
        nes, fdr = float(row["NES"]), float(row["FDR q-val"])
        if not np.isfinite(nes) or not np.isfinite(fdr) or not (0 <= fdr < FDR_THRESHOLD):
            raise ValueError(f"{omics}: {term} does not meet FDR < {FDR_THRESHOLD}: {fdr}")
        # An FDR reported as 0 is a display-limited estimate, not a literal zero.
        score = COLOR_CAP if fdr == 0 else min(-np.log10(fdr), COLOR_CAP)
        rows.append({
            "Omics": omics, "Term": term,
            "Display_Pathway": term.split("::", 1)[-1].replace("_", " "),
            "NES": nes, "FDR q-val": fdr,
            "FDR_Reported_Zero": fdr == 0,
            "Minus_Log10_FDR_Plot": score,
        })
    result = pd.DataFrame(rows)
    result.to_csv(OUT / f"{omics}_Selected_5_GSEA.csv", index=False)
    return result

def plot_selected(df, omics, stem):
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titlesize": 13,
        "axes.labelsize": 11,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
    })

    # Same reference styling: white background, thin gray horizontal/vertical
    # gridlines, coolwarm red/blue dots with dark outlines, dashed NES=0 line.
    ordered = df.iloc[::-1].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(15.5, 6.0))
    fig.subplots_adjust(left=0.48, right=0.87, top=0.80, bottom=0.21)

    y = np.arange(len(ordered))
    norm = Normalize(vmin=0, vmax=COLOR_CAP)
    dots = ax.scatter(
        ordered["NES"], y,
        c=ordered["Minus_Log10_FDR_Plot"],
        cmap="coolwarm", norm=norm,
        s=95, edgecolors="#252525", linewidths=0.5, zorder=3
    )
    ax.set_yticks(y, labels=ordered["Display_Pathway"])
    ax.set_ylim(-0.7, len(ordered) - 0.3)
    ax.axvline(0, color="#777777", linestyle="--", linewidth=1.2)
    ax.grid(True, axis="both", color="#D0D0D0", linewidth=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(axis="both", length=0, pad=7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.set_xlim(-2.8, 2.8)
    ax.set_xticks([-2, -1, 0, 1, 2])
    ax.set_xlabel("Normalized Enrichment Score (NES)")
    ax.set_title(
        f"{omics} GSEA | Selected 5 significant pathways across all libraries\n"
        + COMPARISON, pad=13
    )
    cb = fig.colorbar(dots, ax=ax, pad=0.055, fraction=0.05)
    cb.set_label("−log10(GSEA FDR), capped at 5")
    cb.set_ticks([0, 1, 2, 3, 4, 5])
    fig.text(
        0.5, 0.055,
        "Selected narrative-driven pathways; FDR < 0.05 required.\n"
        "Reported FDR = 0 reflects finite numerical/permutation resolution, not proof of zero probability.",
        ha="center", fontsize=8, color="#555555"
    )
    for ext in ("pdf", "svg", "png"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=600 if ext == "png" else None,
                    facecolor="white")
    plt.close(fig)

rna = extract(rna_file, RNA_TERMS, "Transcriptomic")
protein = extract(protein_file, PROTEIN_TERMS, "Proteomic")
plot_selected(rna, "Transcriptomic", "RNA_Selected5_GSEA_Dotplot")
plot_selected(protein, "Proteomic", "Protein_Selected5_GSEA_Dotplot")
pd.concat([rna, protein], ignore_index=True).to_csv(
    OUT / "Combined_Selected_10_GSEA.csv", index=False
)

zip_path = Path("HOPE_Selected_5x5_Reference_Style.zip")
with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as z:
    for file in OUT.iterdir():
        if file.is_file():
            z.write(file, arcname=file.name)
print("Saved:", zip_path.resolve())
try:
    from google.colab import files
    files.download(str(zip_path))
except ImportError:
    pass

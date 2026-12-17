# XVIVO 20h OHT

Analysis code for porcine cardiac preservation. The primary comparison is 20-hour hypothermic oxygenated perfusion (HOPE20h) versus pooled 4-hour controls (SCS4h and HOPE4h). Individual scripts also cover pairwise comparisons.

[HOPE20h raw RNA-seq counts and audit](transcriptomics/counts) cover all four extended-preservation pigs. The comparison notebook also needs the four controls from the original workbook.

## Where to start

| Analysis | Entry point | Inputs and purpose |
| --- | --- | --- |
| RNA sequencing | [RNA notebook](transcriptomics/ClinControlvsExtPresRNASEQ.ipynb) | Start with raw counts for DESeq2. Later cells cover pathway enrichment, cell markers and co-expression. |
| DIA proteomics | [Proteomics notebook](proteomics/ProteomicsAnalysis.ipynb) | Use the protein group workbook with a `report.pg_matrix` sheet. The workflow uses R limma and GSEA. |
| RNA and protein integration | [Integration notebook](integrated/Integrated_RNA_Proteomics.ipynb) | Combine RNA and protein analyses. See [paired tables](integrated/paired), [discordance](integrated/discordance), [edema](integrated/edema) and [GSEA](integrated/gsea) for follow-up analyses. |
| Drug screening | [RNA drug screen](drug-discovery/RNADrugScreen.ipynb) | Explore candidate compounds from RNA results. Review gene lists before submitting queries to external databases. |
| Metabolomics | [R histories](metabolomics) | Choose the comparison, load MetaboAnalystR and replace the input path placeholder with the local peak list. |
| AGE–RAGE | [Pathway scripts](age-rage) | Select the curated panel or KEGG analysis appropriate for the input identifiers. |

## Running the code

Open a notebook in Google Colab and read the input prompts for the section you need. The notebooks contain multiple analyses and revisions. Run the selected workflow in a fresh session, checking the comparison and column names first. Supply your own authorized data. Download results before ending the session.

Some Python files use Colab upload widgets and `!pip` or `%pip` commands. Paste these scripts into a notebook cell. Plain Python cannot parse those installation commands. For the [standalone limma script](proteomics/run_limma.R), supply the directory containing the input CSV files as the first argument to Rscript.

## Source notes

- Notebook cell sources are preserved. Saved outputs, execution counts and interactive metadata have been cleared.
- The three [discordance versions](integrated/discordance) are separate. The original unnumbered script is in v1. Other revised and fixed variants retain their filenames.
- Six rich-text scripts were converted to Python. They cover AGE–RAGE tables and GSEA, cardiac markers, WGCNA module 2, leading-edge redundancy and [PDF conversion](figures). The leading-edge redundancy file needed an opening triple quote to match the closing delimiter in its introduction.
- Only the audited HOPE20h count matrix and sample manifest are included as study data. Generated figures, reports and result archives are excluded. The analyses have not been rerun or independently validated.

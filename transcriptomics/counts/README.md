# HOPE20h raw RNA-seq counts

[Gene counts](HOPE20h_raw_counts.csv) · [Sample manifest](samples.csv) · [Analysis notebook](../ClinControlvsExtPresRNASEQ.ipynb)

All four HOPE20h pigs in the documented RNA-seq cohort are represented. The matrix contains 35,682 unique porcine Ensembl gene IDs and 142,728 nonnegative integer counts. No counts are missing. Zeros and the original gene order are preserved. These are gene-level counts before filtering or normalization. FASTQ reads are outside this audit.

| IVS sample | Total counts | Genes with positive counts |
| --- | ---: | ---: |
| P48-IVS-HOPE20h | 15,943,569 | 20,398 |
| P60-IVS-HOPE20h | 14,330,659 | 19,903 |
| P62-IVS-HOPE20h | 13,988,865 | 19,501 |
| P64-IVS-HOPE20h | 14,551,179 | 20,251 |

## Audit and scope

RNASeqMethods.docx specifies four HOPE20h animals. Sample_Metadata.csv and both HOPE4H-vs-HOPE20H and SCS4H-vs-HOPE20H differential expression reports identify the same four samples. This verifies coverage of the study cohort. It does not establish sequencing quality or tissue identity independently.

The source was SCS4H-HOPE4H-vs-HOPE20H_raw_counts in the 10-16-26 RNA Analysis folder. All three workbook copies matched byte for byte, as did both CSV copies. The workbook and CSV agreed on all gene IDs, sample names and counts across eight samples. The extract names the blank first header gene_id and selects only the four HOPE20h columns.

For differential expression, use the original eight-sample workbook. This subset alone cannot reproduce comparisons with SCS4h (P45, P54) or HOPE4h (P52, P56).

## SHA-256 checksums

```text
bb91eaba60da2f8eecd39335fdff68e81314eeb141ff6fea183a43a4246c76fe  SCS4H-HOPE4H-vs-HOPE20H_raw_counts.xlsx
b1636cec6325e860b435abc715b8dd03a0a3c5afb8b8f9325ae1b3e80a9285c7  SCS4H-HOPE4H-vs-HOPE20H_raw_counts.csv
1251a6ce17158a1814e680e6f67d5799291220412f56c8d83ad8267c73f56c9d  HOPE20h_raw_counts.csv
e286a25a88066a77f42187fca4bb855d97c416a13c90d40539f6ac1de7e02d5a  samples.csv
```

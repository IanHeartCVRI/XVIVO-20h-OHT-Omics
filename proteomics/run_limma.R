
suppressPackageStartupMessages(library(limma))

args <- commandArgs(trailingOnly=TRUE)
outdir <- args[1]

expr <- read.csv(
  file.path(outdir, "limma_input_matrix.csv"),
  row.names=1,
  check.names=FALSE
)

meta <- read.csv(
  file.path(outdir, "limma_sample_metadata.csv"),
  stringsAsFactors=FALSE
)

expr <- as.matrix(expr)
storage.mode(expr) <- "numeric"

expr <- expr[, meta$Sample, drop=FALSE]

meta$Group <- factor(
  meta$Group,
  levels=c("SCS4h","HOPE4h","HOPE20h")
)

# Group-means model with no intercept.
design <- model.matrix(~0 + Group, data=meta)
colnames(design) <- levels(meta$Group)

contrasts <- makeContrasts(
  HOPE20h_vs_Pooled4h =
    HOPE20h - (HOPE4h + SCS4h)/2,

  HOPE20h_vs_HOPE4h =
    HOPE20h - HOPE4h,

  HOPE20h_vs_SCS4h =
    HOPE20h - SCS4h,

  HOPE4h_vs_SCS4h =
    HOPE4h - SCS4h,

  levels=design
)

# Missing intensities remain NA.
# Proteins without enough observations/residual df
# cannot produce valid moderated statistics.

fit <- lmFit(expr, design)
fit <- contrasts.fit(fit, contrasts)
fit <- eBayes(fit, trend=TRUE, robust=FALSE)

for (contrast in colnames(contrasts)) {

  result <- topTable(
    fit,
    coef=contrast,
    number=Inf,
    adjust.method="BH",
    sort.by="none"
  )

  result$Protein_Row_ID <- rownames(result)

  result <- result[, c(
    "Protein_Row_ID",
    setdiff(colnames(result), "Protein_Row_ID")
  )]

  write.csv(
    result,
    file.path(
      outdir,
      paste0("limma_", contrast, ".csv")
    ),
    row.names=FALSE
  )
}

write.csv(
  contrasts,
  file.path(outdir, "Limma_Contrast_Matrix.csv")
)

cat("Limma completed successfully.\n")

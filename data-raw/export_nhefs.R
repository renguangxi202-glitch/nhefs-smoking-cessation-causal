# =============================================================================
# export_nhefs.R - create the local data snapshot used by the analysis
# Usage (from the repository root): Rscript data-raw/export_nhefs.R
# Requires: causaldata (CRAN)
# Source: NHEFS public-use cohort, distributed in the causaldata R package,
# accompanying Hernan MA & Robins JM, "Causal Inference: What If" (2020).
# =============================================================================

if (!requireNamespace("causaldata", quietly = TRUE)) {
  stop("Install the data source package first: install.packages('causaldata')")
}

dir.create("data", showWarnings = FALSE, recursive = TRUE)

nhefs <- as.data.frame(causaldata::nhefs)
codebook <- as.data.frame(causaldata::nhefs_codebook)

write.csv(nhefs, "data/nhefs.csv", row.names = FALSE, na = "")
write.csv(codebook, "data/nhefs_codebook.csv", row.names = FALSE)

cat("Exported data/nhefs.csv:", nrow(nhefs), "rows x", ncol(nhefs), "columns\n")
cat("Exported data/nhefs_codebook.csv:", nrow(codebook), "variable descriptions\n")
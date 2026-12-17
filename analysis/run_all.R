# =============================================================================
# analysis/run_all.R - run the full NHEFS analysis and make all outputs
# Usage (from repository root): Rscript analysis/run_all.R
# Requires the nhefscausal package to be installed: R CMD INSTALL .
# =============================================================================

if (!file.exists("DESCRIPTION")) {
  stop("Run from the repository root: Rscript analysis/run_all.R")
}
suppressPackageStartupMessages(library(nhefscausal))

dir.create("outputs/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("outputs/figures", recursive = TRUE, showWarnings = FALSE)

res <- run_analysis(
  output_dir = "outputs",
  seed = 20261218L,
  n_boot = 1000L,
  n_boot_ipcw = 500L,
  n_sim_bias = 2000L,
  dml_folds = 5L,
  dml_trees = 500L
)

cat("Estimator results:\n")
print(res$estimates[, c("estimator", "estimate_kg", "se", "ci_low", "ci_high")])
cat("\nBias-adjusted AIPW summary (probabilistic):\n")
print(res$bias$summary[res$bias$summary$metric %in%
                        c("observed_aipw_kg", "adjusted_median_kg",
                          "adjusted_ci_low", "adjusted_ci_high",
                          "prob_adjusted_le_0"), ])

source("analysis/figures.R")
source("analysis/check_model.R")
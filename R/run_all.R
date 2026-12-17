# =============================================================================
# run_all.R - reproduce every number, table and figure in this repository
# Usage (from the repository root):
#   Rscript R/run_all.R
# Requires: R >= 4.1, ggplot2, dplyr, tidyr, patchwork, scales, EValue
# =============================================================================

if (!file.exists("R/01_data.R")) {
  stop("Please run this script from the repository root: Rscript R/run_all.R")
}

t0 <- Sys.time()
steps <- c("R/01_data.R", "R/02_estimators.R", "R/03_diagnostics.R",
           "R/04_sensitivity.R", "R/05_figures.R")

for (s in steps) {
  cat("\n============================================================\n")
  cat("Running:", s, "\n")
  cat("============================================================\n")
  source(s, echo = FALSE)
}

res <- read.csv("outputs/tables/estimator_results.csv")
cat("\n================ Primary estimator summary ================\n")
print(format(res[, c("label", "estimate_kg", "ci_low", "ci_high")], digits = 3), row.names = FALSE)
cat("\nAll done in",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), "seconds.\n")
cat("Outputs: outputs/tables/*.csv and outputs/figures/*.png\n")
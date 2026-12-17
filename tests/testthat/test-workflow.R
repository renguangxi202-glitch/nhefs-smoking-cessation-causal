test_that("run_analysis writes all 16 tables", {
  skip_if_not_installed("ranger")
  skip_if_not_installed("EValue")
  out <- tempfile("nhefs_run_")
  on.exit(unlink(out, recursive = TRUE), add = TRUE)
  res <- run_analysis(output_dir = out, n_boot = 6, n_boot_ipcw = 4,
                      n_sim_bias = 60, dml_folds = 2, dml_trees = 25,
                      seed = 1)
  files <- list.files(file.path(out, "tables"))
  expect_true(all(c(
    "sample_flow.csv", "missingness_summary.csv", "table1_baseline.csv",
    "balance_table.csv", "weight_diagnostics.csv", "propensity_scores.csv",
    "estimator_results.csv", "bootstrap_estimates.csv", "model_fit_stats.csv",
    "ipcw_sensitivity.csv", "censoring_model_qsmk.csv",
    "evalue_sensitivity.csv", "subgroup_results.csv",
    "bias_scenario_grid.csv", "bias_probabilistic_summary.csv",
    "bias_probabilistic_draws.csv"
  ) %in% files))
  expect_equal(nrow(res$estimates), 9L)
  expect_equal(res$main$n_boot_successful, 6L)
  expect_equal(nrow(res$bias$grid), 12L)
  est <- read.csv(file.path(out, "tables", "estimator_results.csv"))
  expect_true(all(c("se", "ci_low", "ci_high", "ci_method") %in% names(est)))
  expect_equal(nrow(est), 9L)
  expect_true(file.exists(file.path(out, "tables", "bias_scenario_grid.csv")))
})

test_that("run_analysis can skip writing files", {
  out <- tempfile("nhefs_nowrite_")
  res <- run_analysis(output_dir = out, n_boot = 4, n_boot_ipcw = 3,
                      n_sim_bias = 20, dml_folds = 2, dml_trees = 20,
                      seed = 1, write_csv = FALSE)
  expect_false(dir.exists(out))
  expect_equal(nrow(res$estimates), 9L)
})
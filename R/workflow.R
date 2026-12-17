#' Run the full NHEFS causal analysis pipeline
#'
#' Runs data preparation, propensity-score weighting, all nine estimators
#' (bootstrap CIs for the eight fast estimators; cross-fitted DML with
#' influence-function inference), diagnostics, IPCW sensitivity, E-values,
#' exploratory subgroups and quantitative bias analysis. Writes the result
#' tables to \code{<output_dir>/tables/} when \code{write_csv = TRUE}.
#'
#' @param output_dir Directory for CSV tables (default \code{"outputs"}).
#' @param seed Random seed for bootstrap and DML.
#' @param n_boot Number of bootstrap resamples for the fast estimators.
#' @param n_boot_ipcw Number of bootstrap resamples for IPCW.
#' @param n_sim_bias Number of probabilistic bias-analysis draws.
#' @param dml_folds Number of cross-fitting folds for DML.
#' @param dml_trees Number of random-forest trees for DML.
#' @param write_csv Logical; write tables to disk (default \code{TRUE}).
#' @return Invisibly, a list with all result tables and model objects.
#' @export
#' @examples
#' \donttest{
#' res <- run_analysis(output_dir = tempfile(), n_boot = 10,
#'                     n_boot_ipcw = 5, n_sim_bias = 100,
#'                     dml_folds = 2, dml_trees = 50)
#' res$estimates
#' }
run_analysis <- function(output_dir = "outputs", seed = 20261218L,
                         n_boot = 1000L, n_boot_ipcw = 500L,
                         n_sim_bias = 2000L, dml_folds = 5L,
                         dml_trees = 500L, write_csv = TRUE) {
  if (isTRUE(write_csv)) {
    dir.create(file.path(output_dir, "tables"), recursive = TRUE,
               showWarnings = FALSE)
  }
  analytic <- analytic_cohort(nhefs)
  flow <- sample_flow(nhefs)
  missing <- missingness_summary(nhefs, analytic)
  table1 <- table1_baseline(analytic)
  balance <- balance_table(analytic)
  diagnostics <- weight_diagnostics(analytic)
  weighted <- add_iptw_weights(analytic)
  ps_out <- data.frame(
    seqn = if ("seqn" %in% names(weighted)) weighted$seqn else seq_len(nrow(weighted)),
    qsmk = weighted$qsmk,
    wt82_71 = weighted$wt82_71,
    ps = weighted$ps,
    w_un = weighted$w_un,
    w_st = weighted$w_st,
    w_un_trunc = weighted$w_un_trunc,
    truncated = weighted$truncated
  )

  main <- summarise_effects(analytic, n_boot = n_boot, seed = seed,
                            include_dml = TRUE, dml_folds = dml_folds,
                            dml_trees = dml_trees)
  estimates <- main$estimates
  boot <- main$bootstrap_draws
  fit_stats <- model_fit_stats(analytic,
                               n_boot_requested = main$n_boot_requested,
                               n_boot_successful = main$n_boot_successful,
                               dml = main$dml)

  ipcw <- ipcw_sensitivity(nhefs, primary_estimates = estimates,
                           n_boot = n_boot_ipcw, seed = seed,
                           n_boot_complete = main$n_boot_successful)
  aipw_row <- estimates[estimates$estimator == "aipw", , drop = FALSE]
  evalue <- evalue_sensitivity(analytic,
                               aipw_estimate = aipw_row$estimate_kg,
                               aipw_se = aipw_row$se)
  subgroups <- subgroup_analysis(analytic)
  qba <- quantitative_bias_analysis(
    analytic,
    tau_hat = aipw_row$estimate_kg,
    se_tau = aipw_row$se,
    tau_ci = c(aipw_row$ci_low, aipw_row$ci_high),
    n_sim = n_sim_bias,
    seed = seed
  )

  tables <- list(
    "sample_flow.csv" = flow,
    "missingness_summary.csv" = missing,
    "table1_baseline.csv" = table1,
    "balance_table.csv" = balance,
    "weight_diagnostics.csv" = diagnostics,
    "propensity_scores.csv" = ps_out,
    "estimator_results.csv" = estimates,
    "bootstrap_estimates.csv" = boot,
    "model_fit_stats.csv" = fit_stats,
    "ipcw_sensitivity.csv" = ipcw$table,
    "censoring_model_qsmk.csv" = ipcw$censoring,
    "evalue_sensitivity.csv" = evalue,
    "subgroup_results.csv" = subgroups,
    "bias_scenario_grid.csv" = qba$grid,
    "bias_probabilistic_summary.csv" = qba$summary,
    "bias_probabilistic_draws.csv" = qba$draws
  )

  if (isTRUE(write_csv)) {
    for (nm in names(tables)) {
      utils::write.csv(
        tables[[nm]],
        file.path(output_dir, "tables", nm),
        row.names = FALSE,
        na = if (identical(nm, "table1_baseline.csv")) "" else "NA"
      )
    }
  }

  invisible(list(
    analytic = analytic,
    tables = tables,
    main = main,
    estimates = estimates,
    bootstrap_draws = boot,
    ipcw = ipcw,
    evalue = evalue,
    subgroups = subgroups,
    bias = qba,
    diagnostics = diagnostics,
    balance = balance,
    table1 = table1,
    output_dir = output_dir
  ))
}
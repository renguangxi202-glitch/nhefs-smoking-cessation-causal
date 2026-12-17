# =============================================================================
# check_model.R - lightweight integrity checks for the NHEFS causal pipeline
# Usage (from the repository root):  Rscript tests/check_model.R
# =============================================================================

required_tables <- c(
  "outputs/tables/sample_flow.csv",
  "outputs/tables/missingness_summary.csv",
  "outputs/tables/estimator_results.csv",
  "outputs/tables/bootstrap_estimates.csv",
  "outputs/tables/propensity_scores.csv",
  "outputs/tables/model_fit_stats.csv",
  "outputs/tables/balance_table.csv",
  "outputs/tables/weight_diagnostics.csv",
  "outputs/tables/table1_baseline.csv",
  "outputs/tables/ipcw_sensitivity.csv",
  "outputs/tables/censoring_model_qsmk.csv",
  "outputs/tables/evalue_sensitivity.csv",
  "outputs/tables/subgroup_results.csv"
)
required_figures <- c(
  "outputs/figures/fig1_balance_love.png",
  "outputs/figures/fig2_ps_overlap.png",
  "outputs/figures/fig3_estimator_forest.png",
  "outputs/figures/fig4_weight_diagnostics.png",
  "outputs/figures/fig5_subgroup_forest.png"
)
missing_files <- c(required_tables, required_figures)[
  !file.exists(c(required_tables, required_figures))
]
if (length(missing_files) > 0) {
  stop("Missing output files (run Rscript R/run_all.R first): ",
       paste(missing_files, collapse = ", "))
}

passed <- 0L
failed <- 0L
check <- function(desc, ok) {
  if (isTRUE(ok)) {
    passed <<- passed + 1L
    cat("PASS -", desc, "\n")
  } else {
    failed <<- failed + 1L
    cat("FAIL -", desc, "\n")
  }
}

flow <- read.csv("outputs/tables/sample_flow.csv")
ps <- read.csv("outputs/tables/propensity_scores.csv")
est <- read.csv("outputs/tables/estimator_results.csv", stringsAsFactors = FALSE)
boot <- read.csv("outputs/tables/bootstrap_estimates.csv", check.names = FALSE)
bal <- read.csv("outputs/tables/balance_table.csv")
diag <- read.csv("outputs/tables/weight_diagnostics.csv")
model_stats <- read.csv("outputs/tables/model_fit_stats.csv")
ipcw <- read.csv("outputs/tables/ipcw_sensitivity.csv", stringsAsFactors = FALSE)
cens <- read.csv("outputs/tables/censoring_model_qsmk.csv")
ev <- read.csv("outputs/tables/evalue_sensitivity.csv")
sub <- read.csv("outputs/tables/subgroup_results.csv")

diag_val <- function(metric) diag$value[diag$metric == metric]
est_val <- function(name, col = "estimate_kg") est[[col]][est$estimator == name]

# ---- Data snapshot and sample flow ------------------------------------------------
raw <- read.csv("data/nhefs.csv")
check("Raw NHEFS snapshot has 1,629 rows and 67 columns",
      nrow(raw) == 1629 && ncol(raw) == 67)
check("Analytic cohort has 1,566 participants (403 quit, 1,163 continued)",
      nrow(ps) == 1566 && sum(ps$qsmk == 1) == 403 && sum(ps$qsmk == 0) == 1163)
check("Sample flow: excluded + analytic = initial cohort",
      flow$n[flow$step == "excluded_missing_wt82"] +
        flow$n[flow$step == "analytic"] == flow$n[flow$step == "initial"] &&
        flow$n[flow$step == "initial"] == 1629)
check("Sample flow: treated + control = analytic cohort",
      flow$n[flow$step == "treated_quit"] + flow$n[flow$step == "control_continued"] == 1566)
check("No missing values in propensity-score / weight output",
      all(!is.na(ps)))

# ---- Propensity score and weights -------------------------------------------------
check("Propensity scores lie strictly inside (0, 1)",
      all(is.finite(ps$ps)) && all(ps$ps > 0 & ps$ps < 1))
check("Estimated PS range matches diagnostics table",
      abs(min(ps$ps) - diag_val("ps_min")) < 1e-8 &&
        abs(max(ps$ps) - diag_val("ps_max")) < 1e-8)
check("All weights are positive and finite",
      all(is.finite(ps$w_un) & ps$w_un > 0) &&
        all(is.finite(ps$w_st) & ps$w_st > 0) &&
        all(is.finite(ps$w_un_trunc) & ps$w_un_trunc > 0))
check("Stabilized weights have mean approximately 1",
      abs(mean(ps$w_st) - 1) < 0.01)
check("Unstabilized weights have mean approximately 2 (one unit per arm)",
      mean(ps$w_un) > 1.8 && mean(ps$w_un) < 2.2)
check("Truncated weights respect truncation bounds",
      all(ps$w_un_trunc >= diag_val("trunc_lower") - 1e-10) &&
        all(ps$w_un_trunc <= diag_val("trunc_upper") + 1e-10) &&
        sum(ps$truncated) == as.integer(diag_val("n_truncated")))
check("Propensity model AUC is plausible (between 0.5 and 1)",
      diag_val("ps_auc") > 0.5 && diag_val("ps_auc") < 1)

# ---- Estimator results ------------------------------------------------------------
expected_estimators <- c("naive", "ols", "iptw_ht", "iptw_stabilized",
                         "iptw_truncated", "gcomp", "aipw")
check("Estimator results contain all seven pre-specified estimators",
      nrow(est) == 7 && setequal(est$estimator, expected_estimators))
check("All estimator point estimates and CIs are finite and ordered",
      all(is.finite(est$estimate_kg)) && all(is.finite(est$ci_low)) &&
        all(is.finite(est$ci_high)) && all(est$ci_low < est$estimate_kg) &&
        all(est$estimate_kg < est$ci_high))
check("Naive estimate equals unadjusted mean difference",
      abs(est_val("naive") - (mean(ps$wt82_71[ps$qsmk == 1]) -
                                mean(ps$wt82_71[ps$qsmk == 0]))) < 1e-8)
check("IPTW Horvitz-Thompson estimate matches formula from saved PS",
      abs(est_val("iptw_ht") -
            mean(ps$qsmk * ps$wt82_71 / ps$ps -
                   (1 - ps$qsmk) * ps$wt82_71 / (1 - ps$ps))) < 1e-8)
check("Normalized stabilized IPTW estimate matches saved weights",
      abs(est_val("iptw_stabilized") -
            (sum(ps$w_st * ps$qsmk * ps$wt82_71) / sum(ps$w_st * ps$qsmk) -
               sum(ps$w_st * (1 - ps$qsmk) * ps$wt82_71) /
               sum(ps$w_st * (1 - ps$qsmk)))) < 1e-8)
check("Adjusted estimates are larger than the naive estimate and in a plausible range",
      all(est$estimate_kg[est$estimator != "naive"] > est_val("naive")) &&
        all(est$estimate_kg > 2 & est$estimate_kg < 5))

# ---- Bootstrap output -------------------------------------------------------------
check("Bootstrap file has 1,000 successful resamples and all estimators",
      nrow(boot) == 1000 && all(expected_estimators %in% names(boot)))
check("Bootstrap SEs match SD of stored bootstrap draws",
      all(sapply(expected_estimators, function(e) {
        abs(sd(boot[[e]]) - est_val(e, "se_boot")) < 1e-8
      })))
check("Bootstrap percentile CIs match stored draws",
      all(sapply(expected_estimators, function(e) {
        q <- as.numeric(quantile(boot[[e]], c(0.025, 0.975)))
        abs(q[1] - est_val(e, "ci_low")) < 1e-8 &&
          abs(q[2] - est_val(e, "ci_high")) < 1e-8
      })))

# ---- Balance and diagnostics ------------------------------------------------------
check("Balance table covers 18 model covariates",
      nrow(bal) == 18 && all(is.finite(bal$smd_before)) && all(is.finite(bal$smd_after)))
check("Max |SMD| falls below 0.05 after weighting and all 18 covariates < 0.10",
      max(bal$abs_smd_after) < 0.05 &&
        all(bal$abs_smd_after < 0.1) &&
        max(bal$abs_smd_after) < max(bal$abs_smd_before))
check("Balance diagnostics agree with balance table",
      abs(diag_val("max_abs_smd_before") - max(bal$abs_smd_before)) < 1e-8 &&
        abs(diag_val("max_abs_smd_after") - max(bal$abs_smd_after)) < 1e-8 &&
        diag_val("n_covariates_after_abs_smd_lt_0.1") == 18)
check("Effective sample sizes are positive and below arm sizes",
      diag_val("ess_treated_stabilized") > 0 &&
        diag_val("ess_treated_stabilized") < sum(ps$qsmk == 1) &&
        diag_val("ess_control_stabilized") > 0 &&
        diag_val("ess_control_stabilized") < sum(ps$qsmk == 0))

# ---- Missing-outcome IPCW sensitivity ---------------------------------------------
check("IPCW sensitivity table has complete-case and IPCW rows",
      nrow(ipcw) == 2 &&
        setequal(ipcw$estimator, c("complete_case_stabilized_iptw", "ipcw_plus_iptw")))
check("IPCW estimate is finite, CI contains estimate, and close to complete-case estimate",
      all(is.finite(ipcw$estimate_kg)) &&
        all(ipcw$ci_low < ipcw$estimate_kg & ipcw$estimate_kg < ipcw$ci_high) &&
        abs(ipcw$estimate_kg[ipcw$estimator == "ipcw_plus_iptw"] -
              ipcw$estimate_kg[ipcw$estimator == "complete_case_stabilized_iptw"]) < 0.5)
check("Censoring model reports a valid odds ratio and predicted observation probabilities in (0, 1]",
      is.finite(cens$odds_ratio) && cens$odds_ratio > 0 &&
        cens$p_obs_analytic_min > 0 && cens$p_obs_analytic_max <= 1)

# ---- E-value ----------------------------------------------------------------------
check("E-value table has three rows with E-values >= 1",
      nrow(ev) == 3 && all(is.finite(ev$evalue_point)) &&
        all(ev$evalue_point >= 1) && all(is.finite(ev$evalue_ci)) &&
        all(ev$evalue_ci >= 1))
check("E-value for point estimate exceeds E-value for CI bound",
      all(ev$evalue_point >= ev$evalue_ci) &&
        all(ev$rr_point > 1) && all(ev$rr_ci_lower > 1))

# ---- Subgroup analyses ------------------------------------------------------------
check("Subgroup table has six rows (three factors x two levels)",
      nrow(sub) == 6 && length(unique(sub$subgroup_variable)) == 3 &&
        all(table(sub$subgroup_variable) == 2))
check("Subgroup sample sizes add to 1,566 within each stratifying variable",
      all(tapply(sub$n, sub$subgroup_variable, sum) == 1566))
check("All subgroup CIs are finite and contain their AIPW estimate",
      all(is.finite(sub$aipw_estimate_kg)) &&
        all(sub$ci_low < sub$aipw_estimate_kg & sub$aipw_estimate_kg < sub$ci_high))

# ---- Output files -----------------------------------------------------------------
check("All five figures exist and are non-trivial PNG files",
      all(file.info(required_figures)$size > 20000))
check("All required output tables exist",
      all(file.exists(required_tables)))

cat(sprintf("\n%d passed, %d failed\n", passed, failed))
if (failed > 0) quit(status = 1)
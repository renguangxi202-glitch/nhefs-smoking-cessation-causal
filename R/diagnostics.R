auc_rank <- function(y, score) {
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  r <- rank(score, ties.method = "average")
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

smd_fun <- function(x, treat, weights = NULL) {
  if (is.null(weights)) {
    m1 <- mean(x[treat == 1]); m0 <- mean(x[treat == 0])
    v1 <- stats::var(x[treat == 1]); v0 <- stats::var(x[treat == 0])
  } else {
    wt <- weights[treat == 1]; wc <- weights[treat == 0]
    m1 <- sum(wt * x[treat == 1]) / sum(wt)
    m0 <- sum(wc * x[treat == 0]) / sum(wc)
    v1 <- sum(wt * (x[treat == 1] - m1)^2) / sum(wt)
    v0 <- sum(wc * (x[treat == 0] - m0)^2) / sum(wc)
  }
  denom <- sqrt((v1 + v0) / 2)
  (m1 - m0) / denom
}

#' Covariate balance before and after stabilized IPTW
#'
#' Computes unweighted and weighted means, absolute standardized mean
#' differences (SMDs) for all 18 model covariates (including quadratic and
#' dummy terms) before and after stabilized inverse probability of treatment
#' weighting.
#'
#' @param data Analytic cohort from \code{\link{analytic_cohort}}.
#' @return A data frame with one row per covariate (18 rows).
#' @export
#' @examples
#' \donttest{
#' bal <- balance_table()
#' max(bal$abs_smd_before)
#' max(bal$abs_smd_after)
#' }
balance_table <- function(data = analytic_cohort()) {
  dat <- add_iptw_weights(data)
  A <- dat$qsmk
  w <- dat$w_st
  X <- data.frame(
    sex = dat$sex,
    race = dat$race,
    age = dat$age,
    age_sq = dat$age^2,
    edu_2 = as.integer(dat$education == "HS dropout"),
    edu_3 = as.integer(dat$education == "HS graduate"),
    edu_4 = as.integer(dat$education == "College dropout"),
    edu_5 = as.integer(dat$education == "College or more"),
    smokeintensity = dat$smokeintensity,
    smokeintensity_sq = dat$smokeintensity^2,
    smokeyrs = dat$smokeyrs,
    smokeyrs_sq = dat$smokeyrs^2,
    exercise_1 = as.integer(dat$exercise == "Moderate exercise"),
    exercise_2 = as.integer(dat$exercise == "Little or no exercise"),
    active_1 = as.integer(dat$active == "Moderately active"),
    active_2 = as.integer(dat$active == "Inactive"),
    wt71 = dat$wt71,
    wt71_sq = dat$wt71^2
  )
  cov_labels <- data.frame(
    variable = names(X),
    label = c(
      "Sex (female vs male)", "Race (Black/other vs White)",
      "Age (years)", "Age squared",
      "Education: HS dropout", "Education: HS graduate",
      "Education: college dropout", "Education: college or more",
      "Smoking intensity (cig/day)", "Smoking intensity squared",
      "Smoking years", "Smoking years squared",
      "Exercise: moderate", "Exercise: little or none",
      "Activity: moderately active", "Activity: inactive",
      "Baseline weight (kg)", "Baseline weight squared"
    ),
    type = c("binary", "binary", "continuous", "continuous",
             "binary", "binary", "binary", "binary",
             "continuous", "continuous", "continuous", "continuous",
             "binary", "binary", "binary", "binary",
             "continuous", "continuous"),
    stringsAsFactors = FALSE
  )
  balance <- cov_labels
  balance$mean_control <- vapply(X, function(x) mean(x[A == 0]), numeric(1))
  balance$mean_treated <- vapply(X, function(x) mean(x[A == 1]), numeric(1))
  balance$smd_before <- vapply(X, function(x) smd_fun(x, A, NULL), numeric(1))
  balance$mean_control_weighted <- vapply(X, function(x) {
    sum(w[A == 0] * x[A == 0]) / sum(w[A == 0])
  }, numeric(1))
  balance$mean_treated_weighted <- vapply(X, function(x) {
    sum(w[A == 1] * x[A == 1]) / sum(w[A == 1])
  }, numeric(1))
  balance$smd_after <- vapply(X, function(x) smd_fun(x, A, w), numeric(1))
  balance$abs_smd_before <- abs(balance$smd_before)
  balance$abs_smd_after <- abs(balance$smd_after)
  balance <- balance[, c("variable", "label", "type",
                         "mean_control", "mean_treated", "smd_before",
                         "mean_control_weighted", "mean_treated_weighted", "smd_after",
                         "abs_smd_before", "abs_smd_after")]
  rownames(balance) <- NULL
  balance
}

#' Propensity-score and weight diagnostics
#'
#' Returns propensity-score distribution, overlap, AUC, IPTW weight summaries,
#' truncation counts, effective sample sizes and post-weighting balance
#' metrics.
#'
#' @param data Analytic cohort from \code{\link{analytic_cohort}}.
#' @return A data frame with columns \code{metric} and \code{value}.
#' @export
#' @examples
#' \donttest{
#' diag <- weight_diagnostics()
#' head(diag)
#' }
weight_diagnostics <- function(data = analytic_cohort()) {
  dat <- add_iptw_weights(data)
  A <- dat$qsmk
  ps <- dat$ps
  balance <- balance_table(dat)
  overlap_lower <- max(min(ps[A == 1]), min(ps[A == 0]))
  overlap_upper <- min(max(ps[A == 1]), max(ps[A == 0]))
  overlap_share <- mean(ps >= overlap_lower & ps <= overlap_upper)
  trunc_bounds <- as.numeric(stats::quantile(dat$w_un, probs = c(0.01, 0.99),
                                             names = FALSE, type = 7))
  data.frame(
    metric = c(
      "n_total", "n_treated", "n_control",
      "ps_min", "ps_max", "ps_median", "ps_mean_treated", "ps_mean_control",
      "ps_auc", "common_support_lower", "common_support_upper",
      "common_support_share",
      "w_un_min", "w_un_median", "w_un_p99", "w_un_max",
      "w_st_min", "w_st_median", "w_st_p99", "w_st_max", "w_st_mean",
      "trunc_lower", "trunc_upper", "n_truncated", "pct_truncated",
      "ess_treated_stabilized", "ess_control_stabilized", "ess_total_stabilized",
      "max_abs_smd_before", "max_abs_smd_after",
      "n_covariates_after_abs_smd_lt_0.1"
    ),
    value = c(
      nrow(dat), sum(A == 1), sum(A == 0),
      min(ps), max(ps), stats::median(ps), mean(ps[A == 1]), mean(ps[A == 0]),
      auc_rank(A, ps), overlap_lower, overlap_upper, overlap_share,
      min(dat$w_un), stats::median(dat$w_un),
      as.numeric(stats::quantile(dat$w_un, 0.99)), max(dat$w_un),
      min(dat$w_st), stats::median(dat$w_st),
      as.numeric(stats::quantile(dat$w_st, 0.99)), max(dat$w_st), mean(dat$w_st),
      trunc_bounds[1], trunc_bounds[2], sum(dat$truncated),
      100 * mean(dat$truncated),
      effective_sample_size(dat$w_st[A == 1]),
      effective_sample_size(dat$w_st[A == 0]),
      effective_sample_size(dat$w_st),
      max(balance$abs_smd_before), max(balance$abs_smd_after),
      sum(balance$abs_smd_after < 0.1)
    ),
    stringsAsFactors = FALSE
  )
}

#' Table 1: baseline characteristics by smoking-cessation status
#'
#' Builds a formatted Table 1 with overall, continued-smoking and quit-smoking
#' columns plus unweighted SMDs.
#'
#' @param data Analytic cohort from \code{\link{analytic_cohort}}.
#' @return A data frame of formatted characteristic rows.
#' @export
#' @examples
#' \donttest{
#' t1 <- table1_baseline()
#' head(t1)
#' }
table1_baseline <- function(data = analytic_cohort()) {
  dat <- prepare_nhefs(data)
  dat <- ensure_analytic(dat)
  A <- dat$qsmk
  balance <- balance_table(dat)
  fmt_mean_sd <- function(x, digits = 1) {
    sprintf(paste0("%.", digits, "f (%.", digits, "f)"), mean(x), stats::sd(x))
  }
  fmt_n_pct <- function(cond) {
    sprintf("%d (%.1f%%)", sum(cond), 100 * mean(cond))
  }
  smd_for <- function(v) round(balance$smd_before[balance$variable == v], 3)
  rows <- list()
  add_row <- function(characteristic, overall, control, treated, smd) {
    rows[[length(rows) + 1L]] <<- data.frame(
      characteristic = characteristic, overall = overall,
      continued_smoking = control, quit_smoking = treated,
      smd_unweighted = smd, stringsAsFactors = FALSE
    )
  }

  add_row("Age, years, mean (SD)",
          fmt_mean_sd(dat$age), fmt_mean_sd(dat$age[A == 0]),
          fmt_mean_sd(dat$age[A == 1]), smd_for("age"))
  add_row("Female sex, n (%)",
          fmt_n_pct(dat$sex == 1), fmt_n_pct(dat$sex[A == 0] == 1),
          fmt_n_pct(dat$sex[A == 1] == 1), smd_for("sex"))
  add_row("Black or other race, n (%)",
          fmt_n_pct(dat$race == 1), fmt_n_pct(dat$race[A == 0] == 1),
          fmt_n_pct(dat$race[A == 1] == 1), smd_for("race"))

  edu_levels <- levels(dat$education)
  for (i in seq_along(edu_levels)) {
    lev <- edu_levels[i]
    smd_val <- if (i == 1) NA_real_ else smd_for(paste0("edu_", i))
    add_row(paste0("Education: ", lev, ", n (%)"),
            fmt_n_pct(dat$education == lev),
            fmt_n_pct(dat$education[A == 0] == lev),
            fmt_n_pct(dat$education[A == 1] == lev),
            smd_val)
  }

  add_row("Smoking intensity, cig/day, mean (SD)",
          fmt_mean_sd(dat$smokeintensity),
          fmt_mean_sd(dat$smokeintensity[A == 0]),
          fmt_mean_sd(dat$smokeintensity[A == 1]),
          smd_for("smokeintensity"))
  add_row("Smoking duration, years, mean (SD)",
          fmt_mean_sd(dat$smokeyrs),
          fmt_mean_sd(dat$smokeyrs[A == 0]),
          fmt_mean_sd(dat$smokeyrs[A == 1]),
          smd_for("smokeyrs"))
  add_row("Baseline weight (1971), kg, mean (SD)",
          fmt_mean_sd(dat$wt71),
          fmt_mean_sd(dat$wt71[A == 0]),
          fmt_mean_sd(dat$wt71[A == 1]),
          smd_for("wt71"))

  ex_levels <- levels(dat$exercise)
  for (i in seq_along(ex_levels)) {
    lev <- ex_levels[i]
    smd_val <- if (i == 1) NA_real_ else smd_for(paste0("exercise_", i - 1))
    add_row(paste0("Exercise: ", lev, ", n (%)"),
            fmt_n_pct(dat$exercise == lev),
            fmt_n_pct(dat$exercise[A == 0] == lev),
            fmt_n_pct(dat$exercise[A == 1] == lev),
            smd_val)
  }

  ac_levels <- levels(dat$active)
  for (i in seq_along(ac_levels)) {
    lev <- ac_levels[i]
    smd_val <- if (i == 1) NA_real_ else smd_for(paste0("active_", i - 1))
    add_row(paste0("Daily activity: ", lev, ", n (%)"),
            fmt_n_pct(dat$active == lev),
            fmt_n_pct(dat$active[A == 0] == lev),
            fmt_n_pct(dat$active[A == 1] == lev),
            smd_val)
  }

  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Model fit and tuning statistics
#'
#' Returns propensity-score and outcome-model fit statistics, truncation
#' bounds, and optionally bootstrap and DML diagnostics.
#'
#' @param data Analytic cohort from \code{\link{analytic_cohort}}.
#' @param n_boot_requested Optional number of requested bootstrap resamples.
#' @param n_boot_successful Optional number of successful bootstrap resamples.
#' @param dml Optional list returned by \code{\link{dml_effect}}.
#' @return A data frame with columns \code{metric} and \code{value}.
#' @export
#' @examples
#' \donttest{
#' ms <- model_fit_stats()
#' head(ms)
#' }
model_fit_stats <- function(data = analytic_cohort(),
                            n_boot_requested = NULL,
                            n_boot_successful = NULL,
                            dml = NULL) {
  dat <- add_iptw_weights(data)
  ps_fit <- fit_propensity_score(dat)
  out_fit <- stats::lm(outcome_formula(), data = dat)
  gm_fit <- stats::lm(gcomp_formula(), data = dat)
  trunc_bounds <- as.numeric(stats::quantile(dat$w_un, probs = c(0.01, 0.99),
                                             names = FALSE, type = 7))
  metric <- c(
    "ps_model_auc", "ps_model_aic",
    "outcome_model_r2", "outcome_model_adj_r2", "outcome_resid_sd",
    "gcomp_model_r2", "gcomp_resid_sd",
    "trunc_lower", "trunc_upper", "n_truncated"
  )
  value <- c(
    auc_rank(dat$qsmk, dat$ps), stats::AIC(ps_fit),
    summary(out_fit)$r.squared, summary(out_fit)$adj.r.squared,
    summary(out_fit)$sigma,
    summary(gm_fit)$r.squared, summary(gm_fit)$sigma,
    trunc_bounds[1], trunc_bounds[2], sum(dat$truncated)
  )
  if (!is.null(n_boot_requested) && !is.null(n_boot_successful)) {
    metric <- c(metric, "bootstrap_requested", "bootstrap_successful")
    value <- c(value, as.numeric(n_boot_requested), as.numeric(n_boot_successful))
  }
  if (!is.null(dml)) {
    metric <- c(metric, "dml_n_folds", "dml_n_trees", "dml_ps_min", "dml_ps_max",
                "dml_ps_trimmed_min", "dml_ps_trimmed_max", "dml_n_trimmed")
    value <- c(value, as.numeric(dml$n_folds), as.numeric(dml$n_trees),
               dml$ps_range[1], dml$ps_range[2],
               dml$ps_trimmed_range[1], dml$ps_trimmed_range[2],
               as.numeric(dml$n_trimmed))
  }
  data.frame(metric = metric, value = value, stringsAsFactors = FALSE)
}
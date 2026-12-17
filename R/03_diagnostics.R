# =============================================================================
# 03_diagnostics.R - standardized mean differences before/after IPTW, overlap,
# effective sample size, and Table 1 baseline characteristics
# =============================================================================

if (!exists("analytic") || !exists("out_fit_main")) {
  stop("Run this script through Rscript R/run_all.R (analysis objects not found).")
}

A <- analytic$qsmk
w <- analytic$w_st

# ---- Covariate matrix with readable labels ----------------------------------------
X <- data.frame(
  sex = analytic$sex,
  race = analytic$race,
  age = analytic$age,
  age_sq = analytic$age^2,
  edu_2 = as.integer(analytic$education == "HS dropout"),
  edu_3 = as.integer(analytic$education == "HS graduate"),
  edu_4 = as.integer(analytic$education == "College dropout"),
  edu_5 = as.integer(analytic$education == "College or more"),
  smokeintensity = analytic$smokeintensity,
  smokeintensity_sq = analytic$smokeintensity^2,
  smokeyrs = analytic$smokeyrs,
  smokeyrs_sq = analytic$smokeyrs^2,
  exercise_1 = as.integer(analytic$exercise == "Moderate exercise"),
  exercise_2 = as.integer(analytic$exercise == "Little or no exercise"),
  active_1 = as.integer(analytic$active == "Moderately active"),
  active_2 = as.integer(analytic$active == "Inactive"),
  wt71 = analytic$wt71,
  wt71_sq = analytic$wt71^2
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

# ---- Weighted / unweighted SMD ----------------------------------------------------
smd_fun <- function(x, treat, weights = NULL) {
  if (is.null(weights)) {
    m1 <- mean(x[treat == 1]); m0 <- mean(x[treat == 0])
    v1 <- var(x[treat == 1]); v0 <- var(x[treat == 0])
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

balance <- cov_labels
balance$mean_control <- sapply(X, function(x) mean(x[A == 0]))
balance$mean_treated <- sapply(X, function(x) mean(x[A == 1]))
balance$smd_before <- sapply(X, function(x) smd_fun(x, A, NULL))
balance$mean_control_weighted <- sapply(X, function(x) {
  sum(w[A == 0] * x[A == 0]) / sum(w[A == 0])
})
balance$mean_treated_weighted <- sapply(X, function(x) {
  sum(w[A == 1] * x[A == 1]) / sum(w[A == 1])
})
balance$smd_after <- sapply(X, function(x) smd_fun(x, A, w))
balance$abs_smd_before <- abs(balance$smd_before)
balance$abs_smd_after <- abs(balance$smd_after)
balance <- balance[, c("variable", "label", "type",
                       "mean_control", "mean_treated", "smd_before",
                       "mean_control_weighted", "mean_treated_weighted", "smd_after",
                       "abs_smd_before", "abs_smd_after")]
write.csv(balance, "outputs/tables/balance_table.csv", row.names = FALSE)

# ---- Propensity-score diagnostics and effective sample size ------------------------
ps <- analytic$ps
auc_rank <- function(y, score) {
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  r <- rank(score, ties.method = "average")
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
ess <- function(weights) sum(weights)^2 / sum(weights^2)
overlap_lower <- max(min(ps[A == 1]), min(ps[A == 0]))
overlap_upper <- min(max(ps[A == 1]), max(ps[A == 0]))
overlap_share <- mean(ps >= overlap_lower & ps <= overlap_upper)

diag <- data.frame(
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
    nrow(analytic), sum(A == 1), sum(A == 0),
    min(ps), max(ps), median(ps), mean(ps[A == 1]), mean(ps[A == 0]),
    auc_rank(A, ps), overlap_lower, overlap_upper, overlap_share,
    min(analytic$w_un), median(analytic$w_un),
    as.numeric(quantile(analytic$w_un, 0.99)), max(analytic$w_un),
    min(analytic$w_st), median(analytic$w_st),
    as.numeric(quantile(analytic$w_st, 0.99)), max(analytic$w_st), mean(analytic$w_st),
    trunc_bounds[1], trunc_bounds[2], sum(analytic$truncated),
    100 * mean(analytic$truncated),
    ess(analytic$w_st[A == 1]), ess(analytic$w_st[A == 0]), ess(analytic$w_st),
    max(balance$abs_smd_before), max(balance$abs_smd_after),
    sum(balance$abs_smd_after < 0.1)
  ),
  stringsAsFactors = FALSE
)
write.csv(diag, "outputs/tables/weight_diagnostics.csv", row.names = FALSE)

# ---- Table 1: baseline characteristics by smoking-cessation status ----------------
fmt_mean_sd <- function(x, digits = 1) {
  sprintf(paste0("%.", digits, "f (%.", digits, "f)"), mean(x), sd(x))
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
        fmt_mean_sd(analytic$age), fmt_mean_sd(analytic$age[A == 0]),
        fmt_mean_sd(analytic$age[A == 1]), smd_for("age"))
add_row("Female sex, n (%)",
        fmt_n_pct(analytic$sex == 1), fmt_n_pct(analytic$sex[A == 0] == 1),
        fmt_n_pct(analytic$sex[A == 1] == 1), smd_for("sex"))
add_row("Black or other race, n (%)",
        fmt_n_pct(analytic$race == 1), fmt_n_pct(analytic$race[A == 0] == 1),
        fmt_n_pct(analytic$race[A == 1] == 1), smd_for("race"))

edu_levels <- levels(analytic$education)
for (i in seq_along(edu_levels)) {
  lev <- edu_levels[i]
  smd_val <- if (i == 1) NA_real_ else smd_for(paste0("edu_", i))
  add_row(paste0("Education: ", lev, ", n (%)"),
          fmt_n_pct(analytic$education == lev),
          fmt_n_pct(analytic$education[A == 0] == lev),
          fmt_n_pct(analytic$education[A == 1] == lev),
          ifelse(is.na(smd_val), NA, smd_val))
}

add_row("Smoking intensity, cig/day, mean (SD)",
        fmt_mean_sd(analytic$smokeintensity),
        fmt_mean_sd(analytic$smokeintensity[A == 0]),
        fmt_mean_sd(analytic$smokeintensity[A == 1]),
        smd_for("smokeintensity"))
add_row("Smoking duration, years, mean (SD)",
        fmt_mean_sd(analytic$smokeyrs),
        fmt_mean_sd(analytic$smokeyrs[A == 0]),
        fmt_mean_sd(analytic$smokeyrs[A == 1]),
        smd_for("smokeyrs"))
add_row("Baseline weight (1971), kg, mean (SD)",
        fmt_mean_sd(analytic$wt71),
        fmt_mean_sd(analytic$wt71[A == 0]),
        fmt_mean_sd(analytic$wt71[A == 1]),
        smd_for("wt71"))

ex_levels <- levels(analytic$exercise)
for (i in seq_along(ex_levels)) {
  lev <- ex_levels[i]
  smd_val <- if (i == 1) NA_real_ else smd_for(paste0("exercise_", i - 1))
  add_row(paste0("Exercise: ", lev, ", n (%)"),
          fmt_n_pct(analytic$exercise == lev),
          fmt_n_pct(analytic$exercise[A == 0] == lev),
          fmt_n_pct(analytic$exercise[A == 1] == lev),
          ifelse(is.na(smd_val), NA, smd_val))
}

ac_levels <- levels(analytic$active)
for (i in seq_along(ac_levels)) {
  lev <- ac_levels[i]
  smd_val <- if (i == 1) NA_real_ else smd_for(paste0("active_", i - 1))
  add_row(paste0("Daily activity: ", lev, ", n (%)"),
          fmt_n_pct(analytic$active == lev),
          fmt_n_pct(analytic$active[A == 0] == lev),
          fmt_n_pct(analytic$active[A == 1] == lev),
          ifelse(is.na(smd_val), NA, smd_val))
}

table1 <- do.call(rbind, rows)
write.csv(table1, "outputs/tables/table1_baseline.csv", row.names = FALSE, na = "")

cat("Max |SMD| before weighting:", round(max(balance$abs_smd_before), 3),
    "| after weighting:", round(max(balance$abs_smd_after), 3), "\n")
cat("AUC of PS model:", round(auc_rank(A, ps), 3),
    "| ESS treated/control:",
    round(ess(w[A == 1])), "/", round(ess(w[A == 0])), "\n")
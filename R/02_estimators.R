# =============================================================================
# 02_estimators.R - propensity score, IPTW variants, regression adjustment,
# g-computation, AIPW, and percentile-bootstrap inference
# =============================================================================

if (!exists("analytic")) {
  stop("Run this script through Rscript R/run_all.R (analytic cohort not found).")
}

f_ps <- as.formula(paste("qsmk ~", paste(conf_terms, collapse = " + ")))
f_out_main <- as.formula(paste("wt82_71 ~ qsmk +", paste(conf_terms, collapse = " + ")))

# G-computation outcome model: allow effect modification by sex, age, baseline
# weight and smoking intensity, plus all pre-specified confounder main terms.
gm_main_terms <- setdiff(conf_terms, c("sex", "age", "wt71", "smokeintensity"))
f_out_interact <- as.formula(paste(
  "wt82_71 ~ qsmk * (sex + age + wt71 + smokeintensity) +",
  paste(gm_main_terms, collapse = " + ")
))

# ---- Core estimator function ------------------------------------------------------
estimate_all <- function(dat) {
  ps_fit_b <- glm(f_ps, data = dat, family = binomial())
  e <- as.numeric(fitted(ps_fit_b))
  if (any(!is.finite(e)) || any(e <= 0 | e >= 1)) {
    stop("Propensity score outside (0, 1): positivity violation in resample.")
  }
  A <- dat$qsmk
  y <- dat$wt82_71
  pbar <- mean(A)

  w_un <- ifelse(A == 1, 1 / e, 1 / (1 - e))
  w_st <- ifelse(A == 1, pbar / e, (1 - pbar) / (1 - e))
  q <- as.numeric(quantile(w_un, probs = c(0.01, 0.99), names = FALSE))
  w_tr <- pmin(pmax(w_un, q[1]), q[2])

  # Regression adjustment (constant-effect linear model)
  out_fit_b <- lm(f_out_main, data = dat)
  ols_est <- unname(coef(out_fit_b)["qsmk"])

  # Predictions under A = 1 and A = 0 for g-computation and AIPW
  d1 <- dat; d1$qsmk <- 1
  d0 <- dat; d0$qsmk <- 0
  m1_main <- predict(out_fit_b, newdata = d1)
  m0_main <- predict(out_fit_b, newdata = d0)

  gm_fit_b <- lm(f_out_interact, data = dat)
  m1_gm <- predict(gm_fit_b, newdata = d1)
  m0_gm <- predict(gm_fit_b, newdata = d0)

  c(
    naive = mean(y[A == 1]) - mean(y[A == 0]),
    ols = ols_est,
    iptw_ht = mean(A * y / e - (1 - A) * y / (1 - e)),
    iptw_stabilized = sum(w_st * A * y) / sum(w_st * A) -
      sum(w_st * (1 - A) * y) / sum(w_st * (1 - A)),
    iptw_truncated = sum(w_tr * A * y) / sum(w_tr * A) -
      sum(w_tr * (1 - A) * y) / sum(w_tr * (1 - A)),
    gcomp = mean(m1_gm - m0_gm),
    aipw = mean(m1_main - m0_main +
                  A * (y - m1_main) / e -
                  (1 - A) * (y - m0_main) / (1 - e))
  )
}

# ---- Primary analysis on the analytic cohort --------------------------------------
ps_fit <- glm(f_ps, data = analytic, family = binomial())
analytic$ps <- as.numeric(fitted(ps_fit))

pbar <- mean(analytic$qsmk)
analytic$w_un <- ifelse(analytic$qsmk == 1, 1 / analytic$ps, 1 / (1 - analytic$ps))
analytic$w_st <- ifelse(analytic$qsmk == 1, pbar / analytic$ps,
                        (1 - pbar) / (1 - analytic$ps))
trunc_bounds <- as.numeric(quantile(analytic$w_un, probs = c(0.01, 0.99), names = FALSE))
analytic$w_un_trunc <- pmin(pmax(analytic$w_un, trunc_bounds[1]), trunc_bounds[2])
analytic$truncated <- as.integer(analytic$w_un < trunc_bounds[1] |
                                   analytic$w_un > trunc_bounds[2])

out_fit_main <- lm(f_out_main, data = analytic)
out_fit_gm <- lm(f_out_interact, data = analytic)

ests <- estimate_all(analytic)

# ---- Nonparametric bootstrap (resample participants, refit everything) ------------
n_boot <- 1000L
set.seed(20261218)
boot_mat <- matrix(NA_real_, nrow = n_boot, ncol = length(ests),
                   dimnames = list(NULL, names(ests)))
n_ok <- 0L
for (b in seq_len(n_boot)) {
  idx <- sample.int(nrow(analytic), size = nrow(analytic), replace = TRUE)
  db <- analytic[idx, ]
  res_b <- tryCatch(estimate_all(db), error = function(e) NULL)
  if (!is.null(res_b) && all(is.finite(res_b))) {
    n_ok <- n_ok + 1L
    boot_mat[n_ok, ] <- res_b
  }
}
if (n_ok < 950L) stop("Too few successful bootstrap replicates: ", n_ok)
boot_mat <- boot_mat[seq_len(n_ok), , drop = FALSE]

estimator_labels <- c(
  naive = "Naive (unadjusted)",
  ols = "OLS regression adjustment",
  iptw_ht = "IPTW (Horvitz-Thompson)",
  iptw_stabilized = "Stabilized IPTW (normalized)",
  iptw_truncated = "Truncated IPTW (1st/99th pct)",
  gcomp = "G-computation (interaction model)",
  aipw = "AIPW (doubly robust)"
)

est_results <- data.frame(
  estimator = names(ests),
  label = unname(estimator_labels[names(ests)]),
  estimate_kg = as.numeric(ests),
  se_boot = apply(boot_mat, 2, sd),
  ci_low = apply(boot_mat, 2, quantile, probs = 0.025),
  ci_high = apply(boot_mat, 2, quantile, probs = 0.975),
  ci_method = sprintf("percentile bootstrap (%d resamples; seed 20261218)", n_ok),
  stringsAsFactors = FALSE
)
write.csv(est_results, "outputs/tables/estimator_results.csv", row.names = FALSE)

boot_out <- data.frame(boot_id = seq_len(n_ok), boot_mat, check.names = FALSE)
write.csv(boot_out, "outputs/tables/bootstrap_estimates.csv", row.names = FALSE)

ps_out <- data.frame(
  seqn = analytic$seqn,
  qsmk = analytic$qsmk,
  wt82_71 = analytic$wt82_71,
  ps = analytic$ps,
  w_un = analytic$w_un,
  w_st = analytic$w_st,
  w_un_trunc = analytic$w_un_trunc,
  truncated = analytic$truncated
)
write.csv(ps_out, "outputs/tables/propensity_scores.csv", row.names = FALSE)

# ---- C-statistic (AUC) of the propensity model ------------------------------------
auc_rank <- function(y, score) {
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  r <- rank(score, ties.method = "average")
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
ps_auc <- auc_rank(analytic$qsmk, analytic$ps)

model_stats <- data.frame(
  metric = c("ps_model_auc", "ps_model_aic",
             "outcome_model_r2", "outcome_model_adj_r2", "outcome_resid_sd",
             "gcomp_model_r2", "gcomp_resid_sd",
             "trunc_lower", "trunc_upper", "n_truncated",
             "bootstrap_requested", "bootstrap_successful"),
  value = c(ps_auc, AIC(ps_fit),
            summary(out_fit_main)$r.squared, summary(out_fit_main)$adj.r.squared,
            summary(out_fit_main)$sigma,
            summary(out_fit_gm)$r.squared, summary(out_fit_gm)$sigma,
            trunc_bounds[1], trunc_bounds[2], sum(analytic$truncated),
            n_boot, n_ok),
  stringsAsFactors = FALSE
)
write.csv(model_stats, "outputs/tables/model_fit_stats.csv", row.names = FALSE)

cat("Point estimates (kg):\n")
print(round(est_results[, c("estimate_kg", "ci_low", "ci_high")], 3))
cat("Bootstrap successful:", n_ok, "of", n_boot, "\n")
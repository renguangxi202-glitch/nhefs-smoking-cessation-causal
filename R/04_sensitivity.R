# =============================================================================
# 04_sensitivity.R - (1) IPCW sensitivity for missing 1982 weight,
# (2) approximate E-value for unmeasured confounding,
# (3) exploratory subgroup AIPW analyses with influence-function SEs
# =============================================================================

if (!exists("analytic") || !exists("nhefs") || !exists("est_results")) {
  stop("Run this script through Rscript R/run_all.R (analysis objects not found).")
}

# ---- 1. IPCW sensitivity for censoring / missing 1982 weight ----------------------
f_cens <- as.formula(paste("obs_wt82 ~ qsmk +", paste(conf_terms, collapse = " + ")))

ipcw_point_fit <- glm(f_cens, data = nhefs, family = binomial())
p_obs_analytic <- predict(ipcw_point_fit, newdata = analytic, type = "response")
w_ipcw_comb <- analytic$w_un / p_obs_analytic
A <- analytic$qsmk
y <- analytic$wt82_71
ipcw_est <- sum(w_ipcw_comb * A * y) / sum(w_ipcw_comb * A) -
  sum(w_ipcw_comb * (1 - A) * y) / sum(w_ipcw_comb * (1 - A))

estimate_ipcw <- function(full_dat) {
  obs <- as.integer(!is.na(full_dat$wt82_71))
  cens_fit_b <- glm(f_cens, data = full_dat, family = binomial())
  p_all <- predict(cens_fit_b, newdata = full_dat, type = "response")
  dat <- full_dat[obs == 1, ]
  p_obs <- p_all[obs == 1]
  e <- as.numeric(fitted(glm(f_ps, data = dat, family = binomial())))
  if (any(e <= 0 | e >= 1) || any(p_obs <= 0 | p_obs > 1)) stop("invalid weights")
  w_b <- ifelse(dat$qsmk == 1, 1 / e, 1 / (1 - e)) / p_obs
  Ab <- dat$qsmk; yb <- dat$wt82_71
  sum(w_b * Ab * yb) / sum(w_b * Ab) - sum(w_b * (1 - Ab) * yb) / sum(w_b * (1 - Ab))
}

n_boot_ipcw <- 500L
set.seed(20261218)
ipcw_boot <- numeric(0)
for (b in seq_len(n_boot_ipcw)) {
  idx <- sample.int(nrow(nhefs), size = nrow(nhefs), replace = TRUE)
  res_b <- tryCatch(estimate_ipcw(nhefs[idx, ]), error = function(e) NULL)
  if (!is.null(res_b) && is.finite(res_b)) ipcw_boot <- c(ipcw_boot, res_b)
}
if (length(ipcw_boot) < 450L) stop("Too few successful IPCW bootstrap replicates.")
ipcw_ci <- as.numeric(quantile(ipcw_boot, probs = c(0.025, 0.975)))

primary_stab <- est_results[est_results$estimator == "iptw_stabilized", ]
ipcw_sensitivity <- data.frame(
  estimator = c("complete_case_stabilized_iptw", "ipcw_plus_iptw"),
  estimate_kg = c(primary_stab$estimate_kg, ipcw_est),
  se_boot = c(primary_stab$se_boot, sd(ipcw_boot)),
  ci_low = c(primary_stab$ci_low, ipcw_ci[1]),
  ci_high = c(primary_stab$ci_high, ipcw_ci[2]),
  n_used = c(nrow(analytic), nrow(analytic)),
  n_boot = c(1000L, length(ipcw_boot)),
  notes = c(
    "Primary complete-case analytic cohort (n = 1,566); stabilized IPTW.",
    "Censoring model for observing 1982 weight fitted in full cohort (n = 1,629); combined IPTW x IPCW weights among observed (n = 1,566)."
  ),
  stringsAsFactors = FALSE
)
write.csv(ipcw_sensitivity, "outputs/tables/ipcw_sensitivity.csv", row.names = FALSE)

cens_coef <- summary(ipcw_point_fit)$coefficients["qsmk", ]
censoring_qsmk <- data.frame(
  term = "qsmk in censoring model (observed 1982 weight)",
  estimate = unname(cens_coef["Estimate"]),
  se = unname(cens_coef["Std. Error"]),
  odds_ratio = exp(unname(cens_coef["Estimate"])),
  ci_low = exp(unname(cens_coef["Estimate"]) - qnorm(0.975) * unname(cens_coef["Std. Error"])),
  ci_high = exp(unname(cens_coef["Estimate"]) + qnorm(0.975) * unname(cens_coef["Std. Error"])),
  p_value = unname(cens_coef["Pr(>|z|)"]),
  p_obs_analytic_min = min(p_obs_analytic),
  p_obs_analytic_max = max(p_obs_analytic),
  p_obs_analytic_mean = mean(p_obs_analytic),
  stringsAsFactors = FALSE
)
write.csv(censoring_qsmk, "outputs/tables/censoring_model_qsmk.csv", row.names = FALSE)

# ---- 2. Approximate E-value for unmeasured confounding ----------------------------
# Continuous outcome: EValue::evalues.OLS uses the Chinn (2000) / VanderWeele (2017)
# approximate conversion from a mean difference to a risk-ratio scale.
sd_y <- sd(analytic$wt82_71)
sd_resid <- summary(out_fit_main)$sigma

ols_se <- summary(out_fit_main)$coefficients["qsmk", "Std. Error"]
ols_est <- unname(coef(out_fit_main)["qsmk"])
aipw_row <- est_results[est_results$estimator == "aipw", ]

extract_evalue <- function(est, se, sd_used) {
  ev <- EValue::evalues.OLS(est = est, se = se, sd = sd_used, delta = 1, true = 0)
  data.frame(
    rr_point = ev["RR", "point"],
    rr_ci_lower = ev["RR", "lower"],
    rr_ci_upper = ev["RR", "upper"],
    evalue_point = ev["E-values", "point"],
    evalue_ci = ev["E-values", "lower"],
    stringsAsFactors = FALSE
  )
}

evalue_tab <- rbind(
  data.frame(estimator = "ols_adjusted_conservative_sd_y",
             estimate_kg = ols_est, se = ols_se, sd_used = sd_y,
             extract_evalue(ols_est, ols_se, sd_y), stringsAsFactors = FALSE),
  data.frame(estimator = "ols_adjusted_residual_sd",
             estimate_kg = ols_est, se = ols_se, sd_used = sd_resid,
             extract_evalue(ols_est, ols_se, sd_resid), stringsAsFactors = FALSE),
  data.frame(estimator = "aipw_conservative_sd_y_approx",
             estimate_kg = aipw_row$estimate_kg, se = aipw_row$se_boot, sd_used = sd_y,
             extract_evalue(aipw_row$estimate_kg, aipw_row$se_boot, sd_y),
             stringsAsFactors = FALSE)
)
evalue_tab$sd_type <- c("SD(Y), conservative", "residual SD", "SD(Y), conservative")
evalue_tab$notes <- c(
  "Primary E-value; linear regression approximation for a continuous outcome.",
  "Less conservative variant using residual SD from the outcome model.",
  "Approximate E-value applied to the AIPW ATE and its bootstrap SE."
)
write.csv(evalue_tab, "outputs/tables/evalue_sensitivity.csv", row.names = FALSE)

# ---- 3. Exploratory subgroup analyses (AIPW within subgroup) ----------------------
sub <- analytic
sub$sex_group <- factor(ifelse(sub$sex == 1, "Female", "Male"),
                        levels = c("Male", "Female"))
sub$smoke_group <- factor(ifelse(sub$smokeintensity >= 20, ">=20 cig/day", "<20 cig/day"),
                          levels = c("<20 cig/day", ">=20 cig/day"))
sub$age_group <- factor(ifelse(sub$age >= 45, ">=45 years", "<45 years"),
                        levels = c("<45 years", ">=45 years"))

aipw_if_sub <- function(dat) {
  e <- as.numeric(fitted(glm(f_ps, data = dat, family = binomial())))
  if (any(e <= 0 | e >= 1)) stop("positivity issue in subgroup")
  of <- lm(f_out_main, data = dat)
  d1 <- dat; d1$qsmk <- 1
  d0 <- dat; d0$qsmk <- 0
  m1 <- predict(of, newdata = d1)
  m0 <- predict(of, newdata = d0)
  Ab <- dat$qsmk; yb <- dat$wt82_71
  psi <- m1 - m0 + Ab * (yb - m1) / e - (1 - Ab) * (yb - m0) / (1 - e)
  est <- mean(psi)
  se <- sd(psi) / sqrt(nrow(dat))
  c(est = est, se = se, low = est - qnorm(0.975) * se, high = est + qnorm(0.975) * se)
}

overall_aipw <- aipw_row$estimate_kg
grp_vars <- c(sex_group = "Sex", smoke_group = "Baseline smoking intensity",
              age_group = "Age at baseline")
sub_rows <- list()
for (v in names(grp_vars)) {
  for (lev in levels(sub[[v]])) {
    dat_s <- sub[sub[[v]] == lev, ]
    res_s <- aipw_if_sub(dat_s)
    sub_rows[[length(sub_rows) + 1L]] <- data.frame(
      subgroup_variable = grp_vars[[v]],
      level = lev,
      n = nrow(dat_s),
      n_treated = sum(dat_s$qsmk == 1),
      n_control = sum(dat_s$qsmk == 0),
      aipw_estimate_kg = unname(res_s["est"]),
      se_if = unname(res_s["se"]),
      ci_low = unname(res_s["low"]),
      ci_high = unname(res_s["high"]),
      overall_aipw_kg = overall_aipw,
      ci_method = "Wald 95% CI using AIPW influence-function SE (exploratory, pointwise)",
      stringsAsFactors = FALSE
    )
  }
}
subgroup_results <- do.call(rbind, sub_rows)
write.csv(subgroup_results, "outputs/tables/subgroup_results.csv", row.names = FALSE)

cat("IPCW + IPTW estimate:", round(ipcw_est, 3), "kg (95% bootstrap CI",
    round(ipcw_ci[1], 3), "to", round(ipcw_ci[2], 3), ")\n")
cat("E-value (OLS, conservative SD):", round(evalue_tab$evalue_point[1], 2),
    "| CI-bound E-value:", round(evalue_tab$evalue_ci[1], 2), "\n")
cat("Subgroup AIPW estimates:\n")
print(subgroup_results[, c("subgroup_variable", "level", "n", "aipw_estimate_kg", "ci_low", "ci_high")])
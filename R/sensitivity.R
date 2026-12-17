censoring_formula <- function() {
  stats::as.formula(paste("obs_wt82 ~ qsmk +",
                          paste(confounder_terms(), collapse = " + ")))
}

#' IPCW sensitivity analysis for missing 10-year weight
#'
#' Fits a logistic model for observing 1982 weight in the full NHEFS cohort
#' (n = 1,629), then combines unstabilized IPTW weights with inverse probability
#' of censoring weights (IPCW) among participants with observed weight. The
#' censoring model is refitted in every participant-level bootstrap resample.
#'
#' @param data NHEFS data frame (default: \code{nhefs}).
#' @param primary_estimates Optional data frame of primary estimator results
#'   (from \code{\link{summarise_effects}}); if supplied, the complete-case
#'   stabilized IPTW row is reused instead of re-bootstrapping it.
#' @param n_boot Number of bootstrap resamples for IPCW (default 500).
#' @param seed Random seed.
#' @param n_boot_complete Number of bootstrap resamples behind the primary
#'   complete-case stabilized IPTW row when \code{primary_estimates} is
#'   supplied (default 1,000).
#' @return A list with \code{table} (two-row sensitivity table),
#'   \code{censoring} (qsmk coefficient in the censoring model),
#'   \code{bootstrap} (numeric vector of IPCW bootstrap estimates) and
#'   \code{n_successful}.
#' @export
#' @examples
#' \donttest{
#' ipcw <- ipcw_sensitivity(n_boot = 20, seed = 1)
#' ipcw$table
#' }
ipcw_sensitivity <- function(data = nhefs, primary_estimates = NULL,
                             n_boot = 500L, seed = 20261218L,
                             n_boot_complete = 1000L) {
  full <- prepare_nhefs(data)
  n_boot <- as.integer(n_boot)
  if (is.na(n_boot) || n_boot < 1L) stop("`n_boot` must be a positive integer.")
  conf_vars <- c("qsmk", nhefs_confounders())
  cc_core <- stats::complete.cases(full[, conf_vars, drop = FALSE])
  full_core <- full[cc_core, , drop = FALSE]
  obs_vec <- as.integer(!is.na(full_core$wt82_71))

  f_cens <- censoring_formula()
  cens_fit <- stats::glm(f_cens, data = full_core, family = stats::binomial())
  analytic <- analytic_cohort(full_core)
  p_obs_analytic <- as.numeric(stats::predict(cens_fit, newdata = analytic,
                                              type = "response"))

  weighted <- add_iptw_weights(analytic)
  w_comb <- weighted$w_un / p_obs_analytic
  A <- analytic$qsmk
  y <- analytic$wt82_71
  ipcw_est <- sum(w_comb * A * y) / sum(w_comb * A) -
    sum(w_comb * (1 - A) * y) / sum(w_comb * (1 - A))

  estimate_ipcw <- function(full_dat) {
    full_dat <- prepare_nhefs(full_dat)
    cc <- stats::complete.cases(full_dat[, conf_vars, drop = FALSE])
    fd <- full_dat[cc, , drop = FALSE]
    obs_b <- as.integer(!is.na(fd$wt82_71))
    cens_fit_b <- stats::glm(f_cens, data = fd, family = stats::binomial())
    p_all <- as.numeric(stats::predict(cens_fit_b, newdata = fd, type = "response"))
    dat <- fd[obs_b == 1, , drop = FALSE]
    p_obs <- p_all[obs_b == 1]
    e <- as.numeric(stats::fitted(stats::glm(ps_formula(), data = dat,
                                             family = stats::binomial())))
    if (any(!is.finite(e)) || any(e <= 0 | e >= 1) ||
        any(!is.finite(p_obs)) || any(p_obs <= 0 | p_obs > 1)) {
      stop("Invalid IPCW or propensity weights in resample.")
    }
    w_b <- ifelse(dat$qsmk == 1, 1 / e, 1 / (1 - e)) / p_obs
    Ab <- dat$qsmk
    yb <- dat$wt82_71
    sum(w_b * Ab * yb) / sum(w_b * Ab) -
      sum(w_b * (1 - Ab) * yb) / sum(w_b * (1 - Ab))
  }

  set.seed(as.integer(seed))
  ipcw_boot <- numeric(0)
  for (b in seq_len(n_boot)) {
    idx <- sample.int(nrow(full_core), size = nrow(full_core), replace = TRUE)
    res_b <- tryCatch(estimate_ipcw(full_core[idx, , drop = FALSE]),
                      error = function(e) NULL)
    if (!is.null(res_b) && is.finite(res_b)) {
      ipcw_boot <- c(ipcw_boot, res_b)
    }
  }
  if (length(ipcw_boot) < max(1L, floor(0.9 * n_boot))) {
    stop("Too few successful IPCW bootstrap replicates: ",
         length(ipcw_boot), " of ", n_boot)
  }
  ipcw_ci <- as.numeric(stats::quantile(ipcw_boot, probs = c(0.025, 0.975)))

  if (is.null(primary_estimates)) {
    boot_primary <- bootstrap_effects(analytic, n_boot = n_boot, seed = seed)
    primary_est <- estimate_fast_estimators(analytic)["iptw_stabilized"]
    primary_se <- stats::sd(boot_primary$iptw_stabilized)
    primary_ci <- as.numeric(stats::quantile(boot_primary$iptw_stabilized,
                                             probs = c(0.025, 0.975)))
    n_boot_complete <- nrow(boot_primary)
  } else {
    if (!all(c("estimator", "estimate_kg", "se", "ci_low", "ci_high") %in%
             names(primary_estimates))) {
      stop("`primary_estimates` must be the `estimates` table from `summarise_effects()`.")
    }
    row_primary <- primary_estimates[primary_estimates$estimator == "iptw_stabilized", ,
                                     drop = FALSE]
    if (nrow(row_primary) != 1L) {
      stop("Could not find a unique `iptw_stabilized` row in `primary_estimates`.")
    }
    primary_est <- row_primary$estimate_kg
    primary_se <- row_primary$se
    primary_ci <- c(row_primary$ci_low, row_primary$ci_high)
    n_boot_complete <- as.integer(n_boot_complete)
  }

  ipcw_sensitivity <- data.frame(
    estimator = c("complete_case_stabilized_iptw", "ipcw_plus_iptw"),
    estimate_kg = c(primary_est, ipcw_est),
    se = c(primary_se, stats::sd(ipcw_boot)),
    ci_low = c(primary_ci[1], ipcw_ci[1]),
    ci_high = c(primary_ci[2], ipcw_ci[2]),
    n_used = c(nrow(analytic), nrow(analytic)),
    n_boot = c(n_boot_complete, length(ipcw_boot)),
    notes = c(
      sprintf("Primary complete-case analytic cohort (n = %s); stabilized IPTW.", nrow(analytic)),
      sprintf(paste("Censoring model for observing 1982 weight fitted in full cohort",
                    "(n = %s); combined IPTW x IPCW weights among observed (n = %s)."),
              nrow(full_core), nrow(analytic))
    ),
    stringsAsFactors = FALSE
  )

  cens_coef <- summary(cens_fit)$coefficients["qsmk", ]
  z <- stats::qnorm(0.975)
  censoring_qsmk <- data.frame(
    term = "qsmk in censoring model (observed 1982 weight)",
    estimate = unname(cens_coef["Estimate"]),
    se = unname(cens_coef["Std. Error"]),
    odds_ratio = exp(unname(cens_coef["Estimate"])),
    ci_low = exp(unname(cens_coef["Estimate"]) - z * unname(cens_coef["Std. Error"])),
    ci_high = exp(unname(cens_coef["Estimate"]) + z * unname(cens_coef["Std. Error"])),
    p_value = unname(cens_coef["Pr(>|z|)"]),
    p_obs_analytic_min = min(p_obs_analytic),
    p_obs_analytic_max = max(p_obs_analytic),
    p_obs_analytic_mean = mean(p_obs_analytic),
    stringsAsFactors = FALSE
  )

  list(table = ipcw_sensitivity, censoring = censoring_qsmk,
       bootstrap = ipcw_boot, n_successful = length(ipcw_boot))
}

#' Approximate E-values for unmeasured confounding
#'
#' Computes E-values for the OLS and AIPW estimates using
#' \code{EValue::evalues.OLS}, which treats a continuous mean difference on an
#' approximate risk-ratio scale (Chinn, 2000; VanderWeele & Ding, 2017).
#' Two standard-deviation choices are reported for OLS: the marginal SD of
#' weight change (conservative) and the residual SD.
#'
#' @param data Analytic cohort from \code{\link{analytic_cohort}}.
#' @param aipw_estimate Optional AIPW point estimate; computed if \code{NULL}.
#' @param aipw_se Optional standard error for AIPW; computed from the
#'   influence function if \code{NULL}.
#' @return A data frame with three rows (two OLS variants, one AIPW variant).
#' @export
#' @examples
#' \donttest{
#' ev <- evalue_sensitivity()
#' ev
#' }
evalue_sensitivity <- function(data = analytic_cohort(),
                               aipw_estimate = NULL, aipw_se = NULL) {
  if (!requireNamespace("EValue", quietly = TRUE)) {
    stop("The `EValue` package is required for `evalue_sensitivity()`.")
  }
  dat <- ensure_analytic(data)
  out_fit_main <- stats::lm(outcome_formula(), data = dat)
  sd_y <- stats::sd(dat$wt82_71)
  sd_resid <- summary(out_fit_main)$sigma
  ols_coef <- summary(out_fit_main)$coefficients["qsmk", ]
  ols_est <- unname(ols_coef["Estimate"])
  ols_se <- unname(ols_coef["Std. Error"])

  if (is.null(aipw_estimate) || is.null(aipw_se)) {
    a <- aipw_if(dat)
    if (is.null(aipw_estimate)) aipw_estimate <- a$estimate
    if (is.null(aipw_se)) aipw_se <- a$se
  }

  extract_evalue <- function(est, se, sd_used) {
    ev <- EValue::evalues.OLS(est = est, se = se, sd = sd_used,
                              delta = 1, true = 0)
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
               estimate_kg = aipw_estimate, se = aipw_se, sd_used = sd_y,
               extract_evalue(aipw_estimate, aipw_se, sd_y),
               stringsAsFactors = FALSE)
  )
  evalue_tab$sd_type <- c("SD(Y), conservative", "residual SD", "SD(Y), conservative")
  evalue_tab$notes <- c(
    "Primary E-value; linear regression approximation for a continuous outcome.",
    "Less conservative variant using residual SD from the outcome model.",
    "Approximate E-value applied to the AIPW ATE and its SE."
  )
  rownames(evalue_tab) <- NULL
  evalue_tab
}

#' Exploratory subgroup AIPW analyses
#'
#' Estimates subgroup-specific AIPW effects of smoking cessation within sex,
#' baseline smoking intensity (<20 vs >=20 cig/day) and age (<45 vs >=45 years)
#' strata, with pointwise Wald 95% CIs from the AIPW influence function.
#'
#' @param data Analytic cohort from \code{\link{analytic_cohort}}.
#' @return A data frame with six subgroup rows.
#' @export
#' @examples
#' \donttest{
#' sg <- subgroup_analysis()
#' sg[, c("subgroup_variable", "level", "aipw_estimate_kg")]
#' }
subgroup_analysis <- function(data = analytic_cohort()) {
  dat <- ensure_analytic(data)
  sub <- dat
  sub$sex_group <- factor(ifelse(sub$sex == 1, "Female", "Male"),
                          levels = c("Male", "Female"))
  sub$smoke_group <- factor(ifelse(sub$smokeintensity >= 20, ">=20 cig/day", "<20 cig/day"),
                            levels = c("<20 cig/day", ">=20 cig/day"))
  sub$age_group <- factor(ifelse(sub$age >= 45, ">=45 years", "<45 years"),
                          levels = c("<45 years", ">=45 years"))

  overall_aipw <- aipw_if(dat)$estimate
  grp_vars <- c(sex_group = "Sex", smoke_group = "Baseline smoking intensity",
                age_group = "Age at baseline")
  sub_rows <- list()
  for (v in names(grp_vars)) {
    for (lev in levels(sub[[v]])) {
      dat_s <- sub[sub[[v]] == lev, , drop = FALSE]
      res_s <- aipw_if(dat_s)
      sub_rows[[length(sub_rows) + 1L]] <- data.frame(
        subgroup_variable = grp_vars[[v]],
        level = lev,
        n = nrow(dat_s),
        n_treated = sum(dat_s$qsmk == 1),
        n_control = sum(dat_s$qsmk == 0),
        aipw_estimate_kg = res_s$estimate,
        se_if = res_s$se,
        ci_low = res_s$ci_low,
        ci_high = res_s$ci_high,
        overall_aipw_kg = overall_aipw,
        ci_method = "Wald 95% CI using AIPW influence-function SE (exploratory, pointwise)",
        stringsAsFactors = FALSE
      )
    }
  }
  out <- do.call(rbind, sub_rows)
  rownames(out) <- NULL
  out
}
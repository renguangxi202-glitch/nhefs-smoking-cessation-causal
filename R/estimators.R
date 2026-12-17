nhefs_estimator_labels <- c(
  naive = "Naive (unadjusted)",
  ols = "OLS regression adjustment",
  iptw_ht = "IPTW (Horvitz-Thompson)",
  iptw_stabilized = "Stabilized IPTW (normalized)",
  iptw_truncated = "Truncated IPTW (1st/99th pct)",
  gcomp = "G-computation (interaction model)",
  aipw = "AIPW (doubly robust)",
  tmle = "TMLE (Gaussian linear fluctuation)",
  dml = "Cross-fitted DML (random forest)"
)

fast_estimator_names <- function() {
  c("naive", "ols", "iptw_ht", "iptw_stabilized", "iptw_truncated",
    "gcomp", "aipw", "tmle")
}

estimate_fast_estimators <- function(data) {
  data <- ensure_analytic(data)
  A <- data$qsmk
  y <- data$wt82_71

  ps_fit <- stats::glm(ps_formula(), data = data, family = stats::binomial())
  e <- as.numeric(stats::fitted(ps_fit))
  if (any(!is.finite(e)) || any(e <= 0 | e >= 1)) {
    stop("Propensity score outside (0, 1): positivity violation in resample.")
  }
  pbar <- mean(A)
  w_un <- ifelse(A == 1, 1 / e, 1 / (1 - e))
  w_st <- ifelse(A == 1, pbar / e, (1 - pbar) / (1 - e))
  q <- as.numeric(stats::quantile(w_un, probs = c(0.01, 0.99),
                                  names = FALSE, type = 7))
  w_tr <- pmin(pmax(w_un, q[1]), q[2])

  out_fit <- stats::lm(outcome_formula(), data = data)
  ols_est <- unname(stats::coef(out_fit)["qsmk"])
  d1 <- data; d1$qsmk <- 1
  d0 <- data; d0$qsmk <- 0
  m1_main <- stats::predict(out_fit, newdata = d1)
  m0_main <- stats::predict(out_fit, newdata = d0)

  gm_fit <- stats::lm(gcomp_formula(), data = data)
  m1_gm <- stats::predict(gm_fit, newdata = d1)
  m0_gm <- stats::predict(gm_fit, newdata = d0)

  # Gaussian TMLE with linear fluctuation around the main-terms outcome model
  Qobs <- ifelse(A == 1, m1_main, m0_main)
  H <- A / e - (1 - A) / (1 - e)
  denom <- sum(H^2)
  if (!is.finite(denom) || denom <= 0) stop("Invalid TMLE fluctuation denominator.")
  eps <- sum(H * (y - Qobs)) / denom
  Q1_star <- m1_main + eps / e
  Q0_star <- m0_main - eps / (1 - e)
  tmle_est <- mean(Q1_star - Q0_star)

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
                  (1 - A) * (y - m0_main) / (1 - e)),
    tmle = tmle_est
  )
}

aipw_if <- function(data) {
  data <- ensure_analytic(data)
  A <- data$qsmk
  y <- data$wt82_71
  e <- as.numeric(stats::fitted(stats::glm(ps_formula(), data = data,
                                            family = stats::binomial())))
  if (any(!is.finite(e)) || any(e <= 0 | e >= 1)) {
    stop("Propensity score outside (0, 1).")
  }
  out_fit <- stats::lm(outcome_formula(), data = data)
  d1 <- data; d1$qsmk <- 1
  d0 <- data; d0$qsmk <- 0
  m1 <- stats::predict(out_fit, newdata = d1)
  m0 <- stats::predict(out_fit, newdata = d0)
  psi <- m1 - m0 + A * (y - m1) / e - (1 - A) * (y - m0) / (1 - e)
  est <- mean(psi)
  se <- stats::sd(psi) / sqrt(nrow(data))
  z <- stats::qnorm(0.975)
  list(estimate = est, se = se,
       ci_low = est - z * se, ci_high = est + z * se)
}

#' Targeted maximum likelihood estimation (TMLE) for the ATE
#'
#' Implements Gaussian TMLE for a continuous outcome with a logistic
#' propensity-score model and a main-terms linear outcome model. The outcome
#' regression is fluctuated along the clever covariate
#' \eqn{H(A, X) = A / e(X) - (1 - A) / (1 - e(X))}; inference uses the
#' efficient influence function. This is the TMLE counterpart to
#' \code{\link{summarise_effects}(include_dml = FALSE)}.
#'
#' @param data Analytic cohort from \code{\link{analytic_cohort}}.
#' @return A list with components \code{estimate}, \code{se}, \code{ci_low},
#'   \code{ci_high} and \code{epsilon}.
#' @export
#' @examples
#' dat <- analytic_cohort()
#' tmle_effect(dat)
tmle_effect <- function(data = analytic_cohort()) {
  data <- ensure_analytic(data)
  A <- data$qsmk
  y <- data$wt82_71
  e <- as.numeric(stats::fitted(stats::glm(ps_formula(), data = data,
                                            family = stats::binomial())))
  if (any(!is.finite(e)) || any(e <= 0 | e >= 1)) {
    stop("Propensity score outside (0, 1).")
  }
  out_fit <- stats::lm(outcome_formula(), data = data)
  d1 <- data; d1$qsmk <- 1
  d0 <- data; d0$qsmk <- 0
  Q1 <- stats::predict(out_fit, newdata = d1)
  Q0 <- stats::predict(out_fit, newdata = d0)
  Qobs <- ifelse(A == 1, Q1, Q0)
  H <- A / e - (1 - A) / (1 - e)
  eps <- sum(H * (y - Qobs)) / sum(H^2)
  Q1_star <- Q1 + eps / e
  Q0_star <- Q0 - eps / (1 - e)
  tau <- mean(Q1_star - Q0_star)
  Qobs_star <- Qobs + eps * H
  D <- H * (y - Qobs_star) + Q1_star - Q0_star - tau
  se <- stats::sd(D) / sqrt(nrow(data))
  z <- stats::qnorm(0.975)
  list(estimate = tau, se = se,
       ci_low = tau - z * se, ci_high = tau + z * se,
       epsilon = eps)
}

#' Participant-level bootstrap for the fast estimators
#'
#' Resamples participants with replacement and refits the propensity-score
#' model, weights (including re-computed 1st/99th truncation bounds) and
#' outcome models in every resample. Returns bootstrap draws for the naive,
#' OLS, IPTW, g-computation, AIPW and TMLE estimators. DML is excluded here
#' because its cross-fitted random forests are evaluated once in
#' \code{\link{summarise_effects}} with influence-function inference.
#'
#' @param data Analytic cohort from \code{\link{analytic_cohort}}.
#' @param n_boot Number of bootstrap resamples (default 1,000).
#' @param seed Random seed for fold assignment and resampling.
#' @return A data frame of bootstrap draws with an integer \code{boot_id}
#'   column and one column per estimator.
#' @export
#' @examples
#' dat <- analytic_cohort()
#' draws <- bootstrap_effects(dat, n_boot = 20, seed = 1)
#' dim(draws)
bootstrap_effects <- function(data = analytic_cohort(), n_boot = 1000L,
                              seed = 20261218L) {
  data <- ensure_analytic(data)
  n_boot <- as.integer(n_boot)
  if (is.na(n_boot) || n_boot < 1L) stop("`n_boot` must be a positive integer.")
  est_names <- fast_estimator_names()
  mat <- matrix(NA_real_, nrow = n_boot, ncol = length(est_names),
                dimnames = list(NULL, est_names))
  set.seed(as.integer(seed))
  n_ok <- 0L
  for (b in seq_len(n_boot)) {
    idx <- sample.int(nrow(data), size = nrow(data), replace = TRUE)
    res_b <- tryCatch(estimate_fast_estimators(data[idx, , drop = FALSE]),
                      error = function(e) NULL)
    if (!is.null(res_b) && all(is.finite(res_b))) {
      n_ok <- n_ok + 1L
      mat[n_ok, ] <- res_b
    }
  }
  if (n_ok < max(1L, floor(0.95 * n_boot))) {
    stop("Too few successful bootstrap replicates: ", n_ok, " of ", n_boot)
  }
  out <- data.frame(boot_id = seq_len(n_ok), mat[seq_len(n_ok), , drop = FALSE],
                    check.names = FALSE)
  attr(out, "n_requested") <- n_boot
  attr(out, "n_successful") <- n_ok
  out
}

#' Point estimates for all causal estimators
#'
#' Computes point estimates for the naive difference, OLS regression
#' adjustment, Horvitz-Thompson IPTW, normalized stabilized IPTW, truncated
#' IPTW, g-computation, AIPW, TMLE and (optionally) cross-fitted DML with
#' random-forest nuisance learners.
#'
#' @param data Analytic cohort from \code{\link{analytic_cohort}}.
#' @param include_dml Logical; include cross-fitted DML (default \code{TRUE}).
#' @param dml_folds Number of cross-fitting folds for DML (default 5).
#' @param dml_trees Number of random-forest trees for DML (default 500).
#' @param seed Random seed for DML fold assignment and forests.
#' @return A data frame with columns \code{estimator}, \code{label} and
#'   \code{estimate_kg}.
#' @export
#' @examples
#' dat <- analytic_cohort()
#' estimate_effects(dat, include_dml = FALSE)
estimate_effects <- function(data = analytic_cohort(), include_dml = TRUE,
                             dml_folds = 5L, dml_trees = 500L,
                             seed = 20261218L) {
  data <- ensure_analytic(data)
  fast <- estimate_fast_estimators(data)
  out <- data.frame(
    estimator = names(fast),
    label = unname(nhefs_estimator_labels[names(fast)]),
    estimate_kg = as.numeric(fast),
    stringsAsFactors = FALSE
  )
  if (isTRUE(include_dml)) {
    dml <- dml_effect(data, n_folds = dml_folds, n_trees = dml_trees,
                      seed = seed)
    out <- rbind(out, data.frame(
      estimator = "dml",
      label = unname(nhefs_estimator_labels["dml"]),
      estimate_kg = dml$estimate,
      stringsAsFactors = FALSE
    ))
  }
  rownames(out) <- NULL
  out
}

#' Summarise the estimator comparison with confidence intervals
#'
#' Computes all nine estimators and returns a comparison table with 95% CIs:
#' percentile bootstrap intervals (1,000 resamples by default) for the eight
#' fast estimators and a Wald interval based on the cross-fitted DML influence
#' function for DML.
#'
#' @param data Analytic cohort from \code{\link{analytic_cohort}}.
#' @param n_boot Number of bootstrap resamples for the fast estimators.
#' @param seed Random seed for bootstrap and DML.
#' @param include_dml Logical; include cross-fitted DML (default \code{TRUE}).
#' @param dml_folds Number of cross-fitting folds for DML.
#' @param dml_trees Number of random-forest trees for DML.
#' @return A list with \code{estimates} (data frame), \code{bootstrap_draws}
#'   (data frame), \code{n_boot_requested}, \code{n_boot_successful} and
#'   \code{dml} (list or \code{NULL}).
#' @export
#' @examples
#' dat <- analytic_cohort()
#' res <- summarise_effects(dat, n_boot = 20, include_dml = FALSE, seed = 1)
#' res$estimates
summarise_effects <- function(data = analytic_cohort(), n_boot = 1000L,
                              seed = 20261218L, include_dml = TRUE,
                              dml_folds = 5L, dml_trees = 500L) {
  data <- ensure_analytic(data)
  n_boot <- as.integer(n_boot)
  fast <- estimate_fast_estimators(data)
  boot <- bootstrap_effects(data, n_boot = n_boot, seed = seed)
  fast_names <- names(fast)
  boot_mat <- as.matrix(boot[, fast_names, drop = FALSE])
  est <- data.frame(
    estimator = fast_names,
    label = unname(nhefs_estimator_labels[fast_names]),
    estimate_kg = as.numeric(fast),
    se = apply(boot_mat, 2, stats::sd),
    ci_low = apply(boot_mat, 2, stats::quantile, probs = 0.025),
    ci_high = apply(boot_mat, 2, stats::quantile, probs = 0.975),
    ci_method = sprintf("percentile bootstrap (%d resamples; seed %d)",
                        nrow(boot), as.integer(seed)),
    stringsAsFactors = FALSE
  )
  dml <- NULL
  if (isTRUE(include_dml)) {
    dml <- dml_effect(data, n_folds = dml_folds, n_trees = dml_trees,
                      seed = seed)
    est <- rbind(est, data.frame(
      estimator = "dml",
      label = unname(nhefs_estimator_labels["dml"]),
      estimate_kg = dml$estimate,
      se = dml$se,
      ci_low = dml$ci_low,
      ci_high = dml$ci_high,
      ci_method = "Wald 95% CI using cross-fitted DML influence-function SE",
      stringsAsFactors = FALSE
    ))
  }
  rownames(est) <- NULL
  list(estimates = est, bootstrap_draws = boot,
       n_boot_requested = n_boot, n_boot_successful = nrow(boot),
       dml = dml)
}
#' Fit the propensity-score model
#'
#' Fits a logistic regression for quitting smoking on the pre-specified baseline
#' confounders (including quadratic terms for age, smoking intensity, smoking
#' years and baseline weight).
#'
#' @param data Analytic cohort from \code{\link{analytic_cohort}}.
#' @return A fitted \code{glm} object.
#' @export
#' @examples
#' dat <- analytic_cohort()
#' ps_fit <- fit_propensity_score(dat)
#' summary(ps_fit)$coefficients["sex", ]
fit_propensity_score <- function(data = analytic_cohort()) {
  data <- ensure_analytic(data)
  stats::glm(ps_formula(), data = data, family = stats::binomial())
}

#' Add propensity scores and IPTW weights
#'
#' Adds the estimated propensity score, unstabilized ATE weights, normalized
#' stabilized ATE weights, 1st/99th-percentile truncated unstabilized weights,
#' and a truncation indicator to an analytic cohort.
#'
#' @param data Analytic cohort from \code{\link{analytic_cohort}}.
#' @return The input data frame with columns \code{ps}, \code{w_un},
#'   \code{w_st}, \code{w_un_trunc} and \code{truncated}.
#' @export
#' @examples
#' head(add_iptw_weights()[, c("qsmk", "ps", "w_un", "w_st")])
add_iptw_weights <- function(data = analytic_cohort()) {
  data <- ensure_analytic(data)
  ps_fit <- stats::glm(ps_formula(), data = data, family = stats::binomial())
  e <- as.numeric(stats::fitted(ps_fit))
  if (any(!is.finite(e)) || any(e <= 0 | e >= 1)) {
    stop("Propensity scores must lie strictly inside (0, 1).")
  }
  A <- data$qsmk
  pbar <- mean(A)
  w_un <- ifelse(A == 1, 1 / e, 1 / (1 - e))
  w_st <- ifelse(A == 1, pbar / e, (1 - pbar) / (1 - e))
  bounds <- as.numeric(stats::quantile(w_un, probs = c(0.01, 0.99),
                                       names = FALSE, type = 7))
  w_tr <- pmin(pmax(w_un, bounds[1]), bounds[2])
  data$ps <- e
  data$w_un <- w_un
  data$w_st <- w_st
  data$w_un_trunc <- w_tr
  data$truncated <- as.integer(w_un < bounds[1] | w_un > bounds[2])
  data
}

#' Effective sample size of a weight vector
#'
#' Computes Kish's effective sample size, \eqn{(\sum w_i)^2 / \sum w_i^2}.
#'
#' @param weights Positive numeric vector of weights.
#' @return A scalar effective sample size.
#' @export
#' @examples
#' effective_sample_size(c(1, 1, 2, 2))
effective_sample_size <- function(weights) {
  weights <- as.numeric(weights)
  if (length(weights) == 0L || any(!is.finite(weights)) || any(weights < 0)) {
    stop("`weights` must be a non-empty, finite, non-negative numeric vector.")
  }
  sum(weights)^2 / sum(weights^2)
}
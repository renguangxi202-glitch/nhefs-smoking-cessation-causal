beta_moments <- function(mean, sd) {
  if (!is.numeric(mean) || length(mean) != 1L || mean <= 0 || mean >= 1) {
    stop("`p0_mean` must be in (0, 1).")
  }
  if (!is.numeric(sd) || length(sd) != 1L || sd <= 0) {
    stop("`p0_sd` must be positive.")
  }
  if (sd^2 >= mean * (1 - mean)) {
    stop("`p0_sd` is too large for Beta moments with this mean.")
  }
  v <- mean * (1 - mean) / sd^2 - 1
  c(alpha = mean * v, beta = (1 - mean) * v)
}

p1_from_or <- function(p0, or_au) {
  odds <- (p0 / (1 - p0)) * or_au
  odds / (1 + odds)
}

#' Quantitative bias analysis for unmeasured confounding
#'
#' Implements a simple binary-unmeasured-confounder bias analysis for the
#' smoking-cessation weight-change ATE. If \eqn{U} is a binary unmeasured
#' confounder with prevalence \eqn{p_0} in the untreated group, prevalence
#' \eqn{p_1} in the treated group given by
#' \eqn{OR_{AU} = p_1(1-p_0) / (p_0(1-p_1))}, and effect \eqn{\delta_Y} on
#' 10-year weight change, the approximate confounding bias is
#' \eqn{\delta_Y (p_1 - p_0)}. A deterministic scenario grid and a
#' probabilistic Monte Carlo analysis are returned.
#'
#' @param data Analytic cohort from \code{\link{analytic_cohort}}; used to
#'   compute the AIPW estimate and influence-function SE when \code{tau_hat}
#'   or \code{se_tau} are not supplied.
#' @param tau_hat Observed ATE estimate (default: AIPW estimate).
#' @param se_tau Standard error of \code{tau_hat} (default: AIPW
#'   influence-function SE).
#' @param tau_ci Optional two-element confidence interval for \code{tau_hat};
#'   if \code{NULL}, a Wald interval using \code{se_tau} is used.
#' @param n_sim Number of probabilistic bias draws (default 2,000).
#' @param seed Random seed for probabilistic draws.
#' @param p0_scenario Untreated-group prevalence of \code{U} for the
#'   deterministic grid (default 0.30).
#' @param or_scenarios Odds ratios for \code{U} and treatment in the
#'   deterministic grid.
#' @param delta_scenarios Effects of \code{U} on 10-year weight change (kg)
#'   in the deterministic grid.
#' @param p0_mean Mean of the Beta prior for \code{p0} (default 0.30).
#' @param p0_sd SD of the Beta prior for \code{p0} (default 0.08).
#' @param or_median Median odds ratio for \code{U} and treatment (default 2.0).
#' @param or_logsd SD of \code{log(OR)} on the log scale (default 0.25).
#' @param delta_median Median effect of \code{U} on weight change, kg
#'   (default 1.0).
#' @param delta_logsd SD of \code{log(delta_Y)} (default 0.5).
#' @return A list with \code{grid} (deterministic scenarios), \code{draws}
#'   (probabilistic draws) and \code{summary} (probabilistic summary table).
#' @export
#' @examples
#' dat <- analytic_cohort()
#' \donttest{
#' qba <- quantitative_bias_analysis(dat, n_sim = 500, seed = 1)
#' head(qba$grid)
#' qba$summary
#' }
quantitative_bias_analysis <- function(data = analytic_cohort(),
                                       tau_hat = NULL, se_tau = NULL,
                                       tau_ci = NULL, n_sim = 2000L,
                                       seed = 20261218L,
                                       p0_scenario = 0.30,
                                       or_scenarios = c(1.5, 2.0, 2.5, 3.0),
                                       delta_scenarios = c(0.5, 1.0, 2.0),
                                       p0_mean = 0.30, p0_sd = 0.08,
                                       or_median = 2.0, or_logsd = 0.25,
                                       delta_median = 1.0, delta_logsd = 0.5) {
  if (is.null(tau_hat) || is.null(se_tau)) {
    ai <- aipw_if(data)
    if (is.null(tau_hat)) tau_hat <- ai$estimate
    if (is.null(se_tau)) se_tau <- ai$se
  }
  if (!is.finite(tau_hat) || !is.finite(se_tau) || se_tau <= 0) {
    stop("`tau_hat` must be finite and `se_tau` must be positive.")
  }
  if (is.null(tau_ci)) {
    z <- stats::qnorm(0.975)
    tau_ci <- c(tau_hat - z * se_tau, tau_hat + z * se_tau)
  }
  if (length(tau_ci) != 2L || any(!is.finite(tau_ci)) || tau_ci[1] > tau_ci[2]) {
    stop("`tau_ci` must be a finite two-element vector with lower <= upper.")
  }
  n_sim <- as.integer(n_sim)
  if (is.na(n_sim) || n_sim < 1L) stop("`n_sim` must be a positive integer.")
  if (!is.numeric(p0_scenario) || length(p0_scenario) != 1L ||
      p0_scenario <= 0 || p0_scenario >= 1) {
    stop("`p0_scenario` must be in (0, 1).")
  }
  if (any(!is.finite(or_scenarios)) || any(or_scenarios <= 0)) {
    stop("`or_scenarios` must be positive.")
  }
  if (any(!is.finite(delta_scenarios))) stop("`delta_scenarios` must be finite.")

  # Deterministic scenario grid
  grid <- expand.grid(
    p0 = p0_scenario,
    or_au = or_scenarios,
    delta_y = delta_scenarios,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  grid$p1 <- p1_from_or(grid$p0, grid$or_au)
  grid$bias_kg <- grid$delta_y * (grid$p1 - grid$p0)
  grid$adjusted_estimate_kg <- tau_hat - grid$bias_kg
  grid$adjusted_ci_low <- tau_ci[1] - grid$bias_kg
  grid$adjusted_ci_high <- tau_ci[2] - grid$bias_kg
  grid$pct_bias_of_estimate <- 100 * grid$bias_kg / tau_hat
  grid$ci_excludes_null <- grid$adjusted_ci_low > 0 | grid$adjusted_ci_high < 0
  grid <- grid[, c("p0", "or_au", "p1", "delta_y", "bias_kg",
                   "adjusted_estimate_kg", "adjusted_ci_low", "adjusted_ci_high",
                   "pct_bias_of_estimate", "ci_excludes_null")]

  # Probabilistic bias analysis
  ab <- beta_moments(p0_mean, p0_sd)
  if (!is.finite(or_median) || or_median <= 0 || !is.finite(or_logsd) || or_logsd <= 0) {
    stop("`or_median` must be positive and `or_logsd` positive.")
  }
  if (!is.finite(delta_median) || delta_median <= 0 ||
      !is.finite(delta_logsd) || delta_logsd <= 0) {
    stop("`delta_median` must be positive and `delta_logsd` positive.")
  }
  set.seed(as.integer(seed))
  p0_draw <- stats::rbeta(n_sim, shape1 = ab["alpha"], shape2 = ab["beta"])
  or_draw <- exp(stats::rnorm(n_sim, mean = log(or_median), sd = or_logsd))
  delta_draw <- stats::rlnorm(n_sim, meanlog = log(delta_median), sdlog = delta_logsd)
  tau_draw <- stats::rnorm(n_sim, mean = tau_hat, sd = se_tau)
  p1_draw <- p1_from_or(p0_draw, or_draw)
  bias_draw <- delta_draw * (p1_draw - p0_draw)
  adjusted_draw <- tau_draw - bias_draw

  draws <- data.frame(
    draw_id = seq_len(n_sim),
    p0_u = p0_draw,
    odds_ratio_u = or_draw,
    delta_y_u = delta_draw,
    p1_u = p1_draw,
    bias_kg = bias_draw,
    tau_draw_kg = tau_draw,
    adjusted_estimate_kg = adjusted_draw,
    stringsAsFactors = FALSE
  )

  q_bias <- as.numeric(stats::quantile(bias_draw, probs = c(0.025, 0.975), names = FALSE))
  q_adj <- as.numeric(stats::quantile(adjusted_draw, probs = c(0.025, 0.975), names = FALSE))
  summary_tab <- data.frame(
    metric = c(
      "observed_aipw_kg", "se_tau", "n_sim",
      "p0_mean_prior", "p0_sd_prior", "or_median_prior", "delta_median_prior",
      "probabilistic_bias_mean_kg", "probabilistic_bias_median_kg",
      "probabilistic_bias_ci_low", "probabilistic_bias_ci_high",
      "adjusted_mean_kg", "adjusted_median_kg",
      "adjusted_ci_low", "adjusted_ci_high",
      "prob_adjusted_le_0", "prob_adjusted_below_1kg", "prob_adjusted_below_2kg",
      "prob_bias_at_least_half_observed"
    ),
    value = c(
      tau_hat, se_tau, n_sim,
      p0_mean, p0_sd, or_median, delta_median,
      mean(bias_draw), stats::median(bias_draw), q_bias[1], q_bias[2],
      mean(adjusted_draw), stats::median(adjusted_draw), q_adj[1], q_adj[2],
      mean(adjusted_draw <= 0), mean(adjusted_draw < 1), mean(adjusted_draw < 2),
      mean(bias_draw >= 0.5 * tau_hat)
    ),
    stringsAsFactors = FALSE
  )

  list(grid = grid, draws = draws, summary = summary_tab)
}
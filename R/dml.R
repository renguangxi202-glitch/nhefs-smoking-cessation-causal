#' Cross-fitted double machine learning (DML) for the ATE
#'
#' Estimates the average treatment effect with 5-fold cross-fitting (by default)
#' using random-forest nuisance learners from \pkg{ranger}: a probability forest
#' for the propensity score and separate regression forests for the treated and
#' control outcome surfaces (T-learner). The orthogonal score is the efficient
#' influence function evaluated with out-of-fold nuisances; standard errors come
#' from the sample standard deviation of the influence function.
#'
#' @param data Analytic cohort from \code{\link{analytic_cohort}}.
#' @param n_folds Number of cross-fitting folds (default 5).
#' @param n_trees Number of trees per random forest (default 500).
#' @param seed Random seed for fold assignment and forest fitting.
#' @param min_node_size Minimum node size for random forests (default 5).
#' @param trim Propensity-score trimming bound; out-of-fold scores are
#'   winsorized to \code{[trim, 1 - trim]} (default 0.01).
#' @return A list with \code{estimate}, \code{se}, \code{ci_low},
#'   \code{ci_high}, \code{n_folds}, \code{n_trees}, \code{seed},
#'   \code{ps_range}, \code{ps_trimmed_range} and \code{n_trimmed}.
#' @export
#' @examples
#' dat <- analytic_cohort()
#' \donttest{
#' dml <- dml_effect(dat, n_folds = 3, n_trees = 100, seed = 1)
#' dml$estimate
#' }
dml_effect <- function(data = analytic_cohort(), n_folds = 5L,
                       n_trees = 500L, seed = 20261218L,
                       min_node_size = 5L, trim = 0.01) {
  if (!requireNamespace("ranger", quietly = TRUE)) {
    stop("The `ranger` package is required for `dml_effect()`.")
  }
  data <- ensure_analytic(data)
  n_folds <- as.integer(n_folds)
  n_trees <- as.integer(n_trees)
  seed <- as.integer(seed)
  if (is.na(n_folds) || n_folds < 2L) stop("`n_folds` must be at least 2.")
  if (is.na(n_trees) || n_trees < 1L) stop("`n_trees` must be positive.")
  if (!is.numeric(trim) || length(trim) != 1L || trim < 0 || trim >= 0.5) {
    stop("`trim` must be a number in [0, 0.5).")
  }

  predictors <- nhefs_confounders()
  A <- data$qsmk
  y <- data$wt82_71
  n <- nrow(data)
  set.seed(seed)
  folds <- sample(rep(seq_len(n_folds), length.out = n))

  e_hat <- m1_hat <- m0_hat <- rep(NA_real_, n)
  for (k in seq_len(n_folds)) {
    test_idx <- which(folds == k)
    train_idx <- which(folds != k)
    train <- data[train_idx, , drop = FALSE]
    test <- data[test_idx, , drop = FALSE]

    ps_fit <- ranger::ranger(
      x = train[, predictors, drop = FALSE],
      y = factor(train$qsmk, levels = c(0, 1)),
      probability = TRUE,
      num.trees = n_trees,
      min.node.size = as.integer(min_node_size),
      num.threads = 1,
      seed = seed + k
    )
    ps_pred <- stats::predict(ps_fit, data = test[, predictors, drop = FALSE])$predictions
    if (!"1" %in% colnames(ps_pred)) stop("Could not find treated probability column.")
    e_hat[test_idx] <- ps_pred[, "1"]

    train1 <- train[train$qsmk == 1, , drop = FALSE]
    train0 <- train[train$qsmk == 0, , drop = FALSE]
    rf1 <- ranger::ranger(
      x = train1[, predictors, drop = FALSE],
      y = train1$wt82_71,
      num.trees = n_trees,
      min.node.size = as.integer(min_node_size),
      num.threads = 1,
      seed = seed + k
    )
    rf0 <- ranger::ranger(
      x = train0[, predictors, drop = FALSE],
      y = train0$wt82_71,
      num.trees = n_trees,
      min.node.size = as.integer(min_node_size),
      num.threads = 1,
      seed = seed + k
    )
    m1_hat[test_idx] <- stats::predict(rf1, data = test[, predictors, drop = FALSE])$predictions
    m0_hat[test_idx] <- stats::predict(rf0, data = test[, predictors, drop = FALSE])$predictions
  }

  if (any(!is.finite(e_hat)) || any(!is.finite(m1_hat)) || any(!is.finite(m0_hat))) {
    stop("Non-finite nuisances produced by DML cross-fitting.")
  }
  if (any(e_hat < 0 | e_hat > 1)) {
    stop("Out-of-fold propensity scores must lie inside [0, 1].")
  }
  # With very small forests a leaf can yield an exact 0/1 probability; clip to
  # the open interval before winsorizing at the user-specified trim bound.
  e_hat <- pmin(pmax(e_hat, 1e-6), 1 - 1e-6)
  e_trim <- pmin(pmax(e_hat, trim), 1 - trim)
  psi <- m1_hat - m0_hat +
    A * (y - m1_hat) / e_trim -
    (1 - A) * (y - m0_hat) / (1 - e_trim)
  tau <- mean(psi)
  se <- stats::sd(psi - tau) / sqrt(n)
  z <- stats::qnorm(0.975)

  list(
    estimate = tau,
    se = se,
    ci_low = tau - z * se,
    ci_high = tau + z * se,
    n_folds = n_folds,
    n_trees = n_trees,
    seed = seed,
    ps_range = range(e_hat),
    ps_trimmed_range = range(e_trim),
    n_trimmed = sum(e_hat != e_trim)
  )
}
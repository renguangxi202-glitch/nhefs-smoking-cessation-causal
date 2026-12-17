#' nhefscausal: Target-trial causal analysis of smoking cessation and weight change
#'
#' A reproducible toolkit for target-trial emulation of smoking cessation and
#' 10-year weight change in the NHEFS cohort. The package ships the `nhefs`
#' data snapshot, data-preparation helpers, propensity-score and weighting
#' utilities, seven classic causal estimators plus TMLE and cross-fitted DML,
#' diagnostics, sensitivity analyses and quantitative bias analysis.
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom stats aggregate binomial coef complete.cases fitted glm lm median
#'   model.matrix predict qnorm quantile rbeta rlnorm rnorm sd var
#' @importFrom utils read.csv
NULL

utils::globalVariables("nhefs")
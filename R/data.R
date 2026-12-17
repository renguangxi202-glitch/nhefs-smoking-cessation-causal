#' NHEFS cohort data
#'
#' Public-use snapshot of the National Health and Nutrition Examination Survey I
#' Epidemiologic Follow-up Study (NHEFS) cohort used in Hernan and Robins
#' (2020), distributed through the \pkg{causaldata} R package.
#'
#' @format A data frame with 1,629 rows and 67 variables. Key analysis
#'   variables include \code{qsmk} (1 = quit smoking, 0 = continued),
#'   \code{wt82_71} (10-year weight change, kg), \code{sex} (0 male, 1 female),
#'   \code{race} (0 White, 1 Black/other), \code{age}, \code{education}
#'   (1-5), \code{smokeintensity}, \code{smokeyrs}, \code{exercise} (0-2),
#'   \code{active} (0-2), \code{wt71} and \code{death}. The complete variable
#'   list is documented in \code{nhefs_codebook}; sex, race, education,
#'   exercise and active are stored as numeric codes.
#' @source Hernan MA, Robins JM (2020). \emph{Causal Inference: What If}.
#'   Data exported from \code{causaldata::nhefs} (Huntington-Klein & Barrett, 2024).
#' @examples
#' head(nhefs[, c("qsmk", "wt82_71", "age", "sex", "wt71")])
"nhefs"

#' NHEFS variable codebook
#'
#' Variable names and descriptions for the \code{nhefs} data frame.
#'
#' @format A data frame with 64 rows and 2 variables: \code{variable} and
#'   \code{description}.
#' @source \code{causaldata::nhefs_codebook}.
"nhefs_codebook"

#' Pre-specified NHEFS confounders
#'
#' Returns the base names of the pre-specified baseline confounders used in the
#' propensity-score and outcome models. Quadratic terms for age, smoking
#' intensity, smoking years and baseline weight are added internally.
#'
#' @return A character vector of baseline confounder names.
#' @export
#' @examples
#' nhefs_confounders()
nhefs_confounders <- function() {
  c("sex", "race", "age", "education", "smokeintensity", "smokeyrs",
    "exercise", "active", "wt71")
}

nhefs_core_vars <- function() {
  c("qsmk", "wt82_71", nhefs_confounders())
}

confounder_terms <- function() {
  c("sex", "race", "age", "I(age^2)", "education",
    "smokeintensity", "I(smokeintensity^2)",
    "smokeyrs", "I(smokeyrs^2)", "exercise", "active",
    "wt71", "I(wt71^2)")
}

ps_formula <- function() {
  stats::as.formula(paste("qsmk ~", paste(confounder_terms(), collapse = " + ")))
}

outcome_formula <- function() {
  stats::as.formula(paste("wt82_71 ~ qsmk +",
                          paste(confounder_terms(), collapse = " + ")))
}

gcomp_formula <- function() {
  gm_main <- setdiff(confounder_terms(), c("sex", "age", "wt71", "smokeintensity"))
  stats::as.formula(paste(
    "wt82_71 ~ qsmk * (sex + age + wt71 + smokeintensity) +",
    paste(gm_main, collapse = " + ")
  ))
}

#' Prepare the NHEFS data frame
#'
#' Recodes education, exercise and daily activity as factors, and adds an
#' indicator for observing the 1982 weight. The function is idempotent.
#'
#' @param data A NHEFS data frame (default: the bundled \code{nhefs} snapshot).
#' @return The input data frame with recoded factors and an \code{obs_wt82}
#'   indicator.
#' @export
#' @examples
#' d <- prepare_nhefs(nhefs)
#' table(d$education)
prepare_nhefs <- function(data = nhefs) {
  if (!is.data.frame(data)) stop("`data` must be a data frame.")
  required <- c("qsmk", "wt82_71", "sex", "race", "age", "education",
                "smokeintensity", "smokeyrs", "exercise", "active", "wt71")
  if (!all(required %in% names(data))) {
    stop("`data` is missing required NHEFS variables: ",
         paste(setdiff(required, names(data)), collapse = ", "))
  }
  if (is.factor(data$sex)) {
    data$sex <- as.numeric(as.character(data$sex))
  }
  if (is.factor(data$race)) {
    data$race <- as.numeric(as.character(data$race))
  }
  recode_levels <- function(x, levels, labels) {
    if (is.factor(x) && all(levels(x) %in% labels)) {
      return(factor(as.character(x), levels = labels))
    }
    vals <- if (is.factor(x)) as.numeric(as.character(x)) else as.numeric(x)
    factor(vals, levels = levels, labels = labels)
  }
  data$education <- recode_levels(
    data$education, 1:5,
    c("8th grade or less", "HS dropout", "HS graduate",
      "College dropout", "College or more")
  )
  data$exercise <- recode_levels(
    data$exercise, 0:2,
    c("Much exercise", "Moderate exercise", "Little or no exercise")
  )
  data$active <- recode_levels(
    data$active, 0:2,
    c("Very active", "Moderately active", "Inactive")
  )
  data$obs_wt82 <- as.integer(!is.na(data$wt82_71))
  data
}

#' Build the complete-case analytic cohort
#'
#' Applies \code{\link{prepare_nhefs}} and restricts to participants with
#' observed 10-year weight change and complete pre-specified baseline
#' confounders. With the bundled data this yields 1,566 participants (403 quit,
#' 1,163 continued).
#'
#' @param data A NHEFS data frame (default: \code{nhefs}).
#' @return A data frame with recoded factors and no missing analysis variables.
#' @export
#' @examples
#' dat <- analytic_cohort()
#' nrow(dat)
analytic_cohort <- function(data = nhefs) {
  d <- prepare_nhefs(data)
  core <- nhefs_core_vars()
  cc <- stats::complete.cases(d[, core, drop = FALSE])
  out <- d[cc, , drop = FALSE]
  rownames(out) <- NULL
  if (nrow(out) == 0L) stop("No complete-case participants remain.")
  out
}

ensure_analytic <- function(data) {
  if (!is.data.frame(data)) stop("`data` must be a data frame.")
  core <- nhefs_core_vars()
  if (!all(core %in% names(data))) {
    stop("`data` is missing required analysis variables: ",
         paste(setdiff(core, names(data)), collapse = ", "))
  }
  if (any(!stats::complete.cases(data[, core, drop = FALSE]))) {
    stop("`data` contains missing analysis variables. ",
         "Use `analytic_cohort()` to construct the complete-case cohort.")
  }
  if (!inherits(data$education, "factor") ||
      !inherits(data$exercise, "factor") ||
      !inherits(data$active, "factor")) {
    data <- prepare_nhefs(data)
  }
  data
}

#' Cohort sample flow
#'
#' Summarises the sample-flow steps from the initial NHEFS cohort to the
#' complete-case analytic cohort and treatment groups.
#'
#' @param data A NHEFS data frame (default: \code{nhefs}).
#' @return A data frame with columns \code{step}, \code{description}, \code{n}
#'   and \code{percent_of_initial}.
#' @export
#' @examples
#' sample_flow()
sample_flow <- function(data = nhefs) {
  d <- prepare_nhefs(data)
  analytic <- analytic_cohort(d)
  n0 <- nrow(d)
  n_excl <- n0 - nrow(analytic)
  n1 <- sum(analytic$qsmk == 1)
  n0_group <- sum(analytic$qsmk == 0)
  data.frame(
    step = c("initial", "excluded_missing_wt82", "analytic",
             "treated_quit", "control_continued"),
    description = c(
      "NHEFS participants with 1971 baseline questionnaire",
      "Excluded: missing 1982 weight (censored before 1982)",
      "Complete-case analytic cohort",
      "Quit smoking between 1971 and 1982 (qsmk = 1)",
      "Continued smoking (qsmk = 0)"
    ),
    n = c(n0, n_excl, nrow(analytic), n1, n0_group),
    percent_of_initial = round(
      100 * c(n0, n_excl, nrow(analytic), n1, n0_group) / n0, 2
    ),
    stringsAsFactors = FALSE
  )
}

#' Missingness summary
#'
#' Reports missingness for key NHEFS variables in the full and analytic data.
#'
#' @param data A NHEFS data frame (default: \code{nhefs}).
#' @param analytic Optional analytic cohort; constructed if \code{NULL}.
#' @return A data frame with missing counts and percentages.
#' @export
#' @examples
#' missingness_summary()
missingness_summary <- function(data = nhefs, analytic = NULL) {
  d <- prepare_nhefs(data)
  if (is.null(analytic)) analytic <- analytic_cohort(d)
  key_vars <- c("qsmk", "wt82_71", "death", "sex", "race", "age", "education",
                "marital", "income", "smokeintensity", "smokeyrs", "exercise",
                "active", "wt71", "cholesterol", "sbp", "dbp")
  key_vars <- intersect(key_vars, names(d))
  data.frame(
    variable = key_vars,
    n_missing_full = vapply(d[key_vars], function(x) sum(is.na(x)), integer(1)),
    pct_missing_full = round(100 * vapply(d[key_vars], function(x) mean(is.na(x)), numeric(1)), 2),
    n_missing_analytic = vapply(analytic[key_vars], function(x) sum(is.na(x)), integer(1)),
    stringsAsFactors = FALSE
  )
}
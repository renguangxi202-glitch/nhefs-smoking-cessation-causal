# =============================================================================
# 01_data.R - load NHEFS, define the target-trial cohort and pre-specified
# confounders, and export sample-flow / missingness tables
# =============================================================================

if (!file.exists("data/nhefs.csv")) {
  stop("data/nhefs.csv not found. Run Rscript data-raw/export_nhefs.R first.")
}

nhefs <- read.csv("data/nhefs.csv", stringsAsFactors = FALSE)

# ---- Recode categorical variables -------------------------------------------------
nhefs$education <- factor(
  nhefs$education,
  levels = 1:5,
  labels = c("8th grade or less", "HS dropout", "HS graduate",
             "College dropout", "College or more")
)
nhefs$exercise <- factor(
  nhefs$exercise,
  levels = 0:2,
  labels = c("Much exercise", "Moderate exercise", "Little or no exercise")
)
nhefs$active <- factor(
  nhefs$active,
  levels = 0:2,
  labels = c("Very active", "Moderately active", "Inactive")
)

# Outcome observation indicator (1 = 1982 weight observed; 0 = censored/missing)
nhefs$obs_wt82 <- as.integer(!is.na(nhefs$wt82_71))

# ---- Pre-specified confounders (Hernán & Robins NHEFS teaching example) ----------
# Continuous terms enter with quadratic terms in both the propensity and outcome
# models; categorical terms enter as factors.
conf_terms <- c(
  "sex", "race", "age", "I(age^2)", "education",
  "smokeintensity", "I(smokeintensity^2)",
  "smokeyrs", "I(smokeyrs^2)", "exercise", "active",
  "wt71", "I(wt71^2)"
)
core_vars <- c(
  "qsmk", "wt82_71", "sex", "race", "age", "education",
  "smokeintensity", "smokeyrs", "exercise", "active", "wt71"
)

# ---- Analytic cohort: complete cases on outcome and pre-specified confounders ----
cc <- complete.cases(nhefs[, core_vars])
analytic <- nhefs[cc, ]
rownames(analytic) <- NULL

stopifnot(
  nrow(nhefs) == 1629L,
  nrow(analytic) == 1566L,
  sum(analytic$qsmk == 1) == 403L,
  sum(analytic$qsmk == 0) == 1163L,
  all(!is.na(analytic[, core_vars]))
)

# ---- Sample flow table ------------------------------------------------------------
n0 <- nrow(nhefs)
sample_flow <- data.frame(
  step = c("initial", "excluded_missing_wt82", "analytic",
           "treated_quit", "control_continued"),
  description = c(
    "NHEFS participants with 1971 baseline questionnaire",
    "Excluded: missing 1982 weight (censored before 1982)",
    "Complete-case analytic cohort",
    "Quit smoking between 1971 and 1982 (qsmk = 1)",
    "Continued smoking (qsmk = 0)"
  ),
  n = c(n0, sum(!cc), nrow(analytic),
        sum(analytic$qsmk == 1), sum(analytic$qsmk == 0)),
  percent_of_initial = round(
    100 * c(n0, sum(!cc), nrow(analytic),
            sum(analytic$qsmk == 1), sum(analytic$qsmk == 0)) / n0, 2
  )
)
write.csv(sample_flow, "outputs/tables/sample_flow.csv", row.names = FALSE)

# ---- Missingness summary for variables used in the analysis -----------------------
key_vars <- c("qsmk", "wt82_71", "death", "sex", "race", "age", "education",
              "marital", "income", "smokeintensity", "smokeyrs", "exercise",
              "active", "wt71", "cholesterol", "sbp", "dbp")
missingness <- data.frame(
  variable = key_vars,
  n_missing_full = sapply(nhefs[key_vars], function(x) sum(is.na(x))),
  pct_missing_full = round(100 * sapply(nhefs[key_vars], function(x) mean(is.na(x))), 2),
  n_missing_analytic = sapply(analytic[key_vars], function(x) sum(is.na(x)))
)
write.csv(missingness, "outputs/tables/missingness_summary.csv", row.names = FALSE)

cat("Analytic cohort:", nrow(analytic), "participants (",
    sum(analytic$qsmk == 1), "quit;", sum(analytic$qsmk == 0), "continued)\n")
cat("Baseline characteristics table is produced in R/03_diagnostics.R\n")
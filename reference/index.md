# Package index

## Package overview

- [`nhefscausal`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/nhefscausal-package.md)
  [`nhefscausal-package`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/nhefscausal-package.md)
  : nhefscausal: Target-trial causal analysis of smoking cessation and
  weight change

## Data and cohort preparation

- [`nhefs`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/nhefs.md)
  : NHEFS cohort data
- [`nhefs_codebook`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/nhefs_codebook.md)
  : NHEFS variable codebook
- [`prepare_nhefs()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/prepare_nhefs.md)
  : Prepare the NHEFS data frame
- [`analytic_cohort()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/analytic_cohort.md)
  : Build the complete-case analytic cohort
- [`nhefs_confounders()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/nhefs_confounders.md)
  : Pre-specified NHEFS confounders
- [`sample_flow()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/sample_flow.md)
  : Cohort sample flow
- [`missingness_summary()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/missingness_summary.md)
  : Missingness summary

## Propensity scores, weights and diagnostics

- [`fit_propensity_score()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/fit_propensity_score.md)
  : Fit the propensity-score model
- [`add_iptw_weights()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/add_iptw_weights.md)
  : Add propensity scores and IPTW weights
- [`effective_sample_size()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/effective_sample_size.md)
  : Effective sample size of a weight vector
- [`balance_table()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/balance_table.md)
  : Covariate balance before and after stabilized IPTW
- [`weight_diagnostics()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/weight_diagnostics.md)
  : Propensity-score and weight diagnostics
- [`table1_baseline()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/table1_baseline.md)
  : Table 1: baseline characteristics by smoking-cessation status
- [`model_fit_stats()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/model_fit_stats.md)
  : Model fit and tuning statistics

## Causal estimators

- [`estimate_effects()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/estimate_effects.md)
  : Point estimates for all causal estimators
- [`summarise_effects()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/summarise_effects.md)
  : Summarise the estimator comparison with confidence intervals
- [`bootstrap_effects()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/bootstrap_effects.md)
  : Participant-level bootstrap for the fast estimators
- [`tmle_effect()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/tmle_effect.md)
  : Targeted maximum likelihood estimation (TMLE) for the ATE
- [`dml_effect()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/dml_effect.md)
  : Cross-fitted double machine learning (DML) for the ATE

## Sensitivity and bias analysis

- [`ipcw_sensitivity()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/ipcw_sensitivity.md)
  : IPCW sensitivity analysis for missing 10-year weight
- [`evalue_sensitivity()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/evalue_sensitivity.md)
  : Approximate E-values for unmeasured confounding
- [`subgroup_analysis()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/subgroup_analysis.md)
  : Exploratory subgroup AIPW analyses
- [`quantitative_bias_analysis()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/quantitative_bias_analysis.md)
  : Quantitative bias analysis for unmeasured confounding

## Reproducible pipeline

- [`run_analysis()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/run_analysis.md)
  : Run the full NHEFS causal analysis pipeline

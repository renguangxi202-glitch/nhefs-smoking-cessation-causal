# Getting started with nhefscausal

`nhefscausal` turns the NHEFS smoking-cessation example into a
reproducible target-trial analysis toolkit. The package bundles a
cleaned snapshot of the cohort, data-preparation helpers, seven classic
causal estimators plus TMLE and cross-fitted double machine learning
(DML), diagnostics, sensitivity analyses and probabilistic quantitative
bias analysis.

The causal question is the mean effect of quitting smoking between 1971
and 1982 on 10-year weight change among people who were still smoking in
1971. The pre-specified baseline confounders are sex, race, age,
education, smoking intensity, years of smoking, recreational exercise,
usual daily activity and baseline weight, with quadratic terms for age,
smoking intensity, smoking years and baseline weight.

## Data and analytic cohort

``` r

library(nhefscausal)

data("nhefs", package = "nhefscausal")
dim(nhefs)
#> [1] 1629   67
table(nhefs$qsmk, useNA = "ifany")
#> 
#>    0    1 
#> 1201  428
```

[`analytic_cohort()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/analytic_cohort.md)
recodes categorical variables and restricts to complete-case
participants with observed 10-year weight change and complete
confounders. With the bundled data this yields 1,566 participants: 403
quit and 1,163 continued smoking.

``` r

dat <- analytic_cohort()
nrow(dat)
#> [1] 1566
table(dat$qsmk)
#> 
#>    0    1 
#> 1163  403
sample_flow()
#>                    step                                          description
#> 1               initial  NHEFS participants with 1971 baseline questionnaire
#> 2 excluded_missing_wt82 Excluded: missing 1982 weight (censored before 1982)
#> 3              analytic                        Complete-case analytic cohort
#> 4          treated_quit        Quit smoking between 1971 and 1982 (qsmk = 1)
#> 5     control_continued                         Continued smoking (qsmk = 0)
#>      n percent_of_initial
#> 1 1629             100.00
#> 2   63               3.87
#> 3 1566              96.13
#> 4  403              24.74
#> 5 1163              71.39
```

## Propensity scores, weights and balance

[`add_iptw_weights()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/add_iptw_weights.md)
fits the logistic propensity-score model and adds unstabilized,
stabilized and 1st/99th-percentile truncated weights.
[`balance_table()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/balance_table.md)
and
[`weight_diagnostics()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/weight_diagnostics.md)
summarise covariate balance (18 model covariates, including quadratic
and dummy terms), overlap and effective sample size.

``` r

weighted <- add_iptw_weights(dat)
summary(weighted$ps)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.0510  0.1746  0.2375  0.2573  0.3195  0.7769
summary(weighted$w_st)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.3312  0.8665  0.9503  0.9988  1.0793  4.2977

bal <- balance_table(dat)
c(max_before = max(bal$abs_smd_before), max_after = max(bal$abs_smd_after))
#> max_before  max_after 
#> 0.28198091 0.03673729

diag_tab <- weight_diagnostics(dat)
diag_tab[diag_tab$metric %in% c("ps_auc", "ps_min", "ps_max",
                                "ess_total_stabilized",
                                "n_covariates_after_abs_smd_lt_0.1"), ]
#>                               metric        value
#> 4                             ps_min 5.100076e-02
#> 5                             ps_max 7.768887e-01
#> 9                             ps_auc 6.626505e-01
#> 28              ess_total_stabilized 1.445701e+03
#> 31 n_covariates_after_abs_smd_lt_0.1 1.800000e+01
```

## Nine estimators

[`estimate_effects()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/estimate_effects.md)
returns point estimates for naive difference, OLS regression adjustment,
Horvitz-Thompson IPTW, normalized stabilized IPTW, truncated IPTW,
g-computation, AIPW, TMLE and cross-fitted DML. The naive, OLS, IPTW and
g-computation estimators are implemented directly with base R
[`glm()`](https://rdrr.io/r/stats/glm.html)/[`lm()`](https://rdrr.io/r/stats/lm.html)
models.

``` r

estimate_effects(dat, include_dml = FALSE)
#>         estimator                              label estimate_kg
#> 1           naive                 Naive (unadjusted)    2.540581
#> 2             ols          OLS regression adjustment    3.462622
#> 3         iptw_ht            IPTW (Horvitz-Thompson)    3.424012
#> 4 iptw_stabilized       Stabilized IPTW (normalized)    3.440535
#> 5  iptw_truncated      Truncated IPTW (1st/99th pct)    3.459298
#> 6           gcomp  G-computation (interaction model)    3.514784
#> 7            aipw               AIPW (doubly robust)    3.445086
#> 8            tmle TMLE (Gaussian linear fluctuation)    3.444925
```

### TMLE

[`tmle_effect()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/tmle_effect.md)
fits a logistic propensity-score model and a main-terms linear outcome
model, then fluctuates the outcome regression along the clever covariate
$`H(A, X) = A / e(X) - (1 - A) / (1 - e(X))`$ with a Gaussian linear
fluctuation. Inference uses the efficient influence function.

``` r

tm <- tmle_effect(dat)
tm
#> $estimate
#> [1] 3.444925
#> 
#> $se
#> [1] 0.4869679
#> 
#> $ci_low
#> [1] 2.490486
#> 
#> $ci_high
#> [1] 4.399365
#> 
#> $epsilon
#> [1] -0.002847377
```

### Cross-fitted DML

[`dml_effect()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/dml_effect.md)
uses 5-fold cross-fitting with random-forest nuisance learners from
`ranger`: a probability forest for the propensity score and separate
regression forests for the treated and control outcome surfaces. The
orthogonal score is the AIPW influence-function score evaluated with
out-of-fold nuisances; standard errors are the sample standard deviation
of the influence function divided by $`\sqrt{n}`$.

``` r

dml <- dml_effect(dat, n_folds = 3, n_trees = 150, seed = 20261218)
dml[c("estimate", "se", "ci_low", "ci_high", "ps_range", "n_trimmed")]
#> $estimate
#> [1] 3.904262
#> 
#> $se
#> [1] 0.6116741
#> 
#> $ci_low
#> [1] 2.705403
#> 
#> $ci_high
#> [1] 5.103121
#> 
#> $ps_range
#> [1] 0.008793651 0.835809524
#> 
#> $n_trimmed
#> [1] 1
```

For the full comparison table with 95% confidence intervals, use
[`summarise_effects()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/summarise_effects.md).
Fast estimators receive percentile bootstrap intervals; DML receives a
Wald interval from its influence function.

``` r

res <- summarise_effects(dat, n_boot = 100, seed = 20261218,
                         include_dml = TRUE, dml_folds = 3, dml_trees = 150)
knitr::kable(res$estimates[, c("estimator", "estimate_kg", "se", "ci_low", "ci_high")],
             digits = 3)
```

| estimator       | estimate_kg |    se | ci_low | ci_high |
|:----------------|------------:|------:|-------:|--------:|
| naive           |       2.541 | 0.469 |  1.824 |   3.589 |
| ols             |       3.463 | 0.485 |  2.704 |   4.466 |
| iptw_ht         |       3.424 | 0.545 |  2.493 |   4.478 |
| iptw_stabilized |       3.441 | 0.536 |  2.556 |   4.480 |
| iptw_truncated  |       3.459 | 0.500 |  2.587 |   4.447 |
| gcomp           |       3.515 | 0.504 |  2.746 |   4.514 |
| aipw            |       3.445 | 0.526 |  2.564 |   4.476 |
| tmle            |       3.445 | 0.525 |  2.563 |   4.477 |
| dml             |       3.904 | 0.612 |  2.705 |   5.103 |

## Sensitivity analyses

[`ipcw_sensitivity()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/ipcw_sensitivity.md)
re-fits a censoring model for observing 1982 weight in the full cohort
and combines IPTW with inverse probability of censoring weights.
[`evalue_sensitivity()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/evalue_sensitivity.md)
computes approximate E-values for unmeasured confounding.
[`subgroup_analysis()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/subgroup_analysis.md)
reports exploratory AIPW estimates by sex, baseline smoking intensity
and age.

``` r

ipcw <- ipcw_sensitivity(n_boot = 20, seed = 20261218)
ipcw$table[, c("estimator", "estimate_kg", "se", "ci_low", "ci_high")]
#>                                     estimator estimate_kg        se   ci_low
#> iptw_stabilized complete_case_stabilized_iptw    3.440535 0.6458223 2.558170
#>                                ipcw_plus_iptw    3.404461 0.5009326 2.487816
#>                  ci_high
#> iptw_stabilized 4.749925
#>                 4.272394

evalue_sensitivity(dat)[, c("estimator", "evalue_point", "evalue_ci")]
#>                        estimator evalue_point evalue_ci
#> 1 ols_adjusted_conservative_sd_y     2.347997  2.039586
#> 2       ols_adjusted_residual_sd     2.447409  2.109425
#> 3  aipw_conservative_sd_y_approx     2.341483  2.000448

subgroup_analysis(dat)[, c("subgroup_variable", "level", "n",
                           "aipw_estimate_kg", "ci_low", "ci_high")]
#>            subgroup_variable        level    n aipw_estimate_kg   ci_low
#> 1                        Sex         Male  762         3.356375 2.118083
#> 2                        Sex       Female  804         3.798659 2.290776
#> 3 Baseline smoking intensity  <20 cig/day  561         2.635800 1.361322
#> 4 Baseline smoking intensity >=20 cig/day 1005         3.907586 2.547254
#> 5            Age at baseline    <45 years  818         3.087521 1.687460
#> 6            Age at baseline   >=45 years  748         3.725084 2.484075
#>    ci_high
#> 1 4.594667
#> 2 5.306541
#> 3 3.910279
#> 4 5.267917
#> 5 4.487583
#> 6 4.966092
```

## Quantitative bias analysis

[`quantitative_bias_analysis()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/quantitative_bias_analysis.md)
asks how strong an unmeasured binary confounder would have to be to
change the conclusion. Under the bias model
$`\text{bias} \approx \delta_Y (p_1 - p_0)`$, where $`p_1`$ is obtained
from $`p_0`$ and the odds ratio $`OR_{AU}`$, the function returns a
deterministic scenario grid and a probabilistic Monte Carlo summary.

``` r

qba <- quantitative_bias_analysis(
  dat,
  tau_hat = res$estimates$estimate_kg[res$estimates$estimator == "aipw"],
  se_tau = res$estimates$se[res$estimates$estimator == "aipw"],
  n_sim = 500,
  seed = 20261218
)
qba$grid
#>     p0 or_au        p1 delta_y    bias_kg adjusted_estimate_kg adjusted_ci_low
#> 1  0.3   1.5 0.3913043     0.5 0.04565217             3.399433        2.368830
#> 2  0.3   2.0 0.4615385     0.5 0.08076923             3.364316        2.333713
#> 3  0.3   2.5 0.5172414     0.5 0.10862069             3.336465        2.305862
#> 4  0.3   3.0 0.5625000     0.5 0.13125000             3.313836        2.283232
#> 5  0.3   1.5 0.3913043     1.0 0.09130435             3.353781        2.323178
#> 6  0.3   2.0 0.4615385     1.0 0.16153846             3.283547        2.252944
#> 7  0.3   2.5 0.5172414     1.0 0.21724138             3.227844        2.197241
#> 8  0.3   3.0 0.5625000     1.0 0.26250000             3.182586        2.151982
#> 9  0.3   1.5 0.3913043     2.0 0.18260870             3.262477        2.231874
#> 10 0.3   2.0 0.4615385     2.0 0.32307692             3.122009        2.091405
#> 11 0.3   2.5 0.5172414     2.0 0.43448276             3.010603        1.980000
#> 12 0.3   3.0 0.5625000     2.0 0.52500000             2.920086        1.889482
#>    adjusted_ci_high pct_bias_of_estimate ci_excludes_null
#> 1          4.430036             1.325139             TRUE
#> 2          4.394919             2.344477             TRUE
#> 3          4.367068             3.152917             TRUE
#> 4          4.344439             3.809775             TRUE
#> 5          4.384384             2.650278             TRUE
#> 6          4.314150             4.688954             TRUE
#> 7          4.258447             6.305834             TRUE
#> 8          4.213189             7.619550             TRUE
#> 9          4.293080             5.300556             TRUE
#> 10         4.152612             9.377907             TRUE
#> 11         4.041206            12.611668             TRUE
#> 12         3.950689            15.239099             TRUE
qba$summary[qba$summary$metric %in%
              c("observed_aipw_kg", "adjusted_median_kg",
                "adjusted_ci_low", "adjusted_ci_high", "prob_adjusted_le_0"), ]
#>                metric    value
#> 1    observed_aipw_kg 3.445086
#> 13 adjusted_median_kg 3.298383
#> 14    adjusted_ci_low 2.244726
#> 15   adjusted_ci_high 4.292921
#> 16 prob_adjusted_le_0 0.000000
```

## Full pipeline

[`run_analysis()`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/run_analysis.md)
runs all tables in one call. With the repository checkout,
`Rscript analysis/run_all.R` additionally builds figures 1–6 and runs
`analysis/check_model.R`; see the repository README for the current
full-cohort results.

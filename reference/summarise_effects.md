# Summarise the estimator comparison with confidence intervals

Computes all nine estimators and returns a comparison table with 95%
CIs: percentile bootstrap intervals (1,000 resamples by default) for the
eight fast estimators and a Wald interval based on the cross-fitted DML
influence function for DML.

## Usage

``` r
summarise_effects(
  data = analytic_cohort(),
  n_boot = 1000L,
  seed = 20261218L,
  include_dml = TRUE,
  dml_folds = 5L,
  dml_trees = 500L
)
```

## Arguments

- data:

  Analytic cohort from
  [`analytic_cohort`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/analytic_cohort.md).

- n_boot:

  Number of bootstrap resamples for the fast estimators.

- seed:

  Random seed for bootstrap and DML.

- include_dml:

  Logical; include cross-fitted DML (default `TRUE`).

- dml_folds:

  Number of cross-fitting folds for DML.

- dml_trees:

  Number of random-forest trees for DML.

## Value

A list with `estimates` (data frame), `bootstrap_draws` (data frame),
`n_boot_requested`, `n_boot_successful` and `dml` (list or `NULL`).

## Examples

``` r
dat <- analytic_cohort()
res <- summarise_effects(dat, n_boot = 20, include_dml = FALSE, seed = 1)
res$estimates
#>         estimator                              label estimate_kg        se
#> 1           naive                 Naive (unadjusted)    2.540581 0.5471879
#> 2             ols          OLS regression adjustment    3.462622 0.4638241
#> 3         iptw_ht            IPTW (Horvitz-Thompson)    3.424012 0.4385680
#> 4 iptw_stabilized       Stabilized IPTW (normalized)    3.440535 0.4627221
#> 5  iptw_truncated      Truncated IPTW (1st/99th pct)    3.459298 0.4721089
#> 6           gcomp  G-computation (interaction model)    3.514784 0.4836425
#> 7            aipw               AIPW (doubly robust)    3.445086 0.4610752
#> 8            tmle TMLE (Gaussian linear fluctuation)    3.444925 0.4612912
#>     ci_low  ci_high                                   ci_method
#> 1 1.549630 3.548409 percentile bootstrap (20 resamples; seed 1)
#> 2 2.642736 4.267177 percentile bootstrap (20 resamples; seed 1)
#> 3 2.671045 4.147063 percentile bootstrap (20 resamples; seed 1)
#> 4 2.624859 4.242065 percentile bootstrap (20 resamples; seed 1)
#> 5 2.598853 4.271040 percentile bootstrap (20 resamples; seed 1)
#> 6 2.684917 4.305712 percentile bootstrap (20 resamples; seed 1)
#> 7 2.568345 4.218467 percentile bootstrap (20 resamples; seed 1)
#> 8 2.570383 4.218517 percentile bootstrap (20 resamples; seed 1)
```

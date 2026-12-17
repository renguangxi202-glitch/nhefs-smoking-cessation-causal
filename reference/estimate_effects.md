# Point estimates for all causal estimators

Computes point estimates for the naive difference, OLS regression
adjustment, Horvitz-Thompson IPTW, normalized stabilized IPTW, truncated
IPTW, g-computation, AIPW, TMLE and (optionally) cross-fitted DML with
random-forest nuisance learners.

## Usage

``` r
estimate_effects(
  data = analytic_cohort(),
  include_dml = TRUE,
  dml_folds = 5L,
  dml_trees = 500L,
  seed = 20261218L
)
```

## Arguments

- data:

  Analytic cohort from
  [`analytic_cohort`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/analytic_cohort.md).

- include_dml:

  Logical; include cross-fitted DML (default `TRUE`).

- dml_folds:

  Number of cross-fitting folds for DML (default 5).

- dml_trees:

  Number of random-forest trees for DML (default 500).

- seed:

  Random seed for DML fold assignment and forests.

## Value

A data frame with columns `estimator`, `label` and `estimate_kg`.

## Examples

``` r
dat <- analytic_cohort()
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

# Cross-fitted double machine learning (DML) for the ATE

Estimates the average treatment effect with 5-fold cross-fitting (by
default) using random-forest nuisance learners from ranger: a
probability forest for the propensity score and separate regression
forests for the treated and control outcome surfaces (T-learner). The
orthogonal score is the efficient influence function evaluated with
out-of-fold nuisances; standard errors come from the sample standard
deviation of the influence function.

## Usage

``` r
dml_effect(
  data = analytic_cohort(),
  n_folds = 5L,
  n_trees = 500L,
  seed = 20261218L,
  min_node_size = 5L,
  trim = 0.01
)
```

## Arguments

- data:

  Analytic cohort from
  [`analytic_cohort`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/analytic_cohort.md).

- n_folds:

  Number of cross-fitting folds (default 5).

- n_trees:

  Number of trees per random forest (default 500).

- seed:

  Random seed for fold assignment and forest fitting.

- min_node_size:

  Minimum node size for random forests (default 5).

- trim:

  Propensity-score trimming bound; out-of-fold scores are winsorized to
  `[trim, 1 - trim]` (default 0.01).

## Value

A list with `estimate`, `se`, `ci_low`, `ci_high`, `n_folds`, `n_trees`,
`seed`, `ps_range`, `ps_trimmed_range` and `n_trimmed`.

## Examples

``` r
dat <- analytic_cohort()
# \donttest{
dml <- dml_effect(dat, n_folds = 3, n_trees = 100, seed = 1)
dml$estimate
#> [1] 3.191126
# }
```

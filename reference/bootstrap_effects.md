# Participant-level bootstrap for the fast estimators

Resamples participants with replacement and refits the propensity-score
model, weights (including re-computed 1st/99th truncation bounds) and
outcome models in every resample. Returns bootstrap draws for the naive,
OLS, IPTW, g-computation, AIPW and TMLE estimators. DML is excluded here
because its cross-fitted random forests are evaluated once in
[`summarise_effects`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/summarise_effects.md)
with influence-function inference.

## Usage

``` r
bootstrap_effects(data = analytic_cohort(), n_boot = 1000L, seed = 20261218L)
```

## Arguments

- data:

  Analytic cohort from
  [`analytic_cohort`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/analytic_cohort.md).

- n_boot:

  Number of bootstrap resamples (default 1,000).

- seed:

  Random seed for fold assignment and resampling.

## Value

A data frame of bootstrap draws with an integer `boot_id` column and one
column per estimator.

## Examples

``` r
dat <- analytic_cohort()
draws <- bootstrap_effects(dat, n_boot = 20, seed = 1)
dim(draws)
#> [1] 20  9
```

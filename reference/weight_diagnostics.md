# Propensity-score and weight diagnostics

Returns propensity-score distribution, overlap, AUC, IPTW weight
summaries, truncation counts, effective sample sizes and post-weighting
balance metrics.

## Usage

``` r
weight_diagnostics(data = analytic_cohort())
```

## Arguments

- data:

  Analytic cohort from
  [`analytic_cohort`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/analytic_cohort.md).

## Value

A data frame with columns `metric` and `value`.

## Examples

``` r
# \donttest{
diag <- weight_diagnostics()
head(diag)
#>      metric        value
#> 1   n_total 1.566000e+03
#> 2 n_treated 4.030000e+02
#> 3 n_control 1.163000e+03
#> 4    ps_min 5.100076e-02
#> 5    ps_max 7.768887e-01
#> 6 ps_median 2.374709e-01
# }
```

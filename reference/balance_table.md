# Covariate balance before and after stabilized IPTW

Computes unweighted and weighted means, absolute standardized mean
differences (SMDs) for all 18 model covariates (including quadratic and
dummy terms) before and after stabilized inverse probability of
treatment weighting.

## Usage

``` r
balance_table(data = analytic_cohort())
```

## Arguments

- data:

  Analytic cohort from
  [`analytic_cohort`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/analytic_cohort.md).

## Value

A data frame with one row per covariate (18 rows).

## Examples

``` r
# \donttest{
bal <- balance_table()
max(bal$abs_smd_before)
#> [1] 0.2819809
max(bal$abs_smd_after)
#> [1] 0.03673729
# }
```

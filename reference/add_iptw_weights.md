# Add propensity scores and IPTW weights

Adds the estimated propensity score, unstabilized ATE weights,
normalized stabilized ATE weights, 1st/99th-percentile truncated
unstabilized weights, and a truncation indicator to an analytic cohort.

## Usage

``` r
add_iptw_weights(data = analytic_cohort())
```

## Arguments

- data:

  Analytic cohort from
  [`analytic_cohort`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/analytic_cohort.md).

## Value

The input data frame with columns `ps`, `w_un`, `w_st`, `w_un_trunc` and
`truncated`.

## Examples

``` r
head(add_iptw_weights()[, c("qsmk", "ps", "w_un", "w_st")])
#>   qsmk         ps     w_un      w_st
#> 1    0 0.09871759 1.109530 0.8239997
#> 2    0 0.14032714 1.163233 0.8638826
#> 3    0 0.12562899 1.143679 0.8493608
#> 4    0 0.40011793 1.666994 1.2380041
#> 5    0 0.29358053 1.415590 1.0512967
#> 6    0 0.16954984 1.204166 0.8942818
```

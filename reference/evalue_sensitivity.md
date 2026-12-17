# Approximate E-values for unmeasured confounding

Computes E-values for the OLS and AIPW estimates using
[`EValue::evalues.OLS`](https://rdrr.io/pkg/EValue/man/evalues.OLS.html),
which treats a continuous mean difference on an approximate risk-ratio
scale (Chinn, 2000; VanderWeele & Ding, 2017). Two standard-deviation
choices are reported for OLS: the marginal SD of weight change
(conservative) and the residual SD.

## Usage

``` r
evalue_sensitivity(
  data = analytic_cohort(),
  aipw_estimate = NULL,
  aipw_se = NULL
)
```

## Arguments

- data:

  Analytic cohort from
  [`analytic_cohort`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/analytic_cohort.md).

- aipw_estimate:

  Optional AIPW point estimate; computed if `NULL`.

- aipw_se:

  Optional standard error for AIPW; computed from the influence function
  if `NULL`.

## Value

A data frame with three rows (two OLS variants, one AIPW variant).

## Examples

``` r
# \donttest{
ev <- evalue_sensitivity()
ev
#>                        estimator estimate_kg        se  sd_used rr_point
#> 1 ols_adjusted_conservative_sd_y    3.462622 0.4384543 7.879913 1.491639
#> 2       ols_adjusted_residual_sd    3.462622 0.4384543 7.320843 1.537893
#> 3  aipw_conservative_sd_y_approx    3.445086 0.4870452 7.879913 1.488622
#>   rr_ci_lower rr_ci_upper evalue_point evalue_ci             sd_type
#> 1    1.350984    1.646939     2.347997  2.039586 SD(Y), conservative
#> 2    1.382380    1.710900     2.447409  2.109425         residual SD
#> 3    1.333533    1.661747     2.341483  2.000448 SD(Y), conservative
#>                                                                        notes
#> 1 Primary E-value; linear regression approximation for a continuous outcome.
#> 2        Less conservative variant using residual SD from the outcome model.
#> 3                    Approximate E-value applied to the AIPW ATE and its SE.
# }
```

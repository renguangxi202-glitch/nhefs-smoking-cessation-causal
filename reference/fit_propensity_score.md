# Fit the propensity-score model

Fits a logistic regression for quitting smoking on the pre-specified
baseline confounders (including quadratic terms for age, smoking
intensity, smoking years and baseline weight).

## Usage

``` r
fit_propensity_score(data = analytic_cohort())
```

## Arguments

- data:

  Analytic cohort from
  [`analytic_cohort`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/analytic_cohort.md).

## Value

A fitted `glm` object.

## Examples

``` r
dat <- analytic_cohort()
ps_fit <- fit_propensity_score(dat)
summary(ps_fit)$coefficients["sex", ]
#>      Estimate    Std. Error       z value      Pr(>|z|) 
#> -0.5274781689  0.1540496370 -3.4240792727  0.0006168862 
```

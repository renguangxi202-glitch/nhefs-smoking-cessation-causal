# Targeted maximum likelihood estimation (TMLE) for the ATE

Implements Gaussian TMLE for a continuous outcome with a logistic
propensity-score model and a main-terms linear outcome model. The
outcome regression is fluctuated along the clever covariate \\H(A, X) =
A / e(X) - (1 - A) / (1 - e(X))\\; inference uses the efficient
influence function. This is the TMLE counterpart to
[`summarise_effects`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/summarise_effects.md)`(include_dml = FALSE)`.

## Usage

``` r
tmle_effect(data = analytic_cohort())
```

## Arguments

- data:

  Analytic cohort from
  [`analytic_cohort`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/analytic_cohort.md).

## Value

A list with components `estimate`, `se`, `ci_low`, `ci_high` and
`epsilon`.

## Examples

``` r
dat <- analytic_cohort()
tmle_effect(dat)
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
#> 
```

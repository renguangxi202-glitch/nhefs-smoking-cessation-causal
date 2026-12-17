# Build the complete-case analytic cohort

Applies
[`prepare_nhefs`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/prepare_nhefs.md)
and restricts to participants with observed 10-year weight change and
complete pre-specified baseline confounders. With the bundled data this
yields 1,566 participants (403 quit, 1,163 continued).

## Usage

``` r
analytic_cohort(data = nhefs)
```

## Arguments

- data:

  A NHEFS data frame (default: `nhefs`).

## Value

A data frame with recoded factors and no missing analysis variables.

## Examples

``` r
dat <- analytic_cohort()
nrow(dat)
#> [1] 1566
```

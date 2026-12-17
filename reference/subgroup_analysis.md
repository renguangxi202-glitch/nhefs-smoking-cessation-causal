# Exploratory subgroup AIPW analyses

Estimates subgroup-specific AIPW effects of smoking cessation within
sex, baseline smoking intensity (\<20 vs \>=20 cig/day) and age (\<45 vs
\>=45 years) strata, with pointwise Wald 95% CIs from the AIPW influence
function.

## Usage

``` r
subgroup_analysis(data = analytic_cohort())
```

## Arguments

- data:

  Analytic cohort from
  [`analytic_cohort`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/analytic_cohort.md).

## Value

A data frame with six subgroup rows.

## Examples

``` r
# \donttest{
sg <- subgroup_analysis()
sg[, c("subgroup_variable", "level", "aipw_estimate_kg")]
#>            subgroup_variable        level aipw_estimate_kg
#> 1                        Sex         Male         3.356375
#> 2                        Sex       Female         3.798659
#> 3 Baseline smoking intensity  <20 cig/day         2.635800
#> 4 Baseline smoking intensity >=20 cig/day         3.907586
#> 5            Age at baseline    <45 years         3.087521
#> 6            Age at baseline   >=45 years         3.725084
# }
```

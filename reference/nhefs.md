# NHEFS cohort data

Public-use snapshot of the National Health and Nutrition Examination
Survey I Epidemiologic Follow-up Study (NHEFS) cohort used in Hernan and
Robins (2020), distributed through the causaldata R package.

## Usage

``` r
nhefs
```

## Format

A data frame with 1,629 rows and 67 variables. Key analysis variables
include `qsmk` (1 = quit smoking, 0 = continued), `wt82_71` (10-year
weight change, kg), `sex` (0 male, 1 female), `race` (0 White, 1
Black/other), `age`, `education` (1-5), `smokeintensity`, `smokeyrs`,
`exercise` (0-2), `active` (0-2), `wt71` and `death`. The complete
variable list is documented in `nhefs_codebook`; sex, race, education,
exercise and active are stored as numeric codes.

## Source

Hernan MA, Robins JM (2020). *Causal Inference: What If*. Data exported
from `causaldata::nhefs` (Huntington-Klein & Barrett, 2024).

## Examples

``` r
head(nhefs[, c("qsmk", "wt82_71", "age", "sex", "wt71")])
#>   qsmk    wt82_71 age sex  wt71
#> 1    0 -10.093960  42   0 79.04
#> 2    0   2.604970  36   0 58.63
#> 3    0   9.414486  56   1 56.81
#> 4    0   4.990117  68   0 59.42
#> 5    0   4.989251  40   0 87.09
#> 6    0   4.419060  43   1 99.00
```

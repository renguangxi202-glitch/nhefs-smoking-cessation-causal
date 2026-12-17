# Missingness summary

Reports missingness for key NHEFS variables in the full and analytic
data.

## Usage

``` r
missingness_summary(data = nhefs, analytic = NULL)
```

## Arguments

- data:

  A NHEFS data frame (default: `nhefs`).

- analytic:

  Optional analytic cohort; constructed if `NULL`.

## Value

A data frame with missing counts and percentages.

## Examples

``` r
missingness_summary()
#>                      variable n_missing_full pct_missing_full
#> qsmk                     qsmk              0             0.00
#> wt82_71               wt82_71             63             3.87
#> death                   death              0             0.00
#> sex                       sex              0             0.00
#> race                     race              0             0.00
#> age                       age              0             0.00
#> education           education              0             0.00
#> marital               marital              0             0.00
#> income                 income             62             3.81
#> smokeintensity smokeintensity              0             0.00
#> smokeyrs             smokeyrs              0             0.00
#> exercise             exercise              0             0.00
#> active                 active              0             0.00
#> wt71                     wt71              0             0.00
#> cholesterol       cholesterol             16             0.98
#> sbp                       sbp             77             4.73
#> dbp                       dbp             81             4.97
#>                n_missing_analytic
#> qsmk                            0
#> wt82_71                         0
#> death                           0
#> sex                             0
#> race                            0
#> age                             0
#> education                       0
#> marital                         0
#> income                         59
#> smokeintensity                  0
#> smokeyrs                        0
#> exercise                        0
#> active                          0
#> wt71                            0
#> cholesterol                    16
#> sbp                            29
#> dbp                            33
```

# Table 1: baseline characteristics by smoking-cessation status

Builds a formatted Table 1 with overall, continued-smoking and
quit-smoking columns plus unweighted SMDs.

## Usage

``` r
table1_baseline(data = analytic_cohort())
```

## Arguments

- data:

  Analytic cohort from
  [`analytic_cohort`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/analytic_cohort.md).

## Value

A data frame of formatted characteristic rows.

## Examples

``` r
# \donttest{
t1 <- table1_baseline()
head(t1)
#>                        characteristic     overall continued_smoking
#> 1               Age, years, mean (SD) 43.7 (12.0)       42.8 (11.8)
#> 2                   Female sex, n (%) 804 (51.3%)       621 (53.4%)
#> 3          Black or other race, n (%) 206 (13.2%)       170 (14.6%)
#> 4 Education: 8th grade or less, n (%) 291 (18.6%)       210 (18.1%)
#> 5        Education: HS dropout, n (%) 340 (21.7%)       266 (22.9%)
#> 6       Education: HS graduate, n (%) 637 (40.7%)       480 (41.3%)
#>   quit_smoking smd_unweighted
#> 1  46.2 (12.2)          0.282
#> 2  183 (45.4%)         -0.160
#> 3    36 (8.9%)         -0.177
#> 4   81 (20.1%)             NA
#> 5   74 (18.4%)         -0.112
#> 6  157 (39.0%)         -0.047
# }
```

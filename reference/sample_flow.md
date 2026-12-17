# Cohort sample flow

Summarises the sample-flow steps from the initial NHEFS cohort to the
complete-case analytic cohort and treatment groups.

## Usage

``` r
sample_flow(data = nhefs)
```

## Arguments

- data:

  A NHEFS data frame (default: `nhefs`).

## Value

A data frame with columns `step`, `description`, `n` and
`percent_of_initial`.

## Examples

``` r
sample_flow()
#>                    step                                          description
#> 1               initial  NHEFS participants with 1971 baseline questionnaire
#> 2 excluded_missing_wt82 Excluded: missing 1982 weight (censored before 1982)
#> 3              analytic                        Complete-case analytic cohort
#> 4          treated_quit        Quit smoking between 1971 and 1982 (qsmk = 1)
#> 5     control_continued                         Continued smoking (qsmk = 0)
#>      n percent_of_initial
#> 1 1629             100.00
#> 2   63               3.87
#> 3 1566              96.13
#> 4  403              24.74
#> 5 1163              71.39
```

# IPCW sensitivity analysis for missing 10-year weight

Fits a logistic model for observing 1982 weight in the full NHEFS cohort
(n = 1,629), then combines unstabilized IPTW weights with inverse
probability of censoring weights (IPCW) among participants with observed
weight. The censoring model is refitted in every participant-level
bootstrap resample.

## Usage

``` r
ipcw_sensitivity(
  data = nhefs,
  primary_estimates = NULL,
  n_boot = 500L,
  seed = 20261218L,
  n_boot_complete = 1000L
)
```

## Arguments

- data:

  NHEFS data frame (default: `nhefs`).

- primary_estimates:

  Optional data frame of primary estimator results (from
  [`summarise_effects`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/summarise_effects.md));
  if supplied, the complete-case stabilized IPTW row is reused instead
  of re-bootstrapping it.

- n_boot:

  Number of bootstrap resamples for IPCW (default 500).

- seed:

  Random seed.

- n_boot_complete:

  Number of bootstrap resamples behind the primary complete-case
  stabilized IPTW row when `primary_estimates` is supplied (default
  1,000).

## Value

A list with `table` (two-row sensitivity table), `censoring` (qsmk
coefficient in the censoring model), `bootstrap` (numeric vector of IPCW
bootstrap estimates) and `n_successful`.

## Examples

``` r
# \donttest{
ipcw <- ipcw_sensitivity(n_boot = 20, seed = 1)
ipcw$table
#>                                     estimator estimate_kg        se   ci_low
#> iptw_stabilized complete_case_stabilized_iptw    3.440535 0.4627221 2.624859
#>                                ipcw_plus_iptw    3.404461 0.4534203 2.709912
#>                  ci_high n_used n_boot
#> iptw_stabilized 4.242065   1566     20
#>                 4.295460   1566     20
#>                                                                                                                                               notes
#> iptw_stabilized                                                                  Primary complete-case analytic cohort (n = 1566); stabilized IPTW.
#>                 Censoring model for observing 1982 weight fitted in full cohort (n = 1629); combined IPTW x IPCW weights among observed (n = 1566).
# }
```

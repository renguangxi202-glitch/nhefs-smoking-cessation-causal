# Model fit and tuning statistics

Returns propensity-score and outcome-model fit statistics, truncation
bounds, and optionally bootstrap and DML diagnostics.

## Usage

``` r
model_fit_stats(
  data = analytic_cohort(),
  n_boot_requested = NULL,
  n_boot_successful = NULL,
  dml = NULL
)
```

## Arguments

- data:

  Analytic cohort from
  [`analytic_cohort`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/analytic_cohort.md).

- n_boot_requested:

  Optional number of requested bootstrap resamples.

- n_boot_successful:

  Optional number of successful bootstrap resamples.

- dml:

  Optional list returned by
  [`dml_effect`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/dml_effect.md).

## Value

A data frame with columns `metric` and `value`.

## Examples

``` r
# \donttest{
ms <- model_fit_stats()
head(ms)
#>                 metric        value
#> 1         ps_model_auc    0.6626505
#> 2         ps_model_aic 1714.8968307
#> 3     outcome_model_r2    0.1473428
#> 4 outcome_model_adj_r2    0.1368638
#> 5     outcome_resid_sd    7.3208426
#> 6       gcomp_model_r2    0.1490392
# }
```

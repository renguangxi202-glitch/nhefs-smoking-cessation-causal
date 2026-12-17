# Quantitative bias analysis for unmeasured confounding

Implements a simple binary-unmeasured-confounder bias analysis for the
smoking-cessation weight-change ATE. If \\U\\ is a binary unmeasured
confounder with prevalence \\p_0\\ in the untreated group, prevalence
\\p_1\\ in the treated group given by \\OR\_{AU} = p_1(1-p_0) /
(p_0(1-p_1))\\, and effect \\\delta_Y\\ on 10-year weight change, the
approximate confounding bias is \\\delta_Y (p_1 - p_0)\\. A
deterministic scenario grid and a probabilistic Monte Carlo analysis are
returned.

## Usage

``` r
quantitative_bias_analysis(
  data = analytic_cohort(),
  tau_hat = NULL,
  se_tau = NULL,
  tau_ci = NULL,
  n_sim = 2000L,
  seed = 20261218L,
  p0_scenario = 0.3,
  or_scenarios = c(1.5, 2, 2.5, 3),
  delta_scenarios = c(0.5, 1, 2),
  p0_mean = 0.3,
  p0_sd = 0.08,
  or_median = 2,
  or_logsd = 0.25,
  delta_median = 1,
  delta_logsd = 0.5
)
```

## Arguments

- data:

  Analytic cohort from
  [`analytic_cohort`](https://renguangxi202-glitch.github.io/nhefs-smoking-cessation-causal/reference/analytic_cohort.md);
  used to compute the AIPW estimate and influence-function SE when
  `tau_hat` or `se_tau` are not supplied.

- tau_hat:

  Observed ATE estimate (default: AIPW estimate).

- se_tau:

  Standard error of `tau_hat` (default: AIPW influence-function SE).

- tau_ci:

  Optional two-element confidence interval for `tau_hat`; if `NULL`, a
  Wald interval using `se_tau` is used.

- n_sim:

  Number of probabilistic bias draws (default 2,000).

- seed:

  Random seed for probabilistic draws.

- p0_scenario:

  Untreated-group prevalence of `U` for the deterministic grid (default
  0.30).

- or_scenarios:

  Odds ratios for `U` and treatment in the deterministic grid.

- delta_scenarios:

  Effects of `U` on 10-year weight change (kg) in the deterministic
  grid.

- p0_mean:

  Mean of the Beta prior for `p0` (default 0.30).

- p0_sd:

  SD of the Beta prior for `p0` (default 0.08).

- or_median:

  Median odds ratio for `U` and treatment (default 2.0).

- or_logsd:

  SD of `log(OR)` on the log scale (default 0.25).

- delta_median:

  Median effect of `U` on weight change, kg (default 1.0).

- delta_logsd:

  SD of `log(delta_Y)` (default 0.5).

## Value

A list with `grid` (deterministic scenarios), `draws` (probabilistic
draws) and `summary` (probabilistic summary table).

## Examples

``` r
dat <- analytic_cohort()
# \donttest{
qba <- quantitative_bias_analysis(dat, n_sim = 500, seed = 1)
head(qba$grid)
#>    p0 or_au        p1 delta_y    bias_kg adjusted_estimate_kg adjusted_ci_low
#> 1 0.3   1.5 0.3913043     0.5 0.04565217             3.399433        2.444842
#> 2 0.3   2.0 0.4615385     0.5 0.08076923             3.364316        2.409725
#> 3 0.3   2.5 0.5172414     0.5 0.10862069             3.336465        2.381874
#> 4 0.3   3.0 0.5625000     0.5 0.13125000             3.313836        2.359244
#> 5 0.3   1.5 0.3913043     1.0 0.09130435             3.353781        2.399190
#> 6 0.3   2.0 0.4615385     1.0 0.16153846             3.283547        2.328956
#>   adjusted_ci_high pct_bias_of_estimate ci_excludes_null
#> 1         4.354024             1.325139             TRUE
#> 2         4.318907             2.344477             TRUE
#> 3         4.291056             3.152917             TRUE
#> 4         4.268427             3.809775             TRUE
#> 5         4.308372             2.650278             TRUE
#> 6         4.238138             4.688954             TRUE
qba$summary
#>                              metric        value
#> 1                  observed_aipw_kg   3.44508552
#> 2                            se_tau   0.48704523
#> 3                             n_sim 500.00000000
#> 4                     p0_mean_prior   0.30000000
#> 5                       p0_sd_prior   0.08000000
#> 6                   or_median_prior   2.00000000
#> 7                delta_median_prior   1.00000000
#> 8        probabilistic_bias_mean_kg   0.17494536
#> 9      probabilistic_bias_median_kg   0.14946971
#> 10        probabilistic_bias_ci_low   0.02763988
#> 11       probabilistic_bias_ci_high   0.51627908
#> 12                 adjusted_mean_kg   3.24466923
#> 13               adjusted_median_kg   3.23847349
#> 14                  adjusted_ci_low   2.21033694
#> 15                 adjusted_ci_high   4.27777381
#> 16               prob_adjusted_le_0   0.00000000
#> 17          prob_adjusted_below_1kg   0.00000000
#> 18          prob_adjusted_below_2kg   0.00600000
#> 19 prob_bias_at_least_half_observed   0.00000000
# }
```

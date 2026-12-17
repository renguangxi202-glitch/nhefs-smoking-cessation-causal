# Run the full NHEFS causal analysis pipeline

Runs data preparation, propensity-score weighting, all nine estimators
(bootstrap CIs for the eight fast estimators; cross-fitted DML with
influence-function inference), diagnostics, IPCW sensitivity, E-values,
exploratory subgroups and quantitative bias analysis. Writes the result
tables to `<output_dir>/tables/` when `write_csv = TRUE`.

## Usage

``` r
run_analysis(
  output_dir = "outputs",
  seed = 20261218L,
  n_boot = 1000L,
  n_boot_ipcw = 500L,
  n_sim_bias = 2000L,
  dml_folds = 5L,
  dml_trees = 500L,
  write_csv = TRUE
)
```

## Arguments

- output_dir:

  Directory for CSV tables (default `"outputs"`).

- seed:

  Random seed for bootstrap and DML.

- n_boot:

  Number of bootstrap resamples for the fast estimators.

- n_boot_ipcw:

  Number of bootstrap resamples for IPCW.

- n_sim_bias:

  Number of probabilistic bias-analysis draws.

- dml_folds:

  Number of cross-fitting folds for DML.

- dml_trees:

  Number of random-forest trees for DML.

- write_csv:

  Logical; write tables to disk (default `TRUE`).

## Value

Invisibly, a list with all result tables and model objects.

## Examples

``` r
# \donttest{
res <- run_analysis(output_dir = tempfile(), n_boot = 10,
                    n_boot_ipcw = 5, n_sim_bias = 100,
                    dml_folds = 2, dml_trees = 50)
res$estimates
#>         estimator                              label estimate_kg        se
#> 1           naive                 Naive (unadjusted)    2.540581 0.5393162
#> 2             ols          OLS regression adjustment    3.462622 0.6965742
#> 3         iptw_ht            IPTW (Horvitz-Thompson)    3.424012 0.7870995
#> 4 iptw_stabilized       Stabilized IPTW (normalized)    3.440535 0.7480385
#> 5  iptw_truncated      Truncated IPTW (1st/99th pct)    3.459298 0.7094381
#> 6           gcomp  G-computation (interaction model)    3.514784 0.7348947
#> 7            aipw               AIPW (doubly robust)    3.445086 0.7432773
#> 8            tmle TMLE (Gaussian linear fluctuation)    3.444925 0.7376449
#> 9             dml   Cross-fitted DML (random forest)    3.739013 1.1337776
#>     ci_low  ci_high                                                ci_method
#> 1 2.161841 3.656643       percentile bootstrap (10 resamples; seed 20261218)
#> 2 2.772400 4.758753       percentile bootstrap (10 resamples; seed 20261218)
#> 3 2.727646 5.097306       percentile bootstrap (10 resamples; seed 20261218)
#> 4 2.761092 5.001079       percentile bootstrap (10 resamples; seed 20261218)
#> 5 2.844583 4.926487       percentile bootstrap (10 resamples; seed 20261218)
#> 6 2.794561 4.954675       percentile bootstrap (10 resamples; seed 20261218)
#> 7 2.794407 4.955290       percentile bootstrap (10 resamples; seed 20261218)
#> 8 2.792512 4.936239       percentile bootstrap (10 resamples; seed 20261218)
#> 9 1.516849 5.961176 Wald 95% CI using cross-fitted DML influence-function SE
# }
```

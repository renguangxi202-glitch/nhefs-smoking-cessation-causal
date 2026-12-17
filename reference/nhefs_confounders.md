# Pre-specified NHEFS confounders

Returns the base names of the pre-specified baseline confounders used in
the propensity-score and outcome models. Quadratic terms for age,
smoking intensity, smoking years and baseline weight are added
internally.

## Usage

``` r
nhefs_confounders()
```

## Value

A character vector of baseline confounder names.

## Examples

``` r
nhefs_confounders()
#> [1] "sex"            "race"           "age"            "education"     
#> [5] "smokeintensity" "smokeyrs"       "exercise"       "active"        
#> [9] "wt71"          
```

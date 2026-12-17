# Prepare the NHEFS data frame

Recodes education, exercise and daily activity as factors, and adds an
indicator for observing the 1982 weight. The function is idempotent.

## Usage

``` r
prepare_nhefs(data = nhefs)
```

## Arguments

- data:

  A NHEFS data frame (default: the bundled `nhefs` snapshot).

## Value

The input data frame with recoded factors and an `obs_wt82` indicator.

## Examples

``` r
d <- prepare_nhefs(nhefs)
table(d$education)
#> 
#> 8th grade or less        HS dropout       HS graduate   College dropout 
#>               311               351               659               126 
#>   College or more 
#>               182 
```

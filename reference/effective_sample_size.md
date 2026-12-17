# Effective sample size of a weight vector

Computes Kish's effective sample size, \\(\sum w_i)^2 / \sum w_i^2\\.

## Usage

``` r
effective_sample_size(weights)
```

## Arguments

- weights:

  Positive numeric vector of weights.

## Value

A scalar effective sample size.

## Examples

``` r
effective_sample_size(c(1, 1, 2, 2))
#> [1] 3.6
```

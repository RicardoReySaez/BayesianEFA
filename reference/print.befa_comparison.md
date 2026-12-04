# Print a Comparison of BEFA Models

Prints the tables of
[`befa_compare()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_compare.md),
each ordered from the best model.

## Usage

``` r
# S3 method for class 'befa_comparison'
print(x, digits = 2, ...)
```

## Arguments

- x:

  A `befa_comparison` object.

- digits:

  Number of decimal places of the ELPD, the criteria and the evidence
  (fit indices, weights and probabilities have three).

- ...:

  Ignored.

## Value

`x`, invisibly.

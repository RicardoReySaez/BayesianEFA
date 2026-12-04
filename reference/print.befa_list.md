# Print a List of BEFA Models

Prints the overview of the models fitted by
[`befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa.md)
with several values of `n_factors`, one row per model.

## Usage

``` r
# S3 method for class 'befa_list'
print(x, digits = 2, ...)
```

## Arguments

- x:

  A `befa_list` object.

- digits:

  Number of decimal places of the ELPD and the WAIC.

- ...:

  Ignored.

## Value

`x`, invisibly.

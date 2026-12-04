# Print BEFA Summary

Prints the tables of
[`summary.befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/summary.befa.md):
the standardized loadings, the variance the factors explain, the
Bayesian fit measures, the information criteria and the omega
coefficients.

## Usage

``` r
# S3 method for class 'summary.befa'
print(
  x,
  digits = 2,
  cutoff = NULL,
  sort = NULL,
  signif_stars = NULL,
  name_width = NULL,
  ...
)
```

## Arguments

- x:

  A `summary.befa` object.

- digits:

  Number of decimal places.

- cutoff, sort, signif_stars, name_width:

  Override the options given to
  [`summary.befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/summary.befa.md).

- ...:

  Ignored.

## Value

`x`, invisibly.

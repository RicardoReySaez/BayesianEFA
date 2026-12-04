# Print the Summary of a List of BEFA Models

Prints the tables of
[`summary.befa_list()`](https://ricardoreysaez.github.io/BayesianEFA/reference/summary.befa_list.md).

## Usage

``` r
# S3 method for class 'summary.befa_list'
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

  A `summary.befa_list` object.

- digits:

  Number of decimal places.

- cutoff, sort, signif_stars, name_width:

  Override the options given to
  [`summary.befa_list()`](https://ricardoreysaez.github.io/BayesianEFA/reference/summary.befa_list.md).

- ...:

  Ignored.

## Value

`x`, invisibly.

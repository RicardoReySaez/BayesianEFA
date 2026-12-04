# Extract Posterior Draws

Returns the posterior draws of a `befa` fit in one of the formats of the
posterior package, in the metric of the model or standardized.

## Usage

``` r
extract_posterior_draws(
  befa_fit,
  pars = NULL,
  format = c("matrix", "array", "df", "list", "rvars"),
  metric = c("model", "std", "raw")
)
```

## Arguments

- befa_fit:

  A `befa` object returned by
  [`befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa.md).

- pars:

  Character vector of parameter names, such as `"Lambda_std"` (all
  standardized loadings) or `"h2[3]"`. `NULL` (default) returns every
  parameter.

- format:

  Output format: `"matrix"` (default), `"array"`, `"df"`, `"list"` or
  `"rvars"`.

- metric:

  `"model"` (default) returns the parameters as the model estimates
  them; `"std"` returns the standardized loadings `Lambda_std`, the
  standardized uniquenesses `Psi_std` and the communalities `h2`; and
  `"raw"` the parameters in the units of the items, which the
  correlation model does not have.

## Value

The posterior draws in the requested format.

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- befa(HS_data, n_factors = 3, model = "raw", seed = 17)
extract_posterior_draws(fit, pars = "Lambda", format = "rvars")
extract_posterior_draws(fit, pars = "Lambda_std", metric = "std")
} # }
```

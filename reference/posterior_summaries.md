# Compute Posterior Summaries

Summarises the posterior draws of a `befa` fit with
[`posterior::summarise_draws()`](https://mc-stan.org/posterior/reference/draws_summary.html).

## Usage

``` r
posterior_summaries(
  befa_fit,
  pars = NULL,
  metric = c("model", "std", "raw"),
  ...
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

- metric:

  `"model"` (default) returns the parameters as the model estimates
  them; `"std"` returns the standardized loadings `Lambda_std`, the
  standardized uniquenesses `Psi_std` and the communalities `h2`; and
  `"raw"` the parameters in the units of the items, which the
  correlation model does not have.

- ...:

  Summary functions passed to
  [`posterior::summarise_draws()`](https://mc-stan.org/posterior/reference/draws_summary.html);
  by default its mean, median, SD, MAD, 5% and 95% quantiles, R-hat and
  effective sample sizes.

## Value

A `draws_summary` data frame.

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- befa(HS_data, n_factors = 3, seed = 17)
posterior_summaries(fit, pars = "h2")
} # }
```

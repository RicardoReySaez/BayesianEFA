# Summarize BEFA Results

Summarises the standardized solution of a fitted model: the posterior
means of the aligned loadings, their communalities and uniquenesses, the
convergence of each item and the variance each factor explains, followed
by the fit indices and the omega coefficients when the fit holds them.

## Usage

``` r
# S3 method for class 'befa'
summary(
  object,
  probs = c(0.025, 0.975),
  cutoff = 0,
  sort = TRUE,
  signif_stars = FALSE,
  name_width = 8L,
  ...
)
```

## Arguments

- object:

  A `befa` object returned by
  [`befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa.md).

- probs:

  Numeric vector of length 2 with the quantiles of the credible
  intervals (default `c(0.025, 0.975)`).

- cutoff:

  Loadings whose absolute posterior mean is below `cutoff` are hidden
  when printing.

- sort:

  Logical. If `TRUE` (default), the items are grouped by the factor of
  their largest loading, from the largest loading to the smallest within
  each factor, as `psych::fa.sort()` does. The factors themselves are
  always ordered by the variance they explain.

- signif_stars:

  Logical. Mark the loadings whose credible interval excludes zero with
  an asterisk.

- name_width:

  Width of the column of item names when printing (default 8, so the
  table keeps its width). Longer names are shortened in the middle,
  which keeps their start and end.

- ...:

  Ignored.

## Value

A `summary.befa` object with:

- `$estimates`: One row per item with its full name (from the columns of
  `data` or of the summary statistics; `Item_1`, ... when they have
  none), the standardized loadings, `h2`, `u2`, the largest R-hat and
  the smallest bulk and tail ESS of its loadings.

- `$sig_matrix`: Which loadings have a credible interval that excludes
  0.

- `$variance`: The share of the variance of the standardized items that
  each factor, and all of them, account for (posterior means).

- `$diagnostics`, `$fit_indices`, `$reliability`: Those of the fit.

- `$header`, `$probs`, `$print_options` and `$tables`: What
  [`print.summary.befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/print.summary.befa.md)
  shows.

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- befa(HS_data, n_factors = 3, seed = 17)
summary(fit, cutoff = 0.3, signif_stars = TRUE)
} # }
```

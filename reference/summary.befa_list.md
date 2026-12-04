# Summarize a List of BEFA Models

Summarises the models fitted by
[`befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa.md)
with several values of `n_factors`: an overview with one row per model,
the tables of
[`befa_compare()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_compare.md)
when the models were compared, and the loadings and the explained
variance of one of them.

## Usage

``` r
# S3 method for class 'befa_list'
summary(
  object,
  show = "best",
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

  A `befa_list` object.

- show:

  The models whose loadings are shown: `"best"` (default), the one with
  the highest ELPD (without an ELPD, the highest posterior model
  probability); `"all"`; or some of the numbers of factors fitted, such
  as `2` or `c(2, 3)`. Showing a model is not selecting it: the
  comparison tables hold the evidence for that decision.

- probs, cutoff, sort, signif_stars, name_width:

  See
  [`summary.befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/summary.befa.md).

- ...:

  Ignored.

## Value

A `summary.befa_list` object with `$header`, `$overview` (one row per
model), `$comparison`, `$shown` (the models whose loadings are shown),
`$models` (their
[`summary.befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/summary.befa.md)),
and `$best`, `$simpler`, `$issues` and `$failed`, which
[`print.summary.befa_list()`](https://ricardoreysaez.github.io/BayesianEFA/reference/print.summary.befa_list.md)
reports.

## Examples

``` r
if (FALSE) { # \dontrun{
fits <- befa(HS_data, n_factors = 1:3, seed = 17)
summary(fits)
summary(fits, show = 2, cutoff = 0.3)
} # }
```

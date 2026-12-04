# Bayesian Factor Scores

Draws the factor scores of every person from their conditional posterior
distribution, once per posterior draw of the (aligned) model parameters.

## Usage

``` r
befa_factor_scores(object, post_summaries = TRUE)
```

## Arguments

- object:

  A `befa` object returned by
  [`befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa.md),
  fitted to raw `data`.

- post_summaries:

  Logical. If `TRUE` (default), also returns posterior summaries
  computed with
  [`posterior::summarise_draws()`](https://mc-stan.org/posterior/reference/draws_summary.html).

## Value

A list of class `befa_factor_scores` with:

- `$eta_draws`: A `draws_array` with the scores `eta[i,m]` of person `i`
  on factor `m`.

- `$summary`: Their posterior summaries (if `post_summaries = TRUE`).

## Details

For person \\i\\ and each posterior draw of \\\mathbf{\Lambda}\\,
\\\mathbf{\Psi}\\ and \\\boldsymbol{\nu}\\, the factor scores follow
\$\$\boldsymbol{\eta}\_i \mid \mathbf{y}\_i \sim \mathcal{N}\left(
\mathbf{\Sigma}\_{\eta} \mathbf{\Lambda}^\top \mathbf{\Psi}^{-1}
(\mathbf{y}\_i - \boldsymbol{\nu}),\\ \mathbf{\Sigma}\_{\eta}\right),
\qquad \mathbf{\Sigma}\_{\eta} = (\mathbf{I}\_M + \mathbf{\Lambda}^\top
\mathbf{\Psi}^{-1} \mathbf{\Lambda})^{-1}\$\$ (Levy & Mislevy, 2016, pp.
199–200), computed in the metric the model was fitted to. With missing
values, the scores condition on the observed items of each person only.
The rows are those the model used: the complete rows under listwise
deletion, and the rows with at least one observed value under FIML. Set
the seed with [`set.seed()`](https://rdrr.io/r/base/Random.html) for
reproducible draws.

## References

Levy, R., & Mislevy, R. J. (2016). *Bayesian psychometric modeling*.
Chapman & Hall/CRC.

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- befa(HS_data, n_factors = 3, seed = 17)
scores <- befa_factor_scores(fit)
matrix(scores$summary$mean, ncol = 3)
} # }
```

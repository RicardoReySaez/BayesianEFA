# Bayesian Reliability Estimation (McDonald's Omega)

Computes McDonald's omega for the total score and for each factor at
every posterior draw, so the coefficients come with their full posterior
distribution.

## Usage

``` r
befa_reliability(object, probs = c(0.025, 0.975))
```

## Arguments

- object:

  A `befa` object returned by
  [`befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa.md).

- probs:

  Numeric vector of length 2 with the quantiles of the credible
  intervals (default `c(0.025, 0.975)`).

## Value

A list of class `befa_reliability` with:

- `$omega_draws`: A `draws_array` with `omega_total` and `omega_F1`,
  ..., `omega_FM`.

- `$summary`: Their posterior summaries from
  [`posterior::summarise_draws()`](https://mc-stan.org/posterior/reference/draws_summary.html).

- `$total`: The posterior mean, SD and credible interval of omega total.

- `$subscales`: The same for each factor, one row per factor.

## Details

Unlike Cronbach's \\\alpha\\, which assumes equal loadings, omega
follows the congeneric structure of the factor model. The coefficients
use the standardized solution (\\\mathbf{\Lambda}\\ and
\\\mathbf{\Psi}\\ of standardized items, with orthogonal factors), so
they describe the sum of the standardized items in every data model.

- Omega total, the share of the variance of the total score due to all
  the factors: \$\$\omega_t = \frac{\sum_m (\sum_j \lambda\_{jm})^2}
  {\sum_m (\sum_j \lambda\_{jm})^2 + \sum_j \psi_j}\$\$

- Omega of factor m, treating the uniquenesses as measurement error:
  \$\$\omega_m = \frac{(\sum_j \lambda\_{jm})^2} {(\sum_j
  \lambda\_{jm})^2 + \sum_j \psi_j}\$\$

## References

McDonald, R. P. (1999). *Test Theory: A Unified Treatment*. Lawrence
Erlbaum Associates.

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- befa(HS_data, n_factors = 3, seed = 17)
befa_reliability(fit)$subscales
} # }
```

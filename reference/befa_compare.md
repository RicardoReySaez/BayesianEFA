# Compare BEFA Models

Compares two or more models fitted to the same data, for instance with
different numbers of factors, in four tables, each ordered from the best
model to the worst: the Bayesian fit indices, the PSIS-LOO comparison
with stacking and pseudo-BMA+ weights, the information criteria with
Akaike weights, and the model evidence with posterior model
probabilities.

## Usage

``` r
befa_compare(
  ...,
  criteria = c("fit", "loo", "ic", "evidence"),
  model_prior = NULL,
  repetitions = 1L,
  pseudobma_bb = TRUE,
  seed = NULL,
  bridge_args = list()
)
```

## Arguments

- ...:

  Two or more `befa` objects fitted to the same data with the same data
  model (not with `prior_only = TRUE`, which leaves the likelihood out),
  or one list of them. Their names label the models (`Model 1`,
  `Model 2`, ... when they have none). A `befa_list` given alone returns
  the comparison it holds, if any; with other arguments, or without one,
  the comparison is computed.

- criteria:

  Tables to compute: any of `"fit"`, `"loo"`, `"ic"` and `"evidence"`
  (default all four). Fits to summary statistics have no pointwise
  log-likelihood, so they allow only `"evidence"`.

- model_prior:

  Prior model probabilities, one per model, for the posterior model
  probabilities. `NULL` (default) makes the models equally probable a
  priori.

- repetitions:

  Repetitions of bridge sampling per model (default 1). The Monte Carlo
  error of each evidence comes from the closed form of Micaletto and
  Vehtari (2025), so repetitions are not needed for it.

- pseudobma_bb:

  Logical. Use the Bayesian bootstrap for the pseudo-BMA weights
  (pseudo-BMA+, default) or not.

- seed:

  Seed of the Bayesian bootstrap and of the simulation of the posterior
  model probabilities, for reproducible results.

- bridge_args:

  List of other arguments of
  [`befa_bridge_sampler()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_bridge_sampler.md),
  such as `method` or `maxiter`.

## Value

An object of class `befa_comparison` with `$models` (the names), `$fit`
(the table of fit indices), `$loo` (the `loo` objects and the comparison
table), `$ic` (the criteria and their Akaike weights), `$evidence` (the
`bridge` objects, the table and the prior model probabilities) and
`$notes`. Every table is ordered from the best model.

## Details

***Bayesian fit indices***

The posterior means of the fit indices of
[`befa_fit_measures()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_fit_measures.md)
and the posterior predictive p-value, ordered by BRMSEA. A fit without
`$fit_indices` gets them computed, which fits its null model.

***LOO comparison***

Each model's ELPD from PSIS-LOO, ordered from the largest, its
difference from the best model (`elpd_diff`, with its standard error
`se_diff`), and `p_worse`, the probability that the model predicts worse
than the best one, \\\Phi(-\mathrm{elpd\\diff} / \mathrm{se\\diff})\\.
The weights come from
[`loo::loo_model_weights()`](https://mc-stan.org/loo/reference/loo_model_weights.html):
stacking chooses the mixture of the models' predictive distributions
that predicts best (Yao et al., 2018), and pseudo-BMA+ normalizes
\\\exp(\mathrm{elpd}\_k)\\ over a Bayesian bootstrap of the
observations. Neither is a probability of a model.

***Information criteria***

WAIC, DIC, DIC_i and BPIC of each model (see
[`befa_fit_measures()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_fit_measures.md)),
ordered by WAIC; lower values indicate better expected predictive
accuracy. Each comes with its Akaike weights, \\w_k = \exp(-\Delta_k /
2) / \sum_j \exp(-\Delta_j / 2)\\, where \\\Delta_k\\ is the difference
from the smallest value. LOOIC is \\-2\\ times the ELPD of the LOO
comparison.

***Model evidence***

The log marginal likelihood of each model from
[`befa_bridge_sampler()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_bridge_sampler.md),
ordered from the largest, with the Monte Carlo standard error of
Micaletto and Vehtari (2025) (with repetitions, their median), which is
reliable below 0.3; and the posterior model probabilities \$\$P(M_k \mid
y) = \frac{p(y \mid M_k) P(M_k)} {\sum_j p(y \mid M_j) P(M_j)}.\$\$
Their intervals come from simulating the log evidences from their
estimates and Monte Carlo errors. Unlike the LOO weights, these
probabilities depend on the priors of every parameter, and assume that
one of the compared models generated the data.

The fit indices, the LOO and the information criteria come from
`$fit_indices` when the fit holds them; otherwise they are computed.

## References

Micaletto, G., & Vehtari, A. (2025). *Bridge sampling diagnostics*.
arXiv:2508.14487.
[doi:10.48550/arXiv.2508.14487](https://doi.org/10.48550/arXiv.2508.14487)

Yao, Y., Vehtari, A., Simpson, D., & Gelman, A. (2018). Using stacking
to average Bayesian predictive distributions. *Bayesian Analysis,
13*(3), 917-1007.
[doi:10.1214/17-BA1091](https://doi.org/10.1214/17-BA1091)

## Examples

``` r
if (FALSE) { # \dontrun{
fit2 <- befa(HS_data, n_factors = 2, seed = 17)
fit3 <- befa(HS_data, n_factors = 3, seed = 17)
befa_compare(two = fit2, three = fit3, seed = 1)
} # }
```

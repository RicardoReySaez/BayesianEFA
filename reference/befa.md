# Bayesian Exploratory Factor Analysis

Fits an exploratory factor model with Stan and returns posterior draws
of interpretable parameters. The loading matrix is left unrestricted
during estimation; its rotational indeterminacy is resolved afterwards,
draw by draw, with Varimax and the Efficient Rotation-Sign-Permutation
(E-RSP) alignment of
[`rsp_align()`](https://ricardoreysaez.github.io/BayesianEFA/reference/rsp_align.md).

## Usage

``` r
befa(
  data = NULL,
  n_factors = NULL,
  ordered = FALSE,
  sample_nobs = NULL,
  sample_mean = NULL,
  sample_cov = NULL,
  sample_cor = NULL,
  model = c("cor", "cov", "raw"),
  lambda_prior = c("unit_vector", "normal"),
  missing = c("listwise", "FIML"),
  method = c("mcmc", "advi", "pathfinder"),
  backend = "auto",
  rotate = c("varimax", "none"),
  rsp_args = NULL,
  prior = list(),
  prior_only = FALSE,
  factor_scores = FALSE,
  compute_fit_indices = TRUE,
  compute_reliability = TRUE,
  loo_args = NULL,
  compare = TRUE,
  compare_criteria = c("fit", "loo", "ic"),
  verbose = TRUE,
  ...
)
```

## Arguments

- data:

  Numeric matrix or data frame with one row per person and one column
  per item. Leave it `NULL` to fit summary statistics instead.

- n_factors:

  Number of latent factors, smaller than the number of items. With
  several values, such as `1:3`, one model is fitted per value and a
  `befa_list` is returned (see Value).

- ordered:

  Ordinal factor analysis. Not implemented yet; only `FALSE` is
  accepted.

- sample_nobs, sample_mean, sample_cov, sample_cor:

  Summary statistics used instead of `data`: the sample size, the item
  means (raw model only), and the covariance or correlation matrix. The
  covariance and raw models need `sample_cov`.

- model:

  Data model: `"cor"` (default) fits the correlation matrix of the
  standardized items, `"cov"` their covariance matrix, and `"raw"` the
  means and the covariance matrix.

- lambda_prior:

  Prior on the loadings: `"unit_vector"` (default), the unit-vector
  prior of Rey-Sáez et al. (2026), or `"normal"`, independent normal
  priors in the metric of the items (not available for `"cor"`).

- missing:

  Treatment of missing values: `"listwise"` (default) keeps the complete
  rows, and `"FIML"` uses every observed value. FIML needs `data`.

- method:

  Estimation method: `"mcmc"` (default) samples with NUTS, `"advi"` fits
  automatic differentiation variational inference, and `"pathfinder"`
  runs Pathfinder.

- backend:

  Stan interface: `"auto"` (default) takes the first one installed among
  stanli, cmdstanr, stanr and rstan that runs `method`. stanli needs no
  C++ compiler; the others compile each model once and keep it for later
  sessions (see
  [`befa_compile_models()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_compile_models.md)).

- rotate:

  `"varimax"` (default) aligns the draws with Varimax and E-RSP, and
  orders the factors by the variance they explain (F1 explains the
  most); `"none"` returns the loadings as Stan sampled them.

- rsp_args:

  List with `max_iter` (default 1000) and `threshold` (default 1e-6) for
  [`rsp_align()`](https://ricardoreysaez.github.io/BayesianEFA/reference/rsp_align.md).

- prior:

  Named list of prior hyperparameters that replace the defaults (see
  Details): `xi`, `h2`, `lambda`, `psi`, `sigma` and `nu`.

- prior_only:

  Logical. Draw from the prior alone, leaving the likelihood out
  (default `FALSE`), to see what the priors imply for the loadings, the
  communalities or the omega coefficients. The data still set the number
  of items and their names, the scale of the normal prior and the
  starting values, and the draws are aligned as usual. The fit indices,
  the factor scores and the comparison of the models need the
  likelihood, so they are skipped.

- factor_scores:

  Logical. Draw the factor scores of every person (see
  [`befa_factor_scores()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_factor_scores.md));
  needs `data`. The draws follow `seed`.

- compute_fit_indices:

  Logical. Compute the Bayesian fit indices and PSIS-LOO (see
  [`befa_fit_measures()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_fit_measures.md));
  needs `data`. Outside the correlation model, this fits the null model
  with the same backend and method.

- compute_reliability:

  Logical. Compute the omega coefficients (see
  [`befa_reliability()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_reliability.md)).

- loo_args:

  List with `r_eff` and `cores` for the PSIS-LOO of the fit indices.

- compare:

  Logical. With several values of `n_factors`, compare the models with
  [`befa_compare()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_compare.md)
  (default `TRUE`). Ignored with one value.

- compare_criteria:

  Tables of the comparison: any of `"fit"`, `"loo"`, `"ic"` and
  `"evidence"`. The default `c("fit", "loo", "ic")` reuses the
  quantities every fit already has; add `"evidence"` for the model
  evidence and the posterior model probabilities from bridge sampling.
  `"fit"` needs `compute_fit_indices = TRUE`.

- verbose:

  Logical. Show the progress bar, the convergence checks and other
  messages.

- ...:

  Options of the estimation method. MCMC takes `chains` (default 4),
  `parallel_chains` (chains that run at once; default up to 4, leaving
  two cores free), `iter_warmup` and `iter_sampling` (default 1000
  each), `adapt_delta` (0.9), `max_treedepth` (15), `seed`, `refresh`
  (iterations between progress updates; `0` hides the progress bar) and
  `init`; the rstan names `iter` (warmup included), `warmup`, `cores`
  and `control` are also accepted. ADVI takes `algorithm` (`"meanfield"`
  or `"fullrank"`), `iter`, `draws`, `tol_rel_obj`, `seed`, `refresh`
  and `init`; Pathfinder takes `draws`, `num_paths`, `iter`,
  `psis_resample`, `seed`, `refresh` and `init`.

## Value

An object of class `befa` with:

- `$draws`: A `draws_array` of the final parameters in the metric of the
  model: `Lambda_std`, `Psi_std` and `h2` for the correlation model;
  `Lambda`, `Psi`, `sigma`, `h2` and (raw model) `nu` for the
  unit-vector prior; `Lambda`, `Psi` and (raw model) `nu` for the normal
  prior. Use
  [`extract_posterior_draws()`](https://ricardoreysaez.github.io/BayesianEFA/reference/extract_posterior_draws.md)
  with `metric = "std"` for the standardized solution.

- `$diagnostics`: The convergence checks (see the messages after the
  fit).

- `$fit`: The method, backend, settings, sampler diagnostics and run
  times, and the draws of the parameters of the Stan program with their
  log densities. Those parameters are not identified and are not meant
  for inference;
  [`befa_bridge_sampler()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_bridge_sampler.md)
  needs them.

- `$rsp`: The reference loadings, objective and sign and permutation
  vectors of the alignment, and `factor_order`, the order in which the
  aligned factors were placed (`NULL` with `rotate = "none"`).

- `$spec`, `$stan_code`, `$stan_data`, `$data`: The structure of the
  model, its Stan program, the data passed to Stan and the prepared
  data.

- `$eta`: The draws of the factor scores (if `factor_scores = TRUE`),
  also returned by
  [`extract_posterior_draws()`](https://ricardoreysaez.github.io/BayesianEFA/reference/extract_posterior_draws.md)
  in every metric.

- `$reliability`: The omega coefficients (if
  `compute_reliability = TRUE`).

- `$fit_indices`: The fit indices (if `compute_fit_indices = TRUE`).

- `$n_factors`, `$model_type`, `$lambda_prior`, `$missing`, `$method`,
  `$backend`, `$rotation`, `$priors_used`, `$options` and `$call`.

With `prior_only = TRUE`, `$draws` and everything computed from them
describe the prior, and `$options$prior_only` is `TRUE`.

With several values of `n_factors`, an object of class `befa_list`: a
list with one `befa` object per model, named `nf1`, `nf2`, ... after its
number of factors. Each fit is the one `befa()` returns for that number
of factors and the same `seed`; the data, the saturated model and the
null model of the fit indices are computed once. Its attributes are
`"n_factors"` (those fitted), `"comparison"` (the result of
[`befa_compare()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_compare.md),
or `NULL`), `"null_model"`, `"call"` and `"failed"` (the error of each
model that could not be fitted; the others are kept). See
[`summary.befa_list()`](https://ricardoreysaez.github.io/BayesianEFA/reference/summary.befa_list.md).

## Details

***The factor model***

Each observed vector is \\\mathbf{y}\_i = \boldsymbol{\nu} +
\mathbf{\Lambda} \boldsymbol{\eta}\_i + \boldsymbol{\epsilon}\_i\\, with
\\\boldsymbol{\eta}\_i \sim \mathcal{N}(\mathbf{0}, \mathbf{I}\_M)\\ and
\\\boldsymbol{\epsilon}\_i \sim \mathcal{N}(\mathbf{0},
\mathbf{\Psi})\\, so that \\\mathbf{y}\_i \sim
\mathcal{N}(\boldsymbol{\nu}, \mathbf{\Lambda}\mathbf{\Lambda}^\top +
\mathbf{\Psi})\\. The correlation model fits the standardized items
(\\\boldsymbol{\nu} = \mathbf{0}\\, unit variances), the covariance
model the centered items, and the raw model also estimates the means.

***Prior distributions***

- Unit-vector prior: each row of the standardized loadings is
  \\\sqrt{h^2_j}\\\mathbf{z}\_j / \lVert \mathbf{z}\_j \rVert\\, with a
  direction uniform on the sphere and a communality \\h^2_j \sim
  \text{Beta}(a, b)\\ (`h2`). By default, \\a\\ and \\b\\ depend on the
  numbers of items \\J\\ and of factors \\M\\: with \\\mu_1 = \sqrt{M /
  (J + 1)}\\ and \\\mu_2 = \sqrt{M (M + 2) / ((J + 1)(J + 3))}\\, the
  mean and second moment of \\h^2_j\\, \\a = \mu_1 s\\ and \\b = (1 -
  \mu_1) s\\, with \\s = (\mu_1 - \mu_2) / (\mu_2 - \mu_1^2)\\. Then
  every correlation the model implies has the second and fourth moments
  of a correlation under the LKJ(1) prior, uniform on the \\J \times J\\
  correlation matrices, whatever the number of factors, so a model with
  more factors does not expect weaker correlations a priori (with
  uniform communalities, their SD is \\1 / (2\sqrt{M})\\), which would
  favour it in the comparison of models. `h2 = c(1, 1)` gives uniform
  communalities. The norm of \\\mathbf{z}\_j\\ has density proportional
  to \\\lVert \mathbf{z}\_j \rVert^{\xi} e^{-\lVert \mathbf{z}\_j
  \rVert^2/2}\\ (`xi`, default 100), which keeps it away from zero; it
  does not affect the loadings. With one factor, each loading follows a
  Beta prior scaled to (-1, 1) (`lambda`, default `c(1, 1)`). The
  uniquenesses are \\1 - h^2_j\\, so Heywood cases cannot occur. Outside
  the correlation model, the item standard deviations \\\sigma_j\\
  follow a half-Student-t (`sigma`, default `c(3, 0, 2.5)`).

- Normal prior (covariance and raw models): \\\lambda\_{jm} \sim
  \mathcal{N}(m s_j, s\\ s_j)\\ and \\\psi_j \sim \text{Inv-Gamma}(a,
  b\\ s_j^2)\\, where \\s_j\\ is the standard deviation of item j
  (`lambda`, default `c(0, 10)`; `psi`, default `c(0.5, 0.5)`). Scaling
  by \\s_j\\ makes the prior independent of the units of the items.

- Means (raw model): \\\nu_j \sim \mathcal{N}(m, s)\\ (`nu`, default
  `c(0, 40)`).

***Estimation***

The Stan program is generated for the structure of the model and
compiled once per backend. Its likelihood uses the Woodbury identity,
whose cost grows with the number of items times the number of factors
instead of the cube of the number of items; under FIML, the rows are
grouped by the items they observe. Each chain runs in its own background
process, starting from the maximum-likelihood EFA that
[`stats::factanal()`](https://rdrr.io/r/stats/factanal.html) computes,
and the convergence checks use the aligned parameters only.

## References

Lewandowski, D., Kurowicka, D., & Joe, H. (2009). Generating random
correlation matrices based on vines and extended onion method. *Journal
of Multivariate Analysis, 100*(9), 1989-2001.
[doi:10.1016/j.jmva.2009.04.008](https://doi.org/10.1016/j.jmva.2009.04.008)

Rey-Sáez, R., Franco-Martínez, A., Revuelta, J., & Vadillo, M. A.
(2026). A unified framework for psychometrics in experimental
psychology: The standardized generalized hierarchical factor model.
*Psychological Methods*. Advance online publication.
[doi:10.1037/met0000846](https://doi.org/10.1037/met0000846)

Rey-Sáez, R., & Revuelta, J. (2026). An efficient
rotation-sign-permutation algorithm to solve rotational indeterminacy in
Bayesian exploratory factor analysis. *Bayesian Analysis*. Advance
publication. [doi:10.1214/26-BA1611](https://doi.org/10.1214/26-BA1611)

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- befa(HS_data, n_factors = 3, seed = 17)
extract_posterior_draws(fit, pars = "Lambda_std", format = "rvars")
posterior_summaries(fit, pars = "h2")

# One model per number of factors, compared
fits <- befa(HS_data, n_factors = 1:3, seed = 17)
summary(fits)
fits$nf2

# What the priors imply, before seeing the data
prior_fit <- befa(HS_data, n_factors = 3, prior_only = TRUE, seed = 17)
summary(prior_fit)
} # }
```

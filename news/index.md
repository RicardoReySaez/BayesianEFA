# Changelog

## BayesianEFA 0.2.0

### Breaking changes and migration

- Fits no longer contain a `$stanfit` object. Use
  [`extract_posterior_draws()`](https://ricardoreysaez.github.io/BayesianEFA/reference/extract_posterior_draws.md)
  and
  [`posterior_summaries()`](https://ricardoreysaez.github.io/BayesianEFA/reference/posterior_summaries.md)
  to access the final, aligned parameters. `$draws` is a
  [`posterior::draws_array`](https://mc-stan.org/posterior/reference/draws_array.html);
  `$fit$draws` contains the unaligned Stan parameter draws used for
  bridge sampling.
- Parameter names follow the model’s metric: `Lambda_std`, `Psi_std` and
  `h2` for `model = "cor"`; `Lambda` and `Psi` for covariance and raw
  models, with `sigma` and `h2` under the unit-vector prior and `nu` for
  the raw model. Use `metric = "std"` with the extraction or summary
  helpers to obtain standardized parameters. The correlation model has
  no raw metric.
- For two or more factors under the unit-vector prior, the default
  communality prior is now `h2 ~ Beta(a, b)`, with hyperparameters
  depending on the numbers of items and factors. The implied
  correlations match the second and fourth moments of LKJ(1)
  correlations across factor counts. To retain the previous uniform
  communality prior, set `prior = list(h2 = c(1, 1))`. The one-factor
  prior is unchanged.
- The normal loading prior for covariance and raw models now estimates
  `Sigma = Lambda Lambda' + Psi` directly. Loading priors scale with
  each item’s SD and uniqueness priors with its variance. Results from
  the old parameterization should be refitted and reviewed.
- `backend = "auto"` now tries stanli, cmdstanr, stanr and rstan, in
  that order, selecting one that supports the requested method. Specify
  the backend explicitly to keep that choice reproducible. The MCMC
  default `adapt_delta` is 0.9 (previously 0.95).
- MCMC options use cmdstanr names (`iter_warmup`, `iter_sampling`,
  `parallel_chains`, `adapt_delta`, `max_treedepth`). The rstan aliases
  `iter`, `warmup`, `cores` and `control` remain supported. Unknown
  options are errors.
- Aligned factors are ordered by explained variance, with the strongest
  factor named F1. Factor labels may differ from earlier fits.

See the “Migrating to BayesianEFA 0.2.0” vignette for examples. Refit
models saved with 0.1.0; their internal structure is not converted
automatically.

### Estimation and installation

- Stan programs are generated for each model structure instead of being
  precompiled into the package. The package’s own C++ code uses Rcpp and
  RcppArmadillo; a Stan backend is optional at installation and required
  when fitting a model.
- Four backends support MCMC and ADVI: stanli, cmdstanr, stanr and
  rstan. Pathfinder is available through stanli, cmdstanr and stanr.
- Compiled models are cached in
  `tools::R_user_dir("BayesianEFA", "cache")` across sessions.
  [`befa_compile_models()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_compile_models.md)
  prepares models in advance and
  [`befa_clear_cache()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_clear_cache.md)
  removes cached models. stanli interprets the programs and needs no
  model compilation.
- Chains run in separate background R processes with a shared progress
  display and maximum-likelihood EFA starting values. Backends are not
  loaded in the user’s R session.
- The likelihood uses the Woodbury identity and groups incomplete rows
  by their observed items. C++ implementations also handle the
  null-model pointwise log-likelihood and saturated-model EM estimates
  under FIML.
- Pathfinder through cmdstanr and stanr computes Pareto k on all
  candidate draws before PSIS resampling.

### New features

- [`befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa.md)
  accepts several factor counts, for example `n_factors = 1:3`, and
  returns a `befa_list` with models named `nf1`, `nf2`, etc. Saturated
  and null models are shared, and a failed candidate does not stop the
  others. By default, the successful models are compared using fit
  indices, PSIS-LOO and information criteria.
- [`befa_compare()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_compare.md)
  compares models fitted to the same data and data model: Bayesian fit
  indices; PSIS-LOO differences, stacking and pseudo-BMA+ weights;
  information criteria and Akaike weights; and optional bridge sampling
  evidence and posterior model probabilities. Predictive weights and
  posterior model probabilities are reported separately.
- [`befa_bridge_sampler()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_bridge_sampler.md)
  estimates log marginal likelihoods through the optional bridgesampling
  package, accounting for rotational symmetry. Model comparisons report
  Monte Carlo uncertainty and accept prior model probabilities. Evidence
  is opt-in in multi-factor
  [`befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa.md)
  calls via `compare_criteria = c("fit", "loo", "ic", "evidence")`.
- [`befa_fit_measures()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_fit_measures.md)
  adds WAIC, DIC, parameterization-invariant DIC_i and BPIC, with
  standard errors, alongside ELPD, LOOIC and p_loo.
- `befa(prior_only = TRUE)` samples the prior for inspecting aligned
  loadings, communalities and reliability. Factor scores, fit measures
  and model comparisons are skipped because they require the likelihood.

### Posterior processing and summaries

- Factor scores, reliability, fit measures and summaries use the final,
  aligned draws across backends and estimation methods. Factor scores
  follow `seed` and are available through
  [`extract_posterior_draws()`](https://ricardoreysaez.github.io/BayesianEFA/reference/extract_posterior_draws.md)
  when computed. Omega always uses the standardized solution.
- MCMC diagnostics report divergences, maximum tree depth, R-hat and
  effective sample sizes for the aligned parameters, with guidance when
  checks fail. ADVI and Pathfinder report approximation Pareto k when
  the backend provides the quantities needed to compute it.
- [`rsp_align()`](https://ricardoreysaez.github.io/BayesianEFA/reference/rsp_align.md)
  uses a C++ Varimax implementation that reproduces
  `stats::varimax(normalize = FALSE)`; the alignment algorithm is
  unchanged.
- [`summary()`](https://rdrr.io/r/base/summary.html) adds explained
  variance and information-criterion tables, uses item names, groups
  items by their main factor by default, and reports convergence
  problems. `name_width` controls the item-name column.
  [`summary()`](https://rdrr.io/r/base/summary.html) on a `befa_list`
  shows the model comparison and the loadings of the model with the
  highest ELPD by default; `show` selects other models.

### Documentation

- The README and tutorials use the new interface and updated prior.
  Sampling examples are precomputed, so package builds and checks do not
  need to run Stan to build the tutorials.
- A migration vignette documents changed defaults, parameter names and
  extraction of posterior draws. `RELEASING.md` describes version
  numbers, annotated Git tags and the release checklist.
- References now cite the published standardized generalized
  hierarchical factor model (*Psychological Methods*,
  <doi:10.1037/met0000846>) and E-RSP algorithm (*Bayesian Analysis*,
  <doi:10.1214/26-BA1611>).

## BayesianEFA 0.1.0

- Initial release.

### Features

- Bayesian Exploratory Factor Analysis via Hamiltonian Monte Carlo
  (Stan).
- Three model parameterizations: correlation (`"cor"`), covariance
  (`"cov"`), and full unstandardized (`"raw"`).
- Unit-vector prior for factor loadings ensuring valid variance
  partitioning and Heywood case prevention (Rey-Sáez et al., 2026).
- RSP alignment algorithm with Varimax rotation for resolving rotational
  indeterminacy across MCMC draws.
- Full Information Maximum Likelihood (FIML) for missing data handling.
- Bayesian fit indices: BRMSEA, BCFI, BTLI, SRMR, Chi-squared with
  posterior predictive p-value, and PSIS-LOO cross-validation.
- Omega reliability coefficients (total and subscale) with full
  posterior uncertainty quantification.
- Bayesian factor scores with posterior distributions.
- Dual backend support: `rstan` and `cmdstanr`.
- Efficient C++ implementations (RcppArmadillo) for the RSP algorithm
  and factor score computation.

# Migrating to BayesianEFA 0.2.0

Version 0.2.0 rewrites the estimation pipeline and adds model comparison
and prior-only sampling. Existing calls to `befa(data, n_factors)` still
fit a model, but the default priors, backend selection and fit object
have changed. Refit analyses saved with 0.1.0: there is no automatic
conversion of their internal fit objects. Keep the original package
version and results if you need to reproduce an earlier analysis.

The examples below illustrate the interface and are not run when
building this vignette. Fitting requires an installed, working Stan
backend.

## Install a backend separately

Stan models are generated when needed, rather than compiled into the
package at installation. The package’s own C++ code still needs an R
compilation toolchain when installing from source.

`backend = "auto"` selects the first available backend that supports the
method, in this order: stanli, cmdstanr, stanr, rstan. Pin the backend
in analysis scripts; installing another interface can otherwise change
which one is selected.

| Backend  | MCMC | ADVI | Pathfinder | Model compilation                         |
|:---------|:-----|:-----|:-----------|:------------------------------------------|
| stanli   | Yes  | Yes  | Yes        | Interpreted; install its runtime          |
| cmdstanr | Yes  | Yes  | Yes        | Compiled; install CmdStan                 |
| stanr    | Yes  | Yes  | Yes        | Compiled                                  |
| rstan    | Yes  | Yes  | No         | Compiled; compatible StanHeaders required |

For example, to use stanli:

``` r

install.packages("stanli", repos = c("https://seantalts.r-universe.dev",
                                     getOption("repos")))
stanli::stanli_install()
```

Compiled backends cache each generated model across sessions. Use
[`befa_compile_models()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_compile_models.md)
to compile models ahead of time, and
[`befa_clear_cache()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_clear_cache.md)
to remove cached models.

## Review the changed defaults

With two or more factors and `lambda_prior = "unit_vector"`, the default
Beta prior on the communalities now depends on the number of items and
factors. The implied correlations match the second and fourth moments of
LKJ(1) correlations, so increasing the number of factors does not imply
progressively weaker correlations a priori. This is a moment match, not
a full LKJ prior on the correlation matrix. The one-factor prior is
unchanged. See [The Unit-Vector
Prior](https://ricardoreysaez.github.io/BayesianEFA/articles/unit_vector_prior.md)
for a visual explanation.

To retain the uniform communality prior used in 0.1.0, specify it
explicitly:

``` r

library(BayesianEFA)

fit <- befa(HS_data, n_factors = 3, backend = "stanli",
            prior = list(h2 = c(1, 1)), adapt_delta = 0.95, seed = 17)
```

This retains those prior and sampler settings, but does not promise
identical draws to 0.1.0. The pipeline, initial values and factor
ordering have changed. For the normal loading prior in covariance and
raw models, the covariance is now parameterized directly as
`Lambda Lambda' + Psi`, and the priors scale with item SDs and
variances. Review those fits separately.

The MCMC default `adapt_delta` is now 0.9 instead of 0.95. Diagnostics
are computed after alignment, using R-hat \< 1.01 and ESS \> 400 as
targets, and also report divergences and maximum tree depth. Short runs
can still produce convergence warnings.

## Update sampler arguments

The preferred MCMC names follow cmdstanr across all backends:

``` r

fit <- befa(HS_data, n_factors = 3, backend = "stanli", method = "mcmc",
            chains = 4, parallel_chains = 4,
            iter_warmup = 1000, iter_sampling = 1000, seed = 17)
```

The rstan aliases `iter`, `warmup`, `cores` and
`control = list(adapt_delta = ..., max_treedepth = ...)` remain
accepted. `iter` includes warmup: `iter = 2000, warmup = 1000`
corresponds to `iter_warmup = 1000, iter_sampling = 1000`. Unknown
options now produce an error. ADVI and Pathfinder have their own
options; see
[`?befa`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa.md).

## Extract aligned parameters through the public helpers

The fit no longer has `$stanfit`. Use
[`extract_posterior_draws()`](https://ricardoreysaez.github.io/BayesianEFA/reference/extract_posterior_draws.md)
and
[`posterior_summaries()`](https://ricardoreysaez.github.io/BayesianEFA/reference/posterior_summaries.md)
rather than backend-specific extraction functions. Parameter names
depend on the metric:

| Model / prior      | Loadings     | Uniquenesses | Other parameters    |
|:-------------------|:-------------|:-------------|:--------------------|
| `cor`, unit vector | `Lambda_std` | `Psi_std`    | `h2`                |
| `cov`, unit vector | `Lambda`     | `Psi`        | `sigma`, `h2`       |
| `raw`, unit vector | `Lambda`     | `Psi`        | `sigma`, `h2`, `nu` |
| `cov`, normal      | `Lambda`     | `Psi`        |                     |
| `raw`, normal      | `Lambda`     | `Psi`        | `nu`                |

``` r

# Correlation model: standardized loadings
draws <- extract_posterior_draws(fit, pars = "Lambda_std", format = "rvars")
posterior_summaries(fit, pars = "h2")

# Covariance/raw model: request standardization explicitly
raw_fit <- befa(HS_data, n_factors = 3, model = "raw",
                backend = "stanli", seed = 17)
extract_posterior_draws(raw_fit, pars = "Lambda")
extract_posterior_draws(raw_fit, pars = "Lambda_std", metric = "std")
```

`metric = "model"` is the default. `metric = "raw"` is unavailable for a
correlation model because it has no item-scale parameters. `$draws`
holds the final parameter draws; `$fit$draws` holds unaligned Stan
parameter draws for internal computations such as bridge sampling.

Aligned factors are ordered by explained variance, so F1 is the
strongest factor. Do not match factors from old and new fits by label
alone. [`summary()`](https://rdrr.io/r/base/summary.html) adds variance
explained and information criteria, uses item names and sorts items by
their main factor by default. Use `sort = FALSE` to retain the input
item order.

## Compare several numbers of factors

``` r

fits <- befa(HS_data, n_factors = 1:3, backend = "stanli", seed = 17)
summary(fits)
summary(fits, show = 2)

# Each entry is an ordinary befa fit
extract_posterior_draws(fits$nf2, pars = "Lambda_std")

# Reuse the comparison computed by befa()
befa_compare(fits)
```

The returned `befa_list` contains `nf1`, `nf2`, etc. A single factor
count still returns a `befa`. Fit indices, PSIS-LOO and information
criteria are compared by default. `summary(fits)` shows the loadings of
the model with the highest ELPD; inspect the comparison and diagnostics
before choosing a model. A failed candidate is reported without stopping
the others.

For bridge sampling evidence and posterior model probabilities, install
the optional bridgesampling package and request `"evidence"`:

``` r

comparison <- befa_compare(fits, criteria = "evidence", seed = 17)
```

Stacking and pseudo-BMA+ weights describe predictive combinations; they
are not posterior model probabilities. Evidence and posterior model
probabilities depend on parameter priors and prior model probabilities.
Fits to summary statistics support evidence comparisons, but lack the
pointwise log-likelihood needed for the other comparison tables.

## Inspect priors before fitting

``` r

prior_fit <- befa(HS_data, n_factors = 3, prior_only = TRUE,
                  backend = "stanli", seed = 17)
summary(prior_fit)
posterior_summaries(prior_fit, pars = "h2")
```

Prior-only fits skip the likelihood, factor scores, fit measures and
model comparison. The data still supply item names, dimensions, scales
for the normal prior and initial values. These fits are intended to
inspect what the chosen priors imply for aligned loadings, communalities
and reliability.

# Compile the Stan models of BayesianEFA in advance

Every structure of the model (correlation, covariance or raw model,
prior on the loadings, complete or incomplete data) has its own Stan
program, which
[`befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa.md)
compiles the first time it is needed and keeps in a cache for later
sessions. This function compiles all of them at once, for instance right
after installing the package. The stanli backend interprets the programs
and never compiles them.

## Usage

``` r
befa_compile_models(backend = "auto", quiet = FALSE)
```

## Arguments

- backend:

  Stan backend: `"auto"` (the one
  [`befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa.md)
  would use, which needs no compilation when it is stanli), or one of
  `"cmdstanr"`, `"stanr"` and `"rstan"`.

- quiet:

  Logical. If `TRUE`, no messages are shown.

## Value

Invisibly, the folders of the compiled models.

## See also

[`befa_clear_cache()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_clear_cache.md)
to remove them.

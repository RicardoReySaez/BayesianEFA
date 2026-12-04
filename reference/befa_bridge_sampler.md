# Marginal Likelihood by Bridge Sampling

Estimates the log marginal likelihood (evidence) of a fitted model with
bridge sampling, taking into account that its loadings are not
identified: the posterior is invariant under every rotation, reflection
and permutation of the factors.

## Usage

``` r
befa_bridge_sampler(
  object,
  method = c("warp3", "normal"),
  repetitions = 1,
  anchors = NULL,
  ...
)
```

## Arguments

- object:

  A `befa` object returned by
  [`befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa.md),
  preferably fitted by MCMC, that did not draw from the prior alone
  (`prior_only = TRUE`).

- method:

  Bridge sampling method of
  [`bridgesampling::bridge_sampler()`](https://rdrr.io/pkg/bridgesampling/man/bridge_sampler.html):
  `"warp3"` (default) or `"normal"`.

- repetitions:

  Number of repetitions of the estimate, which give its Monte Carlo
  error.

- anchors:

  Optional indices of the `n_factors` items whose rows define the
  canonical axes (see Details). By default they are chosen from the
  draws.

- ...:

  Other arguments of
  [`bridgesampling::bridge_sampler()`](https://rdrr.io/pkg/bridgesampling/man/bridge_sampler.html),
  such as `maxiter`.

## Value

The `bridge` object of
[`bridgesampling::bridge_sampler()`](https://rdrr.io/pkg/bridgesampling/man/bridge_sampler.html)
(a `bridge_list` with repetitions), whose `logml` already includes
\\\log \mathrm{Vol}(O(M))\\, so it works with
[`bridgesampling::bf()`](https://rdrr.io/pkg/bridgesampling/man/bf.html)
and
[`bridgesampling::post_prob()`](https://rdrr.io/pkg/bridgesampling/man/post_prob.html).
Its `mcse_logml` is the Monte Carlo standard error of `logml` of
Micaletto and Vehtari (2025), reliable below 0.3. Its attribute `"befa"`
holds the anchors, their pivots (residual communalities) and the
coordinates used.

## Details

Because the posterior is constant along the orbits of the orthogonal
group \\O(M)\\, MCMC chains visit only part of the equivalent copies of
each configuration, and bridge sampling applied to the raw draws is
biased and highly variable. The integral over the group is instead taken
exactly: with the QR decomposition of the block of `n_factors` anchor
rows, every draw of the loadings is written as \\Z = TQ\\, with \\T\\
lower trapezoidal with a positive diagonal and \\Q \in O(M)\\, so that
\$\$p(y) = \mathrm{Vol}(O(M)) \int q(T)\\J(T)\\dT,\qquad J(T) =
\prod\_{i=1}^{M} t\_{ii}^{M-i},\$\$ and bridge sampling estimates the
integral over \\T\\ from the canonicalized draws, without sampling any
new model. The anchors are chosen by a pivoted Cholesky decomposition of
the posterior mean of \\\Lambda\Lambda^\top\\ (strong items of distinct
factors), with half of the draws. With the unit-vector prior, the rows
of \\T\\ are written in polar coordinates, since the prior on their
norms places them on thin spherical shells; with the normal prior and
with one factor, in Cartesian coordinates. With one factor, \\O(1) =
\\-1, 1\\\\ and the identity is \\p(y) = 2 p\_+(y)\\.

The log density is computed in C++ with the formulas of the Stan
program, every constant included. The identity needs a prior on the
loadings that every rotation leaves unchanged: the unit-vector prior,
the normal prior with location 0 (its default) and, with one factor, a
symmetric Beta prior (equal shapes).

## References

Gronau, Q. F., Singmann, H., & Wagenmakers, E.-J. (2020).
bridgesampling: An R package for estimating normalizing constants.
*Journal of Statistical Software, 92*(10), 1-29.
[doi:10.18637/jss.v092.i10](https://doi.org/10.18637/jss.v092.i10)

Micaletto, G., & Vehtari, A. (2025). *Bridge sampling diagnostics*.
arXiv:2508.14487.
[doi:10.48550/arXiv.2508.14487](https://doi.org/10.48550/arXiv.2508.14487)

Meng, X.-L., & Wong, W. H. (1996). Simulating ratios of normalizing
constants via a simple identity: A theoretical exploration. *Statistica
Sinica, 6*(4), 831-860.

Muirhead, R. J. (1982). *Aspects of multivariate statistical theory*.
Wiley.

## Examples

``` r
if (FALSE) { # \dontrun{
fit2 <- befa(HS_data, n_factors = 2, seed = 17, iter_sampling = 5000)
fit3 <- befa(HS_data, n_factors = 3, seed = 17, iter_sampling = 5000)
ml2 <- befa_bridge_sampler(fit2)
ml3 <- befa_bridge_sampler(fit3)
bridgesampling::bf(ml3, ml2)
} # }
```

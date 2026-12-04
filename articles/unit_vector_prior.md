# The Unit-Vector Prior

Our aim is to **maximize interpretability**, both when describing the
loadings and when comparing models with different numbers of factors.
With **one factor**, this is straightforward: we put a **uniform prior
on each loading between -1 and 1**, giving every loading value the same
prior density.

With several factors, extending that idea to every loading separately is
not straightforward. The default `lambda_prior = "unit_vector"` instead
separates an item’s loadings into a **direction** and a **length**. The
direction says how its shared variance is distributed across factors;
the squared length is its communality, the proportion of variance the
factors explain. The remaining variance is its uniqueness. Keeping the
communality between zero and one prevents Heywood cases.

## What is uniform?

With two factors, imagine an arrow pointing anywhere around a circle.
With three, it can point anywhere on a sphere. Every direction is
equally likely before seeing data: the prior has no preferred rotation
of the factor axes. This is what **uniform direction** means. Individual
loading coordinates need not be uniform, and the length is specified
separately.

Communalities have a Beta prior. With two or more factors, its default
parameters depend on the numbers of items and factors. Uniform
communalities are available through `prior = list(h2 = c(1, 1))`, but
are not the current default. The one-factor uniform-loading prior is a
separate special case, rather than an LKJ calibration.

## Keep correlations comparable as factors increase

Independent directions tend to become more nearly perpendicular in
higher dimensions. If communalities stayed uniform, adding factors would
make the prior expect progressively weaker correlations between observed
items. That would also change the basis of an evidence comparison.

We therefore adjust the communality prior so that multifactor models use
the **same marginal reference for correlations between observed items**:
the marginal correlation under **LKJ(1)** for the same number of items.
The aim is to keep Bayes factors from being influenced by an automatic
shift toward weaker prior correlations as factors are added. LKJ(1) is
uniform over valid correlation matrices; its individual correlations
concentrate around zero, increasingly so with more items ([Stan User’s
Guide](https://mc-stan.org/docs/stan-users-guide/regression.html)).

The calibration matches the **second and fourth moments** of that
marginal. It approximates the marginal shape; it does not place an exact
LKJ prior on the full correlation matrix. This keeps multifactor models’
prior expectations comparable, without making their full joint priors
identical or eliminating all prior sensitivity of Bayes factors. Here we
keep the nine items fixed and increase the number of factors.

## Look before seeing the data

`prior_only = TRUE` leaves the likelihood out. `HS_data` supplies the
item names and dimensions here. Fitting requires **stanli**,
**cmdstanr**, **stanr** or **rstan**; `backend = "auto"` selects the
first available one in that order. Choose one explicitly with, for
example, `backend = "cmdstanr"`. See [Getting
Started](https://ricardoreysaez.github.io/BayesianEFA/articles/getting_started.html#stan-backends)
for installation.

``` r

library(BayesianEFA)

prior_fits <- befa(
  HS_data, n_factors = 1:4,
  lambda_prior = "unit_vector",
  prior_only = TRUE,
  backend = "auto",
  compute_reliability = FALSE,
  iter_warmup = 1000,
  iter_sampling = 2000,
  seed = 17,
  verbose = FALSE
)
```

For each draw, the dot product of two rows of standardized loadings
gives their population correlation. For example, with three factors:

``` r

L <- extract_posterior_draws(prior_fits$nf3, pars = "Lambda_std")
rho <- rowSums(L[, paste0("Lambda_std[1,", 1:3, "]")] *
               L[, paste0("Lambda_std[2,", 1:3, "]")])
```

![Left: prior distributions of a population correlation between two
items. Right: prior predictive sample correlations for 100 simulated
people. The dashed curve shows the one-factor exception; the black
reference uses LKJ(1) with nine items in both
panels.](figures/unit-vector-prior-predictive-1.png)

Left: prior distributions of a population correlation between two items.
Right: prior predictive sample correlations for 100 simulated people.
The dashed curve shows the one-factor exception; the black reference
uses LKJ(1) with nine items in both panels.

The multifactor curves stay close to the same LKJ reference as factors
increase. The one-factor curve follows its separate uniform-loading
prior. Sampling variability makes the prior predictive curves wider than
their population counterparts. The aim is to give models with different
numbers of factors comparable prior expectations about observable
associations, while retaining a freely rotating loading matrix.

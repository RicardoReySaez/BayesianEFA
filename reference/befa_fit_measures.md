# Bayesian Fit Indices for Exploratory Factor Analysis

Computes the Bayesian analogues of the usual structural equation
modeling fit indices proposed by Garnier-Villarreal and Jorgensen
(2020), at every posterior draw, together with information criteria of
out-of-sample predictive accuracy (PSIS-LOO, WAIC, DIC, DIC_i and BPIC).

## Usage

``` r
befa_fit_measures(object, loo_args = NULL)
```

## Arguments

- object:

  A `befa` object returned by
  [`befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa.md),
  fitted to raw `data`.

- loo_args:

  List with `r_eff` (logical; relative efficiencies of the MCMC draws)
  and `cores`, passed to
  [`loo::loo()`](https://mc-stan.org/loo/reference/loo.html). Defaults
  to the `loo_args` of the fit.

## Value

A list of class `befa_fitmeasures` with:

- `$fit_draws`: A `draws_array` of `Chi2`, `Chi2_Null`, `BRMSEA`,
  `BGamma`, `Adj_BGamma`, `BMc`, `SRMR`, `BCFI` and `BTLI`.

- `$summary`: Their posterior summaries.

- `$posterior_fit`: The same draws as a data frame.

- `$information`: A matrix with the estimate and standard error of ELPD,
  LOOIC, p_loo, WAIC, p_WAIC, DIC, p_D, DIC_i, p_V and BPIC.

- `$loo_object`: The `loo` object of the model.

- `$details`: `p_star`, `pD`, `N` and `chi2_ppp`.

## Details

***The DevM framework***

The deviance of the model at each draw, relative to the saturated model,
plays the role of the \\\chi^2\\ statistic, \\D_i\\. The effective
number of parameters \\pD\\ is the \\p\_{loo}\\ of PSIS-LOO (Vehtari et
al., 2017), the number of sample moments is \\p^\*\\ (\\J(J+3)/2\\ with
means, \\J(J+1)/2\\ for a covariance matrix and \\J(J-1)/2\\ for a
correlation matrix), the Bayesian degrees of freedom are \\df_B = p^\* -
pD\\, and the noncentrality is \\\lambda_i = \max(0, D_i - p^\*)\\.

***Indices***

- BRMSEA \\= \sqrt{\lambda_i / (df_B N)}\\; BGamma \\= J / (J + 2
  \lambda_i / N)\\ and its adjusted version \\1 - (p^\* / df_B)(1 -
  \hat\Gamma)\\; BMc \\= \exp(-\lambda_i / (2N))\\; and the SRMR of each
  draw.

- Chi2_ppp: the posterior predictive p-value, the share of draws whose
  replicated data deviate more than the observed data (ideally above
  .05).

- BCFI and BTLI compare the model with the null (independence) model,
  which is fitted with the same backend and method (in the covariance
  and raw models; the null correlation model has no free parameters).
  Both are bounded to \[0, 1\].

***Information criteria***

They use the marginal log-likelihood of each person (the factor scores
integrated out), with deviance \\D = -2 \log p(y \mid \theta)\\.

- ELPD, LOOIC and p_loo from PSIS-LOO (Vehtari et al., 2017), and WAIC
  with \\p\_{WAIC}\\, the sum of the posterior variances of the
  pointwise log-likelihood (Watanabe, 2010).

- DIC \\= \bar D + p_D\\, with \\p_D = \bar D - D(\bar\theta)\\
  (Spiegelhalter et al., 2002); \\\bar\theta\\ holds the posterior means
  of the aligned parameters. A negative \\p_D\\ means those means
  describe the posterior poorly (for instance, with `rotate = "none"`).

- DIC_i \\= \bar D + p_V\\, with \\p_V = \mathrm{Var}(D) / 2\\, the
  parameterization-invariant DIC of Xiao and Rabe-Hesketh (2026), which
  needs no point estimate.

- BPIC \\= \bar D + 2 p_D\\ (Ando, 2007).

None of them is a function of a single draw, so they have no posterior
distribution. Their standard errors are computed across persons: from
the pointwise contributions, or by the jackknife over persons for DIC_i
and \\p_V\\, whose variance term does not split into persons. With ADVI
and Pathfinder, PSIS-LOO treats the draws as independent, and the
approximation can bias every criterion.

With missing values, the log-likelihood uses every observed value (FIML)
and the saturated model is estimated with the EM algorithm.

## References

Ando, T. (2007). Bayesian predictive information criterion for the
evaluation of hierarchical Bayesian and empirical Bayes models.
*Biometrika, 94*(2), 443-458.

Garnier-Villarreal, M., & Jorgensen, T. D. (2020). Adapting fit indices
for Bayesian structural equation modeling: Comparison to maximum
likelihood. *Psychological Methods, 25*(1), 46-70.
[doi:10.1037/met0000224](https://doi.org/10.1037/met0000224)

Spiegelhalter, D. J., Best, N. G., Carlin, B. P., & van der Linde, A.
(2002). Bayesian measures of model complexity and fit. *Journal of the
Royal Statistical Society: Series B, 64*(4), 583-639.

Vehtari, A., Gelman, A., & Gabry, J. (2017). Practical Bayesian model
evaluation using leave-one-out cross-validation and WAIC. *Statistics
and Computing, 27*(5), 1413-1432.
[doi:10.1007/s11222-016-9696-4](https://doi.org/10.1007/s11222-016-9696-4)

Watanabe, S. (2010). Asymptotic equivalence of Bayes cross validation
and widely applicable information criterion in singular learning theory.
*Journal of Machine Learning Research, 11*, 3571-3594.

Xiao, X., & Rabe-Hesketh, S. (2026). *A parameterization-invariant DIC*.
arXiv:2605.27844.
[doi:10.48550/arXiv.2605.27844](https://doi.org/10.48550/arXiv.2605.27844)

## Examples

``` r
if (FALSE) { # \dontrun{
fit <- befa(HS_data, n_factors = 3, seed = 17)
befa_fit_measures(fit)
} # }
```

# Choosing the Number of Factors

How many factors do the data support? This example fits one-, two- and
three-factor models to the nine items in `HS_data`, then compares their
fit, predictive performance and model evidence.

## Fit three candidate models

Fitting needs one working Stan backend: stanli, cmdstanr, stanr or
rstan. With `backend = "auto"`, the package uses the first available one
in that order. You can choose one explicitly, for example
`backend = "cmdstanr"`; see [Getting
Started](https://ricardoreysaez.github.io/BayesianEFA/articles/getting_started.html#stan-backends)
for setup. All four support the MCMC estimation used here. Evidence also
needs the optional `bridgesampling` (version 1.2.1 or later) and `coda`
packages:

``` r

install.packages(c("bridgesampling", "coda"))
```

Pass `1:3` to `n_factors` to fit all three candidates with the same data
and settings. Evidence is not part of the automatic comparison by
default: include `"evidence"` in `compare_criteria` to obtain it and the
posterior model probabilities. We retain more MCMC draws than the
default because estimating evidence can require more precision than
estimating loadings.

``` r

library(BayesianEFA)

fits <- befa(
  data = HS_data,
  n_factors = 1:3,
  backend = "auto",
  method = "mcmc",
  compare_criteria = c("fit", "loo", "ic", "evidence"),
  iter_warmup = 1000,
  iter_sampling = 5000,
  seed = 17,
  verbose = FALSE
)
```

Typing `fits` gives a compact overview, with one row per model:

``` r

fits
#>
#> Bayesian EFA with 1, 2, 3 factors
#> Data model: cor; prior: unit_vector; N = 301; rotation: varimax; MCMC with
#> stanli.
#>
#> Overview of the Models
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Model     Rhat    ESS  Div  BRMSEA   BCFI      ELPD     WAIC  P(M|y)
#> ————————————————————————————————————————————————————————————————————
#> nf1      1.001  14630    0   0.194  0.677  -3550.56  7101.10   0.000
#> nf2      1.001   9568    0   0.157  0.874  -3468.89  6937.73   0.000
#> nf3      1.000  11381    0   0.055  0.987  -3420.86  6841.69   1.000
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Note: Rhat and ESS: worst values across the parameters. Div:
#> divergent transitions. BRMSEA and BCFI: posterior means.
#> Note: summary() shows the comparison and the loadings; x$nf1 is the
#> fit of that model.
```

`P(M|y)` is the posterior probability of model `M` given the observed
data `y`, among the compared models and under the specified priors.

The object contains three ordinary `befa` objects: `fits$nf1`,
`fits$nf2` and `fits$nf3`. To inspect the comparison alone, reuse the
result already computed during fitting:

``` r

comparison <- befa_compare(fits)
comparison
#>
#> Table 1. Bayesian Fit Measures
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Model    Chi2_ppp  BRMSEA  BGamma  Adj_BGamma    BMc   SRMR   BCFI   BTLI
#> —————————————————————————————————————————————————————————————————————————
#> nf3         0.126   0.055   0.992       0.973  0.982  0.046  0.987  0.989
#> nf2         0.000   0.157   0.924       0.817  0.831  0.086  0.874  0.726
#> nf1         0.000   0.194   0.826       0.752  0.623  0.147  0.677  0.563
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Note: Posterior means, ordered by BRMSEA. Chi2_ppp: posterior predictive
#> p-value (ideal > .05).
#>
#> Table 2. LOO Comparison
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Model        ELPD     SE  elpd_diff  se_diff  p_worse  w_stack  w_pbma
#> ——————————————————————————————————————————————————————————————————————
#> nf3      -3420.86  42.67       0.00                      0.952   1.000
#> nf2      -3468.89  43.31     -48.02    11.16    1.000    0.000   0.000
#> nf1      -3550.56  46.61    -129.70    18.92    1.000    0.048   0.000
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Note: Ordered by ELPD, with differences from the best model; p_worse
#> is the probability of predicting worse than it. Weights: stacking and
#> pseudo-BMA+.
#>
#> Table 3. Information Criteria
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Model       WAIC  w_WAIC      DIC  w_DIC    DIC_i  w_DIC_i     BPIC  w_BPIC
#> ———————————————————————————————————————————————————————————————————————————
#> nf3      6841.69   1.000  6839.66  1.000  6839.82    1.000  6863.31   1.000
#> nf2      6937.73   0.000  6933.05  0.000  6933.60    0.000  6949.69   0.000
#> nf1      7101.10   0.000  7099.05  0.000  7099.34    0.000  7107.90   0.000
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Note: Ordered by WAIC; lower values are better. w: Akaike weights.
#>
#> Table 4. Model Evidence
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Model      log_ML  MC_SE  P(M|y)  CI_Low  CI_High
#> —————————————————————————————————————————————————
#> nf3      -3453.45  0.004   1.000   1.000    1.000
#> nf2      -3493.15  0.003   0.000   0.000    0.000
#> nf1      -3566.94  0.001   0.000   0.000    0.000
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Note: Ordered by log ML (bridge sampling).
#> MC_SE: Micaletto and Vehtari (2025), reliable
#> below 0.3. Equal prior model probabilities;
#> intervals propagate the Monte Carlo error.
```

## Read the comparison

The tables answer different questions:

| Question | What to read |
|:---|:---|
| Does the model reproduce the observed associations? | BRMSEA and SRMR: smaller is better. Inspect uncertainty with `befa_fit_measures(fits$nf3)`. |
| How well does it predict a left-out person? | Larger ELPD is better. Read `elpd_diff` alongside `se_diff`; a small difference relative to its error gives little reason to prefer the more complex model. Check PSIS-LOO warnings. |
| What do the information criteria suggest? | Smaller WAIC, DIC and BPIC are better. Their weights summarize relative support under each criterion. |
| How much posterior probability does each candidate receive? | Read `Estimate` in the evidence table, alongside `log_ML` and `MC_SE`. |

Here the three-factor model has the smallest BRMSEA and SRMR and the
highest ELPD. Its predictive advantage over two factors is about 48 ELPD
units (SE about 11), so the extra factor brings a clear improvement.

Evidence averages the likelihood over a model’s parameter prior. By
default the three models have equal prior probability, so their
posterior probabilities are their evidences normalized to sum to one:

``` r

comparison$evidence$table
#>        log_ML       MC_SE     Estimate       CI_Low      CI_High
#> nf3 -3453.448 0.003638721 1.000000e+00 1.000000e+00 1.000000e+00
#> nf2 -3493.155 0.003422193 5.695172e-18 5.639724e-18 5.747561e-18
#> nf1 -3566.935 0.001019490 5.166263e-50 5.126125e-50 5.204549e-50
```

Here `nf3` receives essentially all the posterior model probability
among these three candidates, under these parameter and model priors.
Its log evidence exceeds that of `nf2` by about 40 units. Probabilities
printed as zero or one are rounded numerical results. It does not
establish that the model fits well in absolute terms. Stacking,
pseudo-BMA+ and information-criterion weights are not posterior model
probabilities.

`MC_SE` measures numerical uncertainty in `log_ML`; values above 0.3 are
flagged as unreliable. The `CI_Low` and `CI_High` columns propagate this
Monte Carlo error to the model probabilities. They describe the
precision of the evidence calculation. If that precision is poor,
increase `iter_sampling` and check stability before interpreting the
probabilities. Also inspect convergence warnings, R-hat, ESS and
divergences for every candidate.

## Interpret a candidate’s factors

``` r

summary(fits$nf3)$estimates[, c("Variable", "F1", "F2", "F3", "h2", "u2")]
#>   Variable         F1          F2          F3        h2        u2
#> 1       x1 0.31296980  0.12470519  0.59573949 0.4777660 0.5222340
#> 2       x2 0.13094588 -0.03999285  0.46969528 0.2505059 0.7494941
#> 3       x3 0.07660664  0.10865443  0.64962341 0.4484506 0.5515494
#> 4       x4 0.83283470  0.07263624  0.10979908 0.7145400 0.2854600
#> 5       x5 0.86121961  0.06596379  0.02959773 0.7500922 0.2499078
#> 6       x6 0.80939905  0.06215720  0.15681825 0.6872473 0.3127527
#> 7       x7 0.09694208  0.68520684 -0.05577353 0.4919128 0.5080872
#> 8       x8 0.07340204  0.69251386  0.17187002 0.5253215 0.4746785
#> 9       x9 0.16454765  0.49571549  0.40212299 0.4458816 0.5541184
```

Read the largest loadings to identify which items define each factor,
and the communalities (`h2`) to see how much item variance the factors
explain. Here F1 is mainly defined by the textual items x4-x6, F2 by the
speed items x7-x9, and F3 by the visual items x1-x3, with some
cross-loadings. For example, `h2 = 0.75` means that the factors explain
75% of that item’s variance. Use
`posterior_summaries(fits$nf3, pars = "Lambda_std")` to inspect
uncertainty in the loadings.

Already fitted the models without evidence? Add it without sampling
again:

``` r

comparison <- befa_compare(fits, criteria = "evidence", seed = 17)
```

Parameter priors matter for Bayes factors. Our aim is to maximize
interpretability: the one-factor prior is uniform on the loadings, while
multifactor priors use a common LKJ-like marginal reference for item
correlations. This avoids a shift toward weaker prior correlations
simply from adding factors; see [The Unit-Vector
Prior](https://ricardoreysaez.github.io/BayesianEFA/articles/unit_vector_prior.md).

To change the prior probabilities of the models, supply `model_prior` to
[`befa_compare()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_compare.md)
in the order of the models in `fits`.

## The complete summary

Finally, `summary(fits)` brings together the overview, all comparison
tables and the loadings and explained variance of the highest-ELPD
model. That model need not have the largest posterior model probability,
and showing it does not select it: combine the comparison, diagnostics
and substantive interpretation. Use `summary(fits, show = 2)` to inspect
the two-factor solution, or `summary(fits, show = "all")` to see every
candidate.

``` r

summary(fits)
#>
#> Bayesian EFA with 1, 2, 3 factors
#> Data model: cor; prior: unit_vector; N = 301; rotation: varimax; MCMC with
#> stanli.
#>
#> Table 1. Overview of the Models
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Model     Rhat    ESS  Div  BRMSEA   BCFI      ELPD     WAIC  P(M|y)
#> ————————————————————————————————————————————————————————————————————
#> nf1      1.001  14630    0   0.194  0.677  -3550.56  7101.10   0.000
#> nf2      1.001   9568    0   0.157  0.874  -3468.89  6937.73   0.000
#> nf3      1.000  11381    0   0.055  0.987  -3420.86  6841.69   1.000
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Note: Rhat and ESS: worst values across the parameters. Div:
#> divergent transitions. BRMSEA and BCFI: posterior means.
#>
#> Table 2. Bayesian Fit Measures
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Model    Chi2_ppp  BRMSEA  BGamma  Adj_BGamma    BMc   SRMR   BCFI   BTLI
#> —————————————————————————————————————————————————————————————————————————
#> nf3         0.126   0.055   0.992       0.973  0.982  0.046  0.987  0.989
#> nf2         0.000   0.157   0.924       0.817  0.831  0.086  0.874  0.726
#> nf1         0.000   0.194   0.826       0.752  0.623  0.147  0.677  0.563
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Note: Posterior means, ordered by BRMSEA. Chi2_ppp: posterior predictive
#> p-value (ideal > .05).
#>
#> Table 3. LOO Comparison
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Model        ELPD     SE  elpd_diff  se_diff  p_worse  w_stack  w_pbma
#> ——————————————————————————————————————————————————————————————————————
#> nf3      -3420.86  42.67       0.00                      0.952   1.000
#> nf2      -3468.89  43.31     -48.02    11.16    1.000    0.000   0.000
#> nf1      -3550.56  46.61    -129.70    18.92    1.000    0.048   0.000
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Note: Ordered by ELPD, with differences from the best model; p_worse
#> is the probability of predicting worse than it. Weights: stacking and
#> pseudo-BMA+.
#>
#> Table 4. Information Criteria
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Model       WAIC  w_WAIC      DIC  w_DIC    DIC_i  w_DIC_i     BPIC  w_BPIC
#> ———————————————————————————————————————————————————————————————————————————
#> nf3      6841.69   1.000  6839.66  1.000  6839.82    1.000  6863.31   1.000
#> nf2      6937.73   0.000  6933.05  0.000  6933.60    0.000  6949.69   0.000
#> nf1      7101.10   0.000  7099.05  0.000  7099.34    0.000  7107.90   0.000
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Note: Ordered by WAIC; lower values are better. w: Akaike weights.
#>
#> Table 5. Model Evidence
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Model      log_ML  MC_SE  P(M|y)  CI_Low  CI_High
#> —————————————————————————————————————————————————
#> nf3      -3453.45  0.004   1.000   1.000    1.000
#> nf2      -3493.15  0.003   0.000   0.000    0.000
#> nf1      -3566.94  0.001   0.000   0.000    0.000
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Note: Ordered by log ML (bridge sampling).
#> MC_SE: Micaletto and Vehtari (2025), reliable
#> below 0.3. Equal prior model probabilities;
#> intervals propagate the Monte Carlo error.
#>
#> Note: Only nf3 is shown, the model with the highest ELPD. `show`
#> chooses others: summary(x, show = "all").
#>
#> Table 6. Standardized Factor Loadings (nf3)
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Variable      F1     F2     F3    h2    u2  Rhat  EssBulk  EssTail
#> ——————————————————————————————————————————————————————————————————
#> x5          0.86   0.07   0.03  0.75  0.25  1.00    20022    12745
#> x4          0.83   0.07   0.11  0.71  0.29  1.00    19754    14500
#> x6          0.81   0.06   0.16  0.69  0.31  1.00    19658    16899
#> x8          0.07   0.69   0.17  0.53  0.47  1.00    18040    13405
#> x7          0.10   0.69  -0.06  0.49  0.51  1.00    18626    11911
#> x9          0.16   0.50   0.40  0.45  0.55  1.00    18965    16448
#> x3          0.08   0.11   0.65  0.45  0.55  1.00    19821    14386
#> x1          0.31   0.12   0.60  0.48  0.52  1.00    19858    15989
#> x2          0.13  -0.04   0.47  0.25  0.75  1.00    20025    13969
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Note: varimax rotation applied; MCMC with stanli. Diagnostics
#> show worst-case values across factors (max Rhat, min ESS).
#>
#> Table 7. Variance Explained (nf3)
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Statistic                    F1    F2    F3  Total
#> ——————————————————————————————————————————————————
#> Sum of squared loadings    2.27  1.27  1.26   4.79
#> Proportion of total        0.47  0.26  0.26   1.00
#> Proportion of variance     0.25  0.14  0.14   0.53
#> Cumulative variance        0.25  0.39  0.53
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗
#> Note: Posterior means. Proportion of total: share
#> of the explained variance.
```

# Getting Started with BayesianEFA

## Introduction

`BayesianEFA` fits Bayesian Exploratory Factor Analysis models with
Stan.

- **Unconstrained estimation**: the loading matrix is left free, with no
  fixed parameters or arbitrary identification constraints.
- **Rotational indeterminacy solved**: the draws are aligned with
  Varimax and the Efficient Rotation-Sign-Permutation (E-RSP) algorithm,
  so the posterior of every loading is interpretable.
- **Bayesian fit measures**: the Bayesian SEM fit indices of
  Garnier-Villarreal & Jorgensen (2020) and PSIS-LOO.
- **Full posterior inference**: complete distributions for the loadings,
  the factor scores, the fit measures and the reliability coefficients.
- **FIML for missing data**: incomplete data sets use every observed
  value.
- **No Heywood cases**: the unit-vector prior keeps every communality
  below 1.

## Stan backends

`BayesianEFA` writes the Stan program of each model itself and runs it
with one of four interfaces to Stan, all optional:

- **stanli** interprets Stan programs, so it needs no C++ compiler and
  starts at once. It is the default when it is installed:

  ``` r

  install.packages("stanli", repos = c("https://seantalts.r-universe.dev",
                                       getOption("repos")))
  stanli::stanli_install()
  ```

- **cmdstanr**, **stanr** and **rstan** compile each program the first
  time it is needed (half a minute to a minute) and keep it in a cache,
  so later sessions start at once.
  [`befa_compile_models()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_compile_models.md)
  compiles every program in advance, and
  [`befa_clear_cache()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_clear_cache.md)
  removes them.

With `backend = "auto"` (the default),
[`befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa.md)
uses the first available backend that supports the estimation method, in
the order stanli, cmdstanr, stanr and rstan; `backend = "cmdstanr"`, for
instance, chooses one explicitly. All four support MCMC and ADVI;
Pathfinder is available with stanli, cmdstanr and stanr. Choosing a
backend explicitly keeps the interface fixed when other backends are
installed later.

## Fitting a model

The following call fits a three-factor model to the Holzinger and
Swineford (1939) data, aligns the draws, and computes the fit indices,
the omega coefficients and, on request, the factor scores:

``` r

library(BayesianEFA)

befa_fit <- befa(
  data = HS_data,        # one row per person, one column per item
  n_factors = 3,         # number of latent factors
  backend = "auto",     # or choose an installed Stan backend explicitly
  factor_scores = TRUE,  # also draw the factor scores
  seed = 17              # for reproducible results
)
#> BayesianEFA: using the stanli backend.
#> ── Bayesian exploratory factor analysis ────────────────────────────────────────────────── stanli ──
#> ℹ 4 chains of 1000 draws after 1000 warmup iterations, 4 at a time.
#> ✔ Sampled 4 chains in 2.3s.
#> ✔ No divergent transitions.
#> ✔ No transition reached the maximum tree depth (15).
#> ✔ Largest R-hat 1.003, below 1.01.
#> ✔ Smallest effective sample size 2646, above 400.
#> ℹ Drawing the factor scores.
#> ℹ Computing the fit indices and the null model.
```

By default,
[`befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa.md)
fits the correlation matrix (`model = "cor"`) with the unit-vector prior
on the loadings, and runs four chains of 1000 warmup and 1000 kept
iterations of NUTS. After sampling it checks the convergence of the
parameters it returns: the aligned loadings, the uniquenesses and the
communalities.

## Model summary

[`summary()`](https://rdrr.io/r/base/summary.html) prints tables
inspired by the `psych` package. The factors are ordered by the variance
they explain, and the items, listed by their names, are grouped by the
factor of their largest loading (`sort = FALSE` keeps their original
order; long names are shortened to keep the width of the table).
`cutoff` hides the loadings below a threshold, and `signif_stars` marks
those whose 95% credible interval excludes zero. The second table gives
the variance each factor explains:

``` r

summary(befa_fit, cutoff = 0.3, signif_stars = TRUE)
#> 
#> Table 1. Standardized Factor Loadings 
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Variable       F1     F2     F3    h2    u2  Rhat  EssBulk  EssTail
#> ———————————————————————————————————————————————————————————————————
#> x5          0.86*                0.75  0.25  1.00     3930     2675
#> x4          0.83*                0.71  0.29  1.00     3951     3062
#> x6          0.81*                0.69  0.31  1.00     3938     3168
#> x8                 0.69*         0.53  0.47  1.00     3564     2738
#> x7                 0.68*         0.49  0.51  1.00     3538     2708
#> x9                 0.50*  0.40*  0.45  0.55  1.00     3949     3164
#> x3                        0.65*  0.45  0.55  1.00     3580     2712
#> x1          0.31*         0.60*  0.48  0.52  1.00     3974     3355
#> x2                        0.47*  0.25  0.75  1.00     3853     2671
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Note: varimax rotation applied; MCMC with stanli. Diagnostics show
#> worst-case values across factors (max Rhat, min ESS). (*) 95%
#> Credible Interval excludes 0. Loadings with absolute values < 0.30
#> are hidden. 
#> 
#> Table 2. Variance Explained 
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
#> 
#> Table 3. Bayesian Fit Measures 
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Index         Estimate    SD  CI_Low  CI_High
#> —————————————————————————————————————————————
#> Chi2             47.12  6.85   35.36    61.90
#> Chi2_ppp          0.13
#> Chi2_Null       918.85  0.00  918.85   918.85
#> BRMSEA            0.06  0.02    0.00     0.09
#> BGamma            0.99  0.00    0.98     1.00
#> Adj_BGamma        0.97  0.02    0.94     1.00
#> BMc               0.98  0.01    0.96     1.00
#> SRMR              0.05  0.01    0.03     0.06
#> BCFI              0.99  0.01    0.97     1.00
#> BTLI              0.99  0.02    0.94     1.00
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Note: Intervals are 95% credible intervals.
#> PPP: Posterior Predictive p-value (Ideal >
#> .05). 
#> 
#> Table 4. Information Criteria 
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Criterion    Estimate     SE    CI_Low   CI_High
#> ————————————————————————————————————————————————
#> ELPD         -3420.93  42.67  -3504.57  -3337.29
#> LOOIC         6841.87  85.35   6674.59   7009.15
#> p_loo           25.23   1.78     21.74     28.72
#> WAIC          6841.79  85.34   6674.52   7009.06
#> p_WAIC          25.19   1.78     21.70     28.68
#> DIC           6839.78  84.07   6675.02   7004.55
#> p_D             23.71   0.81     22.13     25.29
#> DIC_i         6839.52  79.92   6682.87   6996.17
#> p_V             23.44   5.47     12.73     34.15
#> BPIC          6863.49  84.46   6697.95   7029.02
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Note: SEs across persons (jackknife for DIC_i
#> and p_V); 95% normal intervals. 
#> 
#> Table 5. Factor Reliability (Omega) 
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Factor    Estimate    SD  CI_Low  CI_High
#> —————————————————————————————————————————
#> F1            0.73  0.02    0.69     0.76
#> F2            0.55  0.04    0.45     0.62
#> F3            0.60  0.04    0.53     0.67
#> Total         0.84  0.01    0.82     0.86
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Note: Total is the omega of the full
#> scale. Omega coefficients use the
#> standardized solution.
```

## Posterior draws

The fit holds the draws of the final parameters in the metric of the
model: `Lambda_std`, `Psi_std` and `h2` for the correlation model.
[`extract_posterior_draws()`](https://ricardoreysaez.github.io/BayesianEFA/reference/extract_posterior_draws.md)
returns them in any format of the `posterior` package, and
[`posterior_summaries()`](https://ricardoreysaez.github.io/BayesianEFA/reference/posterior_summaries.md)
summarises them with their convergence diagnostics:

``` r

draws <- extract_posterior_draws(befa_fit, pars = "Lambda_std")

hist(draws[, "Lambda_std[4,1]"],
  breaks = 50,
  col = "#2780e3",
  border = "white",
  main = "Posterior of Lambda_std[4,1]",
  xlab = "Value"
)
```

![plot of chunk draws](figures/getting-started-draws-1.png)

plot of chunk draws

``` r


posterior_summaries(befa_fit, pars = "h2")
#> # A tibble: 9 × 10
#>   variable  mean median     sd    mad    q5   q95  rhat ess_bulk ess_tail
#>   <chr>    <dbl>  <dbl>  <dbl>  <dbl> <dbl> <dbl> <dbl>    <dbl>    <dbl>
#> 1 h2[1]    0.479  0.478 0.0598 0.0608 0.381 0.577 1.000    5186.    3010.
#> 2 h2[2]    0.250  0.248 0.0574 0.0563 0.158 0.344 1.00     4265.    2804.
#> 3 h2[3]    0.450  0.448 0.0735 0.0728 0.336 0.576 1.00     3631.    2646.
#> 4 h2[4]    0.714  0.715 0.0365 0.0364 0.654 0.772 1.00     4205.    2966.
#> 5 h2[5]    0.751  0.751 0.0392 0.0384 0.685 0.814 1.00     4745.    2727.
#> 6 h2[6]    0.687  0.688 0.0352 0.0354 0.627 0.743 1.00     5026.    3007.
#> 7 h2[7]    0.490  0.482 0.0969 0.0913 0.344 0.663 1.00     3549.    2662.
#> 8 h2[8]    0.525  0.522 0.0796 0.0766 0.401 0.663 1.00     3884.    2831.
#> 9 h2[9]    0.446  0.446 0.0545 0.0559 0.355 0.533 1.00     4553.    2890.
```

## Fit measures, reliability and factor scores

The fit indices and the omega coefficients are part of the fit, and
their functions return them with every draw:

``` r

befa_fit_measures(befa_fit)
#> 
#> Table 1. Bayesian Fit Measures 
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Index         Estimate     SD   CI_Low  CI_High
#> ———————————————————————————————————————————————
#> Chi2            47.119  6.847   35.360   61.898
#> Chi2_ppp         0.127
#> Chi2_Null      918.852  0.000  918.852  918.852
#> BRMSEA           0.055  0.020    0.000    0.089
#> BGamma           0.992  0.005    0.981    1.000
#> Adj_BGamma       0.973  0.016    0.937    1.000
#> BMc              0.982  0.011    0.958    1.000
#> SRMR             0.046  0.008    0.033    0.064
#> BCFI             0.987  0.008    0.971    1.000
#> BTLI             0.989  0.018    0.940    1.000
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Note: Intervals are 95% credible intervals.
#> PPP: Posterior Predictive p-value (Ideal >
#> .05). 
#> 
#> Table 2. Information Criteria 
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Criterion     Estimate      SE     CI_Low    CI_High
#> ————————————————————————————————————————————————————
#> ELPD         -3420.934  42.674  -3504.574  -3337.294
#> LOOIC         6841.868  85.348   6674.589   7009.147
#> p_loo           25.227   1.781     21.736     28.717
#> WAIC          6841.792  85.343   6674.523   7009.062
#> p_WAIC          25.189   1.779     21.703     28.675
#> DIC           6839.783  84.066   6675.017   7004.549
#> p_D             23.707   0.806     22.126     25.287
#> DIC_i         6839.518  79.924   6682.870   6996.165
#> p_V             23.441   5.466     12.729     34.154
#> BPIC          6863.490  84.458   6697.955   7029.025
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Note: SEs across persons (jackknife for DIC_i and
#> p_V); 95% normal intervals.

befa_reliability(befa_fit)$subscales
#>     Estimate         SD     Lower     Upper
#> F1 0.7275817 0.02114699 0.6904572 0.7602282
#> F2 0.5481934 0.04256046 0.4540199 0.6195775
#> F3 0.6017967 0.03721764 0.5251156 0.6705527

scores <- befa_factor_scores(befa_fit)
head(matrix(scores$summary$mean, ncol = 3))
#>              [,1]         [,2]       [,3]
#> [1,]  0.038470257 -0.007722724 -0.7380936
#> [2,] -1.157552906  0.812195594  0.6114698
#> [3,] -1.817151925 -1.024560127 -0.1763871
#> [4,]  0.000843787 -0.791868182  0.7229524
#> [5,] -0.095540753  0.345628184 -0.5251857
#> [6,] -1.473661307  1.140259743  0.4612670
```

## How many factors?

Several values of `n_factors` fit one model per value, with the same
settings and seed. The saturated and null models are estimated once, and
the models are compared with
[`befa_compare()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_compare.md):

``` r

fits <- befa(HS_data, n_factors = 1:3, seed = 17, verbose = FALSE)
summary(fits)
#> 
#> Bayesian EFA with 1, 2, 3 factors
#> Data model: cor; prior: unit_vector; N = 301; rotation: varimax; MCMC with
#> stanli. 
#> 
#> Table 1. Overview of the Models 
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Model     Rhat   ESS  Div  BRMSEA   BCFI      ELPD     WAIC
#> ———————————————————————————————————————————————————————————
#> nf1      1.003  2802    0   0.195  0.677  -3550.73  7101.42
#> nf2      1.003  1458    0   0.159  0.874  -3469.09  6938.10
#> nf3      1.003  2646    0   0.055  0.987  -3420.93  6841.79
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Note: Rhat and ESS: worst values across the parameters.
#> Div: divergent transitions. BRMSEA and BCFI: posterior
#> means. 
#> 
#> Table 2. Bayesian Fit Measures 
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Model    Chi2_ppp  BRMSEA  BGamma  Adj_BGamma    BMc   SRMR   BCFI   BTLI
#> —————————————————————————————————————————————————————————————————————————
#> nf3         0.119   0.055   0.992       0.973  0.982  0.046  0.987  0.989
#> nf2         0.000   0.159   0.924       0.814  0.831  0.086  0.874  0.721
#> nf1         0.000   0.195   0.826       0.750  0.623  0.147  0.677  0.558
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Note: Posterior means, ordered by BRMSEA. Chi2_ppp: posterior predictive
#> p-value (ideal > .05). 
#> 
#> Table 3. LOO Comparison 
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Model        ELPD     SE  elpd_diff  se_diff  p_worse  w_stack  w_pbma
#> ——————————————————————————————————————————————————————————————————————
#> nf3      -3420.93  42.67       0.00                      0.952   1.000
#> nf2      -3469.09  43.32     -48.16    11.16    1.000    0.000   0.000
#> nf1      -3550.73  46.61    -129.80    18.92    1.000    0.048   0.000
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Note: Ordered by ELPD, with differences from the best model; p_worse
#> is the probability of predicting worse than it. Weights: stacking and
#> pseudo-BMA+. 
#> 
#> Table 4. Information Criteria 
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Model       WAIC  w_WAIC      DIC  w_DIC    DIC_i  w_DIC_i     BPIC  w_BPIC
#> ———————————————————————————————————————————————————————————————————————————
#> nf3      6841.79   1.000  6839.78  1.000  6839.52    1.000  6863.49   1.000
#> nf2      6938.10   0.000  6933.34  0.000  6933.57    0.000  6950.13   0.000
#> nf1      7101.42   0.000  7099.24  0.000  7099.97    0.000  7108.17   0.000
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Note: Ordered by WAIC; lower values are better. w: Akaike weights. 
#> 
#> Note: Only nf3 is shown, the model with the highest ELPD.
#> `show` chooses others: summary(x, show = "all"). 
#> 
#> Table 5. Standardized Factor Loadings (nf3) 
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Variable      F1     F2     F3    h2    u2  Rhat  EssBulk  EssTail
#> ——————————————————————————————————————————————————————————————————
#> x5          0.86   0.07   0.03  0.75  0.25  1.00     3930     2675
#> x4          0.83   0.07   0.11  0.71  0.29  1.00     3951     3062
#> x6          0.81   0.06   0.16  0.69  0.31  1.00     3938     3168
#> x8          0.07   0.69   0.17  0.53  0.47  1.00     3564     2738
#> x7          0.10   0.68  -0.05  0.49  0.51  1.00     3538     2708
#> x9          0.16   0.50   0.40  0.45  0.55  1.00     3949     3164
#> x3          0.08   0.11   0.65  0.45  0.55  1.00     3580     2712
#> x1          0.31   0.13   0.60  0.48  0.52  1.00     3974     3355
#> x2          0.13  -0.04   0.47  0.25  0.75  1.00     3853     2671
#> ‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗‗ 
#> Note: varimax rotation applied; MCMC with stanli. Diagnostics
#> show worst-case values across factors (max Rhat, min ESS). 
#> 
#> Table 6. Variance Explained (nf3) 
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

The overview has one row per model, followed by the comparison tables
and, so that the output stays short, the loadings of the model with the
highest ELPD. Showing a model is not selecting it: the note says which
simpler models predict about as well, and `summary(fits, show = 2)` or
`summary(fits, show = "all")` shows others. Each fit is a usual `befa`
object (`fits$nf2`). To also compare the model evidence, add
`compare_criteria = c("fit", "loo", "ic", "evidence")` to the call. See
[Choosing the Number of
Factors](https://ricardoreysaez.github.io/BayesianEFA/articles/model_comparison.md)
for a complete example with evidence and posterior model probabilities.

## Other models

See [The Unit-Vector
Prior](https://ricardoreysaez.github.io/BayesianEFA/articles/unit_vector_prior.md)
for a short explanation of the default prior and its implications for
observed correlations.

- `model = "cov"` fits the covariance matrix and `model = "raw"` also
  the item means. Their draws are in the units of the items;
  `extract_posterior_draws(fit, metric = "std")` returns the
  standardized solution.
- `lambda_prior = "normal"` places normal priors on the loadings of the
  covariance and raw models.
- `missing = "FIML"` uses every observed value of incomplete data.
- Summary statistics replace the data:
  `befa(sample_nobs = 301, sample_cor = cor(HS_data), n_factors = 3)`.
- `method = "pathfinder"` and `method = "advi"` approximate the
  posterior in seconds.
  [`befa()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa.md)
  reports the Pareto k of the approximation, and warns when it is above
  0.7.
- `befa_compare(two = fit2, three = fit3)` compares fits to the same
  data with different numbers of factors: the fit indices, PSIS-LOO with
  stacking and pseudo-BMA+ weights, the information criteria with Akaike
  weights, and the model evidence from bridge sampling
  ([`befa_bridge_sampler()`](https://ricardoreysaez.github.io/BayesianEFA/reference/befa_bridge_sampler.md))
  with posterior model probabilities, each table ordered from the best
  model.

## References

- Garnier-Villarreal, M., & Jorgensen, T. D. (2020). Adapting fit
  indices for Bayesian structural equation modeling: Comparison to
  maximum likelihood. *Psychological Methods, 25*(1), 46-70.
  <https://doi.org/10.1037/met0000224>
- Holzinger, K. J., & Swineford, F. A. (1939). *A Study of Factor
  Analysis: The Stability of a Bi-Factor Solution.* Supplementary
  Educational Monograph 48. Chicago: University of Chicago Press.
- McDonald, R. P. (1999). *Test Theory: A Unified Treatment*. Lawrence
  Erlbaum Associates.
- Rey-Sáez, R., Franco-Martínez, A., Revuelta, J., & Vadillo, M. A.
  (2026). A unified framework for psychometrics in experimental
  psychology: The standardized generalized hierarchical factor model.
  *Psychological Methods*. Advance online publication.
  <https://doi.org/10.1037/met0000846>
- Rey-Sáez, R., & Revuelta, J. (2026). An efficient
  rotation-sign-permutation algorithm to solve rotational indeterminacy
  in Bayesian exploratory factor analysis. *Bayesian Analysis*. Advance
  publication. <https://doi.org/10.1214/26-BA1611>

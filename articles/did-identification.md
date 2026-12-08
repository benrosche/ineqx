# DiD identification: parallel trends, controls, and diagnostics

With a pre/post panel, `ineqx_params(post = ...)` builds a
difference-in-differences (DiD) counterfactual for every treated unit in
the post period. It predicts from the fitted GAMLSS model at the four
treatment-by-period combinations, using the unit’s own covariates, and
sets

``` math
\hat\mu_{0i} = \hat\mu_i(D{=}1,P{=}0) + \big[\hat\mu_i(D{=}0,P{=}1) - \hat\mu_i(D{=}0,P{=}0)\big],
\qquad
\hat\sigma_{0i} = \hat\sigma_i(D{=}1,P{=}0)\,\frac{\hat\sigma_i(D{=}0,P{=}1)}{\hat\sigma_i(D{=}0,P{=}0)} .
```

That is, the treated unit’s pre-period prediction plus the trend implied
for an untreated unit with the same covariates, on the mean scale and on
the log-SD scale. The counterfactuals are then aggregated over the
treated in each group x time cell (with weights, if any) into $`\mu_0`$,
$`\sigma_0`$, $`\beta`$, and $`\lambda`$.

*Which* trend is applied depends on how the controls enter the model
formula. This article compares three specifications and shows the
diagnostics that
[`ineqx_params()`](https://benrosche.github.io/ineqx/reference/ineqx_params.md)
reports.

- [1. Plain parallel trends](#plain)
- [2. Controls x post](#xpost)
- [3. Conditional parallel trends](#cpt)
- [Comparing the three](#compare)
- [Diagnostics](#diagnostics)
- [Practical advice](#advice)

``` r

library(ineqx)
data("earnings_panel")
d <- earnings_panel

# Coarse controls measured BEFORE treatment (first wave), so they are
# constant within a person: baseline age band and baseline marital status.
first <- d[d$post == 0, ]
d$age_band0 <- cut(first$age, c(17, 25, 30, 35, 50))[match(d$id, first$id)]
d$married0  <- factor(first$married)[match(d$id, first$id)]

# Cells: SES group x decade, with the treatment (mother) and period (post).
cells <- "mother * post * ses * factor(decade)"
```

`mother` is the treatment, `post` marks the second wave, and the
decomposition groups are SES (`ses`) within decades (`decade`). All
three models below share the saturated cell structure
`mother * post * ses * factor(decade)` and differ only in how the
controls (age, race, marital status) enter. The same right-hand side is
used for the mean (`mu`) and the log-SD (`sigma`) equation.

``` r

fit_did <- function(rhs) {
  fit_ineqx_model(
    formula_mu    = as.formula(paste("earnweek ~", rhs)),
    formula_sigma = as.formula(paste("~", rhs)),
    data = d, weights = "earnwt", trace = FALSE
  )
}
params_did <- function(model) {
  ineqx_params(model = model, data = d,
               treat = "mother", group = "ses", time = "decade",
               post = "post", vcov = FALSE, verbose = FALSE)
}
```

------------------------------------------------------------------------

### 1. Plain parallel trends: controls additive

``` r

rhs_plain <- paste(cells, "+ age + I(age^2) + race + married0")
p_plain <- params_did(fit_did(rhs_plain))
```

The controls shift the *level* of the outcome but not its trend: the
term $`\hat\mu(0,1) - \hat\mu(0,0)`$ is the same for every unit in a
cell, because the control coefficients cancel. Identification rests on
**unconditional parallel trends** within each group x time cell: absent
treatment, mothers’ earnings (and log SD) would have changed as much as
non-mothers’. The controls only help with precision and with the
composition of the counterfactual *levels* (and with the marginal
variance, which includes the dispersion of predicted means).

### 2. Controls x post only

``` r

rhs_xpost <- paste(cells, "+ age + I(age^2) + race + married0",
                   "+ (age_band0 + race + married0):post")
p_xpost <- params_did(fit_did(rhs_xpost))
```

Now the trend may differ by control level. That looks like conditional
parallel trends, but the covariate-specific trend coefficients
(`age_band0:post`, …) are estimated from **treated and untreated units
together**. The treated units’ post-period change includes the treatment
effect. So when the effect differs across control levels (or the treated
are concentrated in some levels), part of the effect heterogeneity is
absorbed by the `control:post` coefficients. Those coefficients are then
added back into the counterfactual trend
$`\hat\mu(0,1) - \hat\mu(0,0)`$. Part of the treatment effect thus
**leaks into the counterfactual**, and $`\beta`$ (and $`\lambda`$) are
biased. The direction of the bias depends on how the effect and the
treated share vary across control levels. This specification does not
correspond to a clean identifying assumption and is best avoided.

### 3. Conditional parallel trends: controls x treat x post

``` r

rhs_cpt <- paste(cells, "+ age + I(age^2) + race + married0",
                 "+ (age_band0 + race + married0) * mother * post")
p_cpt <- params_did(fit_did(rhs_cpt))
```

Interacting the controls with `mother * post` gives the treated their
own covariate-specific pre/post changes (`control:mother:post`). The
covariate-specific trend `control:post`, which enters the
counterfactual, is therefore learned **from the untreated only**. The
assumption is **conditional parallel trends**: within each group x time
cell and control level, absent treatment, mothers would have followed
the trend of non-mothers with the same controls.

Because
[`ineqx_params()`](https://benrosche.github.io/ineqx/reference/ineqx_params.md)
evaluates the counterfactual at each treated unit’s own covariates and
then averages over the treated, the result is the average of the
**covariate-specific effects over the covariate distribution of the
treated**. In other words, it is the ATT under conditional parallel
trends. This is the outcome-regression DiD estimator of Heckman,
Ichimura & Todd (1997) and Sant’Anna & Zhao (2020, *Journal of
Econometrics*), applied here to the mean *and* to the scale of the
outcome.

The assumption applies to **both equations**. In the `sigma` equation it
says that, conditional on the controls, the treated’s log SD would have
changed like the untreated’s. The counterfactual
$`\hat\sigma_0 = \hat\sigma(1,0)\,\hat\sigma(0,1)/\hat\sigma(0,0)`$ is a
parallel trend on the log-SD scale. If you only interact the controls in
the mean equation, the variance counterfactual still rests on
unconditional parallel trends in log SD.

### Comparing the three

``` r

cmp <- data.frame(
  ses    = p_plain$data$group,
  decade = p_plain$data$time,
  beta_plain   = p_plain$data$beta,
  beta_xpost   = p_xpost$data$beta,
  beta_cpt     = p_cpt$data$beta,
  lambda_plain = p_plain$data$lambda,
  lambda_xpost = p_xpost$data$lambda,
  lambda_cpt   = p_cpt$data$lambda
)
knitr::kable(cmp, digits = c(0, 0, 1, 1, 1, 3, 3, 3))
```

| ses | decade | beta_plain | beta_xpost | beta_cpt | lambda_plain | lambda_xpost | lambda_cpt |
|:---|---:|---:|---:|---:|---:|---:|---:|
| High | 1980 | -126.2 | -131.0 | -132.7 | 0.053 | 0.055 | 0.032 |
| Low | 1980 | -150.3 | -148.7 | -150.4 | -0.013 | -0.021 | -0.013 |
| Middle | 1980 | -121.8 | -125.3 | -123.7 | -0.012 | -0.024 | -0.028 |
| High | 1990 | -88.9 | -84.2 | -83.6 | 0.063 | 0.069 | 0.052 |
| Low | 1990 | -114.3 | -116.6 | -120.9 | 0.037 | 0.027 | 0.003 |
| Middle | 1990 | -134.0 | -141.7 | -139.9 | 0.018 | 0.004 | -0.017 |
| High | 2000 | -49.5 | -58.4 | -46.7 | 0.036 | 0.032 | 0.020 |
| Low | 2000 | -72.5 | -82.3 | -79.3 | 0.022 | -0.005 | 0.005 |
| Middle | 2000 | -95.2 | -105.3 | -105.7 | 0.045 | 0.022 | -0.001 |
| High | 2010 | 0.5 | -17.2 | -2.9 | 0.029 | 0.000 | -0.022 |
| Low | 2010 | -55.4 | -60.7 | -54.7 | 0.055 | 0.047 | 0.041 |
| Middle | 2010 | -46.5 | -53.9 | -47.0 | 0.012 | 0.016 | 0.002 |

In this synthetic panel, the mean penalties are broadly similar, but the
dispersion effects ($`\lambda`$) are smaller under conditional parallel
trends than under plain parallel trends. Specifications 2 and 3
condition on the same control-specific trends. They differ only in
whether those trends are learned from everyone or from the untreated
alone. Where they diverge (e.g. $`\beta`$ for High SES in 2000 and
2010), the gap is the leakage described above. Which specification is
credible is a substantive question: plain parallel trends is the
stronger assumption, and conditional parallel trends needs the controls
to be pre-treatment and to have overlap.

------------------------------------------------------------------------

### Diagnostics

In model mode,
[`ineqx_params()`](https://benrosche.github.io/ineqx/reference/ineqx_params.md)
runs three cheap checks. They reuse the predictions it already computed,
and they never change an estimate. Each check issues one warning
summarising the flagged cells, stores its results in `$diagnostics`, and
adds one line to [`print()`](https://rdrr.io/r/base/print.html):

- **aliased**: `NA` (aliased) coefficients in the mu or sigma equation;
- **support**: for factors interacted with treat and/or post, every
  level present among the treated target units of a cell must also be
  present among the untreated of that cell in the pre and the post
  period (and among the treated in the pre period, for factors
  interacted with the treatment). Only factors are checked; numeric
  covariates are not;
- **prefit** (DiD): the model-implied pre-period mean and SD of the
  treated in each cell versus the weighted mean and SD of the outcome
  among treated pre-period observations, on the scale the model was fit
  on. A cell is flagged if the SD ratio is outside $`[0.5, 2]`$ or the
  means differ by more than 0.5 SD (see `diagnostics_control`).

The conditional-parallel-trends model passes all three:

``` r

p_cpt
#> ineqx_params object
#>   Type: longitudinal 
#>   Inequality measure: Var 
#>   Estimand: marginal 
#>   Groups (3): High, Low, Middle
#>   Time periods (4): 1980, 1990, 2000, 2010
#> 
#> Group-level parameters:
#> 
#>   time 1980:
#>       group     pi   mu0 sigma0   beta   lambda
#>        High 0.2465 567.2  486.3 -132.7  0.03150
#>         Low 0.2500 349.9  271.9 -150.4 -0.01284
#>      Middle 0.5035 408.1  366.3 -123.7 -0.02846
#> 
#>   time 1990:
#>       group     pi   mu0 sigma0    beta    lambda
#>        High 0.2383 698.9  608.8  -83.62  0.051517
#>         Low 0.2202 396.3  349.6 -120.89  0.003165
#>      Middle 0.5415 525.3  464.7 -139.89 -0.017125
#> 
#>   time 2000:
#>       group     pi   mu0 sigma0    beta    lambda
#>        High 0.3016 833.3  793.1  -46.74  0.020344
#>         Low 0.2016 439.0  411.7  -79.26  0.004603
#>      Middle 0.4968 627.0  569.7 -105.71 -0.001485
#> 
#>   time 2010:
#>       group     pi    mu0 sigma0    beta    lambda
#>        High 0.3272 1006.5 1045.7  -2.906 -0.022142
#>         Low 0.1750  537.2  474.9 -54.701  0.040599
#>      Middle 0.4979  769.4  759.2 -46.982  0.002489
#> 
#> Diagnostics:
#>   aliased coefficients: none
#>   support of interacted factors: ok
#>   pre-period fit: ok (12 cells)
head(p_cpt$diagnostics$prefit)
#>    group time n_treated_pre mean_model mean_data sd_model  sd_data  sd_ratio
#> 1    Low 1980           195   338.3392  334.2316 272.9348 270.9608 1.0072852
#> 2 Middle 1980           393   388.8839  390.0047 348.0806 350.0736 0.9943069
#> 3   High 1980           193   560.2878  554.1028 460.7456 443.8250 1.0381245
#> 4    Low 1990           204   397.1846  388.1299 330.0866 320.2186 1.0308167
#> 5 Middle 1990           497   483.3618  478.7060 440.0369 427.4731 1.0293909
#> 6   High 1990           219   689.9990  691.1407 581.3696 582.4555 0.9981357
#>   mean_diff_sd  flag
#> 1  0.015159412 FALSE
#> 2 -0.003201407 FALSE
#> 3  0.013935719 FALSE
#> 4  0.028276655 FALSE
#> 5  0.010891501 FALSE
#> 6 -0.001960216 FALSE
```

#### A support problem: interacting a time-varying control

Suppose we instead build the age band from *current* age, which changes
between the waves, and add a band for women over 40:

``` r

d$age_band_now <- cut(d$age, c(17, 25, 30, 35, 40, 50))
rhs_now <- paste(cells, "+ age + I(age^2) + race + married0",
                 "+ (age_band_now + race + married0) * mother * post")
p_now <- params_did(fit_did(rhs_now))
#> Warning: ineqx_params diagnostics (aliased): 2 aliased (NA) coefficient(s) --
#> mu: mother:post:age_band_now(40,50] | sigma: mother:post:age_band_now(40,50].
#> These terms are not identified (collinear or empty cells); predictions treat
#> them as 0. See $diagnostics$aliased. Set diagnostics = FALSE to skip these
#> checks.
#> Warning: ineqx_params diagnostics (support): 3 cell x level combination(s) of
#> factors interacted with treat/post occur among treated target units but not
#> among untreated pre/post (or treated pre) units of the same cell: Middle/2010
#> age_band_now=(40,50]; High/2010 age_band_now=(40,50]; Low/2010
#> age_band_now=(40,50]. The counterfactual for these units extrapolates. See
#> $diagnostics$support. Set diagnostics = FALSE to skip these checks.
p_now$diagnostics$aliased
#>   equation                     coefficient
#> 1       mu mother:post:age_band_now(40,50]
#> 2    sigma mother:post:age_band_now(40,50]
p_now$diagnostics$support
#>    group time     variable   level n_target n_untreated_pre n_untreated_post
#> 1 Middle 2010 age_band_now (40,50]        3             160              177
#> 2   High 2010 age_band_now (40,50]        5             104              117
#> 3    Low 2010 age_band_now (40,50]        2              56               66
#>   n_treated_pre
#> 1             0
#> 2             0
#> 3             0
```

No mother is over 40 in the first wave, but a few have turned 41 by the
second. With no treated pre-period observation in that band, the model
cannot separate the band’s treated level from its treated change:
`mother:post:age_band_now(40,50]` is aliased, and the counterfactual
$`\hat\mu(1,0)`$ for these women extrapolates. The fix is to interact
only **pre-treatment** (baseline) controls, as `age_band0` above.

#### A pre-period fit problem: interacted flexible terms in a small cell

The pre-period check catches extreme predictions. These typically come
from flexible terms (polynomials, splines) interacted with treat x post
in small cells. Here is a small simulated panel in which group B has
only 8 treated units, and a quartic in a time-varying covariate `z` is
interacted with `x * post * group`:

``` r

set.seed(2)
n <- 800
g <- sample(c("A", "B"), n, replace = TRUE, prob = c(0.6, 0.4))
x <- rbinom(n, 1, 0.5)
trB <- which(g == "B" & x == 1)
x[trB[-(1:8)]] <- 0                     # only 8 treated in group B
z0 <- runif(n, 0, 3)
sim <- rbind(data.frame(id = 1:n, group = g, x = x, post = 0, z = z0),
             data.frame(id = 1:n, group = g, x = x, post = 1, z = z0 + 1))
sim$y <- 10 + 2 * (sim$group == "B") + 0.5 * sim$x + sim$post +
  0.2 * sim$z - 1.5 * sim$x * sim$post + rnorm(nrow(sim))

m_flex <- fit_ineqx_model(
  y ~ x * post * group + (z + I(z^2) + I(z^3) + I(z^4)) * x * post * group,
    ~ x * post * group,
  data = sim, trace = FALSE)
p_flex <- ineqx_params(model = m_flex, data = sim, treat = "x",
                       group = "group", post = "post",
                       vcov = FALSE, verbose = FALSE)
#> Warning: ineqx_params diagnostics (pre-period fit): the model-implied
#> pre-period moments of the treated deviate from the data in 1 of 2 cell(s)
#> (thresholds: SD ratio outside [0.5, 2] or |mean diff| > 0.5 SD): B (SD
#> model/data = 33.55, mean diff = -21.01 SD, n = 8). Flexible terms interacted
#> with treat x post often cause this; keep them additive. See
#> $diagnostics$prefit. Set diagnostics = FALSE to skip these checks.
p_flex$diagnostics$prefit
#>   group n_treated_pre mean_model mean_data  sd_model   sd_data  sd_ratio
#> 1     A           223  11.195164  10.95485  1.121713 1.0957457  1.023699
#> 2     B             8  -2.559889  12.35882 23.819573 0.7100076 33.548337
#>   mean_diff_sd  flag
#> 1    0.2193138 FALSE
#> 2  -21.0120443  TRUE
```

The model-implied pre-period distribution of the treated in group B is
far from the data. The same distortion enters $`\sigma_0`$ and
$`\lambda`$ through the counterfactual. With `z` entering additively (or
interacted only through a coarse factor), the check passes:

``` r

m_add <- fit_ineqx_model(y ~ x * post * group + z, ~ x * post * group,
                         data = sim, trace = FALSE)
p_add <- ineqx_params(model = m_add, data = sim, treat = "x",
                      group = "group", post = "post",
                      vcov = FALSE, verbose = FALSE)
p_add$diagnostics$prefit
#>   group n_treated_pre mean_model mean_data  sd_model   sd_data sd_ratio
#> 1     A           223   11.16977  10.95485 1.0963320 1.0957457 1.000535
#> 2     B             8   12.57374  12.35882 0.7492202 0.7100076 1.055228
#>   mean_diff_sd  flag
#> 1    0.1961370 FALSE
#> 2    0.3026958 FALSE
```

Set `diagnostics = FALSE` to skip the checks. The estimates are
identical either way, and bootstrap replicates always skip them.

------------------------------------------------------------------------

### Practical advice

- Decide which parallel-trends assumption you want. Use **additive
  controls** for plain parallel trends, or **controls x treat x post**
  for conditional parallel trends. Avoid controls x post alone.
- Interact **coarse, pre-treatment controls** only (bands, categories).
  Keep **flexible terms** (polynomials, splines, continuous controls)
  **additive**. They then adjust levels without each treated cell
  needing its own curve.
- Apply the same interactions in the **sigma equation** if you want
  conditional parallel trends for the dispersion effects too.
- **Check support**. Every interacted control level among the treated
  should also occur among the untreated, in both periods, within each
  group x time cell. Collapse sparse levels if needed.
- **Read the diagnostics**. Aliased coefficients, support gaps, or a
  pre-period mismatch for the treated all signal that a cell’s
  counterfactual is being extrapolated.

**References.** Heckman, J. J., Ichimura, H., & Todd, P. E. (1997).
Matching as an econometric evaluation estimator. *Review of Economic
Studies*, 64(4), 605-654. Sant’Anna, P. H. C., & Zhao, J. (2020). Doubly
robust difference-in-differences estimators. *Journal of Econometrics*,
219(1), 101-122.

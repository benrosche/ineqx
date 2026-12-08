# Create an ineqx_params object

Constructs a standardized parameter object that serves as the interface
between model estimation and variance decomposition. This decouples the
two stages: users can construct `ineqx_params` from any estimation
method (GAMLSS, Bayesian models, simulation, or manual specification).

## Usage

``` r
ineqx_params(
  data,
  model = NULL,
  treat = NULL,
  group = NULL,
  time = NULL,
  post = NULL,
  ystat = "Var",
  estimand = c("marginal", "residual"),
  vcov = NULL,
  na.action = stats::na.omit,
  weights = NULL,
  diagnostics = TRUE,
  diagnostics_control = list(),
  verbose = TRUE
)
```

## Arguments

- data:

  For descriptive mode: a data.frame with columns `group`, `pi`, `mu`,
  `sigma`. For causal manual mode: a data.frame with columns `group`,
  `pi`, `mu0`, `sigma0`, `beta`, `lambda` (and optionally `time`). For
  model mode: the data.frame used to fit the model.

- model:

  A fitted `gamlss` object. If provided, parameters are extracted from
  the model via counterfactual predictions. Default: NULL (manual
  specification).

- treat:

  Character, name of the treatment variable in `data`. Required when
  `model` is provided. Must be coded as 0 (untreated) and 1 (treated),
  or with multiple non-zero treatment levels.

- group:

  Character, name of the grouping variable in `data`. Required when
  `model` is provided.

- time:

  Character, name of the time variable. NULL for cross-sectional. Used
  in both manual mode (if `data` contains a `time` column) and model
  mode.

- post:

  Character, name of the pre/post indicator for DiD designs. Only used
  in model mode. NULL for simple difference estimator. For
  `ystat = "CV2"`, keep the outcome in levels and use `post` to
  construct the DiD contrast; applying `"CV2"` to first differences is
  not recommended.

- ystat:

  Character, either `"Var"` (variance) or `"CV2"` (squared coefficient
  of variation). Default: `"Var"`.

- estimand:

  Character, either `"marginal"` (default) or `"residual"`. The
  `"marginal"` estimand computes each group's variance by the law of
  total variance over the covariate distribution of the treated (paper
  eqs 10, 37-38): the average conditional residual variance plus the
  dispersion of predicted conditional means across covariate profiles.
  Controls therefore contribute to within-group inequality. The
  `"residual"` variant (paper Appendix B.7) uses the conditional scale
  parameter directly and omits the predicted-mean dispersion term,
  answering a residual-inequality question instead. In the manual
  (data.frame) mode this only tags the object; the supplied
  `sigma0`/`lambda` are taken as marginal \\S\\/\\\Lambda\\ (or residual
  \\\sigma\\/\\\lambda\\ when `"residual"`).

- vcov:

  For manual mode: an optional variance-covariance matrix (or named list
  of matrices for longitudinal data). For model mode: logical, whether
  to extract the vcov via numerical Jacobian (default: TRUE). Set to
  FALSE for faster computation without SEs.

- na.action:

  A function that handles NAs in `data`. Only used in model mode.
  Applied to the subset of `data` containing the variables referenced by
  the model's mu/sigma formulas plus `treat`, `group`, `time`, and
  `post`. Defaults to [`na.omit`](https://rdrr.io/r/stats/na.fail.html),
  matching the integrated
  [`ineqx()`](https://benrosche.github.io/ineqx/reference/ineqx.md)
  path. Pass `na.fail` to error on NAs, or `na.pass` to keep them (and
  let [`predict()`](https://rdrr.io/r/stats/predict.html) propagate
  them).

- weights:

  Sampling weights for the group-level aggregation. Only used in model
  mode. One of: `NULL` (default) to reuse the model's weights, a
  character column name in `data`, a numeric vector of length
  `nrow(data)`, or `FALSE` to aggregate unweighted. With `NULL`, the
  weight column is taken from a model fit by
  [`fit_ineqx_model`](https://benrosche.github.io/ineqx/reference/fit_ineqx_model.md)`(weights = "col")`,
  or from a bare column name in the `weights =` argument of a direct
  `gamlss()` call; if the model has non-constant prior weights that
  cannot be matched to a column (e.g. a numeric vector was passed at fit
  time), a warning is issued and the aggregation is unweighted, so pass
  `weights` explicitly in that case. When weights are used, `pi` is each
  group's weighted share of the treated population in each time period,
  and the group moments (`mu0`, `sigma0`, `beta`, `lambda`, and the DiD
  pre-period anchors) are weighted means (weighted law of total variance
  for the marginal estimand) over the target subpopulation – the treated
  in the post period for DiD, the whole group-time cell otherwise. The
  delta-method vcov uses the same weighted aggregation. Only relative
  weights matter here; all-equal weights give exactly the unweighted
  result.

- diagnostics:

  Logical, run the model diagnostics described in the section
  *Diagnostics* (model mode only). Default `TRUE`. The diagnostics only
  issue warnings and never change any estimate or the vcov; set to
  `FALSE` to skip them (bootstrap replicates always do).

- diagnostics_control:

  A list of thresholds for the diagnostics: `sd_ratio` (default 2; a
  pre-period cell is flagged if the SD ratio model/data is above
  `sd_ratio` or below `1 / sd_ratio`), `mean_diff` (default 0.5; flagged
  if the model and data means differ by more than `mean_diff` empirical
  SDs), `min_n` (default 2; minimum number of treated pre-period
  observations for the comparison) and `max_list` (default 5; number of
  flagged entries listed in each warning). Unspecified elements keep
  their defaults.

- verbose:

  Logical, print progress messages (model mode). Default TRUE.

## Value

An object of class `"ineqx_desc_params"` (descriptive mode) or
`"ineqx_params"` (causal mode). In model mode with `diagnostics = TRUE`,
the element `$diagnostics` holds the diagnostics (see the *Diagnostics*
section); it is `NULL` otherwise.

## Details

There are three usage modes:

- Descriptive (manual):

  Pass a data.frame with columns `group`, `pi`, `mu`, `sigma`. Returns
  an `ineqx_desc_params` object representing a counterfactual reference
  for descriptive decomposition.

- Causal (manual):

  Pass a data.frame with columns `group`, `pi`, `mu0`, `sigma0`, `beta`,
  `lambda` (and optionally `time`). Returns an `ineqx_params` object.

- Causal (from fitted gamlss):

  Pass a fitted `gamlss` object via `model`, along with the raw data and
  variable names. The function extracts treatment effects via
  counterfactual predictions.

The mode is auto-detected from the columns in `data`: if `mu` and
`sigma` are present (without `mu0`, `sigma0`), the descriptive path is
used; otherwise the causal path is used.

When `model` is provided, the function generates predictions under
counterfactual treatment assignments. For each observation, it predicts
the outcome under treat=0 (baseline) and treat=1 (treated), for both the
mean (mu) and standard deviation (sigma) equations. The average marginal
effects are computed within each group-time cell.

For the simple difference estimator, the ATT is: \$\$\beta\_{D,j} =
E\[\hat{\mu}(D=1) - \hat{\mu}(D=0) \| G=j\]\$\$

## Diagnostics

In model mode, `ineqx_params()` runs three cheap checks (no extra model
fits; they reuse the predictions and aggregates already computed),
stores the results in `$diagnostics` (a list of data.frames), emits one
concise warning per check that flags something, and summarises them in
[`print()`](https://rdrr.io/r/base/print.html):

- `aliased`:

  Coefficients of the mu or sigma equation that are `NA` (aliased:
  collinear terms or empty interaction cells). Columns `equation`,
  `coefficient`.

- `support`:

  For factor variables that the model interacts with `treat` and/or
  `post` (read from the model terms; a variable counts as a factor if it
  evaluates to a factor, character or logical vector, e.g. a factor
  column or `factor(x)`), every level present among the treated target
  units of a group x time cell (treated, post-period for DiD) must also
  occur in that cell among the untreated in the pre and in the post
  period (DiD) or among the untreated (simple difference). For DiD,
  factors that interact with `treat` must also occur among the treated
  in the pre period. Only the flagged cell x variable x level rows are
  returned, with the counts in each comparison cell (`NA` = not
  required). Numeric covariates (including polynomials and splines) and
  additive factors are not checked; the names of the checked factors are
  in `attr(, "checked")`.

- `prefit`:

  (DiD only.) Per group x time cell, the model-implied pre-period mean
  and SD of the treated (`mu1_pre`, `sigma1_pre`, i.e. marginal or
  residual moments per `estimand`, evaluated at the covariates of the
  treated target units) versus the empirical mean and SD of the outcome
  among treated pre-period observations of the cell, weighted with the
  aggregation weights (population SD formula). The outcome is compared
  on the scale the model was fit on: the left-hand side of the mu
  formula evaluated in `data` (so `log(y)` or `log1p(y)` in the formula
  are honoured), log-transformed if the model was fit with
  `fit_ineqx_model(transform = "log")`. Cells whose SD ratio or
  standardized mean difference exceed the thresholds in
  `diagnostics_control` are flagged. Large discrepancies typically come
  from flexible terms (polynomials, splines) interacted with treat x
  post in small cells, and propagate into `sigma0` and `lambda`. With
  time-varying covariates, small differences are expected because the
  model moments use the treated units' post-period covariates.

## Identification in DiD designs

With `post`, the counterfactual for each treated post-period unit is
\\\hat\mu(1,0) + \hat\mu(0,1) - \hat\mu(0,0)\\ (and the analogous ratio
for \\\sigma\\), evaluated at the unit's own covariates. With controls
entering additively this imposes plain parallel trends. Interacting
controls with `post` only lets the treated contribute to the estimated
covariate-specific trends, so part of a heterogeneous treatment effect
leaks into the counterfactual. Interacting (coarse) controls with
`treat * post` identifies the trends from the untreated only and imposes
conditional parallel trends in both the mean and the log-SD equation (an
outcome-regression DiD in the sense of Sant'Anna and Zhao, 2020). See
[`vignette("did-identification", package = "ineqx")`](https://benrosche.github.io/ineqx/articles/did-identification.md).

## Survey weights and standard errors

The delta-method vcov is model-based: it propagates the GAMLSS
coefficient covariance, treating the weights as fixed, and is not a
design-based (survey) variance. Fit with
[`fit_ineqx_model`](https://benrosche.github.io/ineqx/reference/fit_ineqx_model.md),
which normalizes the weights to mean 1, so that this covariance reflects
the actual number of observations; a model fit directly with `gamlss()`
on raw survey weights (e.g. CPS weights with mean \\\sim 10^4\\) treats
them as frequency weights and understates the SEs by roughly
\\\sqrt{\mathrm{mean}(w)}\\. Prefer the bootstrap
([`bootstrap_params`](https://benrosche.github.io/ineqx/reference/bootstrap_params.md))
for final inference.

## Examples

``` r
# Descriptive counterfactual reference (equal groups, no inequality)
desc_ref <- ineqx_params(
  data = data.frame(
    group = c("workers", "managers"),
    pi = c(0.5, 0.5),
    mu = c(0, 0),
    sigma = c(0, 0)
  )
)

# Causal manual specification for a two-group example
params <- ineqx_params(
  data = data.frame(
    group = c("workers", "managers"),
    pi = c(0.5, 0.5),
    mu0 = c(500, 1000),
    sigma0 = c(200, 400),
    beta = c(60, 100),
    lambda = c(-0.1, -0.2)
  )
)

if (FALSE) { # \dontrun{
# From a fitted gamlss model
params <- ineqx_params(
  model = my_gamlss, data = mydata,
  treat = "x", group = "SES",
  ystat = "Var", vcov = TRUE
)

# Stepwise DiD: pass `post`, the indicator for the post-treatment
# observation in a paired pre/post panel. ineqx_params() then runs the
# 4-prediction DiD extraction (parallel-trends adjusted) instead of the
# 2-prediction simple-difference extraction.
did_params <- ineqx_params(
  model = my_did_gamlss, data = panel_data,
  treat = "treat", group = "edu", time = "year5",
  post = "post01", ystat = "Var", vcov = TRUE
)

# V_L (variance of log earnings) via the split-step workflow:
log_model  <- fit_ineqx_model(
  formula_mu    = y ~ treat * group * time,
  formula_sigma =   ~ treat * group * time,
  data = mydata, transform = "log"
)
log_params <- ineqx_params(model = log_model, data = mydata,
                           treat = "treat", group = "group", time = "time",
                           ystat = "Var", vcov = TRUE)
fit_vl <- ineqx(params = log_params, ystat = "VL", ref = 1980)
} # }
```

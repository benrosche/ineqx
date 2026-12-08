# Changelog

## ineqx 0.5.2

### New features

- [`ineqx_params()`](https://benrosche.github.io/ineqx/reference/ineqx_params.md)
  (model path) now runs model diagnostics and stores them in
  `$diagnostics`. The checks only warn and never change `params` or
  `vcov` (verified bit-identical with diagnostics on and off). They need
  no extra model fits, and bootstrap replicates skip them. New
  arguments: `diagnostics = TRUE` (set `FALSE` to skip) and
  `diagnostics_control = list(sd_ratio = 2, mean_diff = 0.5, min_n = 2, max_list = 5)`.
  Each check emits at most one concise warning, and
  [`print()`](https://rdrr.io/r/base/print.html) adds one line per
  check:
  - `aliased`: NA (aliased) coefficients in the mu or sigma equation.
  - `support`: levels of factors interacted with treat and/or post that
    occur among the treated target units of a group x time cell but not
    among the untreated of that cell in the pre and post period (DiD;
    treated pre-period too for factors interacted with treat) or among
    the untreated (simple difference). Numeric covariates are not
    checked.
  - `prefit` (DiD): model-implied pre-period mean/SD of the treated
    (`mu1_pre`, `sigma1_pre`) vs the weighted empirical mean/SD of the
    outcome among treated pre-period observations, per cell, on the
    scale the model was fit on. Cells are flagged if the SD ratio is
    outside \[0.5, 2\] or the means differ by more than 0.5 SD.

### Documentation

- New article
  [`vignette("did-identification")`](https://benrosche.github.io/ineqx/articles/did-identification.md).
  It covers plain parallel trends (additive controls), controls x post
  (leaks part of a heterogeneous effect into the counterfactual), and
  conditional parallel trends (controls x treat x post;
  outcome-regression DiD as in Sant’Anna & Zhao 2020, for both the mean
  and the log-SD equation), with practical advice and the diagnostics
  output.
  [`?ineqx_params`](https://benrosche.github.io/ineqx/reference/ineqx_params.md)
  gains “Diagnostics” and “Identification in DiD designs” sections.

### Packaging

- `.Rbuildignore` now excludes source tarballs (`*.tar.gz`), so an old
  tarball in the package root is never packed into a new build.

## ineqx 0.5.1

### Bug fixes

- Survey weights are now treated as sampling (probability) weights.
  `fit_ineqx_model(weights = ...)` rescales the weights to mean 1 within
  the estimation sample before fitting. Previously gamlss treated them
  as frequency weights, so with large survey weights (e.g. CPS, mean
  ~10^4) the effective n was `sum(w)` and the model-based (delta-method)
  SEs were too small by roughly `sqrt(mean(w))`. Point estimates are
  unchanged. The bootstrap refits
  ([`bootstrap_params()`](https://benrosche.github.io/ineqx/reference/bootstrap_params.md),
  [`bootstrap_se()`](https://benrosche.github.io/ineqx/reference/bootstrap_se.md))
  rescale the resampled weights the same way. These SEs remain
  model-based, not design-based; prefer the bootstrap for final
  inference.
  [`ineqx_params()`](https://benrosche.github.io/ineqx/reference/ineqx_params.md)
  warns when a model’s prior weights do not have mean 1 and a vcov is
  requested.

- Weights now enter the group-level aggregation in
  [`ineqx_params()`](https://benrosche.github.io/ineqx/reference/ineqx_params.md)
  (model path). `pi` is each group’s weighted share of the treated
  population (treated post-period for DiD) within each time period, and
  the group moments are weighted means (weighted law of total variance
  for `estimand = "marginal"`) over the target subpopulation. The
  delta-method Jacobian (analytic and finite-difference branches) uses
  the same weighted aggregation. Previously `pi` was the share of
  treated counts and all moments were unweighted.

### New features

- New `weights` argument on
  [`ineqx_params()`](https://benrosche.github.io/ineqx/reference/ineqx_params.md):
  `NULL` (default) reuses the weights the model was fit with (the column
  recorded by `fit_ineqx_model(weights = "col")`, or a bare column name
  in a direct `gamlss(weights = col)` call); a column name or numeric
  vector sets them explicitly; `FALSE` aggregates unweighted. If the
  model has non-constant prior weights that cannot be matched to a
  column, a warning is issued and the aggregation is unweighted. The
  params object records `$weighted`.
- `ineqx(..., weights = ...)` now passes the weights through to the
  aggregation and to the bootstrap replicates
  ([`bootstrap_se()`](https://benrosche.github.io/ineqx/reference/bootstrap_se.md)
  gains a `weights` argument; previously the integrated bootstrap
  ignored the weights).
- With `weights = NULL` or all-equal weights, results are numerically
  identical to 0.5.0.

## ineqx 0.5.0

### Breaking changes

- The bundled `cps_sample` dataset (real CPS microdata) is replaced by
  `earnings_panel`, a smaller synthetic two-wave panel with CPS-style
  variables (`earnweek`, `earnwt`, `educ`, `ses`, `mother`, `post`,
  `decade`, …). Its data-generating process is documented in
  `create/create_earnings_panel.R` and uses stratified draws so that the
  examples give smooth, interpretable results. README, vignettes, and
  tests now use `earnings_panel`.

- The causal decomposition now targets **marginal** counterfactual
  inequality by default, rather than residual (conditional) inequality.
  Within-group variance is computed by the law of total variance over
  the covariate distribution of the treated within each group: the
  average conditional residual variance *plus* the dispersion of
  predicted conditional means across covariate profiles. Control
  variables that adjust the counterfactual predictions therefore
  contribute to within-group inequality. When the model contains no
  within-group control variation, the marginal and residual results
  coincide, so analyses without controls are unaffected.

### New features

- New `estimand` argument on
  [`ineqx()`](https://benrosche.github.io/ineqx/reference/ineqx.md) and
  [`ineqx_params()`](https://benrosche.github.io/ineqx/reference/ineqx_params.md):
  `"marginal"` (default) or `"residual"`. The `"residual"` variant
  reproduces the previous behavior (conditional scale parameter only,
  omitting the predicted-mean dispersion term). The chosen estimand is
  recorded on the params/result objects and shown by
  [`print()`](https://rdrr.io/r/base/print.html).
- Marginal delta-method standard errors use a numerical Jacobian of the
  full prediction + g-computation routine (the marginal group variance
  is nonlinear in both the mean- and scale-equation coefficients); the
  residual variant keeps the fast analytical Jacobian. The bootstrap
  path honors `estimand` throughout. The marginal Jacobian is evaluated
  with incremental finite differences (each coefficient perturbation is
  a rank-1 update of the cached predictions), making it O(N \* p) rather
  than O(N \* p^2) – nearly as fast as the analytical path even for
  models with large coefficient counts.

## ineqx 0.4.0

### Breaking changes

- Merged `ineq()` and
  [`ineqx()`](https://benrosche.github.io/ineqx/reference/ineqx.md) into
  a single
  [`ineqx()`](https://benrosche.github.io/ineqx/reference/ineqx.md)
  function
  - If no `treat` is specified: descriptive decomposition (was `ineq()`)
  - If `treat` is specified or `params` provided: causal decomposition
- `ineq()` removed — use
  [`ineqx()`](https://benrosche.github.io/ineqx/reference/ineqx.md)
  without `treat` instead
- `y` is now a separate argument (character, column name in `data`);
  `formula_mu` is now one-sided (like `formula_sigma`)
- [`boot_config()`](https://benrosche.github.io/ineqx/reference/boot_config.md)
  now requires `y` argument and one-sided `formula_mu`
- Default `order` changed from
  `c("behavioral", "compositional", "pretreatment")` to `"shapley"`
- Argument order:
  `y, ystat, treat, post, group, time, ref, order, formula_mu, formula_sigma, params, weights, se, data`
- Renamed modes: “Mode A” → “integrated estimation”, “Mode B” →
  “externally estimated model”

### Improvements

- Fully parallel argument structure: descriptive and causal paths share
  `y`, `group`, `time`, `ref`, `ystat`, `order`, `data`
- Public API reduced to 2 main functions:
  [`ineqx()`](https://benrosche.github.io/ineqx/reference/ineqx.md) and
  [`ineqx_params()`](https://benrosche.github.io/ineqx/reference/ineqx_params.md)

## ineqx 0.3.0

### Breaking changes

- Streamlined to 3 user-facing functions: `ineq()`,
  [`ineqx()`](https://benrosche.github.io/ineqx/reference/ineqx.md),
  [`ineqx_params()`](https://benrosche.github.io/ineqx/reference/ineqx_params.md)
- `desc_decompose()` replaced by `ineq()` with enhanced counterfactual
  decomposition
- `extract_params()` merged into `ineqx_params(model = ...)`
- [`causal_decompose_cross()`](https://benrosche.github.io/ineqx/reference/causal_decompose_cross.md),
  [`causal_decompose_longit()`](https://benrosche.github.io/ineqx/reference/causal_decompose_longit.md),
  [`causal_shapley()`](https://benrosche.github.io/ineqx/reference/causal_shapley.md),
  [`fit_ineqx_model()`](https://benrosche.github.io/ineqx/reference/fit_ineqx_model.md)
  are now internal
- [`ineqx()`](https://benrosche.github.io/ineqx/reference/ineqx.md)
  `se_method`/`boot` arguments replaced by unified `se` argument:
  `"delta"` (default), `"none"`, or
  [`boot_config()`](https://benrosche.github.io/ineqx/reference/boot_config.md)
  object
- [`ineqx()`](https://benrosche.github.io/ineqx/reference/ineqx.md) no
  longer returns `ineqx_result` wrapper; returns decomposition object
  directly

### New features

- `ineq()`: descriptive W/B decomposition with counterfactual
  parameter-switching decomposition (mu, sigma, pi) and Shapley
  averaging
- [`ineqx()`](https://benrosche.github.io/ineqx/reference/ineqx.md)
  integrated estimation: GAMLSS fitting via
  `formula_mu`/`formula_sigma`/`data` arguments
- `order = "shapley"` supported for ordering-robust decomposition
- [`ineqx_params()`](https://benrosche.github.io/ineqx/reference/ineqx_params.md)
  accepts either manual data.frame or fitted gamlss model (via `model`
  arg)

### Improvements

- Cleaner print/plot methods for all result classes

## ineqx 0.2.0

### Changes

- Complete package redesign with new modular architecture
- Old functions removed: `wibe()`, `calcAME()`, `plot.ineqx()`
- Replaced by: `desc_decompose()`, `extract_params()`, new S3 plot
  methods
- The `c.`/`i.` variable prefix convention has been removed; use plain
  column names
- `zeallot` dependency removed; `gamlss` moved from `Depends` to
  `Suggests`

### New features

- [`ineqx_params()`](https://benrosche.github.io/ineqx/reference/ineqx_params.md):
  Standardized input format that decouples estimation from
  decomposition. Users can construct parameters from any estimation
  method.
- [`causal_decompose_cross()`](https://benrosche.github.io/ineqx/reference/causal_decompose_cross.md):
  Cross-sectional causal decomposition (treatment effect on variance =
  within + between)
- [`causal_decompose_longit()`](https://benrosche.github.io/ineqx/reference/causal_decompose_longit.md):
  Longitudinal causal decomposition with configurable decomposition
  ordering (6 possible orderings via the `order` parameter)
- [`causal_shapley()`](https://benrosche.github.io/ineqx/reference/causal_shapley.md):
  Shapley values averaged across all 6 orderings as robustness check
- `desc_decompose()`: Clean descriptive within/between decomposition
- `extract_params()`: Extract decomposition parameters from fitted
  GAMLSS models
- [`fit_ineqx_model()`](https://benrosche.github.io/ineqx/reference/fit_ineqx_model.md):
  Convenience wrapper for fitting GAMLSS models
- Both `Var` (variance) and `CV2` (squared coefficient of variation)
  supported throughout
- Print, summary, and plot methods for all result classes

### Bug fixes

- CV2 decomposition corrected (was marked as incorrect in v0.1.0)

## ineqx 0.1.0

- Initial release

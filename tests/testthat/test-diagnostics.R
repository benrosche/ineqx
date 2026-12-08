# ============================================================================ #
# Tests for the model diagnostics in ineqx_params() (model path):
#   aliased coefficients, support of interacted factors, pre-period fit.
# Simulation helpers live in helper-diagnostics.R.
# ============================================================================ #

skip_if_not_installed("gamlss")

# Collect all warnings (and the value) of an expression.
.collect_warnings <- function(expr) {
  ws <- character(0)
  val <- withCallingHandlers(
    suppressMessages(expr),
    warning = function(w) {
      ws <<- c(ws, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = val, warnings = ws)
}

test_that("(a) an aliased coefficient triggers the aliasing warning", {
  d <- .sim_diag_simple(seed = 3)
  d$z2 <- 2 * d$z  # perfectly collinear with z
  m <- fit_ineqx_model(y ~ x * group + z + z2, ~ x * group + z + z2,
                       data = d, trace = FALSE)
  r <- .collect_warnings(ineqx_params(model = m, data = d, treat = "x",
                                      group = "group", vcov = FALSE,
                                      verbose = FALSE))
  hit <- grep("diagnostics \\(aliased\\)", r$warnings, value = TRUE)
  expect_length(hit, 1L)
  expect_match(hit, "z2")
  al <- r$value$diagnostics$aliased
  expect_s3_class(al, "data.frame")
  expect_setequal(al$equation, c("mu", "sigma"))
  expect_true(all(al$coefficient == "z2"))
  expect_null(r$value$diagnostics$prefit)  # simple difference: no pre-period
})

test_that("aliasing list is truncated in the warning", {
  d <- .sim_diag_simple(seed = 3)
  for (k in 1:8) d[[paste0("zz", k)]] <- k * d$z
  m <- fit_ineqx_model(
    as.formula(paste("y ~ x * group + z +", paste0("zz", 1:8, collapse = "+"))),
    ~ x * group, data = d, trace = FALSE)
  r <- .collect_warnings(ineqx_params(model = m, data = d, treat = "x",
                                      group = "group", vcov = FALSE,
                                      verbose = FALSE))
  hit <- grep("diagnostics \\(aliased\\)", r$warnings, value = TRUE)
  expect_match(hit, "and 3 more")
  expect_equal(nrow(r$value$diagnostics$aliased), 8L)
})

test_that("(b) a factor level present only among treated triggers the support warning", {
  d <- .sim_diag_did(seed = 4, only_treated_level = TRUE)
  m <- fit_ineqx_model(y ~ x * post * group + z + f * x * post,
                       ~ x * post * group + z,
                       data = d, trace = FALSE)
  r <- .collect_warnings(ineqx_params(model = m, data = d, treat = "x",
                                      group = "group", post = "post",
                                      vcov = FALSE, verbose = FALSE))
  hit <- grep("diagnostics \\(support\\)", r$warnings, value = TRUE)
  expect_length(hit, 1L)
  expect_match(hit, "A f=c", fixed = TRUE)
  s <- r$value$diagnostics$support
  expect_equal(nrow(s), 1L)
  expect_equal(s$group, "A")
  expect_equal(s$variable, "f")
  expect_equal(s$level, "c")
  expect_equal(s$n_untreated_pre, 0L)
  expect_equal(s$n_untreated_post, 0L)
  expect_equal(s$n_target, 15L)
  # Group B has level "c" among the untreated: not flagged.
  expect_false("B" %in% s$group)
})

test_that("support check: simple difference and factor(...) wrappers", {
  d <- .sim_diag_simple(seed = 5)
  d$k <- sample(1:2, nrow(d), replace = TRUE)
  d$k[d$group == "C" & d$x == 1][1:5] <- 3L
  d$k[d$group == "A" & d$x == 0][1:5] <- 3L
  m <- fit_ineqx_model(y ~ x * group + factor(k) * x, ~ x * group,
                       data = d, trace = FALSE)
  r <- .collect_warnings(ineqx_params(model = m, data = d, treat = "x",
                                      group = "group", vcov = FALSE,
                                      verbose = FALSE))
  s <- r$value$diagnostics$support
  expect_equal(nrow(s), 1L)
  expect_equal(s$group, "C")
  expect_equal(s$variable, "factor(k)")
  expect_equal(s$level, "3")
  expect_equal(s$n_untreated, 0L)
  # Numeric covariates and additive factors are not checked.
  m2 <- fit_ineqx_model(y ~ x * group + factor(k) + z * x, ~ x * group,
                        data = d, trace = FALSE)
  r2 <- .collect_warnings(ineqx_params(model = m2, data = d, treat = "x",
                                       group = "group", vcov = FALSE,
                                       verbose = FALSE))
  expect_length(grep("support", r2$warnings), 0L)
  expect_length(attr(r2$value$diagnostics$support, "checked"), 0L)
})

test_that("(c) a bad pre-period fit is flagged; a well-specified model is not", {
  d <- .sim_diag_did(seed = 2, n_id = 800, n_small = 8)

  # Quartic in a time-varying covariate, interacted with treat x post x group,
  # learned from 8 treated units in group B and evaluated one unit outside
  # their pre-period range.
  m_bad <- fit_ineqx_model(
    y ~ x * post * group + (I(z) + I(z^2) + I(z^3) + I(z^4)) * x * post * group,
    ~ x * post * group, data = d, trace = FALSE)
  r <- .collect_warnings(ineqx_params(model = m_bad, data = d, treat = "x",
                                      group = "group", post = "post",
                                      vcov = FALSE, verbose = FALSE))
  hit <- grep("diagnostics \\(pre-period fit\\)", r$warnings, value = TRUE)
  expect_length(hit, 1L)
  expect_match(hit, "B (SD model/data", fixed = TRUE)
  pf <- r$value$diagnostics$prefit
  expect_true(pf$flag[pf$group == "B"])
  expect_false(pf$flag[pf$group == "A"])
  expect_equal(pf$n_treated_pre[pf$group == "B"], 8L)
  expect_equal(pf$mean_model, r$value$data$mu1_pre)
  expect_equal(pf$sd_model, r$value$data$sigma1_pre)

  # Well-specified model: no diagnostic warnings at all.
  m_ok <- fit_ineqx_model(y ~ x * post * group + z, ~ x * post * group,
                          data = d, trace = FALSE)
  r_ok <- .collect_warnings(ineqx_params(model = m_ok, data = d, treat = "x",
                                         group = "group", post = "post",
                                         vcov = FALSE, verbose = FALSE))
  expect_length(grep("diagnostics", r_ok$warnings), 0L)
  expect_false(any(r_ok$value$diagnostics$prefit$flag))

  # Saturated model with no covariates: model and data moments coincide.
  m_sat <- fit_ineqx_model(y ~ x * post * group, ~ x * post * group,
                           data = d, trace = FALSE)
  p_sat <- suppressMessages(ineqx_params(model = m_sat, data = d, treat = "x",
                                         group = "group", post = "post",
                                         vcov = FALSE, verbose = FALSE))
  pf <- p_sat$diagnostics$prefit
  expect_equal(pf$mean_model, pf$mean_data, tolerance = 1e-8)
  expect_equal(pf$sd_model, pf$sd_data, tolerance = 1e-6)

  # Thresholds are configurable.
  r_loose <- .collect_warnings(ineqx_params(
    model = m_bad, data = d, treat = "x", group = "group", post = "post",
    vcov = FALSE, verbose = FALSE,
    diagnostics_control = list(sd_ratio = 1e6, mean_diff = 1e6)))
  expect_length(grep("pre-period", r_loose$warnings), 0L)
  expect_error(ineqx_params(model = m_ok, data = d, treat = "x",
                            group = "group", post = "post", vcov = FALSE,
                            diagnostics_control = list(foo = 1)),
               "Unknown")
})

test_that("pre-period fit uses the weights and the model's outcome scale", {
  d <- .sim_diag_did(seed = 6, n_id = 600)
  d$y <- exp(d$y / 5)
  m <- fit_ineqx_model(y ~ x * post * group, ~ x * post * group, data = d,
                       weights = "w", transform = "log", trace = FALSE)
  p <- suppressMessages(ineqx_params(model = m, data = d, treat = "x",
                                     group = "group", post = "post",
                                     vcov = FALSE, verbose = FALSE))
  pf <- p$diagnostics$prefit
  ix <- d$x == 1 & d$post == 0 & d$group == "A"
  ly <- log(d$y[ix]); wi <- d$w[ix]
  m_w <- sum(wi * ly) / sum(wi)
  expect_equal(pf$mean_data[pf$group == "A"], m_w)
  expect_equal(pf$sd_data[pf$group == "A"],
               sqrt(sum(wi * (ly - m_w)^2) / sum(wi)))
  expect_equal(pf$mean_model, pf$mean_data, tolerance = 1e-6)

  # log(y) on the LHS of the formula is evaluated the same way.
  m2 <- fit_ineqx_model(log(y) ~ x * post * group, ~ x * post * group,
                        data = d, weights = "w", trace = FALSE)
  p2 <- suppressMessages(ineqx_params(model = m2, data = d, treat = "x",
                                      group = "group", post = "post",
                                      vcov = FALSE, verbose = FALSE))
  expect_equal(p2$diagnostics$prefit$mean_data, pf$mean_data)
})

test_that("(d) diagnostics = FALSE: no warnings, identical params and vcov", {
  d <- .sim_diag_did(seed = 4, only_treated_level = TRUE)
  d$z2 <- 2 * d$z
  m <- fit_ineqx_model(y ~ x * post * group + z + z2 + f * x * post,
                       ~ x * post * group + z,
                       data = d, weights = "w", trace = FALSE)
  for (est in c("marginal", "residual")) {
    on <- .collect_warnings(ineqx_params(
      model = m, data = d, treat = "x", group = "group", post = "post",
      estimand = est, vcov = TRUE, verbose = FALSE))
    expect_true(length(grep("diagnostics", on$warnings)) >= 2L)
    expect_no_warning(off <- suppressMessages(ineqx_params(
      model = m, data = d, treat = "x", group = "group", post = "post",
      estimand = est, vcov = TRUE, verbose = FALSE, diagnostics = FALSE)))
    expect_null(off$diagnostics)
    expect_identical(on$value$data, off$data)
    expect_identical(on$value$vcov, off$vcov)
  }
})

test_that("params and vcov are unchanged relative to ineqx 0.5.1", {
  ref <- readRDS(test_path("fixtures", "params_v051.rds"))
  for (diag in c(TRUE, FALSE)) {
    cur <- .diag_regression_params(diagnostics = diag)
    expect_equal(names(cur), names(ref))
    for (nm in names(ref)) {
      expect_equal(cur[[nm]]$data, ref[[nm]]$data, tolerance = 1e-10,
                   info = paste(nm, diag))
      expect_equal(cur[[nm]]$vcov, ref[[nm]]$vcov, tolerance = 1e-10,
                   info = paste(nm, diag))
    }
  }
})

test_that("print.ineqx_params reports one line per diagnostic check", {
  d <- .sim_diag_did(seed = 4, only_treated_level = TRUE)
  m <- fit_ineqx_model(y ~ x * post * group + f * x * post,
                       ~ x * post * group, data = d, trace = FALSE)
  p <- suppressWarnings(suppressMessages(ineqx_params(
    model = m, data = d, treat = "x", group = "group", post = "post",
    vcov = FALSE, verbose = FALSE)))
  out <- capture.output(print(p))
  expect_true(any(grepl("^Diagnostics:", out)))
  expect_true(any(grepl("aliased coefficients: none", out)))
  expect_true(any(grepl("support of interacted factors: 1 cell x level", out)))
  expect_true(any(grepl("pre-period fit: ok", out)))

  p_off <- suppressMessages(ineqx_params(
    model = m, data = d, treat = "x", group = "group", post = "post",
    vcov = FALSE, verbose = FALSE, diagnostics = FALSE))
  expect_false(any(grepl("Diagnostics", capture.output(print(p_off)))))
})

test_that("bootstrap replicates run without diagnostics", {
  d <- .sim_diag_did(seed = 4, only_treated_level = TRUE, n_id = 400)
  # The replicate would otherwise warn about the unsupported level "c".
  expect_no_warning(rep_params <- suppressMessages(.boot_fit_params(
    data = d, resample_ids = seq_len(nrow(d)),
    formula_mu = y ~ x * post * group + f * x * post,
    formula_sigma = ~ x * post * group,
    treat = "x", group = "group", time = NULL, post = "post",
    ystat = "Var", estimand = "marginal", weights = NULL)))
  expect_null(rep_params$diagnostics)
})

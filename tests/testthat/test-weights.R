# ============================================================================ #
# Tests for survey (sampling) weights
#
# - fit_ineqx_model() rescales weights to mean 1, so model-based SEs do not
#   shrink with the weight scale (gamlss treats prior weights as frequency
#   weights).
# - ineqx_params() aggregates pi and the group moments with the weights.
# ============================================================================ #

skip_if_not_installed("gamlss")

# Simple-difference data: a within-group control z (so the marginal estimand
# has a predicted-mean dispersion term) and weights that oversample treated
# units in group A (so weighted and unweighted shares differ).
.make_weighted_data <- function(seed = 1, n = 1200) {
  set.seed(seed)
  g <- sample(c("A", "B", "C"), n, replace = TRUE)
  x <- rbinom(n, 1, 0.4)
  z <- rnorm(n)
  base <- c(A = 0, B = 2, C = 4)[g]
  beta <- c(A = 0.5, B = 1.0, C = 1.5)[g]
  y <- base + beta * x + 0.8 * z + rnorm(n, sd = exp(0.1 * x))
  w <- runif(n, 0.5, 1.5) * ifelse(g == "A" & x == 1, 3, 1)
  data.frame(y = y, group = g, x = x, z = z, w = w, stringsAsFactors = FALSE)
}

# Paired pre/post DiD data with weights.
.make_weighted_did <- function(seed = 2, n_id = 600) {
  set.seed(seed)
  id <- seq_len(n_id)
  g <- sample(c("A", "B"), n_id, replace = TRUE)
  x <- rbinom(n_id, 1, 0.5)
  w <- runif(n_id, 0.2, 3) * ifelse(g == "B" & x == 1, 2, 1)
  d <- rbind(
    data.frame(id = id, group = g, x = x, post = 0, w = w),
    data.frame(id = id, group = g, x = x, post = 1, w = w)
  )
  d$y <- 10 + 2 * (d$group == "B") + 0.5 * d$x + 1 * d$post +
    1.5 * d$x * d$post + rnorm(nrow(d), sd = exp(0.2 * d$x * d$post))
  d
}

.params <- function(m, d, ..., estimand = "marginal") {
  suppressMessages(ineqx_params(model = m, data = d, treat = "x",
                                group = "group", estimand = estimand,
                                verbose = FALSE, ...))
}

.fit <- function(d, weights = NULL, did = FALSE) {
  if (did) {
    fit_ineqx_model(y ~ x * group * post, ~ x * group * post, data = d,
                    weights = weights, trace = FALSE)
  } else {
    fit_ineqx_model(y ~ x * group + z, ~ x * group + z, data = d,
                    weights = weights, trace = FALSE)
  }
}

test_that("delta SEs and point estimates are invariant to the weight scale", {
  d <- .make_weighted_data()
  d$w_big <- d$w * 1e4
  for (est in c("marginal", "residual")) {
    p1 <- .params(.fit(d, "w"),     d, estimand = est)
    p2 <- .params(.fit(d, "w_big"), d, estimand = est)
    # (ii) point estimates
    expect_equal(p1$data, p2$data, tolerance = 1e-8)
    # (i) model-based SEs
    expect_equal(p1$vcov, p2$vcov, tolerance = 1e-6)
  }
  # The rescaled fit's coefficient SEs are of the order of the unweighted
  # fit's, not ~100x smaller.
  se_w  <- sqrt(diag(ineqx:::.extract_raw_vcov(.fit(d, "w_big"))))
  se_uw <- sqrt(diag(ineqx:::.extract_raw_vcov(.fit(d))))
  expect_true(all(se_w / se_uw > 0.5 & se_w / se_uw < 2))
})

test_that("DiD delta SEs are invariant to the weight scale", {
  d <- .make_weighted_did()
  d$w_big <- d$w * 14223
  p1 <- .params(.fit(d, "w", did = TRUE),     d, post = "post")
  p2 <- .params(.fit(d, "w_big", did = TRUE), d, post = "post")
  expect_equal(p1$data, p2$data, tolerance = 1e-8)
  expect_equal(p1$vcov, p2$vcov, tolerance = 1e-6)
})

test_that("equal weights reproduce the unweighted results exactly", {
  d <- .make_weighted_data()
  m <- .fit(d)
  for (est in c("marginal", "residual")) {
    p0 <- .params(m, d, estimand = est)
    p_eq <- .params(m, d, weights = rep(7, nrow(d)), estimand = est)
    expect_identical(p_eq$data, p0$data)
    expect_identical(p_eq$vcov, p0$vcov)
  }
  # Fitting with equal weights matches the unweighted fit
  d$w_eq <- 7
  p_fit_eq <- .params(.fit(d, "w_eq"), d)
  expect_equal(p_fit_eq$data, .params(m, d)$data, tolerance = 1e-10)
  expect_equal(p_fit_eq$vcov, .params(m, d)$vcov, tolerance = 1e-10)
  expect_false(p_fit_eq$weighted)

  # DiD
  dd <- .make_weighted_did()
  md <- .fit(dd, did = TRUE)
  for (est in c("marginal", "residual")) {
    q0 <- .params(md, dd, post = "post", estimand = est)
    q_eq <- .params(md, dd, post = "post", weights = rep(3, nrow(dd)),
                    estimand = est)
    expect_identical(q_eq$data, q0$data)
    expect_identical(q_eq$vcov, q0$vcov)
  }
})

test_that("weighted pi equals the weighted treated share", {
  d <- .make_weighted_data()
  p <- .params(.fit(d, "w"), d)
  expect_true(p$weighted)
  tr <- d$x == 1
  expected <- tapply(d$w[tr], d$group[tr], sum) / sum(d$w[tr])
  expect_equal(p$data$pi, as.vector(expected[p$data$group]), tolerance = 1e-12)
  # and differs from the count share
  counts <- tapply(tr, d$group, sum) / sum(tr)
  expect_false(isTRUE(all.equal(p$data$pi, as.vector(counts[p$data$group]))))

  # DiD: weighted share of the treated post-period population
  dd <- .make_weighted_did()
  q <- .params(.fit(dd, "w", did = TRUE), dd, post = "post")
  tp <- dd$x == 1 & dd$post == 1
  expected_d <- tapply(dd$w[tp], dd$group[tp], sum) / sum(dd$w[tp])
  expect_equal(q$data$pi, as.vector(expected_d[q$data$group]), tolerance = 1e-12)
})

test_that("weights are picked up from the model and can be overridden", {
  d <- .make_weighted_data()
  m <- .fit(d, "w")
  p_auto <- .params(m, d)
  p_name <- .params(m, d, weights = "w")
  p_vec  <- .params(m, d, weights = d$w)
  expect_identical(p_auto$data, p_name$data)
  expect_identical(p_auto$data, p_vec$data)
  # weights = FALSE: aggregate unweighted (count shares)
  p_off <- .params(m, d, weights = FALSE)
  tr <- d$x == 1
  counts <- tapply(tr, d$group, sum) / sum(tr)
  expect_equal(p_off$data$pi, as.vector(counts[p_off$data$group]))
  expect_false(p_off$weighted)

  # A direct gamlss fit with a bare column name is recognized too
  m_direct <- gamlss::gamlss(y ~ x * group + z, sigma.formula = ~ x * group + z,
                             weights = w, data = d, trace = FALSE)
  p_direct <- .params(m_direct, d, vcov = FALSE)
  expect_equal(p_direct$data$pi, p_auto$data$pi)

  # Unmatchable non-constant prior weights -> warning, unweighted aggregation
  wvec <- d$w
  m_vec <- fit_ineqx_model(y ~ x * group + z, ~ x * group + z, data = d,
                           weights = wvec, trace = FALSE)
  expect_warning(p_unw <- .params(m_vec, d, vcov = FALSE),
                 "could not match them")
  expect_false(p_unw$weighted)
})

test_that("raw (un-normalized) prior weights trigger an SE warning", {
  d <- .make_weighted_data()
  d$w_big <- d$w * 1e4
  m_raw <- gamlss::gamlss(y ~ x * group + z, sigma.formula = ~ x * group + z,
                          weights = w_big, data = d, trace = FALSE)
  expect_warning(.params(m_raw, d), "frequency weights")
})

test_that("weighted marginal moments match a hand computation", {
  # Helper level: weighted law of total variance on a toy vector
  m0 <- c(1, 2, 4, 10); m1 <- c(2, 3, 5, 11)
  s0 <- c(1, 1, 2, 3);  s1 <- c(1.5, 1, 2, 4)
  w  <- c(1, 2, 3, 100)
  idx <- 1:3
  gm <- ineqx:::.marginal_group_moments(m0, m1, s0, s1, idx, w)
  wi <- w[idx] / sum(w[idx])
  mu0 <- sum(wi * m0[idx]); mu1 <- sum(wi * m1[idx])
  S2_0 <- sum(wi * s0[idx]^2) + sum(wi * (m0[idx] - mu0)^2)
  S2_1 <- sum(wi * s1[idx]^2) + sum(wi * (m1[idx] - mu1)^2)
  expect_equal(gm$mu0, mu0)
  expect_equal(gm$mu1, mu1)
  expect_equal(gm$sigma0, sqrt(S2_0))
  expect_equal(gm$sigma1, sqrt(S2_1))
  expect_equal(gm$beta, mu1 - mu0)
  expect_equal(gm$lambda, 0.5 * log(S2_1 / S2_0))

  # Model level: hand computation from predict()
  d <- .make_weighted_data()
  m <- .fit(d, "w")
  p <- .params(m, d, vcov = FALSE)
  nd0 <- d; nd0$x <- 0
  nd1 <- d; nd1$x <- 1
  fd <- d[, c("y", "x", "group", "z")]
  mu_0 <- predict(m, what = "mu", newdata = nd0[, names(fd)], data = fd)
  mu_1 <- predict(m, what = "mu", newdata = nd1[, names(fd)], data = fd)
  sg_0 <- predict(m, what = "sigma", type = "response",
                  newdata = nd0[, names(fd)], data = fd)
  for (g in c("A", "B", "C")) {
    i <- d$group == g
    wi <- d$w[i] / sum(d$w[i])
    mu0_h <- sum(wi * mu_0[i])
    S0_h  <- sqrt(sum(wi * sg_0[i]^2) + sum(wi * (mu_0[i] - mu0_h)^2))
    row <- p$data[p$data$group == g, ]
    expect_equal(row$mu0, mu0_h, tolerance = 1e-10)
    expect_equal(row$beta, sum(wi * (mu_1[i] - mu_0[i])), tolerance = 1e-10)
    expect_equal(row$sigma0, S0_h, tolerance = 1e-10)
  }

  # Residual estimand: weighted means of the conditional predictions
  pr <- .params(m, d, vcov = FALSE, estimand = "residual")
  for (g in c("A", "B", "C")) {
    i <- d$group == g
    wi <- d$w[i] / sum(d$w[i])
    row <- pr$data[pr$data$group == g, ]
    expect_equal(row$mu0, sum(wi * mu_0[i]), tolerance = 1e-10)
    expect_equal(row$sigma0, sum(wi * sg_0[i]), tolerance = 1e-10)
  }
})

test_that("weighted delta-method Jacobian is consistent with finite differences", {
  # The residual estimand uses an analytic Jacobian (weighted column means);
  # the marginal one uses finite differences. Both must be evaluated at the
  # weighted aggregation: for a model without controls the two estimands'
  # beta coincide, so their beta-variances must match.
  d <- .make_weighted_data()
  m <- fit_ineqx_model(y ~ x * group, ~ x * group, data = d, weights = "w",
                       trace = FALSE)
  pm <- .params(m, d, estimand = "marginal")
  pr <- .params(m, d, estimand = "residual")
  J <- 3
  expect_equal(diag(pm$vcov)[1:J], diag(pr$vcov)[1:J], tolerance = 1e-4)
})

test_that("bootstrap runs with weights and replicates aggregate with weights", {
  d <- .make_weighted_data(n = 600)
  bp <- suppressWarnings(bootstrap_params(
    data = d, formula_mu = y ~ x * group + z, formula_sigma = ~ x * group + z,
    treat = "x", group = "group", weights = "w",
    B = 4, seed = 1, verbose = FALSE
  ))
  expect_s3_class(bp, "ineqx_boot_params")
  expect_equal(bp$B_successful, 4)
  # Original params match the weighted split-step extraction
  p <- .params(.fit(d, "w"), d, vcov = FALSE)
  expect_equal(bp$orig_params$data$pi, p$data$pi, tolerance = 1e-10)
  expect_equal(bp$orig_params$data$beta, p$data$beta, tolerance = 1e-6)
  # Each replicate's pi is the weighted treated share of its resample
  for (b in seq_along(bp$params_list)) {
    rs <- d[bp$boot_indices[[b]], ]
    tr <- rs$x == 1
    expected <- tapply(rs$w[tr], rs$group[tr], sum) / sum(rs$w[tr])
    pd <- bp$params_list[[b]]$data
    expect_equal(pd$pi, as.vector(expected[pd$group]), tolerance = 1e-12)
    expect_true(bp$params_list[[b]]$weighted)
  }
  se <- decompose_boot_params(bp)
  expect_s3_class(se, "ineqx_boot")

  # Integrated ineqx() with weights and bootstrap SEs
  res <- suppressWarnings(suppressMessages(ineqx(
    y = "y", treat = "x", group = "group", data = d,
    formula_mu = ~ x * group + z, formula_sigma = ~ x * group + z,
    weights = "w", se = boot_config(B = 3, seed = 1, verbose = FALSE),
    trace = FALSE
  )))
  expect_equal(res$params$data$pi, p$data$pi, tolerance = 1e-10)
  expect_true(is.finite(res$se$se_tau_total))
})

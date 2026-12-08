# Simulation helpers for the ineqx_params() diagnostics tests
# (test-diagnostics.R). Also used to build fixtures/params_v051.rds.

# Paired pre/post panel, two groups, weights, a factor control `f` and a
# time-varying numeric control `z` (z rises by 1 between the waves).
#   only_treated_level: if TRUE, level "c" of `f` occurs in group A only among
#                       treated units (it occurs among untreated in group B).
#   n_small:            number of treated units in group B (small cell).
.sim_diag_did <- function(seed = 1, n_id = 1200, only_treated_level = FALSE,
                          n_small = NULL) {
  set.seed(seed)
  g <- sample(c("A", "B"), n_id, replace = TRUE, prob = c(0.6, 0.4))
  x <- rbinom(n_id, 1, 0.5)
  if (!is.null(n_small)) {
    trB <- which(g == "B" & x == 1)
    x[setdiff(trB, trB[seq_len(n_small)])] <- 0L
  }
  f <- sample(c("a", "b"), n_id, replace = TRUE)
  if (only_treated_level) {
    f[g == "A" & x == 1][1:15] <- "c"
    f[g == "B" & x == 0][1:15] <- "c"
    f[g == "B" & x == 1][1:5]  <- "c"
  }
  z0 <- runif(n_id, 0, 3)
  w  <- runif(n_id, 0.5, 2)
  d <- rbind(
    data.frame(id = seq_len(n_id), group = g, x = x, f = f, post = 0,
               z = z0, w = w, stringsAsFactors = FALSE),
    data.frame(id = seq_len(n_id), group = g, x = x, f = f, post = 1,
               z = z0 + 1, w = w, stringsAsFactors = FALSE)
  )
  d$f <- factor(d$f)
  d$y <- 10 + 2 * (d$group == "B") + 0.5 * d$x + 1 * d$post +
    0.2 * d$z + 0.3 * (d$f == "b") - 1.5 * d$x * d$post +
    stats::rnorm(nrow(d), sd = exp(0.2 * d$x * d$post))
  d
}

# Cross-sectional simple-difference data with a factor control.
.sim_diag_simple <- function(seed = 2, n = 1000) {
  set.seed(seed)
  g <- sample(c("A", "B", "C"), n, replace = TRUE)
  x <- rbinom(n, 1, 0.4)
  f <- factor(sample(c("a", "b"), n, replace = TRUE))
  z <- stats::rnorm(n)
  y <- c(A = 0, B = 2, C = 4)[g] + 0.8 * x + 0.5 * z + 0.3 * (f == "b") +
    stats::rnorm(n, sd = exp(0.1 * x))
  data.frame(y = y, group = g, x = x, f = f, z = z,
             w = runif(n, 0.5, 2), stringsAsFactors = FALSE)
}

# The fixed set of fits/params used for the numeric regression fixture.
.diag_regression_params <- function(...) {
  dd <- .sim_diag_did(seed = 11)
  ds <- .sim_diag_simple(seed = 12)
  m_did <- fit_ineqx_model(y ~ x * post * group + z + f * x * post,
                           ~ x * post * group + z + f * x * post,
                           data = dd, weights = "w", trace = FALSE)
  m_sd  <- fit_ineqx_model(y ~ x * group + z + f * x, ~ x * group + z,
                           data = ds, weights = "w", trace = FALSE)
  out <- list()
  for (est in c("marginal", "residual")) {
    p <- suppressWarnings(suppressMessages(ineqx_params(
      model = m_did, data = dd, treat = "x", group = "group", post = "post",
      estimand = est, vcov = TRUE, verbose = FALSE, ...)))
    out[[paste0("did_", est)]] <- list(data = p$data, vcov = p$vcov)
    p <- suppressWarnings(suppressMessages(ineqx_params(
      model = m_sd, data = ds, treat = "x", group = "group",
      estimand = est, vcov = TRUE, verbose = FALSE, ...)))
    out[[paste0("sd_", est)]] <- list(data = p$data, vcov = p$vcov)
  }
  out
}

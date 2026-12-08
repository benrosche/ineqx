# ============================================================================ #
# Model diagnostics for ineqx_params() (model path)
#
# Three cheap checks, run after the counterfactual predictions and group-level
# aggregation have been computed. They never stop and never change any
# numeric result: they only read objects that ineqx_params() already built
# (the fitted model's coefficients, the estimation data, the aggregation
# weights, and the per-cell pre-period anchors mu1_pre / sigma1_pre).
#
#   aliased : NA (aliased) coefficients in the mu or sigma equation.
#   support : levels of factor controls that are interacted with treat/post
#             and present among the treated target units of a group x time
#             cell but missing in a comparison cell of that group x time
#             (untreated pre, untreated post, treated pre for DiD; untreated
#             for the simple difference).
#   prefit  : (DiD only) model-implied pre-period mean / SD of the treated vs
#             the (weighted) empirical mean / SD of the outcome among treated
#             pre-period observations, per group x time cell.
# ============================================================================ #

# Default thresholds; user values in `diagnostics_control` override these.
.diagnostics_control <- function(ctrl = list()) {
  defaults <- list(
    sd_ratio  = 2,    # flag SD model/data > sd_ratio or < 1 / sd_ratio
    mean_diff = 0.5,  # flag |mean model - mean data| > mean_diff * SD data
    min_n     = 2L,   # minimum treated pre-period obs. to compare moments
    max_list  = 5L    # max. flagged entries listed in a warning
  )
  if (is.null(ctrl)) ctrl <- list()
  if (!is.list(ctrl)) stop("'diagnostics_control' must be a list.")
  unknown <- setdiff(names(ctrl), names(defaults))
  if (length(unknown) > 0L) {
    stop("Unknown 'diagnostics_control' element(s): ",
         paste(unknown, collapse = ", "), ". Allowed: ",
         paste(names(defaults), collapse = ", "), ".")
  }
  ctrl <- utils::modifyList(defaults, ctrl)
  if (!is.numeric(ctrl$sd_ratio) || length(ctrl$sd_ratio) != 1L ||
      ctrl$sd_ratio <= 1) {
    stop("diagnostics_control$sd_ratio must be a single number > 1.")
  }
  if (!is.numeric(ctrl$mean_diff) || length(ctrl$mean_diff) != 1L ||
      ctrl$mean_diff <= 0) {
    stop("diagnostics_control$mean_diff must be a single positive number.")
  }
  ctrl
}


# ---------------------------------------------------------------------------- #
# Driver. Each check is wrapped in tryCatch so a failing check yields NULL and
# a warning, never an error.
# ---------------------------------------------------------------------------- #

.run_ineqx_diagnostics <- function(model, data, treat, post, group, time_var,
                                   has_time, w, result_df, ctrl) {
  is_did <- !is.null(post)
  .safe <- function(expr, what) {
    tryCatch(expr, error = function(e) {
      warning("ineqx_params diagnostics: the ", what, " check failed (",
              conditionMessage(e), ") and was skipped.", call. = FALSE)
      NULL
    })
  }
  out <- list(
    aliased = .safe(.diag_aliased(model), "aliasing"),
    support = .safe(.diag_support(model, data, treat, post, group, time_var),
                    "support"),
    prefit  = if (is_did) {
      .safe(.diag_prefit(model, data, treat, post, group, time_var, w,
                         result_df, ctrl), "pre-period fit")
    } else NULL
  )
  if (!has_time) {
    for (nm in c("support", "prefit")) {
      if (!is.null(out[[nm]])) out[[nm]]$time <- NULL
    }
  }
  attr(out, "control") <- ctrl
  out
}


# ---------------------------------------------------------------------------- #
# (a) Aliased coefficients
# ---------------------------------------------------------------------------- #

.diag_aliased <- function(model) {
  rows <- list()
  for (eq in c("mu", "sigma")) {
    cf <- tryCatch(stats::coef(model, what = eq), error = function(e) NULL)
    if (is.null(cf)) next
    na <- is.na(cf)
    if (any(na)) {
      rows[[eq]] <- data.frame(equation = eq, coefficient = names(cf)[na],
                               stringsAsFactors = FALSE)
    }
  }
  if (length(rows) == 0L) {
    return(data.frame(equation = character(0), coefficient = character(0),
                      stringsAsFactors = FALSE))
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}


# ---------------------------------------------------------------------------- #
# (b) Support / overlap for factor controls interacted with treat and/or post
#
# Interacted factors are read from the model terms: for every term of the mu
# and sigma formulas that involves the treat or post variable, the other
# variables of that term are candidates. A candidate is checked if it
# evaluates (in `data`) to a factor, character or logical vector, e.g.
# `race` stored as a factor or `factor(age_band)`. Numeric covariates
# (including poly(), splines) are skipped. The group and time variables are
# skipped since they are constant within a cell.
# ---------------------------------------------------------------------------- #

.diag_interacted_factors <- function(model, data, treat, post, group,
                                     time_var) {
  dp_vars <- c(treat, post)
  labs <- character(0)
  with_treat <- character(0)  # labels that share a term with `treat`
  for (eq in c("mu", "sigma")) {
    f <- tryCatch(stats::formula(model, what = eq), error = function(e) NULL)
    if (is.null(f)) next
    fac <- attr(stats::terms(f), "factors")
    if (length(fac) == 0L) next
    rows <- rownames(fac)
    row_vars <- lapply(rows, function(r) all.vars(str2lang(r)))
    is_dp <- vapply(row_vars, function(v) any(v %in% dp_vars), logical(1))
    is_d  <- vapply(row_vars, function(v) treat %in% v, logical(1))
    for (j in seq_len(ncol(fac))) {
      inv <- which(fac[, j] > 0)
      if (!any(is_dp[inv])) next
      cand <- rows[inv[!is_dp[inv]]]
      labs <- c(labs, cand)
      if (any(is_d[inv])) with_treat <- c(with_treat, cand)
    }
  }
  labs <- unique(labs)

  env <- environment(stats::formula(model, what = "mu"))
  if (is.null(env)) env <- globalenv()
  out <- list()
  for (lab in labs) {
    v <- all.vars(str2lang(lab))
    if (length(v) == 0L || all(v %in% c(group, time_var))) next
    val <- tryCatch(eval(str2lang(lab), data, env), error = function(e) NULL)
    if (is.null(val) || NROW(val) != nrow(data) || !is.null(dim(val))) next
    if (is.factor(val) || is.character(val) || is.logical(val)) {
      out[[lab]] <- structure(as.character(val),
                              with_treat = lab %in% with_treat)
    }
  }
  out
}

.diag_support <- function(model, data, treat, post, group, time_var) {
  facs <- .diag_interacted_factors(model, data, treat, post, group, time_var)
  is_did <- !is.null(post)
  empty <- if (is_did) {
    data.frame(group = character(0), time = character(0),
               variable = character(0), level = character(0),
               n_target = integer(0), n_untreated_pre = integer(0),
               n_untreated_post = integer(0), n_treated_pre = integer(0),
               stringsAsFactors = FALSE)
  } else {
    data.frame(group = character(0), time = character(0),
               variable = character(0), level = character(0),
               n_target = integer(0), n_untreated = integer(0),
               stringsAsFactors = FALSE)
  }
  # Degenerate design: cells defined by the treatment itself (group or time
  # is the treat variable) contain no untreated units by construction, so a
  # within-cell comparison is meaningless.
  if (treat %in% c(group, time_var)) facs <- list()
  attr(empty, "checked") <- names(facs)
  if (length(facs) == 0L) return(empty)

  tr <- data[[treat]] != 0
  pp <- if (is_did) data[[post]] == 1 else NULL
  cells <- unique(data.frame(g = data[[group]], t = data[[time_var]],
                             stringsAsFactors = FALSE))
  rows <- list()
  for (ci in seq_len(nrow(cells))) {
    in_cell <- data[[group]] == cells$g[ci] & data[[time_var]] == cells$t[ci]
    if (is_did) {
      tgt <- in_cell & tr & pp
      cmp <- list(n_untreated_pre  = in_cell & !tr & !pp,
                  n_untreated_post = in_cell & !tr & pp,
                  n_treated_pre    = in_cell & tr & !pp)
    } else {
      tgt <- in_cell & tr
      cmp <- list(n_untreated = in_cell & !tr)
    }
    if (!any(tgt, na.rm = TRUE)) next
    for (lab in names(facs)) {
      x <- facs[[lab]]
      lv <- sort(unique(x[tgt & !is.na(x)]))
      if (length(lv) == 0L) next
      n_t <- as.vector(table(factor(x[tgt], levels = lv)))
      n_c <- lapply(cmp, function(ix) {
        as.vector(table(factor(x[ix], levels = lv)))
      })
      # Treated pre-period support matters only for factors that interact
      # with `treat` (their treat-specific coefficients are learned from the
      # treated pre-period); report NA otherwise.
      if (is_did && !isTRUE(attr(x, "with_treat"))) {
        n_c$n_treated_pre <- rep(NA_integer_, length(lv))
      }
      bad <- Reduce(`|`, lapply(n_c, function(n) !is.na(n) & n == 0L))
      if (!any(bad)) next
      rows[[length(rows) + 1L]] <- data.frame(
        group = as.character(cells$g[ci]), time = as.character(cells$t[ci]),
        variable = lab, level = lv[bad], n_target = n_t[bad],
        as.data.frame(lapply(n_c, function(n) n[bad])),
        stringsAsFactors = FALSE
      )
    }
  }
  if (length(rows) == 0L) return(empty)
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  attr(out, "checked") <- names(facs)
  out
}


# ---------------------------------------------------------------------------- #
# (c) Pre-period fit (DiD)
#
# Compares the model-implied pre-period moments of the treated (mu1_pre,
# sigma1_pre from ineqx_params(); marginal or residual per the estimand) with
# the weighted empirical mean and SD of the outcome among treated pre-period
# observations in the cell. The outcome is taken on the scale the model was
# fit on: the LHS of the mu formula evaluated in `data` (so log(y) or
# log1p(y) in the formula are honoured), log-transformed again if the model
# was fit by fit_ineqx_model(transform = "log"). Empirical SD uses the
# population (divide-by-sum-of-weights) formula.
# ---------------------------------------------------------------------------- #

.diag_model_response <- function(model, data) {
  f <- stats::formula(model, what = "mu")
  if (length(f) < 3L) return(NULL)
  env <- environment(f)
  if (is.null(env)) env <- globalenv()
  y <- tryCatch(eval(f[[2L]], data, env), error = function(e) NULL)
  if (is.null(y) || !is.numeric(y) || length(y) != nrow(data)) return(NULL)
  if (identical(attr(model, "ineqx_transform"), "log")) y <- log(y)
  y
}

.diag_prefit <- function(model, data, treat, post, group, time_var, w,
                         result_df, ctrl) {
  y <- .diag_model_response(model, data)
  if (is.null(y)) {
    warning("ineqx_params diagnostics: the outcome could not be evaluated in ",
            "'data'; pre-period fit check skipped.", call. = FALSE)
    return(NULL)
  }
  tr_pre <- data[[treat]] != 0 & data[[post]] == 0
  n_cells <- nrow(result_df)
  out <- data.frame(
    group = as.character(result_df$group), time = as.character(result_df$time),
    n_treated_pre = integer(n_cells),
    mean_model = result_df$mu1_pre, mean_data = NA_real_,
    sd_model = result_df$sigma1_pre, sd_data = NA_real_,
    sd_ratio = NA_real_, mean_diff_sd = NA_real_, flag = FALSE,
    stringsAsFactors = FALSE
  )
  for (i in seq_len(n_cells)) {
    ix <- which(tr_pre & !is.na(y) &
                  data[[group]] == result_df$group[i] &
                  data[[time_var]] == result_df$time[i])
    out$n_treated_pre[i] <- length(ix)
    if (length(ix) < ctrl$min_n) next
    wi <- if (is.null(w)) NULL else w[ix]
    m  <- .wmean(y[ix], wi)
    s  <- sqrt(.wmean((y[ix] - m)^2, wi))
    out$mean_data[i] <- m
    out$sd_data[i]   <- s
    if (s > 0) {
      out$sd_ratio[i]     <- out$sd_model[i] / s
      out$mean_diff_sd[i] <- (out$mean_model[i] - m) / s
    }
  }
  out$flag <- !is.na(out$sd_ratio) &
    (out$sd_ratio > ctrl$sd_ratio | out$sd_ratio < 1 / ctrl$sd_ratio |
       abs(out$mean_diff_sd) > ctrl$mean_diff)
  out
}


# ---------------------------------------------------------------------------- #
# Warnings: one concise warning per check that flagged something.
# ---------------------------------------------------------------------------- #

.diag_trunc <- function(x, max_list) {
  if (length(x) <= max_list) return(paste(x, collapse = "; "))
  paste0(paste(x[seq_len(max_list)], collapse = "; "), "; ... and ",
         length(x) - max_list, " more")
}

.diag_cell_label <- function(d) {
  if ("time" %in% names(d)) paste0(d$group, "/", d$time) else d$group
}

.warn_ineqx_diagnostics <- function(diag) {
  ctrl <- attr(diag, "control")
  k <- ctrl$max_list
  tail_msg <- " Set diagnostics = FALSE to skip these checks."

  a <- diag$aliased
  if (!is.null(a) && nrow(a) > 0L) {
    parts <- vapply(split(a$coefficient, a$equation), function(cf) {
      .diag_trunc(cf, k)
    }, character(1))
    warning("ineqx_params diagnostics (aliased): ", nrow(a), " aliased (NA) ",
            "coefficient(s) -- ",
            paste0(names(parts), ": ", parts, collapse = " | "),
            ". These terms are not identified (collinear or empty cells); ",
            "predictions treat them as 0. See $diagnostics$aliased.",
            tail_msg, call. = FALSE)
  }

  s <- diag$support
  if (!is.null(s) && nrow(s) > 0L) {
    ent <- paste0(.diag_cell_label(s), " ", s$variable, "=", s$level)
    cmp <- if ("n_untreated_pre" %in% names(s)) {
      "untreated pre/post (or treated pre) units of the same cell"
    } else {
      "untreated units of the same cell"
    }
    warning("ineqx_params diagnostics (support): ", nrow(s), " cell x level ",
            "combination(s) of factors interacted with treat/post occur among ",
            "treated target units but not among ", cmp, ": ",
            .diag_trunc(ent, k), ". The counterfactual for these units ",
            "extrapolates. See $diagnostics$support.", tail_msg, call. = FALSE)
  }

  p <- diag$prefit
  if (!is.null(p) && any(p$flag)) {
    f <- p[p$flag, , drop = FALSE]
    ent <- sprintf("%s (SD model/data = %.2f, mean diff = %.2f SD, n = %d)",
                   .diag_cell_label(f), f$sd_ratio, f$mean_diff_sd,
                   f$n_treated_pre)
    warning("ineqx_params diagnostics (pre-period fit): the model-implied ",
            "pre-period moments of the treated deviate from the data in ",
            nrow(f), " of ", nrow(p), " cell(s) (thresholds: SD ratio outside ",
            sprintf("[%.2g, %.2g]", 1 / ctrl$sd_ratio, ctrl$sd_ratio),
            " or |mean diff| > ", ctrl$mean_diff, " SD): ",
            .diag_trunc(ent, k), ". Flexible terms interacted with ",
            "treat x post often cause this; keep them additive. ",
            "See $diagnostics$prefit.", tail_msg, call. = FALSE)
  }
  invisible(NULL)
}


# ---------------------------------------------------------------------------- #
# One-line-per-check summary used by print.ineqx_params()
# ---------------------------------------------------------------------------- #

.print_ineqx_diagnostics <- function(diag) {
  cat("\nDiagnostics:\n")
  a <- diag$aliased
  cat("  aliased coefficients: ",
      if (is.null(a)) "not run" else if (nrow(a) == 0L) "none" else
        paste0(nrow(a), " flagged (see $diagnostics$aliased)"),
      "\n", sep = "")
  s <- diag$support
  cat("  support of interacted factors: ",
      if (is.null(s)) "not run" else if (length(attr(s, "checked")) == 0L)
        "no factor interacted with treat/post" else if (nrow(s) == 0L)
        "ok" else paste0(nrow(s), " cell x level combination(s) flagged ",
                         "(see $diagnostics$support)"),
      "\n", sep = "")
  p <- diag$prefit
  if (!is.null(p)) {
    cat("  pre-period fit: ",
        if (any(p$flag)) paste0(sum(p$flag), " of ", nrow(p),
                                " cell(s) flagged (see $diagnostics$prefit)")
        else paste0("ok (", nrow(p), " cells)"),
        "\n", sep = "")
  }
  invisible(NULL)
}

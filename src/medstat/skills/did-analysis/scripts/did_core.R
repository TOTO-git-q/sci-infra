#!/usr/bin/env Rscript
# did_core.R -- estimation kernel for the did-analysis module: two-way fixed
# effects difference-in-differences, event-study (dynamic DiD), the
# Callaway-Sant'Anna estimator for staggered adoption (package `did`),
# placebo fits, group means and the wild cluster bootstrap.
#
# This file holds estimation only. Rules live in did_qc.R, tables, figures and
# drafted prose in did_report.R, the command line in run_did.R.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# Conventions used throughout
#   * The user's columns are copied into internal columns dd_y, dd_unit,
#     dd_time, dd_tidx, dd_w, dd_off, dd_cl, dd_g, dd_ever, dd_D, dd_rel.
#     "tidx" is the rank of the period among the observed periods, so a
#     relative period is a difference in tidx and never depends on the units of
#     the time column (calendar years with gaps behave like consecutive ones).
#   * dd_g is the first treated period (tidx) of a unit; NA = never treated.
#     dd_D = 1 when dd_g is not NA and dd_tidx >= dd_g (an absorbing treatment).
#   * A "unit" is the level at which treatment is assigned (patient, hospital,
#     region). Several rows per unit and period are allowed (patients nested in
#     hospital-periods); treatment is constant within a unit-period by design.

# ------------------------------------------------------------------ errors ---

.dd_stop <- function(code, msg) {
  stop(structure(class = c("did_error", "error", "condition"),
                 list(message = sprintf("%s: %s", code, msg), call = NULL,
                      did_code = code)))
}

.dd_num <- function(x) suppressWarnings(as.numeric(x))

`%||%` <- function(a, b) {
  if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
}

# A package can be declared missing through MEDSTAT_DID_SIMULATE_MISSING (a
# comma-separated list). The smoke test uses this to exercise the typed
# dependency paths on a platform where the package is in fact installed.
dd_pkg_ok <- function(pkg) {
  sim <- trimws(unlist(strsplit(Sys.getenv("MEDSTAT_DID_SIMULATE_MISSING", ""), ",", fixed = TRUE)))
  if (pkg %in% sim) return(FALSE)
  requireNamespace(pkg, quietly = TRUE)
}

dd_require <- function(pkgs, why = NULL) {
  miss <- pkgs[!vapply(pkgs, dd_pkg_ok, logical(1))]
  if (length(miss)) {
    .dd_stop("MS_MISSING_PACKAGE", sprintf(
      "the %s package%s required%s is not installed. Install with install.packages(%s).",
      paste(sprintf("'%s'", miss), collapse = ", "), if (length(miss) > 1) "s" else "",
      if (is.null(why)) "" else paste0(" for ", why),
      paste(sprintf("'%s'", miss), collapse = ", ")))
  }
  invisible(TRUE)
}

# --------------------------------------------------------------- arguments ---

dd_parse_args <- function(argv) {
  out <- list(); seen <- character(0); i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) {
      .dd_stop("MS_INVALID_PARAMETER",
               sprintf("unexpected positional argument '%s'; every input must be a --flag.", a))
    }
    key <- sub("^--", "", a); val <- NULL
    if (grepl("=", key, fixed = TRUE)) {
      j <- regexpr("=", key, fixed = TRUE)
      val <- substr(key, j + 1, nchar(key)); key <- substr(key, 1, j - 1); i <- i + 1
    } else if (i < length(argv) && !startsWith(argv[i + 1], "--")) {
      val <- argv[i + 1]; i <- i + 2
    } else { val <- "TRUE"; i <- i + 1 }
    if (key %in% seen) {
      .dd_stop("MS_INVALID_PARAMETER", sprintf("--%s was given more than once.", key))
    }
    seen <- c(seen, key); out[[key]] <- val
  }
  out
}

# "a=x;b=y" -> c(a = "x", b = "y"); empty input gives an empty named vector.
dd_parse_kv <- function(x, what = "value") {
  if (is.null(x) || !nzchar(trimws(x))) return(stats::setNames(character(0), character(0)))
  v <- trimws(unlist(strsplit(x, ";", fixed = TRUE)))
  v <- v[nzchar(v)]
  parts <- regmatches(v, regexpr("=", v, fixed = TRUE), invert = TRUE)
  if (any(vapply(parts, length, integer(1)) != 2)) {
    .dd_stop("MS_INVALID_PARAMETER",
             sprintf("expected %s as 'name=value;name2=value2'; got '%s'.", what, x))
  }
  stats::setNames(trimws(vapply(parts, `[`, character(1), 2)),
                  trimws(vapply(parts, `[`, character(1), 1)))
}

dd_read_labels <- function(x) {
  if (is.null(x) || !nzchar(x)) return(stats::setNames(character(0), character(0)))
  if (file.exists(x)) {
    d <- utils::read.csv(x, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
    nm <- tolower(names(d))
    vi <- which(nm %in% c("variable", "var", "name"))
    li <- which(nm %in% c("label", "labels"))
    if (!length(vi) || !length(li)) {
      .dd_stop("MS_INVALID_PARAMETER", "--labels file needs 'variable' and 'label' columns.")
    }
    return(stats::setNames(as.character(d[[li[1]]]), as.character(d[[vi[1]]])))
  }
  dd_parse_kv(x, "labels")
}

dd_label <- function(labels, key) {
  if (!is.null(labels) && key %in% names(labels)) return(unname(labels[[key]]))
  k <- gsub("[_.]+", " ", key)
  paste0(toupper(substring(k, 1, 1)), substring(k, 2))
}

dd_read_data <- function(path) {
  if (!file.exists(path)) .dd_stop("MS_FILE_NOT_FOUND", path)
  d <- if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    readRDS(path)
  } else {
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                    na.strings = c("NA", ""), fileEncoding = "UTF-8")
  }
  if (!is.data.frame(d) || !nrow(d)) .dd_stop("MS_EMPTY_DATA", sprintf("%s has no rows.", path))
  as.data.frame(d, stringsAsFactors = FALSE)
}

dd_hash <- function(x) {
  s <- paste(utils::capture.output(utils::str(x, max.level = 3, list.len = 200)), collapse = "|")
  b <- as.integer(charToRaw(s))
  sprintf("%08x", sum(b * ((seq_along(b) %% 251L) + 1L)) %% 4294967296)
}

dd_ci_pct <- function(alpha) {
  v <- 100 * (1 - alpha)
  if (abs(v - round(v)) < 1e-8) sprintf("%d", as.integer(round(v))) else sprintf("%g", v)
}

# Run expr with a fixed RNG seed and restore the caller's RNG state afterwards.
dd_with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv()) else NULL
  on.exit({
    if (had) assign(".Random.seed", old, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  }, add = TRUE)
  set.seed(seed)
  force(expr)
}

# ------------------------------------------------------------ data prepare ---

.dd_binary01 <- function(x, what) {
  if (is.logical(x)) x <- as.integer(x)
  if (is.character(x) || is.factor(x)) {
    xc <- tolower(trimws(as.character(x)))
    x <- ifelse(xc %in% c("1", "true", "t", "yes", "y"), 1,
         ifelse(xc %in% c("0", "false", "f", "no", "n"), 0, NA))
  }
  x <- .dd_num(x)
  bad <- !is.na(x) & !(x %in% c(0, 1))
  if (any(bad)) .dd_stop("MS_INVALID_PARAMETER", sprintf("%s must be coded 0/1 (found other values in %d row(s)).", what, sum(bad)))
  x
}

#' Build the analysis panel from the user's data and the declared roles.
#'
#' spec: outcome, unit, time, treated, post, tt_col, tt_value, outcome_type
#' (auto|continuous|binary|count), offset, weights, cluster, placebo_outcome.
#' Exactly one treatment definition: (treated + post), (treated + tt_value) or
#' tt_col (per-unit first treated period; blank/Inf = never treated).
dd_prepare <- function(dat, spec) {
  roles <- c(spec$outcome, spec$unit, spec$time, spec$treated, spec$post, spec$tt_col,
             spec$offset, spec$weights, spec$cluster, spec$placebo_outcome)
  miss <- setdiff(roles, names(dat))
  if (length(miss)) .dd_stop("MS_MISSING_COLUMNS", sprintf("column(s) not found in the data: %s.", paste(miss, collapse = ", ")))
  n_input <- nrow(dat)
  y_raw <- dat[[spec$outcome]]
  if (!is.numeric(y_raw) && !is.logical(y_raw)) {
    y_raw <- .dd_num(y_raw)
    if (all(is.na(y_raw))) .dd_stop("MS_INVALID_PARAMETER", sprintf("the outcome column '%s' is not numeric.", spec$outcome))
  }
  y <- as.numeric(y_raw)
  tm_raw <- dat[[spec$time]]
  if (inherits(tm_raw, c("Date", "POSIXt")) || is.character(tm_raw) || is.factor(tm_raw)) {
    tmn <- .dd_num(tm_raw)
    if (any(is.na(tmn) & !is.na(tm_raw))) {
      .dd_stop("MS_INVALID_PARAMETER", sprintf("the time column '%s' must be numeric (for example a year or a period number); dates and text are not accepted.", spec$time))
    }
    tm_raw <- tmn
  }
  tm <- as.numeric(tm_raw)
  unit <- as.character(dat[[spec$unit]])
  w <- if (is.null(spec$weights)) rep(1, n_input) else .dd_num(dat[[spec$weights]])
  off <- if (is.null(spec$offset)) rep(NA_real_, n_input) else .dd_num(dat[[spec$offset]])
  cl <- if (is.null(spec$cluster)) unit else as.character(dat[[spec$cluster]])
  treated <- if (!is.null(spec$treated)) .dd_binary01(dat[[spec$treated]], sprintf("the treated-group column '%s'", spec$treated)) else rep(NA_real_, n_input)
  post <- if (!is.null(spec$post)) .dd_binary01(dat[[spec$post]], sprintf("the post-period column '%s'", spec$post)) else rep(NA_real_, n_input)
  ttv <- rep(NA_real_, n_input)
  if (!is.null(spec$tt_col)) {
    raw <- dat[[spec$tt_col]]
    ttv <- .dd_num(raw)
    if (any(is.na(ttv) & !is.na(raw) & nzchar(trimws(as.character(raw))))) {
      .dd_stop("MS_INVALID_PARAMETER", sprintf("the treatment-time column '%s' must be numeric (blank or Inf = never treated).", spec$tt_col))
    }
    ttv[is.infinite(ttv)] <- NA_real_
  }
  ypl <- if (is.null(spec$placebo_outcome)) rep(NA_real_, n_input) else .dd_num(dat[[spec$placebo_outcome]])

  # complete cases on the analysis variables (a blank treatment time means never treated)
  chk <- list(outcome = is.na(y), unit = is.na(unit) | !nzchar(unit), time = is.na(tm),
              weights = is.na(w), cluster = is.na(cl) | !nzchar(cl))
  if (!is.null(spec$offset)) chk$offset <- is.na(off)
  if (!is.null(spec$treated)) chk$treated <- is.na(treated)
  if (!is.null(spec$post)) chk$post <- is.na(post)
  drop_rows <- Reduce(`|`, chk)
  # first-reason accounting, in the order of `chk`
  seen <- rep(FALSE, n_input); drops <- integer(0)
  for (nm in names(chk)) { new <- chk[[nm]] & !seen; drops[nm] <- sum(new); seen <- seen | chk[[nm]] }
  keep <- !drop_rows
  if (sum(keep) < 4) .dd_stop("MS_EMPTY_DATA", sprintf("only %d row(s) remain after dropping rows with missing analysis values.", sum(keep)))
  if (any(!is.na(w[keep]) & w[keep] <= 0)) .dd_stop("MS_INVALID_PARAMETER", "--weights must be strictly positive.")
  if (!is.null(spec$offset) && any(off[keep] <= 0)) .dd_stop("MS_INVALID_PARAMETER", "the --offset (exposure) column must be strictly positive.")

  d <- data.frame(dd_y = y, dd_unit = unit, dd_time = tm, dd_w = w, dd_off = off, dd_cl = cl,
                  dd_treated = treated, dd_post = post, dd_tt = ttv, dd_yplacebo = ypl,
                  stringsAsFactors = FALSE)[keep, , drop = FALSE]
  rownames(d) <- NULL
  periods <- sort(unique(d$dd_time))
  if (length(periods) < 3) .dd_stop("MS_INVALID_PARAMETER", sprintf("the panel has only %d distinct period(s); a difference-in-differences design needs at least 2 and an event study at least 3.", length(periods)))
  d$dd_tidx <- match(d$dd_time, periods)

  # ---- treatment timing -----------------------------------------------------
  units <- sort(unique(d$dd_unit))
  ufirst <- match(units, d$dd_unit)
  g_unit <- rep(NA_real_, length(units)); names(g_unit) <- units
  mode <- NULL
  if (!is.null(spec$tt_col)) {
    mode <- "treatment_time"
    sp <- tapply(d$dd_tt, d$dd_unit, function(v) length(unique(v[!is.na(v)])) + (anyNA(v) && any(!is.na(v))) * 100)
    if (any(sp[units] > 1)) {
      .dd_stop("MS_INVALID_PARAMETER", sprintf("the treatment-time column '%s' must hold ONE value per unit (%d unit(s) have several, or a mix of blank and a period).", spec$tt_col, sum(sp[units] > 1)))
    }
    tt_u <- tapply(d$dd_tt, d$dd_unit, function(v) if (all(is.na(v))) NA_real_ else v[!is.na(v)][1])[units]
    zero_ok <- !(0 %in% periods)
    tt_u[!is.na(tt_u) & tt_u == 0 & zero_ok] <- NA_real_   # 0 = never treated unless 0 is an observed period
    bad <- !is.na(tt_u) & !(tt_u %in% periods)
    if (any(bad)) .dd_stop("MS_INVALID_PARAMETER", sprintf("treatment time(s) %s are not among the observed periods.", paste(sort(unique(tt_u[bad])), collapse = ", ")))
    g_unit[] <- match(tt_u, periods)
  } else {
    tr_u <- tapply(d$dd_treated, d$dd_unit, function(v) length(unique(v)))
    if (any(tr_u[units] > 1)) {
      .dd_stop("MS_INVALID_PARAMETER", sprintf("--treated must be constant within a unit (%d unit(s) switch group). Use --treatment-time for a unit-specific treatment period.", sum(tr_u[units] > 1)))
    }
    ever_u <- tapply(d$dd_treated, d$dd_unit, function(v) v[1])[units]
    if (!is.null(spec$post)) {
      mode <- "treated_post"
      po_t <- tapply(d$dd_post, d$dd_tidx, function(v) length(unique(v)))
      if (any(po_t > 1)) .dd_stop("MS_INVALID_PARAMETER", sprintf("--post must be a PERIOD indicator (the same value for every unit in a period); %d period(s) mix 0 and 1. A unit-specific treatment indicator belongs in --treatment-time.", sum(po_t > 1)))
      pv <- tapply(d$dd_post, d$dd_tidx, function(v) v[1])
      if (any(diff(as.numeric(pv)) < 0)) .dd_stop("MS_INVALID_PARAMETER", "--post must switch from 0 to 1 once and stay 1 (an absorbing post period).")
      if (!any(pv == 1)) .dd_stop("MS_INVALID_PARAMETER", "--post is 0 in every period: there is no post-treatment period.")
      if (all(pv == 1)) .dd_stop("MS_INVALID_PARAMETER", "--post is 1 in every period: there is no pre-treatment period.")
      g0 <- as.integer(names(pv))[which(pv == 1)[1]]
    } else {
      mode <- "treated_time"
      g0 <- match(spec$tt_value, periods)
      if (is.na(g0)) .dd_stop("MS_INVALID_PARAMETER", sprintf("--treatment-time %s is not one of the observed periods.", format(spec$tt_value)))
    }
    g_unit[] <- ifelse(ever_u == 1, g0, NA_real_)
  }
  if (all(is.na(g_unit))) .dd_stop("MS_INVALID_PARAMETER", "no unit is treated under the declared treatment definition.")
  if (any(!is.na(g_unit) & g_unit <= 1)) .dd_stop("MS_INVALID_PARAMETER", "a unit is treated from the first observed period: it has no pre-treatment period.")
  d$dd_g <- unname(g_unit[d$dd_unit])
  d$dd_ever <- as.integer(!is.na(d$dd_g))
  d$dd_D <- as.integer(!is.na(d$dd_g) & d$dd_tidx >= d$dd_g)
  d$dd_rel <- ifelse(is.na(d$dd_g), NA_real_, d$dd_tidx - d$dd_g)
  d$dd_loff <- if (is.null(spec$offset)) 0 else log(d$dd_off)

  # clusters must contain whole units
  ncl <- tapply(d$dd_cl, d$dd_unit, function(v) length(unique(v)))
  if (any(ncl > 1)) .dd_stop("MS_INVALID_PARAMETER", sprintf("--cluster must be constant within a unit (%d unit(s) fall in several clusters); clusters must contain whole units.", sum(ncl > 1)))
  d$dd_cl <- factor(d$dd_cl)

  # ---- outcome type ---------------------------------------------------------
  otype <- spec$outcome_type %||% "auto"
  yv <- d$dd_y
  looks_bin <- all(yv %in% c(0, 1))
  if (identical(otype, "auto")) otype <- if (looks_bin) "binary" else "continuous"
  if (identical(otype, "binary") && !looks_bin) .dd_stop("MS_INVALID_PARAMETER", "--outcome-type binary needs an outcome coded 0/1.")
  if (identical(otype, "count")) {
    if (any(yv < 0) || any(abs(yv - round(yv)) > 1e-8)) .dd_stop("MS_INVALID_PARAMETER", "--outcome-type count needs a non-negative integer outcome.")
  }

  ug <- data.frame(unit = units, g = unname(g_unit), stringsAsFactors = FALSE)
  cohorts <- sort(unique(ug$g[!is.na(ug$g)]))
  n_per_unit <- tapply(d$dd_tidx, d$dd_unit, function(v) length(unique(v)))
  cell_n <- as.integer(table(paste(d$dd_unit, d$dd_tidx)))
  g_min <- min(cohorts)
  facts <- list(
    mode = mode, n_input = n_input, n_complete = nrow(d), drops = drops,
    n_units = length(units), n_treated_units = sum(!is.na(ug$g)), n_comparison_units = sum(is.na(ug$g)),
    n_clusters = nlevels(d$dd_cl), n_periods = length(periods), periods = periods,
    cohorts = cohorts, cohort_periods = periods[cohorts], cohort_sizes = as.integer(table(factor(ug$g[!is.na(ug$g)], levels = cohorts))),
    staggered = length(cohorts) > 1, first_adoption_idx = g_min, first_adoption_time = periods[g_min],
    n_pre_min = g_min - 1L, n_pre_max = max(cohorts) - 1L, n_post_min = length(periods) - max(cohorts) + 1L,
    has_never_treated = any(is.na(ug$g)),
    balanced = all(n_per_unit[units] == length(periods)),
    n_unbalanced_units = sum(n_per_unit[units] < length(periods)),
    max_rows_per_cell = max(cell_n), repeated_rows = any(cell_n > 1),
    outcome_type = otype, weighted = !is.null(spec$weights), has_offset = !is.null(spec$offset),
    cluster_is_unit = is.null(spec$cluster) || identical(spec$cluster, spec$unit))
  list(data = d, units = ug, facts = facts, spec = spec)
}

# ------------------------------------------------------------ linear / GLM ---

.dd_family <- function(type) if (identical(type, "count")) stats::quasipoisson() else stats::quasibinomial()

# Units with an all-zero count contribute nothing to a Poisson likelihood with
# unit fixed effects (the unit effect runs to minus infinity); drop them
# explicitly so the fit is stable, and say how many were dropped.
dd_prune_zero_units <- function(d, type) {
  if (!identical(type, "count")) return(list(data = d, dropped = 0L))
  tot <- tapply(d$dd_y, d$dd_unit, sum)
  zero <- names(tot)[tot <= 0]
  list(data = d[!d$dd_unit %in% zero, , drop = FALSE], dropped = length(zero))
}

#' Fit one fixed-effects regression with cluster-robust inference.
#'
#' d         analysis data (dd_ columns)
#' term_mat  n x q matrix of treatment terms (named columns)
#' type      continuous | binary (linear probability) | count (quasi-Poisson)
#' unit_fe   TRUE = unit + period fixed effects (two-way FE);
#'           FALSE = group (ever-treated) + period effects (used for the logit)
#' family    NULL = lm; otherwise a glm family object
#' Returns coefficient table for the treatment terms and everything the
#' bootstrap and the Wald tests need.
dd_fit_fe <- function(d, term_mat, alpha, family = NULL, unit_fe = TRUE) {
  tn <- sprintf("tm_%d", seq_len(ncol(term_mat)))
  mf <- data.frame(dd_y = d$dd_y, dd_w = d$dd_w, dd_loff = d$dd_loff,
                   dd_unit = factor(d$dd_unit), dd_tf = factor(d$dd_tidx), dd_gev = d$dd_ever,
                   stringsAsFactors = FALSE)
  for (j in seq_along(tn)) mf[[tn[j]]] <- term_mat[, j]
  rhs <- c(tn, if (unit_fe) "dd_unit" else "dd_gev", "dd_tf")
  fml <- stats::as.formula(paste("dd_y ~", paste(rhs, collapse = " + ")))
  is_glm <- !is.null(family)
  fit <- if (is_glm) suppressWarnings(stats::glm(fml, data = mf, family = family, weights = dd_w, offset = dd_loff))
         else stats::lm(fml, data = mf, weights = dd_w)
  cf <- stats::coef(fit)
  ok <- tn[!is.na(cf[tn])]
  if (!length(ok)) .dd_stop("MS_MODEL_FAILED", "every treatment term is collinear with the unit and period effects; the design identifies no effect.")
  V <- sandwich::vcovCL(fit, cluster = d$dd_cl, type = "HC1")
  G <- nlevels(droplevels(d$dd_cl))
  b <- cf[ok]; se <- sqrt(diag(V)[ok])
  dfres <- G - 1
  crit <- if (is_glm) stats::qnorm(1 - alpha / 2) else stats::qt(1 - alpha / 2, dfres)
  stat <- b / se
  p <- if (is_glm) 2 * stats::pnorm(-abs(stat)) else 2 * stats::pt(-abs(stat), dfres)
  out <- data.frame(term = colnames(term_mat)[match(ok, tn)], coef = unname(b), se = unname(se),
                    stat = unname(stat), p_value = unname(p),
                    lo = unname(b - crit * se), hi = unname(b + crit * se), stringsAsFactors = FALSE)
  list(table = out, V = V[ok, ok, drop = FALSE], terms = ok, term_names = colnames(term_mat)[match(ok, tn)],
       fit = fit, mf = mf, G = G, df = if (is_glm) Inf else dfres, n = nrow(mf), rank = fit$rank,
       glm = is_glm, unit_fe = unit_fe, crit = crit, aliased = setdiff(tn, ok))
}

# Joint Wald test of a set of coefficients; F(q, G-1) for linear, chi-square for GLM.
dd_wald_joint <- function(b, V, G, glm = FALSE) {
  q <- length(b)
  if (q < 1) return(list(ok = FALSE, note = "no coefficient to test"))
  if (q > G - 1) return(list(ok = FALSE, q = q, note = sprintf("%d coefficients exceed the %d degrees of freedom the %d clusters allow", q, G - 1, G)))
  W <- tryCatch(as.numeric(t(b) %*% solve(V, b)), error = function(e) NA_real_)
  if (!is.finite(W)) return(list(ok = FALSE, q = q, note = "the covariance matrix of the coefficients is singular"))
  if (glm) list(ok = TRUE, q = q, stat = W, stat_name = "chi-square", df1 = q, df2 = NA_real_,
                p_value = stats::pchisq(W, q, lower.tail = FALSE))
  else list(ok = TRUE, q = q, stat = W / q, stat_name = "F", df1 = q, df2 = G - 1,
            p_value = stats::pf(W / q, q, G - 1, lower.tail = FALSE))
}

# ------------------------------------------------------------ wild bootstrap -

# Wild cluster restricted bootstrap-t for the linear model (Cameron, Gelbach and
# Miller 2008): Rademacher weights, null imposed. The studentising constant is
# the same HC1 cluster adjustment sandwich::vcovCL uses, so the observed
# t statistic reproduces the regression output exactly. All work is done on the
# fixed-effect-partialled-out problem (Frisch-Waugh-Lovell), which is exact for
# a single coefficient.
dd_wcb_linear <- function(d, D, B, seed, rank_full = NULL) {
  mf_unit <- factor(d$dd_unit); mf_tf <- factor(d$dd_tidx)
  Z <- stats::model.matrix(~ mf_unit + mf_tf)
  sw <- sqrt(d$dd_w)
  ys <- sw * d$dd_y; Ds <- sw * D; Zs <- sw * Z
  qz <- qr(Zs)
  Dt <- qr.resid(qz, Ds); ssd <- sum(Dt^2)
  if (!is.finite(ssd) || ssd < 1e-10) return(list(ok = FALSE, note = "the treatment indicator is collinear with the fixed effects"))
  cl <- as.integer(factor(d$dd_cl)); G <- max(cl); n <- length(ys)
  k <- (rank_full %||% (qz$rank + 1L))
  cadj <- G / (G - 1) * (n - 1) / (n - k)
  stat <- function(yv) {
    yt <- qr.resid(qz, yv)
    b <- sum(Dt * yt) / ssd
    u <- yt - Dt * b
    sc <- rowsum(Dt * u, cl)
    v <- cadj * sum(sc^2) / ssd^2
    c(b = b, t = b / sqrt(v))
  }
  obs <- stat(ys)
  e0 <- qr.resid(qz, ys); f0 <- ys - e0
  tb <- dd_with_seed(seed, {
    vapply(seq_len(B), function(i) {
      v <- sample(c(-1, 1), G, replace = TRUE)
      stat(f0 + v[cl] * e0)["t"]
    }, numeric(1))
  })
  list(ok = TRUE, method = "wild cluster restricted bootstrap-t, Rademacher weights", B = B,
       t_obs = unname(obs["t"]), b_obs = unname(obs["b"]), G = G,
       p_value = (1 + sum(abs(tb) >= abs(obs["t"]) - 1e-10)) / (B + 1),
       distinct = if (G <= 20) 2^G else Inf)
}

# Wild cluster score bootstrap (Kline and Santos 2012) for a canonical-link GLM:
# restricted fit without the treatment term, efficient score for that term,
# cluster-level Rademacher sign flips. With Rademacher weights the studentising
# denominator is identical in every draw, so the test is the cluster sign-flip
# randomisation test of the restricted score.
dd_wcb_score <- function(d, D, family, unit_fe, B, seed) {
  mf <- data.frame(dd_y = d$dd_y, dd_w = d$dd_w, dd_loff = d$dd_loff,
                   dd_unit = factor(d$dd_unit), dd_tf = factor(d$dd_tidx), dd_gev = d$dd_ever)
  fml <- stats::as.formula(paste("dd_y ~", if (unit_fe) "dd_unit" else "dd_gev", "+ dd_tf"))
  f0 <- suppressWarnings(stats::glm(fml, data = mf, family = family, weights = dd_w, offset = dd_loff))
  Z <- stats::model.matrix(f0)
  Z <- Z[, !is.na(stats::coef(f0)), drop = FALSE]
  W0 <- f0$weights; sw <- sqrt(W0)
  keep <- is.finite(W0) & W0 > 0
  if (!all(keep)) return(list(ok = FALSE, note = "the restricted model has zero working weights"))
  Dt <- qr.resid(qr(sw * Z), sw * D) / sw
  s <- f0$prior.weights * (f0$y - f0$fitted.values) * Dt
  cl <- as.integer(factor(d$dd_cl)); G <- max(cl)
  sg <- as.numeric(rowsum(s, cl))
  den <- sqrt(sum(sg^2))
  if (!is.finite(den) || den <= 0) return(list(ok = FALSE, note = "the restricted score is degenerate"))
  t_obs <- sum(sg) / den
  tb <- dd_with_seed(seed, vapply(seq_len(B), function(i) sum(sample(c(-1, 1), G, replace = TRUE) * sg) / den, numeric(1)))
  list(ok = TRUE, method = "wild cluster score bootstrap (cluster sign flips of the restricted score), Rademacher weights",
       B = B, t_obs = t_obs, G = G, p_value = (1 + sum(abs(tb) >= abs(t_obs) - 1e-10)) / (B + 1),
       distinct = if (G <= 20) 2^G else Inf)
}

# ------------------------------------------------------------ main estimate --

.dd_row <- function(id, label, estimator, type, scale, role, fit_row, fit, d, extra = list()) {
  est <- if (identical(scale, "ratio")) exp(fit_row$coef) else fit_row$coef
  lo <- if (identical(scale, "ratio")) exp(fit_row$lo) else fit_row$lo
  hi <- if (identical(scale, "ratio")) exp(fit_row$hi) else fit_row$hi
  base <- list(id = id, label = label, estimator = estimator, outcome_type = type, scale = scale, role = role,
               effect_type = switch(scale, ratio = if (identical(type, "binary")) "OR" else "IRR",
                                    difference = if (identical(type, "binary")) "prop_diff" else "beta"),
               coef = fit_row$coef, se = fit_row$se, estimate = est, ci_low = lo, ci_high = hi,
               p_value = fit_row$p_value, stat = fit_row$stat, df = fit$df,
               n_obs = fit$n, n_units = length(unique(d$dd_unit)), n_treated_units = length(unique(d$dd_unit[d$dd_ever == 1])),
               n_clusters = fit$G, n_periods = length(unique(d$dd_tidx)),
               n_events = if (identical(type, "binary")) as.integer(round(sum(d$dd_y))) else NA_integer_,
               se_type = sprintf("cluster-robust (HC1), %d clusters", fit$G), boot = NULL, notes = character(0))
  utils::modifyList(base, extra)
}

#' The primary TWFE difference-in-differences estimate (and the logistic
#' interaction for a binary outcome) on a data frame d with columns dd_*.
#' dvec = the treatment indicator column to use (default d$dd_D).
dd_fit_main <- function(d, type, alpha, dvec = NULL, id_prefix = "twfe", label_prefix = "",
                        wild = FALSE, boot_reps = 999L, seed = 1L, role = "primary") {
  if (is.null(dvec)) dvec <- d$dd_D
  pr <- dd_prune_zero_units(d, type)
  dp <- pr$data
  dv <- if (length(dvec) == nrow(d)) dvec[match(rownames(dp), rownames(d))] else dvec
  tm <- matrix(dv, ncol = 1, dimnames = list(NULL, "Treatment effect"))
  rows <- list()
  if (identical(type, "count")) {
    fit <- dd_fit_fe(dp, tm, alpha, family = .dd_family("count"))
    r <- .dd_row(id_prefix, paste0(label_prefix, "Two-way fixed effects, quasi-Poisson (ratio of rate ratios)"),
                 "twfe", type, "ratio", role, fit$table[1, ], fit, dp,
                 list(model = "quasi-Poisson, log link, unit and period fixed effects"))
    if (pr$dropped > 0) r$notes <- c(r$notes, sprintf("%d unit(s) with an all-zero count were dropped from the Poisson fit", pr$dropped))
    if (wild) r$boot <- dd_wcb_score(dp, dv, .dd_family("count"), TRUE, boot_reps, seed)
    rows[[id_prefix]] <- list(row = r, fit = fit)
  } else {
    fit <- dd_fit_fe(dp, tm, alpha)
    r <- .dd_row(id_prefix, paste0(label_prefix, if (identical(type, "binary")) "Two-way fixed effects, linear probability model (risk difference)"
                                                else "Two-way fixed effects, linear (mean difference)"),
                 "twfe", type, "difference", role, fit$table[1, ], fit, dp,
                 list(model = "OLS, unit and period fixed effects"))
    if (wild) r$boot <- dd_wcb_linear(dp, dv, boot_reps, seed, rank_full = fit$rank)
    rows[[id_prefix]] <- list(row = r, fit = fit)
    if (identical(type, "binary")) {
      fit2 <- dd_fit_fe(dp, tm, alpha, family = .dd_family("binary"), unit_fe = FALSE)
      r2 <- .dd_row(paste0(id_prefix, "_logit"), paste0(label_prefix, "Logistic interaction (ratio of odds ratios), group and period effects"),
                    "twfe_logit", type, "ratio", "secondary", fit2$table[1, ], fit2, dp,
                    list(model = "quasi-binomial (logit) with ever-treated group and period effects; unit fixed effects are not used because of the incidental-parameters problem"))
      if (wild) r2$boot <- dd_wcb_score(dp, dv, .dd_family("binary"), FALSE, boot_reps, seed)
      rows[[paste0(id_prefix, "_logit")]] <- list(row = r2, fit = fit2)
    }
  }
  rows
}

# ------------------------------------------------------------ event study ----

#' TWFE event study: one coefficient per relative period (reference -1), the
#' end points binned. Returns the coefficient table and the lead Wald test.
dd_fit_event <- function(d, type, alpha, max_lead = NULL, max_lag = NULL) {
  pr <- dd_prune_zero_units(d, type); dp <- pr$data
  rel <- dp$dd_rel
  rng <- range(rel, na.rm = TRUE)
  k_lo <- if (is.null(max_lead)) rng[1] else -max_lead
  k_hi <- if (is.null(max_lag)) rng[2] else max_lag
  k_lo <- min(k_lo, -2); k_hi <- max(k_hi, 0)
  relb <- pmin(pmax(rel, k_lo), k_hi)
  ks <- sort(setdiff(unique(relb[!is.na(relb)]), -1))
  # the binned end points exist only if some relative period reaches beyond them
  tm <- sapply(ks, function(k) as.numeric(!is.na(relb) & relb == k))
  tm <- matrix(tm, ncol = length(ks))
  lab <- vapply(ks, function(k) {
    if (k == k_lo && rng[1] < k_lo) sprintf("<= %d", as.integer(k))
    else if (k == k_hi && rng[2] > k_hi) sprintf(">= %d", as.integer(k))
    else sprintf("%d", as.integer(k))
  }, character(1))
  colnames(tm) <- sprintf("k=%d", as.integer(ks))
  fit <- if (identical(type, "count")) dd_fit_fe(dp, tm, alpha, family = .dd_family("count"))
         else dd_fit_fe(dp, tm, alpha)
  tab <- fit$table
  kk <- as.integer(sub("^k=", "", tab$term))
  tab$k <- kk
  tab$label <- lab[match(kk, as.integer(ks))]
  tab$binned <- grepl("^(<=|>=)", tab$label)
  ratio <- identical(type, "count")
  tab$estimate <- if (ratio) exp(tab$coef) else tab$coef
  tab$ci_low <- if (ratio) exp(tab$lo) else tab$lo
  tab$ci_high <- if (ratio) exp(tab$hi) else tab$hi
  # leads (k < 0, excluding the reference) joint test
  lead_idx <- which(tab$k < 0)
  jt <- if (length(lead_idx)) dd_wald_joint(tab$coef[lead_idx], fit$V[lead_idx, lead_idx, drop = FALSE], fit$G, glm = fit$glm)
        else list(ok = FALSE, note = "no pre-treatment coefficient other than the reference is estimable")
  jt$n_leads <- length(lead_idx)
  lag_idx <- which(tab$k >= 0)
  ref <- data.frame(term = "reference", coef = 0, se = NA_real_, stat = NA_real_, p_value = NA_real_, lo = NA_real_, hi = NA_real_,
                    k = -1L, label = "-1", binned = FALSE, estimate = if (ratio) 1 else 0, ci_low = NA_real_, ci_high = NA_real_,
                    stringsAsFactors = FALSE)
  tab <- rbind(tab, ref); tab <- tab[order(tab$k), , drop = FALSE]; rownames(tab) <- NULL
  list(table = tab, lead_test = jt, scale = if (ratio) "ratio" else "difference", fit = fit, n_obs = fit$n,
       n_clusters = fit$G, k_lo = k_lo, k_hi = k_hi, aliased = fit$aliased,
       binned_lo = rng[1] < k_lo, binned_hi = rng[2] > k_hi)
}

# ------------------------------------------------- Callaway and Sant'Anna ----

#' Callaway-Sant'Anna group-time ATTs (no covariates, universal base period,
#' outcome regression = difference in means) aggregated to event time and to
#' a single overall ATT. Analytic influence-function standard errors at the
#' unit level; when clusters are coarser than units, the multiplier bootstrap.
dd_cs_fit <- function(prep, alpha, seed, max_lead = NULL, max_lag = NULL, boot_reps = 999L) {
  dd_require("did", "the Callaway-Sant'Anna estimator for staggered adoption")
  d <- prep$data; f <- prep$facts
  key <- paste(d$dd_unit, d$dd_tidx, sep = "\r")
  if (f$repeated_rows) {
    ag <- rowsum(cbind(wy = d$dd_w * d$dd_y, w = d$dd_w), key)
    first <- match(rownames(ag), key)
    cell <- data.frame(dd_unit = d$dd_unit[first], dd_tidx = d$dd_tidx[first], dd_g = d$dd_g[first],
                       dd_cl = d$dd_cl[first], y = ag[, "wy"] / ag[, "w"], w = ag[, "w"], stringsAsFactors = FALSE)
  } else {
    cell <- data.frame(dd_unit = d$dd_unit, dd_tidx = d$dd_tidx, dd_g = d$dd_g, dd_cl = d$dd_cl, y = d$dd_y, w = d$dd_w,
                       stringsAsFactors = FALSE)
  }
  uw <- tapply(cell$w, cell$dd_unit, mean)
  cell$wu <- unname(uw[cell$dd_unit])
  cell$id <- as.integer(factor(cell$dd_unit)); cell$t <- cell$dd_tidx
  cell$g <- ifelse(is.na(cell$dd_g), 0L, as.integer(cell$dd_g))
  cell$clv <- as.integer(factor(cell$dd_cl))
  coarse <- !isTRUE(f$cluster_is_unit) && nlevels(cell$dd_cl) < length(unique(cell$id))
  cg <- if (isTRUE(f$has_never_treated)) "nevertreated" else "notyettreated"
  args <- list(yname = "y", tname = "t", idname = "id", gname = "g", data = cell, xformla = ~1,
               control_group = cg, base_period = "universal", est_method = "reg", panel = TRUE,
               allow_unbalanced_panel = !isTRUE(f$balanced) || isTRUE(f$repeated_rows),
               bstrap = coarse, cband = FALSE, alp = alpha, print_details = FALSE)
  if (isTRUE(f$weighted)) { args$weightsname <- "wu" }
  if (coarse) { args$clustervars <- "clv"; args$biters <- boot_reps }
  m <- dd_with_seed(seed, tryCatch(suppressMessages(do.call(did::att_gt, args)),
                                   error = function(e) .dd_stop("MS_MODEL_FAILED", sprintf("did::att_gt failed: %s", conditionMessage(e)))))
  agg_args <- list(MP = m, bstrap = coarse, cband = FALSE, na.rm = TRUE, alp = alpha)
  if (coarse) agg_args$biters <- boot_reps
  dyn_args <- agg_args; dyn_args$type <- "dynamic"
  if (!is.null(max_lead)) dyn_args$min_e <- -max_lead
  if (!is.null(max_lag)) dyn_args$max_e <- max_lag
  dyn <- dd_with_seed(seed, tryCatch(suppressMessages(do.call(did::aggte, dyn_args)),
                                     error = function(e) .dd_stop("MS_MODEL_FAILED", sprintf("did::aggte(type = 'dynamic') failed: %s", conditionMessage(e)))))
  sim_args <- agg_args; sim_args$type <- "simple"
  sim <- dd_with_seed(seed, tryCatch(suppressMessages(do.call(did::aggte, sim_args)),
                                     error = function(e) NULL))
  z <- stats::qnorm(1 - alpha / 2)
  et <- data.frame(k = as.integer(dyn$egt), coef = dyn$att.egt, se = dyn$se.egt, stringsAsFactors = FALSE)
  et$estimate <- et$coef
  et$ci_low <- et$coef - z * et$se; et$ci_high <- et$coef + z * et$se
  et$stat <- et$coef / et$se
  et$p_value <- 2 * stats::pnorm(-abs(et$stat))
  et$label <- sprintf("%d", et$k); et$binned <- FALSE
  et$p_value[et$k == -1L] <- NA_real_
  et <- et[order(et$k), , drop = FALSE]; rownames(et) <- NULL
  # joint Wald test of the leads (k <= -2) from the influence functions
  lead_test <- list(ok = FALSE, note = if (coarse) "not available when clusters are coarser than units (bootstrap standard errors)" else "influence functions unavailable")
  if (!coarse) {
    IF <- tryCatch(dyn$inf.function$dynamic.inf.func.e, error = function(e) NULL)
    ks <- as.integer(dyn$egt)
    li <- which(ks <= -2 & is.finite(dyn$se.egt) & dyn$se.egt > 0)
    if (!is.null(IF) && length(li)) {
      n <- nrow(IF)
      Vl <- crossprod(IF[, li, drop = FALSE]) / n^2
      lead_test <- dd_wald_joint(dyn$att.egt[li], Vl, G = Inf, glm = TRUE)
      lead_test$n_leads <- length(li)
    } else if (!length(li)) lead_test$note <- "no pre-treatment event time other than the reference is estimable"
  }
  ov <- function(a, id, lab) {
    est <- a$overall.att; se <- a$overall.se
    st <- est / se
    list(id = id, label = lab, estimator = "callaway_santanna", outcome_type = prep$facts$outcome_type, scale = "difference",
         effect_type = if (identical(prep$facts$outcome_type, "binary")) "prop_diff" else "beta",
         coef = est, se = se, estimate = est, ci_low = est - z * se, ci_high = est + z * se,
         p_value = 2 * stats::pnorm(-abs(st)), stat = st, df = Inf, n_obs = nrow(cell),
         n_units = length(unique(cell$id)), n_treated_units = length(unique(cell$id[cell$g > 0])),
         n_clusters = length(unique(cell$clv)), n_periods = length(unique(cell$t)),
         n_events = if (identical(prep$facts$outcome_type, "binary")) as.integer(round(sum(d$dd_y))) else NA_integer_,
         se_type = if (coarse) sprintf("multiplier bootstrap, clustered (%d clusters)", length(unique(cell$clv)))
                   else "analytic influence-function, unit level",
         boot = NULL, notes = character(0), model = "att_gt, universal base period, outcome regression, no covariates")
  }
  rows <- list(cs_dynamic = ov(dyn, "cs_dynamic", "Callaway-Sant'Anna, average over post-treatment event times (dynamic aggregation)"))
  rows$cs_dynamic$role <- "primary"
  if (!is.null(sim)) { rows$cs_simple <- ov(sim, "cs_simple", "Callaway-Sant'Anna, simple overall ATT (weighted by group size)"); rows$cs_simple$role <- "secondary" }
  list(rows = rows, event = et, lead_test = lead_test, control_group = cg, version = as.character(utils::packageVersion("did")),
       n_cells = nrow(cell), coarse = coarse, wpval = tryCatch(m$Wpval, error = function(e) NA_real_),
       uses_cell_means = isTRUE(f$repeated_rows))
}

# ------------------------------------------------------------- placebo -------

#' In-time placebo: restrict to the periods before ANY unit is treated and
#' assign a fake treatment at placebo-time to the ever-treated units.
dd_placebo_time <- function(prep, type, alpha, placebo_time, wild, boot_reps, seed) {
  d <- prep$data; f <- prep$facts
  p_idx <- match(placebo_time, f$periods)
  if (is.na(p_idx)) .dd_stop("MS_INVALID_PARAMETER", sprintf("--placebo-time %s is not one of the observed periods.", format(placebo_time)))
  if (f$n_pre_min < 2) .dd_stop("MS_INVALID_PARAMETER", "a placebo treatment time needs at least 2 periods before the first treatment.")
  if (p_idx < 2 || p_idx > f$n_pre_min) {
    .dd_stop("MS_INVALID_PARAMETER", sprintf(
      "--placebo-time must fall in the pre-treatment window with at least one earlier period (periods %s to %s); the first treatment is at %s.",
      format(f$periods[2]), format(f$periods[f$n_pre_min]), format(f$first_adoption_time)))
  }
  dsub <- d[d$dd_tidx < f$first_adoption_idx, , drop = FALSE]
  dv <- as.integer(dsub$dd_ever == 1 & dsub$dd_tidx >= p_idx)
  rows <- dd_fit_main(dsub, type, alpha, dvec = dv, id_prefix = "placebo_time",
                      label_prefix = sprintf("Placebo treatment at %s: ", format(placebo_time)),
                      wild = wild, boot_reps = boot_reps, seed = seed, role = "placebo")
  r <- rows[[1]]$row
  r$id <- "placebo_time"
  r$label <- sprintf("Placebo treatment time %s (pre-treatment data only)", format(placebo_time))
  r$n_periods <- length(unique(dsub$dd_tidx))
  list(row = r, n_pre_periods = length(unique(dsub$dd_tidx)))
}

dd_placebo_outcome <- function(prep, type, alpha, wild, boot_reps, seed, label) {
  d <- prep$data
  d$dd_y <- d$dd_yplacebo
  d <- d[!is.na(d$dd_y), , drop = FALSE]
  ptype <- type
  if (identical(type, "binary") && !all(d$dd_y %in% c(0, 1))) ptype <- "continuous"
  if (identical(type, "count") && (any(d$dd_y < 0) || any(abs(d$dd_y - round(d$dd_y)) > 1e-8))) {
    .dd_stop("MS_INVALID_PARAMETER", "--outcome-type count needs a non-negative integer placebo outcome as well.")
  }
  rows <- dd_fit_main(d, ptype, alpha, id_prefix = "placebo_outcome", label_prefix = "",
                      wild = wild, boot_reps = boot_reps, seed = seed, role = "placebo")
  r <- rows[[1]]$row
  r$id <- "placebo_outcome"
  r$label <- sprintf("Placebo outcome (%s), same specification", label)
  r
}

# ------------------------------------------------------------- group means ---

dd_group_means <- function(prep) {
  d <- prep$data; f <- prep$facts
  grp_cohort <- d$dd_g
  use_cohorts <- f$staggered && length(f$cohorts) <= 6
  d$grp <- if (!f$staggered) ifelse(d$dd_ever == 1, "Treated", "Comparison")
           else if (use_cohorts) ifelse(is.na(grp_cohort), "Never treated", sprintf("Treated from %s", format(f$periods[grp_cohort])))
           else ifelse(d$dd_ever == 1, "Ever treated", "Never treated")
  is_count_rate <- identical(f$outcome_type, "count") && f$has_offset
  key <- paste(d$grp, d$dd_tidx, sep = "\r")
  grp <- d$grp[!duplicated(key)]; tid <- d$dd_tidx[!duplicated(key)]
  out <- do.call(rbind, lapply(split(seq_len(nrow(d)), key), function(ix) {
    w <- d$dd_w[ix]; y <- d$dd_y[ix]
    m <- if (is_count_rate) sum(w * y) / sum(w * d$dd_off[ix]) else sum(w * y) / sum(w)
    data.frame(group = d$grp[ix[1]], period_index = d$dd_tidx[ix[1]], time = d$dd_time[ix[1]],
               n_units = length(unique(d$dd_unit[ix])), n_obs = length(ix), mean = m,
               stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out <- out[order(out$group, out$period_index), , drop = FALSE]
  attr(out, "measure") <- if (is_count_rate) "rate (events per unit of exposure)" else if (identical(f$outcome_type, "binary")) "proportion" else "mean"
  out
}

# --------------------------------------------------------------- estimate ----

#' Run every estimator the options ask for. Returns the results object that the
#' QC, report and runner layers consume. Nothing is written to disk here.
dd_estimate <- function(prep, cfg) {
  f <- prep$facts; d <- prep$data; type <- f$outcome_type
  alpha <- cfg$alpha; seed <- cfg$seed
  G <- f$n_clusters
  wild <- switch(cfg$wild, on = TRUE, off = FALSE, auto = G < 20)
  res <- list(facts = f, outcome_type = type, alpha = alpha, seed = seed, wild = wild, boot_reps = cfg$boot_reps)
  use_cs <- isTRUE(cfg$use_cs)
  res$use_cs <- use_cs
  twfe <- dd_fit_main(d, type, alpha, id_prefix = "twfe", wild = wild, boot_reps = cfg$boot_reps, seed = seed,
                      role = if (use_cs) "comparison" else "primary")
  if (use_cs) {
    for (nm in names(twfe)) {
      twfe[[nm]]$row$notes <- c(twfe[[nm]]$row$notes,
                                "comparison only: under staggered adoption and heterogeneous effects the two-way fixed-effects estimate is a weighted average with possibly negative weights (Goodman-Bacon 2021)")
    }
  }
  res$twfe <- twfe
  res$main_rows <- lapply(twfe, `[[`, "row")
  res$cs <- NULL
  if (use_cs) {
    res$cs <- dd_cs_fit(prep, alpha, seed, cfg$max_lead, cfg$max_lag, cfg$boot_reps)
    res$main_rows <- c(res$cs$rows, res$main_rows)
  }
  # event study
  res$event <- NULL
  if (isTRUE(cfg$event_study)) {
    ev <- dd_fit_event(d, type, alpha, cfg$max_lead, cfg$max_lag)
    res$event <- list(twfe = ev, cs = res$cs)
    # the pre-trend evidence follows the primary estimator
    if (use_cs) {
      res$pretrend <- c(list(estimator = "Callaway-Sant'Anna"), res$cs$lead_test)
      res$pretrend_twfe <- c(list(estimator = "two-way fixed effects"), ev$lead_test)
    } else {
      res$pretrend <- c(list(estimator = "two-way fixed effects"), ev$lead_test)
    }
  }
  # placebo
  res$placebo <- list()
  if (!is.null(cfg$placebo_time)) {
    res$placebo$time <- dd_placebo_time(prep, type, alpha, cfg$placebo_time, wild, cfg$boot_reps, seed)$row
  }
  if (!is.null(cfg$placebo_outcome)) {
    res$placebo$outcome <- dd_placebo_outcome(prep, type, alpha, wild, cfg$boot_reps, seed, cfg$placebo_outcome_label %||% cfg$placebo_outcome)
  }
  res$group_means <- dd_group_means(prep)
  res
}

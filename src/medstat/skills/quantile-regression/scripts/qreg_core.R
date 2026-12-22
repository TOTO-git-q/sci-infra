#!/usr/bin/env Rscript
# qreg_core.R -- estimation kernel for the quantile-regression module:
# conditional quantile regression (quantreg::rq) at one or several quantile
# levels (tau), bootstrap / cluster-bootstrap / nid / rank inference, the
# weighted (survey) estimator with PSU-cluster bootstrap, the OLS mean
# reference fit, the test of equality of a coefficient across tau and the
# predicted-quantile machinery.
#
# This file holds estimation only. Rules live in qreg_qc.R, tables, figures
# and drafted prose in qreg_report.R, the command line in run_qreg.R.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# Conventions used throughout
#   * Every predictor is copied into an internal column named qr_v01, qr_v02,
#     ... (exposure first), the outcome into qr_y, the sampling weight into
#     qr_w and the bootstrap cluster id into qr_cl. Formulas and coefficient
#     names therefore never depend on what the user called a column, and a
#     coefficient name splits back into (variable, level) by a fixed-width
#     prefix.
#   * A coefficient is a difference in the tau-th CONDITIONAL quantile of the
#     outcome, in the outcome's own units, per 1-unit increase of a continuous
#     predictor or versus the reference level of a categorical one.

# ------------------------------------------------------------------ errors ---

.qr_stop <- function(code, msg) {
  stop(structure(class = c("qreg_error", "error", "condition"),
                 list(message = sprintf("%s: %s", code, msg), call = NULL,
                      qreg_code = code)))
}

.qr_num <- function(x) suppressWarnings(as.numeric(x))

`%||%` <- function(a, b) {
  if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
}

# A package can be declared missing through MEDSTAT_QREG_SIMULATE_MISSING (a
# comma-separated list). The smoke test uses this to exercise the typed
# dependency paths on a platform where the package is in fact installed.
qr_pkg_ok <- function(pkg) {
  sim <- trimws(unlist(strsplit(Sys.getenv("MEDSTAT_QREG_SIMULATE_MISSING", ""), ",", fixed = TRUE)))
  if (pkg %in% sim) return(FALSE)
  requireNamespace(pkg, quietly = TRUE)
}

qr_require <- function(pkgs, why = NULL) {
  miss <- pkgs[!vapply(pkgs, qr_pkg_ok, logical(1))]
  if (length(miss)) {
    .qr_stop("MS_MISSING_PACKAGE", sprintf(
      "the %s package%s required%s is not installed. Install with install.packages(%s).",
      paste(sprintf("'%s'", miss), collapse = ", "), if (length(miss) > 1) "s" else "",
      if (is.null(why)) "" else paste0(" for ", why),
      paste(sprintf("'%s'", miss), collapse = ", ")))
  }
  invisible(TRUE)
}

# --------------------------------------------------------------- arguments ---

qr_parse_args <- function(argv) {
  out <- list(); seen <- character(0); i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) {
      .qr_stop("MS_INVALID_PARAMETER",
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
      .qr_stop("MS_INVALID_PARAMETER", sprintf("--%s was given more than once.", key))
    }
    seen <- c(seen, key); out[[key]] <- val
  }
  out
}

qr_csv_list <- function(x) {
  if (is.null(x) || !nzchar(x)) return(character(0))
  v <- trimws(unlist(strsplit(x, ",", fixed = TRUE)))
  v[nzchar(v)]
}

# "a=x;b=y" -> c(a = "x", b = "y"); empty input gives an empty named vector.
qr_parse_kv <- function(x, what = "value") {
  if (is.null(x) || !nzchar(trimws(x))) return(stats::setNames(character(0), character(0)))
  v <- trimws(unlist(strsplit(x, ";", fixed = TRUE)))
  v <- v[nzchar(v)]
  parts <- regmatches(v, regexpr("=", v, fixed = TRUE), invert = TRUE)
  if (any(vapply(parts, length, integer(1)) != 2)) {
    .qr_stop("MS_INVALID_PARAMETER",
             sprintf("expected %s as 'name=value;name2=value2'; got '%s'.", what, x))
  }
  stats::setNames(trimws(vapply(parts, `[`, character(1), 2)),
                  trimws(vapply(parts, `[`, character(1), 1)))
}

# Labels are optional (a missing one is reported by QR-06 and falls back to a
# tidied column name, never to a raw identifier with underscores).
qr_read_labels <- function(x) {
  if (is.null(x) || !nzchar(x)) return(stats::setNames(character(0), character(0)))
  if (file.exists(x)) {
    d <- utils::read.csv(x, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
    nm <- tolower(names(d))
    vi <- which(nm %in% c("variable", "var", "name"))
    li <- which(nm %in% c("label", "labels"))
    if (!length(vi) || !length(li)) {
      .qr_stop("MS_INVALID_PARAMETER", "--labels file needs 'variable' and 'label' columns.")
    }
    return(stats::setNames(as.character(d[[li[1]]]), as.character(d[[vi[1]]])))
  }
  qr_parse_kv(x, "labels")
}

qr_label <- function(labels, key) {
  if (!is.null(labels) && key %in% names(labels)) return(unname(labels[[key]]))
  k <- gsub("[_.]+", " ", key)
  paste0(toupper(substring(k, 1, 1)), substring(k, 2))
}

qr_read_data <- function(path) {
  if (!file.exists(path)) .qr_stop("MS_FILE_NOT_FOUND", path)
  d <- if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    readRDS(path)
  } else {
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                    na.strings = c("NA", ""), fileEncoding = "UTF-8")
  }
  if (!is.data.frame(d) || !nrow(d)) .qr_stop("MS_EMPTY_DATA", sprintf("%s has no rows.", path))
  as.data.frame(d, stringsAsFactors = FALSE)
}

qr_hash <- function(x) {
  s <- paste(utils::capture.output(utils::str(x, max.level = 3, list.len = 200)), collapse = "|")
  b <- as.integer(charToRaw(s))
  sprintf("%08x", sum(b * ((seq_along(b) %% 251L) + 1L)) %% 4294967296)
}

qr_ci_pct <- function(alpha) {
  v <- 100 * (1 - alpha)
  if (abs(v - round(v)) < 1e-8) sprintf("%d", as.integer(round(v))) else sprintf("%g", v)
}

# ---------------------------------------------------------------- tau helpers ---

# "0.1,0.5" -> sorted unique numeric vector in (0, 1); anything else is refused.
qr_parse_taus <- function(x, what = "--tau") {
  v <- qr_csv_list(x)
  num <- .qr_num(v)
  if (!length(num) || any(!is.finite(num)) || any(num <= 0 | num >= 1)) {
    .qr_stop("MS_INVALID_PARAMETER", sprintf(
      "%s must be one or more numbers strictly between 0 and 1 (for example 0.5 or 0.1,0.25,0.5,0.75,0.9); got '%s'.",
      what, x))
  }
  num <- sort(unique(round(num, 6)))
  if (length(num) > 19) .qr_stop("MS_INVALID_PARAMETER", sprintf("%s lists more than 19 quantile levels.", what))
  num
}

# "tau=0.5" -- the key written to the effect table's level column.
qr_tau_key <- function(tau) sprintf("tau=%s", format(tau, scientific = FALSE, digits = 10, trim = TRUE))

qr_tau_name <- function(tau) {
  p <- round(100 * tau, 4)
  if (abs(tau - 0.5) < 1e-12) return("median")
  suf <- if (abs(p - round(p)) < 1e-8) {
    n <- as.integer(round(p))
    if (n %% 100 %in% 11:13) "th" else switch(as.character(n %% 10), "1" = "st", "2" = "nd", "3" = "rd", "th")
  } else "th"
  sprintf("%s%s percentile", format(p, scientific = FALSE, trim = TRUE), suf)
}

# ---------------------------------------------------------- data preparation ---

.qr_sort_values <- function(v) {
  v <- unique(v[!is.na(v)])
  num <- suppressWarnings(as.numeric(v))
  if (length(v) && all(is.finite(num))) v[order(num)] else sort(v)
}

#' Build the analysis frame.
#'
#' spec fields used: outcome, exposure, covars (union of every tier),
#' categorical, predictor_ref, weights, svy_strata, svy_psu, cluster, nest.
#' Returns the FULL data with derived columns (qr_y, qr_v01, ..., qr_w, qr_cl)
#' added, so a survey design can be built once on all rows; the complete-case
#' flag is returned separately and never used to drop rows.
qr_prepare <- function(dat, spec) {
  vars <- unique(c(spec$exposure, spec$covars))
  need <- unique(c(spec$outcome, vars, spec$weights, spec$svy_strata, spec$svy_psu, spec$cluster))
  miss <- setdiff(need, names(dat))
  if (length(miss)) {
    .qr_stop("MS_MISSING_COLUMNS", sprintf("column(s) not found in the data: %s.", paste(miss, collapse = ", ")))
  }
  if (spec$outcome %in% vars) {
    .qr_stop("MS_INVALID_PARAMETER", "the outcome cannot also be listed as the exposure or a covariate.")
  }
  if (length(vars) > 99) .qr_stop("MS_INVALID_PARAMETER", "at most 99 predictors are supported.")
  n_input <- nrow(dat)

  # ---- outcome ----------------------------------------------------------
  y <- dat[[spec$outcome]]
  if (is.factor(y) || is.logical(y)) {
    .qr_stop("MS_INVALID_PARAMETER", sprintf(
      "the outcome '%s' is a %s column; quantile regression needs a numeric outcome.", spec$outcome,
      if (is.logical(y)) "logical" else "factor"))
  }
  if (!is.numeric(y)) {
    yy <- .qr_num(trimws(as.character(y)))
    bad <- is.na(yy) & !is.na(y) & nzchar(trimws(as.character(y)))
    if (any(bad)) {
      .qr_stop("MS_INVALID_PARAMETER", sprintf(
        "the outcome '%s' holds non-numeric values (for example '%s'); quantile regression needs a numeric outcome.",
        spec$outcome, as.character(y)[which(bad)[1]]))
    }
    y <- yy
  }
  y <- as.numeric(y)
  y[!is.finite(y)] <- NA_real_
  dat$qr_y <- y

  # ---- weights and cluster -------------------------------------------------
  if (!is.null(spec$weights)) {
    w <- .qr_num(dat[[spec$weights]])
    if (any(!is.na(dat[[spec$weights]]) & is.na(w))) {
      .qr_stop("MS_INVALID_PARAMETER", sprintf("the weight column '%s' must be numeric.", spec$weights))
    }
    if (any(w < 0, na.rm = TRUE) || any(!is.finite(w) & !is.na(w))) {
      .qr_stop("MS_INVALID_PARAMETER", sprintf("the weight column '%s' holds negative or non-finite values.", spec$weights))
    }
    dat$qr_w <- w
  }
  if (!is.null(spec$svy_psu)) {
    pc <- as.character(dat[[spec$svy_psu]])
    sc <- if (!is.null(spec$svy_strata)) as.character(dat[[spec$svy_strata]]) else NULL
    # a PSU label reused across strata is a different PSU when nest = TRUE
    dat$qr_cl <- if (!is.null(sc) && isTRUE(spec$nest)) paste(sc, pc, sep = "::") else pc
  } else if (!is.null(spec$cluster)) {
    cl <- as.character(dat[[spec$cluster]])
    cl[!nzchar(trimws(cl))] <- NA_character_
    if (anyNA(cl)) {
      .qr_stop("MS_INVALID_PARAMETER", sprintf(
        "the cluster column '%s' has missing values; every row needs a cluster id.", spec$cluster))
    }
    dat$qr_cl <- cl
  }

  # ---- predictors ------------------------------------------------------
  varmap <- NULL
  for (i in seq_along(vars)) {
    v <- vars[i]; id <- sprintf("qr_v%02d", i)
    x <- dat[[v]]
    force_cat <- v %in% spec$categorical
    ty <- if (force_cat) "categorical" else {
      tryCatch(classify_variable(x, var_name = v)$type,
               error = function(e) .qr_stop("MS_INVALID_PARAMETER", sprintf(
                 "predictor '%s' is not numeric, logical, character or factor.", v)))
    }
    if (identical(ty, "constant")) {
      .qr_stop("MS_INVALID_PARAMETER", sprintf("predictor '%s' has a single distinct value.", v))
    }
    if (ty %in% c("continuous", "ordinal") && !is.numeric(x)) ty <- "categorical"
    if (identical(ty, "continuous")) {
      xv <- as.numeric(x); xv[!is.finite(xv)] <- NA_real_
      dat[[id]] <- xv
      varmap <- rbind(varmap, data.frame(var = v, id = id, type = "continuous", ref = NA_character_,
                                         levels = NA_character_, stringsAsFactors = FALSE))
    } else {
      xc <- as.character(x)
      xc[!nzchar(trimws(xc))] <- NA_character_
      lvx <- if (is.factor(x)) levels(x)[levels(x) %in% xc] else .qr_sort_values(xc)
      ref <- spec$predictor_ref[v]
      if (!is.na(ref) && length(ref)) {
        if (!ref %in% lvx) {
          .qr_stop("MS_INVALID_PARAMETER", sprintf(
            "--predictor-ref gives '%s' for '%s', which is not one of its levels (%s).",
            ref, v, paste(lvx, collapse = ", ")))
        }
      } else {
        ref <- lvx[1]
      }
      lvx <- c(ref, setdiff(lvx, ref))
      dat[[id]] <- factor(xc, levels = lvx)
      varmap <- rbind(varmap, data.frame(var = v, id = id, type = "factor", ref = ref,
                                         levels = paste(lvx, collapse = "\r"), stringsAsFactors = FALSE))
    }
  }
  varmap$role <- ifelse(varmap$var == spec$exposure, "exposure", "covariate")

  all_ids <- c("qr_y", varmap$id)
  cc <- stats::complete.cases(dat[, all_ids, drop = FALSE])
  n_zero_w <- 0L
  if (!is.null(spec$weights)) {
    zw <- !is.na(dat$qr_w) & dat$qr_w == 0
    n_zero_w <- sum(zw & cc)
    cc <- cc & !is.na(dat$qr_w) & dat$qr_w > 0
  }
  list(data = dat, cc = cc, varmap = varmap, n_input = n_input, n_complete = sum(cc),
       n_outcome_missing = sum(is.na(y)), n_zero_weight = n_zero_w)
}

# fixed-width prefix lookup: coefficient name -> (variable, level)
qr_split_coef <- function(cn, varmap) {
  out <- data.frame(var = NA_character_, id = NA_character_, level = NA_character_, stringsAsFactors = FALSE)
  out <- out[rep(1, length(cn)), , drop = FALSE]
  for (i in seq_along(cn)) {
    pre <- substr(cn[i], 1, 6)
    k <- match(pre, varmap$id)
    if (is.na(k)) next
    out$var[i] <- varmap$var[k]; out$id[i] <- varmap$id[k]
    out$level[i] <- if (identical(varmap$type[k], "continuous")) NA_character_ else substring(cn[i], 7)
  }
  out
}

qr_formula <- function(ids) {
  if (!length(ids)) stats::as.formula("qr_y ~ 1") else stats::reformulate(ids, response = "qr_y")
}

# ------------------------------------------------------------- the rq fits ---

# Fit one quantile regression. Warnings (non-unique solution and so on) are
# captured and returned, never printed, so QR-10 can report them.
qr_fit_rq <- function(formula, data, tau, weighted = FALSE) {
  qr_require("quantreg", "quantile regression")
  caught <- character(0)
  method <- if (nrow(data) > 5000) "fn" else "br"
  fit <- withCallingHandlers(
    if (weighted) quantreg::rq(formula = formula, tau = tau, data = data, weights = qr_w, method = method)
    else quantreg::rq(formula = formula, tau = tau, data = data, method = method),
    warning = function(w) { caught <<- c(caught, conditionMessage(w)); invokeRestart("muffleWarning") })
  b <- stats::coef(fit)
  mm <- stats::model.matrix(formula, data)
  if (any(!is.finite(b)) || qr(mm)$rank < ncol(mm)) {
    .qr_stop("MS_MODEL_FAILED", paste0(
      "the design matrix is rank deficient or the fit returned non-finite coefficients; ",
      "remove the aliased covariate or a duplicated indicator."))
  }
  list(fit = fit, beta = b, tau = tau, method = method, notes = unique(caught), n = nrow(data),
       p = length(b))
}

# Inference for one rq fit. se = "boot" (xy-pairs, or the Hagemann cluster
# bootstrap when `cluster` is given), "nid" (Hendricks-Koenker sandwich with
# the Hall-Sheather bandwidth) or "rank" (rank inversion, heteroskedasticity
# robust). Returns one row per coefficient, the covariance matrix and, for
# the bootstrap, the R x p matrix of replicates. The seed is set immediately
# before each bootstrap call, so every tau (and tier) sees the SAME resampling
# draws: that is what makes the test of equality across tau valid (common
# random numbers) and the whole run reproducible.
qr_inference <- function(rec, se = c("boot", "nid", "rank"), n_boot = 500L, cluster = NULL,
                         alpha = 0.05, seed = 1L, keep_boot = FALSE) {
  se <- match.arg(se)
  fit <- rec$fit; p <- rec$p; n <- rec$n
  caught <- character(0)
  hold <- function(expr) withCallingHandlers(expr, warning = function(w) {
    caught <<- c(caught, conditionMessage(w)); invokeRestart("muffleWarning") })
  B <- NULL; df <- Inf
  if (identical(se, "boot")) {
    set.seed(as.integer(seed))
    s <- if (!is.null(cluster)) hold(summary(fit, se = "boot", R = as.integer(n_boot), cluster = cluster, covariance = TRUE))
         else hold(summary(fit, se = "boot", R = as.integer(n_boot), bsmethod = "xy", covariance = TRUE))
    V <- s$cov; B <- s$B
    serr <- sqrt(diag(V))
    est <- unname(rec$beta)
    crit <- stats::qnorm(1 - alpha / 2)
    lo <- est - crit * serr; hi <- est + crit * serr
    stat <- est / serr; pv <- 2 * stats::pnorm(-abs(stat))
  } else if (identical(se, "nid")) {
    s <- hold(summary(fit, se = "nid", covariance = TRUE))
    V <- s$cov; serr <- sqrt(diag(V)); est <- unname(rec$beta); df <- n - p
    crit <- stats::qt(1 - alpha / 2, df)
    lo <- est - crit * serr; hi <- est + crit * serr
    stat <- est / serr; pv <- 2 * stats::pt(-abs(stat), df)
  } else {
    s <- hold(summary(fit, se = "rank", iid = FALSE, alpha = alpha))
    cf <- s$coefficients
    est <- unname(rec$beta)
    lo <- as.numeric(cf[, 2]); hi <- as.numeric(cf[, 3])
    z <- stats::qnorm(1 - alpha / 2)
    serr <- (hi - lo) / (2 * z)             # the SE implied by the interval half-width
    stat <- est / serr; pv <- 2 * stats::pnorm(-abs(stat))
    sn <- hold(summary(fit, se = "nid", covariance = TRUE))
    V <- sn$cov                             # used only for predicted-quantile intervals
  }
  dimnames(V) <- list(names(rec$beta), names(rec$beta))
  tab <- data.frame(coef = names(rec$beta), est = est, se = serr, ci_low = lo, ci_high = hi,
                    stat = stat, p_value = pv, stringsAsFactors = FALSE)
  list(table = tab, V = V, B = if (isTRUE(keep_boot)) B else NULL, df = df, se_method = se,
       notes = unique(caught))
}

# --------------------------------------------------------- OLS mean reference ---

# OLS (or weighted least squares) fit for the mean reference line, with
# heteroskedasticity-robust (HC1) SEs, cluster-robust (CR1) SEs when a cluster
# id is supplied, and the design-based fit of survey::svyglm for a survey run.
qr_fit_ols <- function(formula, data, weighted = FALSE, cluster = NULL, design = NULL, alpha = 0.05) {
  if (!is.null(design)) {
    qr_require("survey", "the design-based OLS mean reference")
    old <- getOption("survey.lonely.psu")
    options(survey.lonely.psu = attr(design, "ms_lonely_psu_default") %||% "adjust")
    on.exit(options(survey.lonely.psu = old), add = TRUE)
    g <- survey::svyglm(formula, design = design)
    cf <- stats::coef(g); V <- as.matrix(stats::vcov(g)); df <- stats::df.residual(g)
    method <- "survey::svyglm (design-based)"
  } else {
    X <- stats::model.matrix(formula, data); y <- data$qr_y; n <- nrow(X); p <- ncol(X)
    w <- if (weighted) data$qr_w else rep(1, n)
    XtWX <- crossprod(X, X * w)
    bread <- solve(XtWX)
    cf <- as.numeric(bread %*% crossprod(X, w * y)); names(cf) <- colnames(X)
    e <- as.numeric(y - X %*% cf)
    sc <- X * (w * e)                              # score contributions
    if (!is.null(cluster)) {
      G <- length(unique(cluster))
      sg <- rowsum(sc, group = cluster, reorder = FALSE)
      meat <- crossprod(sg)
      V <- bread %*% meat %*% bread * (G / (G - 1)) * ((n - 1) / (n - p))
      df <- G - 1
      method <- "ordinary least squares, cluster-robust (CR1) standard errors"
    } else {
      meat <- crossprod(sc)
      V <- bread %*% meat %*% bread * (n / (n - p))
      df <- n - p
      method <- if (weighted) "weighted least squares, robust (HC1) standard errors"
                else "ordinary least squares, robust (HC1) standard errors"
    }
  }
  serr <- sqrt(diag(V))
  crit <- stats::qt(1 - alpha / 2, df)
  stat <- cf / serr
  tab <- data.frame(coef = names(cf), est = unname(cf), se = unname(serr), ci_low = unname(cf - crit * serr),
                    ci_high = unname(cf + crit * serr), stat = unname(stat),
                    p_value = unname(2 * stats::pt(-abs(stat), df)), stringsAsFactors = FALSE)
  list(table = tab, V = V, df = df, method = method)
}

# tidy a coefficient table: drop the intercept, attach (var, level), add tier/tau
qr_tidy <- function(tab, varmap, tier, tau = NA_real_, stat_name = "quantile") {
  tab <- tab[tab$coef != "(Intercept)", , drop = FALSE]
  sp <- qr_split_coef(tab$coef, varmap)
  data.frame(tier = tier, tau = tau, stat = stat_name, coef = tab$coef, var = sp$var, id = sp$id,
             level = sp$level, est = tab$est, se = tab$se, ci_low = tab$ci_low, ci_high = tab$ci_high,
             p_value = tab$p_value, stringsAsFactors = FALSE)
}

# --------------------------------------------- equality of coefficients over tau ---

# Wald test, from the bootstrap covariance, that every coefficient in `cols`
# is the same at every tau in `taus`. `Blist` holds the R x p replicate matrix
# of each tau, drawn with the SAME seed (common random numbers), and `betas`
# the matching point estimates. Contrasts are adjacent differences, so
# df = length(cols) * (T - 1). Returns list(ok, chi2, df, p_value, note).
qr_equality_wald <- function(betas, Blist, cols) {
  T <- length(betas)
  if (T < 2) return(list(ok = FALSE, chi2 = NA_real_, df = NA_integer_, p_value = NA_real_,
                         note = "only one tau"))
  th <- unlist(lapply(betas, function(b) b[cols]))
  Bs <- do.call(cbind, lapply(Blist, function(B) B[, cols, drop = FALSE]))
  k <- length(cols)
  C <- matrix(0, k * (T - 1), k * T)
  for (j in seq_len(T - 1)) {
    for (m in seq_len(k)) {
      C[(j - 1) * k + m, (j - 1) * k + m] <- -1
      C[(j - 1) * k + m, j * k + m] <- 1
    }
  }
  S <- stats::cov(Bs)
  d <- as.numeric(C %*% th)
  M <- C %*% S %*% t(C)
  dfree <- nrow(C)
  if (nrow(Bs) <= dfree + 1) {
    return(list(ok = FALSE, chi2 = NA_real_, df = dfree, p_value = NA_real_,
                note = "too few bootstrap replicates for this many contrasts"))
  }
  inv <- tryCatch(solve(M), error = function(e) NULL)
  if (is.null(inv)) {
    return(list(ok = FALSE, chi2 = NA_real_, df = dfree, p_value = NA_real_,
                note = "the bootstrap covariance of the contrasts is singular"))
  }
  chi2 <- as.numeric(t(d) %*% inv %*% d)
  list(ok = TRUE, chi2 = chi2, df = dfree, p_value = stats::pchisq(chi2, dfree, lower.tail = FALSE), note = NA_character_)
}

# Koenker-Bassett (1982) test of equal slopes across tau through
# quantreg::anova.rq. Valid only without weights or clustering (anova.rq
# ignores both), so the caller restricts it to the plain route. Returns the
# per-coefficient rows (joint = FALSE) and the all-slopes row (joint = TRUE).
qr_equality_anova <- function(formula, data, taus) {
  qr_require("quantreg", "the Koenker-Bassett equality test")
  caught <- character(0)
  res <- tryCatch(withCallingHandlers({
    f <- quantreg::rq(formula = formula, tau = taus, data = data, method = if (nrow(data) > 5000) "fn" else "br")
    a1 <- stats::anova(f, joint = FALSE, iid = FALSE)
    a2 <- stats::anova(f, joint = TRUE, iid = FALSE)
    t1 <- as.data.frame(a1$table); t2 <- as.data.frame(a2$table)
    cn <- setdiff(rownames(stats::coef(f)), "(Intercept)")
    if (length(cn) != nrow(t1)) stop("anova.rq returned an unexpected number of rows")
    list(ok = TRUE, per = data.frame(coef = cn, df = t1$ndf, f_value = t1$Tn, p_value = t1$pvalue,
                                     stringsAsFactors = FALSE),
         joint = data.frame(df = t2$ndf[1], f_value = t2$Tn[1], p_value = t2$pvalue[1],
                            stringsAsFactors = FALSE), note = NA_character_)
  }, warning = function(w) { caught <<- c(caught, conditionMessage(w)); invokeRestart("muffleWarning") }),
  error = function(e) list(ok = FALSE, per = NULL, joint = NULL, note = conditionMessage(e)))
  res$warnings <- unique(caught)
  res
}

# ----------------------------------------------------- predicted quantiles ---

# Weighted quantile (type-7 style interpolation on the weighted ECDF is not
# needed here: a simple step quantile is enough for choosing exposure values).
qr_wquantile <- function(x, w, probs) {
  o <- order(x); x <- x[o]; w <- w[o]
  cw <- cumsum(w) / sum(w)
  vapply(probs, function(p) x[which(cw >= p - 1e-12)[1]], numeric(1))
}

# Exposure scenarios for the primary-tier profile. Continuous exposure: the
# 25th and 75th percentiles of the analysed sample (or --predict-at values);
# categorical exposure: every level. Every other covariate sits at its mean
# (continuous; weighted mean under a survey design) or reference level.
qr_scenarios <- function(prep, spec, d, predict_at = NULL, weights = NULL) {
  vm <- prep$varmap
  w <- if (is.null(weights)) rep(1, nrow(d)) else weights
  base <- list()
  for (i in seq_len(nrow(vm))) {
    if (identical(vm$type[i], "continuous")) {
      base[[vm$id[i]]] <- stats::weighted.mean(d[[vm$id[i]]], w)
    } else {
      base[[vm$id[i]]] <- vm$ref[i]
    }
  }
  k <- match(spec$exposure, vm$var); eid <- vm$id[k]
  if (identical(vm$type[k], "continuous")) {
    if (!is.null(predict_at)) {
      vals <- unique(predict_at)
      labs <- format(vals, trim = TRUE, digits = 6)
    } else {
      raw <- if (is.null(weights)) as.numeric(stats::quantile(d[[eid]], c(0.25, 0.75), type = 7))
             else qr_wquantile(d[[eid]], w, c(0.25, 0.75))
      keep <- !duplicated(raw)
      vals <- raw[keep]
      labs <- sprintf("%s (%s percentile)", format(vals, trim = TRUE, digits = 6), c("25th", "75th")[keep])
    }
  } else {
    if (!is.null(predict_at)) {
      .qr_stop("MS_INVALID_PARAMETER", "--predict-at applies to a continuous exposure only.")
    }
    vals <- strsplit(vm$levels[k], "\r", fixed = TRUE)[[1]]
    labs <- vals
  }
  cols <- lapply(vm$id, function(id) {
    if (identical(vm$type[match(id, vm$id)], "continuous")) {
      vapply(seq_along(vals), function(j) as.numeric(if (id == eid) vals[j] else base[[id]]), numeric(1))
    } else {
      factor(vapply(seq_along(vals), function(j) as.character(if (id == eid) vals[j] else base[[id]]), character(1)),
             levels = levels(d[[id]]))
    }
  })
  newdata <- as.data.frame(stats::setNames(cols, vm$id), stringsAsFactors = FALSE)
  list(newdata = newdata, labels = labs, values = vals, exposure_id = eid)
}

qr_scenario_matrix <- function(newdata, ids) {
  stats::model.matrix(stats::reformulate(ids), newdata)
}

# Predicted conditional quantile with a Wald interval from the coefficient
# covariance. beta, V and df come from qr_inference() (V for rank is the nid
# sandwich, see there).
qr_predict_quantile <- function(beta, V, X, alpha = 0.05, df = Inf) {
  est <- as.numeric(X %*% beta)
  se <- sqrt(pmax(0, rowSums((X %*% V) * X)))
  crit <- if (is.finite(df)) stats::qt(1 - alpha / 2, df) else stats::qnorm(1 - alpha / 2)
  data.frame(estimate = est, se = se, ci_low = est - crit * se, ci_high = est + crit * se)
}

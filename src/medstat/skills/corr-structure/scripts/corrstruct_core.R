#!/usr/bin/env Rscript
# corrstruct_core.R -- estimation kernel for the corr-structure module:
# scale reliability (Cronbach's alpha with Feldt and bootstrap intervals,
# McDonald's omega, split-half) and correlation structure (correlation matrix
# with Fisher intervals, partial correlations, parallel analysis, PCA, KMO and
# Bartlett, EFA, one-factor versus k-factor common-axis comparison).
#
# This file holds estimation only. Rules live in corrstruct_qc.R, tables,
# figures and drafted prose in corrstruct_report.R, the command line in
# run_corrstruct.R.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# Conventions used throughout
#   * Every item is copied into an internal column cs_i001, cs_i002, ... so
#     formulas never depend on what the user called a column.
#   * Reversal of a named item is x' = (max + min) - x, with max and min taken
#     from --scale-range when declared and from the observed range otherwise.
#   * The correlation matrix of the structure route follows --method; the
#     reliability coefficients are always built from Pearson covariances.

# ------------------------------------------------------------------ errors ---

.cs_stop <- function(code, msg) {
  stop(structure(class = c("corrstruct_error", "error", "condition"),
                 list(message = sprintf("%s: %s", code, msg), call = NULL,
                      corrstruct_code = code)))
}

.cs_num <- function(x) suppressWarnings(as.numeric(x))

`%||%` <- function(a, b) {
  if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
}

# A package can be declared missing through MEDSTAT_CORRSTRUCT_SIMULATE_MISSING
# (comma-separated). The smoke test uses it to exercise the typed dependency
# path on a platform where the package is in fact installed.
cs_pkg_ok <- function(pkg) {
  sim <- trimws(unlist(strsplit(Sys.getenv("MEDSTAT_CORRSTRUCT_SIMULATE_MISSING", ""), ",", fixed = TRUE)))
  if (pkg %in% sim) return(FALSE)
  requireNamespace(pkg, quietly = TRUE)
}

cs_require <- function(pkgs, why = NULL) {
  miss <- pkgs[!vapply(pkgs, cs_pkg_ok, logical(1))]
  if (length(miss)) {
    .cs_stop("MS_MISSING_PACKAGE", sprintf(
      "the %s package%s required%s is not installed. Install with install.packages(%s).",
      paste(sprintf("'%s'", miss), collapse = ", "), if (length(miss) > 1) "s" else "",
      if (is.null(why)) "" else paste0(" for ", why),
      paste(sprintf("'%s'", miss), collapse = ", ")))
  }
  invisible(TRUE)
}

# Evaluate an expression with output, messages and warnings captured (psych
# prints freely). Returns list(value, warnings, messages).
cs_quiet <- function(expr) {
  w <- character(0); m <- character(0); val <- NULL
  utils::capture.output(
    val <- withCallingHandlers(expr,
      warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") },
      message = function(x) { m <<- c(m, conditionMessage(x)); invokeRestart("muffleMessage") }))
  list(value = val, warnings = w, messages = m)
}

# --------------------------------------------------------------- arguments ---

cs_parse_args <- function(argv) {
  out <- list(); seen <- character(0); i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) {
      .cs_stop("MS_INVALID_PARAMETER",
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
      .cs_stop("MS_INVALID_PARAMETER", sprintf("--%s was given more than once.", key))
    }
    seen <- c(seen, key); out[[key]] <- val
  }
  out
}

cs_csv_list <- function(x) {
  if (is.null(x) || !nzchar(x)) return(character(0))
  v <- trimws(unlist(strsplit(x, ",", fixed = TRUE)))
  v[nzchar(v)]
}

cs_parse_kv <- function(x, what = "value") {
  if (is.null(x) || !nzchar(trimws(x))) return(stats::setNames(character(0), character(0)))
  v <- trimws(unlist(strsplit(x, ";", fixed = TRUE)))
  v <- v[nzchar(v)]
  parts <- regmatches(v, regexpr("=", v, fixed = TRUE), invert = TRUE)
  if (any(vapply(parts, length, integer(1)) != 2)) {
    .cs_stop("MS_INVALID_PARAMETER",
             sprintf("expected %s as 'name=value;name2=value2'; got '%s'.", what, x))
  }
  stats::setNames(trimws(vapply(parts, `[`, character(1), 2)),
                  trimws(vapply(parts, `[`, character(1), 1)))
}

cs_read_labels <- function(x) {
  if (is.null(x) || !nzchar(x)) return(stats::setNames(character(0), character(0)))
  if (file.exists(x)) {
    d <- utils::read.csv(x, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
    nm <- tolower(names(d))
    vi <- which(nm %in% c("variable", "var", "name", "item"))
    li <- which(nm %in% c("label", "labels"))
    if (!length(vi) || !length(li)) {
      .cs_stop("MS_INVALID_PARAMETER", "--labels file needs 'variable' and 'label' columns.")
    }
    return(stats::setNames(as.character(d[[li[1]]]), as.character(d[[vi[1]]])))
  }
  cs_parse_kv(x, "labels")
}

# A missing label falls back to a tidied column name, never to a raw identifier.
cs_label <- function(labels, key) {
  if (!is.null(labels) && key %in% names(labels)) return(unname(labels[[key]]))
  k <- gsub("[_.]+", " ", key)
  paste0(toupper(substring(k, 1, 1)), substring(k, 2))
}

cs_read_data <- function(path) {
  if (!file.exists(path)) .cs_stop("MS_FILE_NOT_FOUND", path)
  d <- if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    readRDS(path)
  } else {
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                    na.strings = c("NA", ""), fileEncoding = "UTF-8")
  }
  if (!is.data.frame(d) || !nrow(d)) .cs_stop("MS_EMPTY_DATA", sprintf("%s has no rows.", path))
  as.data.frame(d, stringsAsFactors = FALSE)
}

cs_hash <- function(x) {
  s <- paste(utils::capture.output(utils::str(x, max.level = 3, list.len = 200)), collapse = "|")
  b <- as.integer(charToRaw(s))
  sprintf("%08x", sum(b * ((seq_along(b) %% 251L) + 1L)) %% 4294967296)
}

cs_ci_pct <- function(alpha) {
  v <- 100 * (1 - alpha)
  if (abs(v - round(v)) < 1e-8) sprintf("%d", as.integer(round(v))) else sprintf("%g", v)
}

# ---------------------------------------------------------- data preparation ---

#' Build the analysis frame.
#'
#' spec fields used: items, reverse, scale_range (numeric length 2 or NULL),
#' weights, svy_strata, svy_psu.
#' Returns the FULL data with the derived columns cs_i001.. appended (so a
#' survey design can be built once on all rows); the complete-case flag is
#' returned separately and never used to drop rows.
cs_prepare <- function(dat, spec) {
  items <- spec$items
  need <- unique(c(items, spec$weights, spec$svy_strata, spec$svy_psu))
  miss <- setdiff(need, names(dat))
  if (length(miss)) {
    .cs_stop("MS_MISSING_COLUMNS", sprintf("column(s) not found in the data: %s.", paste(miss, collapse = ", ")))
  }
  if (anyDuplicated(items)) .cs_stop("MS_INVALID_PARAMETER", "--items lists a column more than once.")
  if (length(items) < 3) {
    .cs_stop("MS_INVALID_PARAMETER", "at least three items (columns) are needed; got fewer in --items.")
  }
  if (length(items) > 200) .cs_stop("MS_INVALID_PARAMETER", "at most 200 items are supported.")
  design_cols <- c(spec$weights, spec$svy_strata, spec$svy_psu)
  if (any(items %in% design_cols)) {
    .cs_stop("MS_INVALID_PARAMETER", "a survey design column cannot also be an item.")
  }
  rev_items <- spec$reverse
  unknown <- setdiff(rev_items, items)
  if (length(unknown)) {
    .cs_stop("MS_INVALID_PARAMETER", sprintf("--reverse-items names column(s) that are not in --items: %s.",
                                            paste(unknown, collapse = ", ")))
  }
  ids <- sprintf("cs_i%03d", seq_along(items))
  n_input <- nrow(dat)
  X <- matrix(NA_real_, n_input, length(items), dimnames = list(NULL, items))
  for (j in seq_along(items)) {
    x <- dat[[items[j]]]
    if (is.factor(x)) x <- as.character(x)
    if (is.logical(x)) x <- as.numeric(x)
    if (is.character(x)) {
      xt <- trimws(x); xt[!nzchar(xt)] <- NA_character_
      xn <- .cs_num(xt)
      if (any(is.na(xn) & !is.na(xt))) {
        .cs_stop("MS_INVALID_PARAMETER", sprintf("item '%s' holds non-numeric values; every item must be numeric.", items[j]))
      }
      x <- xn
    }
    if (!is.numeric(x)) .cs_stop("MS_INVALID_PARAMETER", sprintf("item '%s' is not numeric.", items[j]))
    x <- as.numeric(x); x[!is.finite(x)] <- NA_real_
    if (sum(!is.na(x)) < 3) {
      .cs_stop("MS_EMPTY_DATA", sprintf("item '%s' has fewer than three non-missing values.", items[j]))
    }
    if (length(unique(x[!is.na(x)])) < 2) {
      .cs_stop("MS_INVALID_PARAMETER", sprintf("item '%s' has a single distinct value; it carries no information.", items[j]))
    }
    X[, j] <- x
  }
  # ---- reversal ---------------------------------------------------------
  rev_tab <- NULL
  if (length(rev_items)) {
    rows <- list()
    for (it in rev_items) {
      j <- match(it, items); x <- X[, j]
      if (!is.null(spec$scale_range)) { lo <- spec$scale_range[1]; hi <- spec$scale_range[2]; src <- "declared with --scale-range" }
      else { lo <- min(x, na.rm = TRUE); hi <- max(x, na.rm = TRUE); src <- "observed range of the item" }
      if (any(x < lo - 1e-9 | x > hi + 1e-9, na.rm = TRUE)) {
        .cs_stop("MS_INVALID_PARAMETER", sprintf("item '%s' holds values outside --scale-range %s to %s.", it,
                                                format(lo), format(hi)))
      }
      X[, j] <- (hi + lo) - x
      rows[[it]] <- data.frame(item = it, lo = lo, hi = hi, source = src, stringsAsFactors = FALSE)
    }
    rev_tab <- do.call(rbind, rows); rownames(rev_tab) <- NULL
  }
  dat[ids] <- as.data.frame(X)
  distinct <- vapply(seq_along(items), function(j) length(unique(X[!is.na(X[, j]), j])), integer(1))
  list(data = dat, items = items, ids = ids, X = X, complete = stats::complete.cases(X),
       n_input = n_input, n_complete = sum(stats::complete.cases(X)),
       reversed = rev_items, reverse_table = rev_tab, distinct = stats::setNames(distinct, items),
       n_item_obs = stats::setNames(colSums(!is.na(X)), items))
}

# ------------------------------------------------------- matrices and CIs ----

# Unweighted covariance / correlation of an items matrix.
cs_mat_unweighted <- function(X, method = "pearson", missing = "listwise") {
  rows_in <- nrow(X)
  if (identical(missing, "listwise")) X <- X[stats::complete.cases(X), , drop = FALSE]
  use <- if (identical(missing, "listwise")) "everything" else "pairwise.complete.obs"
  S <- suppressWarnings(stats::cov(X, use = use))
  R <- suppressWarnings(stats::cor(X, method = method, use = use))
  N <- crossprod(!is.na(X)); storage.mode(N) <- "double"
  dimnames(N) <- dimnames(R)
  if (anyNA(R) || anyNA(S)) {
    .cs_stop("MS_INVALID_PARAMETER", "some pair of items has no overlapping complete observations; the correlation matrix cannot be formed.")
  }
  if (min(N) < 3) {
    .cs_stop("MS_EMPTY_DATA", "some pair of items has fewer than three overlapping observations.")
  }
  list(R = R, S = S, N = N, n = min(N), n_fit = min(N), n_rows = nrow(X), n_rows_in = rows_in,
       method = method, missing = missing, weighted = FALSE)
}

# Design-based covariance / correlation. dom is a safe_domain() subset of the
# full design; every row in it is complete on the items.
cs_mat_weighted <- function(dom, ids, items, weights_col) {
  f <- stats::as.formula(paste("~", paste(ids, collapse = " + ")))
  V <- survey::svyvar(f, dom)
  S <- matrix(as.numeric(V), length(ids), length(ids), dimnames = list(items, items))
  S <- (S + t(S)) / 2
  R <- stats::cov2cor(S)
  d <- dom$variables
  w <- d[[weights_col]]
  n <- nrow(d)
  n_eff <- sum(w)^2 / sum(w^2)
  N <- matrix(n, length(ids), length(ids), dimnames = list(items, items))
  list(R = R, S = S, N = N, n = n, n_fit = n_eff, n_rows = n, n_rows_in = NA_integer_, n_eff = n_eff,
       method = "pearson", missing = "listwise", weighted = TRUE)
}

# Fisher z intervals for every pair. Pearson: SE = 1/sqrt(n-3). Spearman:
# SE = sqrt((1 + r^2/2)/(n-3)) (Bonett and Wright 2000; Fieller, Hartley and
# Pearson 1957 use 1.06/(n-3)). A Bonferroni interval over the m pairs backs the
# heatmap significance marker.
cs_pair_table <- function(mat, items, alpha) {
  p <- length(items); m <- p * (p - 1) / 2
  idx <- which(upper.tri(mat$R), arr.ind = TRUE)
  r <- mat$R[idx]; n <- mat$N[idx]
  if (isTRUE(mat$weighted)) n <- rep(mat$n_fit, length(r))
  rr <- pmax(pmin(r, 1 - 1e-12), -1 + 1e-12)
  z <- atanh(rr)
  se <- if (identical(mat$method, "spearman")) sqrt((1 + rr^2 / 2) / pmax(n - 3, 1)) else 1 / sqrt(pmax(n - 3, 1))
  crit <- stats::qnorm(1 - alpha / 2); critb <- stats::qnorm(1 - alpha / (2 * m))
  pv <- 2 * stats::pnorm(-abs(z) / se)
  data.frame(item1 = items[idx[, 1]], item2 = items[idx[, 2]], r = r, n = n,
             ci_low = tanh(z - crit * se), ci_high = tanh(z + crit * se), p_value = pv,
             p_bonferroni = pmin(1, pv * m),
             ci_low_bonferroni = tanh(z - critb * se), ci_high_bonferroni = tanh(z + critb * se),
             sig_bonferroni = (tanh(z - critb * se) > 0) | (tanh(z + critb * se) < 0),
             stringsAsFactors = FALSE)
}

# Smallest eigenvalue; a matrix below the tolerance is smoothed with
# psych::cor.smooth and flagged (CS-07).
cs_pd <- function(R, tol = 1e-8) {
  ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) >= tol) return(list(R = R, smoothed = FALSE, min_eig = min(ev)))
  q <- cs_quiet(psych::cor.smooth(R))
  Rs <- q$value; dimnames(Rs) <- dimnames(R)
  list(R = Rs, smoothed = TRUE, min_eig = min(ev))
}

# ------------------------------------------------------------- reliability ---

# Alpha, item-total statistics and alpha-if-deleted from a covariance matrix.
cs_alpha_cov <- function(S) {
  k <- ncol(S)
  R <- stats::cov2cor(S)
  rbar <- mean(R[lower.tri(R)])
  raw <- k / (k - 1) * (1 - sum(diag(S)) / sum(S))
  std <- k * rbar / (1 + (k - 1) * rbar)
  r_drop <- r_tot <- a_raw <- a_std <- numeric(k)
  for (i in seq_len(k)) {
    cov_i <- sum(S[i, ]) - S[i, i]
    var_rest <- sum(S[-i, -i])
    r_drop[i] <- cov_i / sqrt(S[i, i] * var_rest)
    r_tot[i] <- sum(S[i, ]) / sqrt(S[i, i] * sum(S))
    Sd <- S[-i, -i, drop = FALSE]; Rd <- stats::cov2cor(Sd); kd <- k - 1
    a_raw[i] <- kd / (kd - 1) * (1 - sum(diag(Sd)) / sum(Sd))
    rb <- mean(Rd[lower.tri(Rd)]); a_std[i] <- kd * rb / (1 + (kd - 1) * rb)
  }
  list(raw = raw, std = std, rbar = rbar, r_drop = r_drop, r_total = r_tot,
       alpha_drop_raw = a_raw, alpha_drop_std = a_std, k = k)
}

# Feldt (1965) interval for alpha, as in psych::alpha.ci.
cs_feldt <- function(alpha, n, k, level_alpha = 0.05) {
  df1 <- n - 1; df2 <- (n - 1) * (k - 1)
  c(low = 1 - (1 - alpha) * stats::qf(1 - level_alpha / 2, df1, df2),
    high = 1 - (1 - alpha) * stats::qf(level_alpha / 2, df1, df2))
}

# McDonald's omega through psych::omega. g = number of group factors.
# g = 1: omega_h is not meaningful (it equals omega_t); omega_h is returned NA.
cs_omega <- function(R, n, g, fm = "minres") {
  q <- tryCatch(cs_quiet(psych::omega(R, nfactors = g, n.obs = max(10L, as.integer(round(n))), plot = FALSE,
                                      flip = FALSE, fm = fm)),
                error = function(e) structure(list(msg = conditionMessage(e)), class = "cs_fail"))
  if (inherits(q, "cs_fail")) return(list(ok = FALSE, total = NA_real_, hier = NA_real_, g = g, note = q$msg, warnings = character(0)))
  o <- q$value
  tot <- as.numeric(o$omega.tot)
  hier <- if (g >= 2) as.numeric(o$omega_h) else NA_real_
  list(ok = is.finite(tot), total = tot, hier = hier, g = g, note = NA_character_, warnings = q$warnings,
       alpha = as.numeric(o$alpha))
}

# Row bootstrap for alpha (raw, standardised) and, when requested, omega.
cs_bootstrap <- function(X, B, g, missing = "listwise", with_omega = TRUE, seed = 1L) {
  set.seed(seed)
  if (identical(missing, "listwise")) X <- X[stats::complete.cases(X), , drop = FALSE]
  n <- nrow(X); use <- if (identical(missing, "listwise")) "everything" else "pairwise.complete.obs"
  out <- matrix(NA_real_, B, 4, dimnames = list(NULL, c("alpha_raw", "alpha_std", "omega_total", "omega_hier")))
  for (b in seq_len(B)) {
    Xb <- X[sample.int(n, n, replace = TRUE), , drop = FALSE]
    S <- suppressWarnings(stats::cov(Xb, use = use))
    if (anyNA(S) || any(diag(S) <= 0) || sum(S) <= 0) next
    a <- cs_alpha_cov(S)
    out[b, 1:2] <- c(a$raw, a$std)
    if (with_omega) {
      om <- tryCatch(cs_omega(stats::cov2cor(S), n, g), error = function(e) list(ok = FALSE))
      if (isTRUE(om$ok)) out[b, 3:4] <- c(om$total, om$hier)
    }
  }
  out
}

cs_boot_ci <- function(x, alpha) {
  x <- x[is.finite(x)]
  if (length(x) < 20) return(c(low = NA_real_, high = NA_real_, n_valid = length(x)))
  q <- stats::quantile(x, c(alpha / 2, 1 - alpha / 2), names = FALSE, type = 6)
  c(low = q[1], high = q[2], n_valid = length(x))
}

# Split-half reliability through psych::splitHalf (all splits when p <= 16,
# 10000 random splits otherwise).
cs_splithalf <- function(X = NULL, S = NULL, seed = 1L) {
  set.seed(seed)
  p <- if (!is.null(X)) ncol(X) else ncol(S)
  q <- tryCatch(cs_quiet(if (!is.null(S)) psych::splitHalf(S, raw = FALSE, brute = p <= 16, covar = TRUE)
                         else psych::splitHalf(X, raw = FALSE, brute = p <= 16)),
                error = function(e) structure(list(msg = conditionMessage(e)), class = "cs_fail"))
  if (inherits(q, "cs_fail")) return(list(ok = FALSE, note = q$msg))
  s <- q$value
  list(ok = TRUE, mean = as.numeric(s$meanr), min = as.numeric(s$minrb), max = as.numeric(s$maxrb),
       lambda6 = as.numeric(s$lambda6), n_splits = if (p <= 16) as.integer(choose(p, floor(p / 2)) / (if (p %% 2 == 0) 2 else 1)) else 10000L,
       brute = p <= 16, note = NA_character_)
}

#' Full reliability block for an items matrix / covariance.
#'
#' unweighted: X is the items matrix (listwise or pairwise handled by cov);
#' weighted: S is the design-based covariance, X is NULL.
cs_reliability <- function(mat, X, items, alpha_level, n_fit, g, boot = 0L, alpha_ci = "feldt", seed = 1L,
                           missing = "listwise") {
  S <- mat$S; k <- length(items)
  own <- cs_alpha_cov(S)
  psy <- NULL; engine <- "own covariance formulas (design-based covariance)"
  engine_diff <- NA_real_
  if (!mat$weighted) {
    Xa <- if (identical(missing, "listwise")) X[stats::complete.cases(X), , drop = FALSE] else X
    q <- tryCatch(cs_quiet(psych::alpha(Xa, check.keys = FALSE)), error = function(e) NULL)
    if (!is.null(q)) {
      psy <- q$value
      engine <- "psych::alpha"
      engine_diff <- max(abs(c(psy$total$raw_alpha - own$raw, psy$total$std.alpha - own$std,
                               psy$item.stats$r.drop - own$r_drop,
                               psy$alpha.drop$raw_alpha - own$alpha_drop_raw,
                               psy$alpha.drop$std.alpha - own$alpha_drop_std)))
    }
  }
  a <- if (!is.null(psy)) list(raw = as.numeric(psy$total$raw_alpha), std = as.numeric(psy$total$std.alpha),
                               rbar = as.numeric(psy$total$average_r),
                               r_drop = as.numeric(psy$item.stats$r.drop),
                               r_total = as.numeric(psy$item.stats$raw.r),
                               alpha_drop_raw = as.numeric(psy$alpha.drop$raw_alpha),
                               alpha_drop_std = as.numeric(psy$alpha.drop$std.alpha),
                               g6 = as.numeric(psy$total$`G6(smc)`), ase = as.numeric(psy$total$ase))
       else c(own[c("raw", "std", "rbar", "r_drop", "r_total", "alpha_drop_raw", "alpha_drop_std")],
              list(g6 = NA_real_, ase = NA_real_))
  feldt_raw <- cs_feldt(a$raw, n_fit, k, alpha_level)
  feldt_std <- cs_feldt(a$std, n_fit, k, alpha_level)
  # omega (from the Pearson correlation matrix); g group factors
  om <- cs_omega(stats::cov2cor(S), n_fit, g)
  # bootstrap (unweighted only)
  bt <- NULL
  ci_note <- NULL
  if (boot > 0 && !mat$weighted && !is.null(X)) {
    B <- cs_bootstrap(X, boot, g, missing = missing, with_omega = isTRUE(om$ok), seed = seed)
    bt <- list(B = boot, alpha_raw = cs_boot_ci(B[, 1], alpha_level), alpha_std = cs_boot_ci(B[, 2], alpha_level),
               omega_total = cs_boot_ci(B[, 3], alpha_level), omega_hier = cs_boot_ci(B[, 4], alpha_level))
  } else if (boot > 0 && mat$weighted) {
    ci_note <- "the row bootstrap is not valid for a complex survey design and was not run"
  }
  sh <- cs_splithalf(X = if (!mat$weighted) (if (identical(missing, "listwise")) X[stats::complete.cases(X), , drop = FALSE] else X) else NULL,
                     S = if (mat$weighted) S else NULL, seed = seed + 1L)
  list(alpha = a, feldt_raw = feldt_raw, feldt_std = feldt_std, omega = om, boot = bt, split = sh,
       engine = engine, engine_diff = engine_diff, own = own, k = k, n_fit = n_fit, alpha_ci = alpha_ci,
       ci_note = ci_note, psych_warnings = if (!is.null(psy)) character(0) else character(0))
}

# --------------------------------------------------------- parallel analysis ---

# Horn's parallel analysis on a correlation matrix through psych::fa.parallel
# (simulated normal data of the same size; fa = "pc"). The retained number is
# the count of leading observed eigenvalues above the 95th percentile of the
# simulated eigenvalues (Glorfeld 1995).
cs_parallel <- function(R, n_obs, iter = 100L, seed = 1L, quant = 0.95) {
  set.seed(seed)
  p <- ncol(R)
  obs <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  q <- tryCatch(cs_quiet(psych::fa.parallel(R, n.obs = max(10L, as.integer(round(n_obs))), fa = "pc",
                                            n.iter = iter, plot = FALSE)),
                error = function(e) structure(list(msg = conditionMessage(e)), class = "cs_fail"))
  if (inherits(q, "cs_fail")) {
    return(list(ok = FALSE, note = q$msg, obs = obs, crit = rep(NA_real_, p), sim_mean = rep(NA_real_, p),
                k_raw = NA_integer_, k = 1L, iter = iter, quant = quant, criterion = "failed"))
  }
  fp <- q$value
  crit_note <- "95th percentile of the simulated eigenvalues"
  if (is.matrix(fp$values) && ncol(fp$values) == p && nrow(fp$values) >= 20) {
    crit <- apply(fp$values, 2, stats::quantile, probs = quant, names = FALSE)
    sim_mean <- colMeans(fp$values)
  } else {
    crit <- as.numeric(fp$pc.sim); sim_mean <- crit
    crit_note <- "mean of the simulated eigenvalues (the per-draw eigenvalues were not returned)"
  }
  exceed <- obs > crit
  k_raw <- if (!exceed[1]) 0L else (which(!exceed)[1] - 1L)
  if (is.na(k_raw)) k_raw <- p
  list(ok = TRUE, obs = obs, crit = crit, sim_mean = sim_mean, k_raw = as.integer(k_raw), k = max(1L, as.integer(k_raw)),
       iter = iter, quant = quant, criterion = crit_note, note = NA_character_)
}

# ------------------------------------------------------------------ PCA ------

# Unrotated principal components and, when k >= 2, varimax-rotated components.
# Each column is oriented so that its loadings sum to a positive value (the sign
# of a component is arbitrary).
cs_pca <- function(R, n_obs, k, items) {
  p <- ncol(R)
  ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  orient <- function(L) { for (j in seq_len(ncol(L))) if (sum(L[, j]) < 0) L[, j] <- -L[, j]; L }
  n_i <- max(10L, as.integer(round(n_obs)))
  un <- cs_quiet(psych::principal(R, nfactors = k, rotate = "none", n.obs = n_i))$value
  L0 <- orient(matrix(unclass(un$loadings), p, k)); dimnames(L0) <- list(items, paste0("PC", seq_len(k)))
  Lr <- NULL
  if (k >= 2) {
    vm <- cs_quiet(psych::principal(R, nfactors = k, rotate = "varimax", n.obs = n_i))$value
    Lr <- orient(matrix(unclass(vm$loadings), p, k))
    colnames(Lr) <- paste0("RC", seq_len(k)); rownames(Lr) <- items
  }
  h2 <- rowSums(L0^2)
  list(eigen = ev, prop = ev / p, cum = cumsum(ev) / p, loadings = L0, loadings_rotated = Lr, h2 = h2, k = k,
       pc1_prop = ev[1] / p)
}

# Assign each item to the rotated component on which it loads most strongly and
# compare the median absolute correlation within and between those domains.
cs_domains <- function(R, pca, items) {
  Lr <- pca$loadings_rotated
  if (is.null(Lr)) return(NULL)
  dom <- apply(abs(Lr), 1, which.max)
  names(dom) <- items
  idx <- which(upper.tri(R), arr.ind = TRUE)
  same <- dom[idx[, 1]] == dom[idx[, 2]]
  ar <- abs(R[idx])
  list(domain = dom, sizes = as.integer(table(factor(dom, levels = seq_len(ncol(Lr))))),
       within_median = if (any(same)) stats::median(ar[same]) else NA_real_,
       between_median = if (any(!same)) stats::median(ar[!same]) else NA_real_,
       between_max = if (any(!same)) max(ar[!same]) else NA_real_,
       within_min = if (any(same)) min(ar[same]) else NA_real_)
}

# ------------------------------------------------------------ factorability ---

cs_factorability <- function(R, n_fit, items) {
  k <- tryCatch(cs_quiet(psych::KMO(R))$value, error = function(e) NULL)
  b <- tryCatch(cs_quiet(psych::cortest.bartlett(R, n = max(10L, as.integer(round(n_fit)))))$value, error = function(e) NULL)
  list(kmo = if (!is.null(k)) as.numeric(k$MSA) else NA_real_,
       msa = if (!is.null(k)) stats::setNames(as.numeric(k$MSAi), items) else stats::setNames(rep(NA_real_, length(items)), items),
       bartlett_chisq = if (!is.null(b)) as.numeric(b$chisq) else NA_real_,
       bartlett_df = if (!is.null(b)) as.numeric(b$df) else NA_real_,
       bartlett_p = if (!is.null(b)) as.numeric(b$p.value) else NA_real_,
       ok = !is.null(k) && !is.null(b))
}

# ---------------------------------------------------------------- EFA --------

cs_fit_row <- function(f) {
  g <- function(x) if (is.null(x) || !length(x)) NA_real_ else as.numeric(x)[1]
  rm <- f$RMSEA
  data.frame(k = f$factors, rmsea = g(rm["RMSEA"]), rmsea_low = g(rm["lower"]), rmsea_high = g(rm["upper"]),
             tli = g(f$TLI), cfi = g(f$CFI), bic = g(f$BIC), srmr = g(f$rms),
             chisq = g(f$STATISTIC), df = g(f$dof), p_value = g(f$PVAL), stringsAsFactors = FALSE)
}

# One psych::fa fit on a correlation matrix. Returns NULL fit with a note when
# the solver fails.
cs_efa <- function(R, n_obs, k, fm = "ml", rotate = "oblimin", items = colnames(R)) {
  rot <- if (k < 2) "none" else rotate
  q <- tryCatch(cs_quiet(psych::fa(R, nfactors = k, n.obs = max(10L, as.integer(round(n_obs))), fm = fm, rotate = rot)),
                error = function(e) structure(list(msg = conditionMessage(e)), class = "cs_fail"))
  if (inherits(q, "cs_fail")) return(list(ok = FALSE, k = k, note = q$msg))
  f <- q$value
  p <- nrow(R)
  L <- matrix(unclass(f$loadings), p, k); dimnames(L) <- list(items, paste0("F", seq_len(k)))
  for (j in seq_len(k)) if (sum(L[, j]) < 0) L[, j] <- -L[, j]
  h2 <- as.numeric(f$communality); u2 <- as.numeric(f$uniquenesses)
  Phi <- if (!is.null(f$Phi)) { P <- f$Phi; dimnames(P) <- list(paste0("F", seq_len(k)), paste0("F", seq_len(k))); P } else NULL
  ssl <- tryCatch(as.numeric(f$Vaccounted["SS loadings", ]), error = function(e) colSums(L^2))
  heywood <- any(h2 > 0.995 | u2 < 0.005, na.rm = TRUE) ||
    any(grepl("Heywood", c(q$warnings, q$messages), ignore.case = TRUE))
  list(ok = TRUE, k = k, fm = fm, rotation = rot, loadings = L, h2 = stats::setNames(h2, items), u2 = stats::setNames(u2, items),
       phi = Phi, ss = ssl, fit = cs_fit_row(f), heywood = heywood, warnings = q$warnings, note = NA_character_)
}

# One-factor versus k-factor comparison (the common-axis question).
# Verdict rules (method-notes.md):
#   multiple_domains: parallel analysis retains >= 2 components AND the k-factor
#                     model has a BIC lower than the one-factor model by more than 10
#                     (Raftery 1995: "very strong" evidence).
#   single_axis:      parallel analysis retains 1 component AND the k-factor model is
#                     not preferred by BIC (difference <= 10) AND the one-factor model
#                     is acceptable (RMSEA <= 0.08, Browne and Cudeck 1993).
#   ambiguous:        anything else; both fits are reported and the sentence says so.
cs_common_axis <- function(R, n_obs, k_pa, fm = "ml", rotate = "none", items = colnames(R), k_alt = max(2L, k_pa)) {
  p <- ncol(R)
  df_of <- function(k) ((p - k)^2 - (p + k)) / 2
  notes <- character(0)
  fits <- list(); rows <- NULL
  if (df_of(1) > 0) {
    f1 <- cs_efa(R, n_obs, 1L, fm, rotate, items)
    if (isTRUE(f1$ok)) { fits$one <- f1; rows <- rbind(rows, f1$fit) } else notes <- c(notes, paste("one-factor model:", f1$note))
  } else notes <- c(notes, "too few items (fewer than 5) to estimate the one-factor model with positive degrees of freedom")
  if (df_of(k_alt) > 0) {
    fk <- cs_efa(R, n_obs, k_alt, fm, rotate, items)
    if (isTRUE(fk$ok)) { fits$k <- fk; rows <- rbind(rows, fk$fit) } else notes <- c(notes, paste(k_alt, "-factor model: ", fk$note, sep = ""))
  } else notes <- c(notes, sprintf("too few items to estimate a %d-factor model with positive degrees of freedom", k_alt))
  verdict <- "not_assessed"; bic_diff <- NA_real_; lrt <- NULL
  if (!is.null(fits$one) && !is.null(fits$k)) {
    b1 <- fits$one$fit$bic; bk <- fits$k$fit$bic; bic_diff <- b1 - bk
    r1 <- fits$one$fit$rmsea
    if (identical(fm, "ml")) {
      d <- fits$one$fit$chisq - fits$k$fit$chisq; ddf <- fits$one$fit$df - fits$k$fit$df
      lrt <- list(chisq = d, df = ddf, p_value = if (is.finite(d) && ddf > 0) stats::pchisq(d, ddf, lower.tail = FALSE) else NA_real_)
    }
    verdict <- if (k_pa >= 2L && is.finite(bic_diff) && bic_diff > 10) "multiple_domains"
               else if (k_pa == 1L && is.finite(bic_diff) && bic_diff <= 10 && is.finite(r1) && r1 <= 0.08) "single_axis"
               else "ambiguous"
  } else if (!is.null(fits$one) && is.null(fits$k)) {
    verdict <- "not_assessed"
  }
  if (!is.null(rows)) rows$model <- sprintf("%d-factor", rows$k)
  list(fits = fits, table = rows, verdict = verdict, bic_diff = bic_diff, lrt = lrt, k_alt = k_alt, k_pa = k_pa,
       fm = fm, notes = notes)
}

# ------------------------------------------------------------ partial r ------

# Partial correlations from the inverse of the (smoothed) correlation matrix.
# Under a survey design (or when n_fit - p is too small) no P values are given.
cs_partial <- function(R, n_fit, items, alpha, p_values = TRUE) {
  p <- ncol(R)
  P <- tryCatch(solve(R), error = function(e) NULL)
  if (is.null(P)) .cs_stop("MS_MODEL_FAILED", "the correlation matrix is singular (collinear items); partial correlations cannot be computed.")
  pc <- -stats::cov2cor(P); diag(pc) <- 1; pc <- (pc + t(pc)) / 2
  dimnames(pc) <- list(items, items)
  idx <- which(upper.tri(pc), arr.ind = TRUE)
  m <- nrow(idx); r <- pc[idx]
  df <- n_fit - p
  pv <- rep(NA_real_, m)
  if (p_values && is.finite(df) && df > 2) {
    t <- r * sqrt(df / pmax(1 - r^2, 1e-12))
    pv <- 2 * stats::pt(-abs(t), df)
  }
  pr <- if (all(is.na(pv))) rep(NA_real_, m) else stats::p.adjust(pv, "holm")
  list(matrix = pc, pairs = data.frame(item1 = items[idx[, 1]], item2 = items[idx[, 2]], partial_r = r,
                                       p_value = pv, p_holm = pr, stringsAsFactors = FALSE),
       df = df, p_values = p_values && is.finite(df) && df > 2)
}

# Order of the items for the heatmap: average-linkage hierarchical clustering
# on 1 - |r| (a strongly negative pair is as close as a strongly positive one).
cs_order <- function(R, how = "hclust") {
  p <- ncol(R)
  if (identical(how, "given") || p < 3) return(seq_len(p))
  d <- stats::as.dist(1 - abs(R))
  stats::hclust(d, method = "average")$order
}

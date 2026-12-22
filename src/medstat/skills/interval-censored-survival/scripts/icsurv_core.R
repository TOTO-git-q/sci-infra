#!/usr/bin/env Rscript
# icsurv_core.R -- estimation kernel for the interval-censored-survival module:
# Turnbull non-parametric maximum likelihood estimation (own EM on the
# innermost intervals, cross-checked against survival::survfit), the
# generalised log-rank (Sun 1996 score) group test with a permutation
# reference distribution, the semi-parametric proportional hazards model
# (icenReg::ic_sp), parametric Weibull / lognormal / loglogistic models
# (survival::survreg), the midpoint-imputation Cox sensitivity fit, and the
# left-truncated (delayed entry) Cox / Kaplan-Meier route.
#
# This file holds estimation only. Rules live in icsurv_qc.R, tables, figures
# and drafted prose in icsurv_report.R, the command line in run_icsurv.R.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# Conventions used throughout
#   * Every predictor is copied into an internal column named ic_v01, ic_v02,
#     ... (exposure first); a coefficient name splits back into (variable,
#     level) by a fixed-width six-character prefix.
#   * An event time is known to lie in (L, R]. R = Inf is a right-censored
#     observation, L = 0 a left-censored one, L = R an exactly observed time.
#   * A hazard ratio above 1 means a HIGHER hazard, that is an EARLIER event.
#     A time ratio above 1 (accelerated failure time models) means a LATER
#     event, that is longer survival.

# ------------------------------------------------------------------ errors ---

.ic_stop <- function(code, msg) {
  stop(structure(class = c("icsurv_error", "error", "condition"),
                 list(message = sprintf("%s: %s", code, msg), call = NULL,
                      icsurv_code = code)))
}

.ic_num <- function(x) suppressWarnings(as.numeric(x))

`%||%` <- function(a, b) {
  if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
}

# A package can be declared missing through MEDSTAT_ICSURV_SIMULATE_MISSING (a
# comma-separated list). The smoke test uses this to exercise the typed
# dependency paths on a platform where the package is in fact installed.
ic_pkg_ok <- function(pkg) {
  sim <- trimws(unlist(strsplit(Sys.getenv("MEDSTAT_ICSURV_SIMULATE_MISSING", ""), ",", fixed = TRUE)))
  if (pkg %in% sim) return(FALSE)
  requireNamespace(pkg, quietly = TRUE)
}

ic_require <- function(pkgs, why = NULL) {
  miss <- pkgs[!vapply(pkgs, ic_pkg_ok, logical(1))]
  if (length(miss)) {
    .ic_stop("MS_MISSING_PACKAGE", sprintf(
      "the %s package%s required%s is not installed. Install with install.packages(%s).",
      paste(sprintf("'%s'", miss), collapse = ", "), if (length(miss) > 1) "s" else "",
      if (is.null(why)) "" else paste0(" for ", why),
      paste(sprintf("'%s'", miss), collapse = ", ")))
  }
  invisible(TRUE)
}

# --------------------------------------------------------------- arguments ---

ic_parse_args <- function(argv) {
  out <- list(); seen <- character(0); i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) {
      .ic_stop("MS_INVALID_PARAMETER",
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
      .ic_stop("MS_INVALID_PARAMETER", sprintf("--%s was given more than once.", key))
    }
    seen <- c(seen, key); out[[key]] <- val
  }
  out
}

ic_csv_list <- function(x) {
  if (is.null(x) || !nzchar(x)) return(character(0))
  v <- trimws(unlist(strsplit(x, ",", fixed = TRUE)))
  v[nzchar(v)]
}

# "a=x;b=y" -> c(a = "x", b = "y")
ic_parse_kv <- function(x, what = "value") {
  if (is.null(x) || !nzchar(trimws(x))) return(stats::setNames(character(0), character(0)))
  v <- trimws(unlist(strsplit(x, ";", fixed = TRUE)))
  v <- v[nzchar(v)]
  parts <- regmatches(v, regexpr("=", v, fixed = TRUE), invert = TRUE)
  if (any(vapply(parts, length, integer(1)) != 2)) {
    .ic_stop("MS_INVALID_PARAMETER",
             sprintf("expected %s as 'name=value;name2=value2'; got '%s'.", what, x))
  }
  stats::setNames(trimws(vapply(parts, `[`, character(1), 2)),
                  trimws(vapply(parts, `[`, character(1), 1)))
}

ic_read_labels <- function(x) {
  if (is.null(x) || !nzchar(x)) return(stats::setNames(character(0), character(0)))
  if (file.exists(x)) {
    d <- utils::read.csv(x, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
    nm <- tolower(names(d))
    vi <- which(nm %in% c("variable", "var", "name"))
    li <- which(nm %in% c("label", "labels"))
    if (!length(vi) || !length(li)) {
      .ic_stop("MS_INVALID_PARAMETER", "--labels file needs 'variable' and 'label' columns.")
    }
    return(stats::setNames(as.character(d[[li[1]]]), as.character(d[[vi[1]]])))
  }
  ic_parse_kv(x, "labels")
}

ic_label <- function(labels, key) {
  if (!is.null(labels) && key %in% names(labels)) return(unname(labels[[key]]))
  k <- gsub("[_.]+", " ", key)
  paste0(toupper(substring(k, 1, 1)), substring(k, 2))
}

ic_read_data <- function(path) {
  if (!file.exists(path)) .ic_stop("MS_FILE_NOT_FOUND", path)
  d <- if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    readRDS(path)
  } else {
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                    na.strings = c("NA", ""), fileEncoding = "UTF-8")
  }
  if (!is.data.frame(d) || !nrow(d)) .ic_stop("MS_EMPTY_DATA", sprintf("%s has no rows.", path))
  as.data.frame(d, stringsAsFactors = FALSE)
}

ic_hash <- function(x) {
  s <- paste(utils::capture.output(utils::str(x, max.level = 3, list.len = 200)), collapse = "|")
  b <- as.integer(charToRaw(s))
  sprintf("%08x", sum(b * ((seq_along(b) %% 251L) + 1L)) %% 4294967296)
}

ic_ci_pct <- function(alpha) {
  v <- 100 * (1 - alpha)
  if (abs(v - round(v)) < 1e-8) sprintf("%d", as.integer(round(v))) else sprintf("%g", v)
}

# Wald summary on the log scale.
ic_wald <- function(est, se, alpha = 0.05) {
  crit <- stats::qnorm(1 - alpha / 2)
  stat <- est / se
  data.frame(est = est, se = se, ratio = exp(est), ci_low = exp(est - crit * se),
             ci_high = exp(est + crit * se), stat = stat,
             p_value = 2 * stats::pnorm(-abs(stat)), stringsAsFactors = FALSE)
}

# ---------------------------------------------------------- data preparation ---

.ic_sort_values <- function(v) {
  v <- unique(v[!is.na(v)])
  num <- suppressWarnings(as.numeric(v))
  if (length(v) && all(is.finite(num))) v[order(num)] else sort(v)
}

#' Build the analysis frame.
#'
#' spec fields: mode ("interval" or "entry"), left, right (interval mode),
#' time, event, entry (entry mode), exposure, covars (union of every tier),
#' categorical, predictor_ref.
#' Adds the derived columns ic_L, ic_R (interval mode: L = 0 for a
#' left-censored time, R = Inf for a right-censored one), ic_time, ic_event,
#' ic_entry, and the predictor columns ic_v01.... Returns the full data and a
#' complete-case flag; nothing is dropped here.
ic_prepare <- function(dat, spec) {
  vars <- unique(c(spec$exposure, spec$covars))
  tcols <- if (identical(spec$mode, "interval")) c(spec$left, spec$right)
           else c(spec$time, spec$event, spec$entry)
  need <- unique(c(tcols, vars))
  miss <- setdiff(need, names(dat))
  if (length(miss)) {
    .ic_stop("MS_MISSING_COLUMNS", sprintf("column(s) not found in the data: %s.", paste(miss, collapse = ", ")))
  }
  if (any(tcols %in% vars)) {
    .ic_stop("MS_INVALID_PARAMETER", "a time, event or entry column cannot also be the exposure or a covariate.")
  }
  if (length(vars) > 99) .ic_stop("MS_INVALID_PARAMETER", "at most 99 predictors are supported.")
  if (spec$exposure %in% spec$covars) {
    .ic_stop("MS_INVALID_PARAMETER", "the exposure must not be repeated among the covariate lists.")
  }
  n_input <- nrow(dat)
  num_col <- function(cn) {
    x <- dat[[cn]]
    if (is.factor(x)) x <- as.character(x)
    xn <- suppressWarnings(as.numeric(x))
    bad <- !is.na(x) & is.na(xn) & !(is.character(x) && tolower(trimws(x)) %in% c("inf", "+inf"))
    if (any(bad)) .ic_stop("MS_INVALID_PARAMETER", sprintf("column '%s' holds non-numeric values.", cn))
    xn
  }
  timing_missing <- rep(FALSE, n_input)
  if (identical(spec$mode, "interval")) {
    Lraw <- num_col(spec$left); Rraw <- num_col(spec$right)
    Rraw[is.nan(Rraw)] <- NA_real_
    # R missing or Inf = right-censored; L missing is NOT a valid code (a
    # left-censored time is coded L = 0), so a row with a missing L is a
    # missing-data row and is excluded as such (disclosed by IC-10).
    timing_missing <- is.na(Lraw)
    dat$ic_L <- Lraw
    dat$ic_R <- ifelse(is.na(Rraw), Inf, Rraw)
    dat$ic_time <- NA_real_; dat$ic_event <- NA_real_; dat$ic_entry <- NA_real_
  } else {
    tm <- num_col(spec$time); ev <- num_col(spec$event)
    en <- if (!is.null(spec$entry)) num_col(spec$entry) else rep(0, n_input)
    if (any(!ev[!is.na(ev)] %in% c(0, 1))) {
      .ic_stop("MS_INVALID_PARAMETER", sprintf("the event column '%s' must be coded 0/1.", spec$event))
    }
    timing_missing <- is.na(tm) | is.na(ev) | is.na(en)
    dat$ic_time <- tm; dat$ic_event <- ev; dat$ic_entry <- en
    dat$ic_L <- NA_real_; dat$ic_R <- NA_real_
  }
  # ---- predictors ------------------------------------------------------
  varmap <- NULL
  for (i in seq_along(vars)) {
    v <- vars[i]; id <- sprintf("ic_v%02d", i)
    x <- dat[[v]]
    force_cat <- v %in% spec$categorical
    ty <- if (force_cat) "categorical" else {
      tryCatch(classify_variable(x, var_name = v)$type,
               error = function(e) .ic_stop("MS_INVALID_PARAMETER", sprintf(
                 "predictor '%s' is not numeric, logical, character or factor.", v)))
    }
    if (identical(ty, "constant")) {
      .ic_stop("MS_INVALID_PARAMETER", sprintf("predictor '%s' has a single distinct value.", v))
    }
    if (ty %in% c("continuous", "ordinal") && !is.numeric(x)) ty <- "categorical"
    if (identical(ty, "continuous")) {
      dat[[id]] <- as.numeric(x)
      varmap <- rbind(varmap, data.frame(var = v, id = id, type = "continuous", ref = NA_character_,
                                         levels = NA_character_, stringsAsFactors = FALSE))
    } else {
      xc <- as.character(x)
      xc[!nzchar(trimws(xc))] <- NA_character_
      lvx <- if (is.factor(x)) levels(x)[levels(x) %in% xc] else .ic_sort_values(xc)
      ref <- spec$predictor_ref[v]
      if (!is.na(ref) && length(ref)) {
        if (!ref %in% lvx) {
          .ic_stop("MS_INVALID_PARAMETER", sprintf(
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
  cc <- !timing_missing & stats::complete.cases(dat[, varmap$id, drop = FALSE])
  list(data = dat, cc = cc, varmap = varmap, n_input = n_input, n_complete = sum(cc),
       n_timing_missing = sum(timing_missing))
}

# fixed-width prefix lookup: coefficient name -> (variable, level)
ic_split_coef <- function(cn, varmap) {
  out <- data.frame(var = NA_character_, id = NA_character_, level = NA_character_, stringsAsFactors = FALSE)
  out <- out[rep(1, length(cn)), , drop = FALSE]
  for (i in seq_along(cn)) {
    k <- match(substr(cn[i], 1, 6), varmap$id)
    if (is.na(k)) next
    out$var[i] <- varmap$var[k]; out$id[i] <- varmap$id[k]
    out$level[i] <- if (identical(varmap$type[k], "continuous")) NA_character_ else substring(cn[i], 7)
  }
  out
}

ic_rhs <- function(ids) if (length(ids)) paste(ids, collapse = " + ") else "1"

# Surv() arguments for the engines that take NA-coded censoring (survreg).
ic_surv_na <- function(d) {
  L <- d$ic_L; R <- d$ic_R
  L[!is.na(L) & L <= 0 & is.finite(R) & L < R] <- NA_real_   # left-censored: (0, R]
  R[is.infinite(R)] <- NA_real_                               # right-censored
  list(L = L, R = R)
}

# ------------------------------------------------------------- interval data ---

# Classification of every row: "exact", "right", "left", "interval".
ic_row_type <- function(L, R) {
  ifelse(L == R, "exact", ifelse(is.infinite(R), "right", ifelse(L <= 0, "left", "interval")))
}

# Midpoint imputation. Exact times stay; right-censored times are the left
# endpoint (event = 0); a left-censored time is R / 2; an interval is its
# midpoint. Returns time and event.
ic_midpoint <- function(L, R) {
  tp <- ic_row_type(L, R)
  time <- ifelse(tp == "exact", L, ifelse(tp == "right", L, (L + R) / 2))
  list(time = time, event = as.integer(tp != "right"), type = tp)
}

# ---------------------------------------------------------- Turnbull NPMLE ---

# Dense rank of the sort keys (value, tie code) so interval containment is an
# integer comparison. Tie codes: exact left point -1, right point 0, open left
# point 1 (an observation (L, R] has its left point just AFTER L).
.ic_key_rank <- function(v, code, all_v, all_c) {
  o <- order(all_v, all_c)
  sv <- all_v[o]; sc <- all_c[o]
  new <- c(TRUE, sv[-1] != sv[-length(sv)] | sc[-1] != sc[-length(sc)])
  rk <- cumsum(new)
  # position of each queried key among the sorted unique keys
  uk_v <- sv[new]; uk_c <- sc[new]
  idx <- match(paste(v, code), paste(uk_v, uk_c))
  rk[new][idx]
}

#' Turnbull non-parametric maximum likelihood estimator.
#'
#' Innermost intervals are the intervals between a left endpoint and the next
#' right endpoint in the pooled ordered set of endpoints; all NPMLE mass sits
#' inside them. The mass is found by the EM algorithm (self-consistency).
#' Rows with identical (L, R) are collapsed to counts for speed.
ic_turnbull <- function(L, R, tol = 1e-10, maxit = 50000L) {
  n <- length(L)
  exact <- L == R
  lcode <- ifelse(exact, -1, 1)
  all_v <- c(L, R); all_c <- c(lcode, rep(0, n))
  typ <- c(rep("L", n), rep("R", n))
  o <- order(all_v, all_c, typ == "R")        # at a tied key a left point precedes a right one
  sv <- all_v[o]; sc <- all_c[o]; st <- typ[o]
  k <- which(st[-length(st)] == "L" & st[-1] == "R")
  q <- sv[k]; qc <- sc[k]; r <- sv[k + 1]; rc <- sc[k + 1]
  ## unique pairs (guards a pathological tie pattern)
  u <- !duplicated(paste(q, qc, r, rc))
  q <- q[u]; qc <- qc[u]; r <- r[u]; rc <- rc[u]
  m <- length(q)
  # collapse identical observations
  key <- paste(L, R)
  uk <- !duplicated(key)
  cnt <- as.numeric(table(factor(key, levels = key[uk])))
  Lu <- L[uk]; Ru <- R[uk]; ex_u <- exact[uk]
  Lc <- ifelse(ex_u, -1, 1)
  # containment of innermost interval j in observation i:
  #   key(L_i) <= key(q_j)  and  key(r_j) <= key(R_i)
  keys_v <- c(Lu, Ru, q, r); keys_c <- c(Lc, rep(0, length(Ru)), qc, rc)
  nu <- length(Lu)
  rk <- .ic_key_rank(keys_v, keys_c, keys_v, keys_c)
  rkL <- rk[seq_len(nu)]; rkR <- rk[nu + seq_len(nu)]
  rkq <- rk[2 * nu + seq_len(m)]; rkr <- rk[2 * nu + m + seq_len(m)]
  A <- outer(seq_len(nu), seq_len(m), function(i, j) (rkL[i] <= rkq[j]) & (rkr[j] <= rkR[i])) * 1
  if (any(rowSums(A) == 0)) {
    .ic_stop("MS_MODEL_FAILED", "an observation contains no innermost interval; the Turnbull algorithm cannot start.")
  }
  p <- rep(1 / m, m); it <- 0L; delta <- Inf
  N <- sum(cnt)
  repeat {
    it <- it + 1L
    w <- as.vector(A %*% p)
    pn <- p * as.vector(crossprod(A, cnt / w)) / N
    delta <- max(abs(pn - p)); p <- pn
    if (delta < tol || it >= maxit) break
  }
  w <- as.vector(A %*% p)
  loglik <- sum(cnt * log(w))
  rep_pt <- ifelse(is.finite(r), ifelse(q == r, r, (q + r) / 2), q)
  list(q = q, r = r, mass = p, rep = rep_pt, m = m, n = n, iterations = it, delta = delta,
       converged = delta < tol, loglik = loglik, qkey = rkq, rkey = rkr,
       exact_j = (q == r))
}

#' Survival at a time from a Turnbull fit.
#'   est   : the survfit convention (mass at the interval representative point)
#'   lower : S(t) if every mass that could have failed by t had
#'   upper : S(t) if only the mass that has certainly failed by t had
#' est lies between lower and upper; lower == upper when t is outside every
#' Turnbull interval.
ic_turnbull_surv <- function(fit, times) {
  vapply(times, function(t) {
    sure <- fit$r <= t
    poss <- fit$q < t | sure
    est <- fit$rep <= t
    c(est = 1 - sum(fit$mass[est]), lower = 1 - sum(fit$mass[poss]), upper = 1 - sum(fit$mass[sure]))
  }, numeric(3))
}

# survival::survfit as the second engine. Returns the largest absolute
# difference between 1 - S at survfit's own time points and the cumulative
# Turnbull mass up to the innermost interval holding each time point.
ic_crosscheck_survfit <- function(L, R, fit) {
  # survfit treats every interval as CLOSED; this module (like icenReg) takes an
  # interval-censored time as lying in the half-open (L, R]. Moving each open
  # left end up by a negligible epsilon makes the two likelihoods identical.
  fin <- c(L, R[is.finite(R)])
  eps <- 1e-6 * max(1, diff(range(fin)))
  Lq <- ifelse(L == R, L, L + eps)
  sa <- ic_surv_na(data.frame(ic_L = Lq, ic_R = R))
  sa$L[L <= 0 & is.finite(R)] <- NA_real_
  sf <- tryCatch(survival::survfit(survival::Surv(sa$L, sa$R, type = "interval2") ~ 1),
                 error = function(e) NULL)
  if (is.null(sf)) return(list(ok = FALSE, max_abs = NA_real_, note = "survival::survfit could not fit the interval-censored data"))
  # Compare the two cumulative-mass sequences without relying on where survfit
  # puts its representative points: every cumulative value one engine reports
  # at a positive-mass step must be found (within the tolerance) in the other.
  o <- order(fit$q, fit$r)
  # survfit reports no step for the tail interval (T_last, Inf): leave it out
  mine <- cumsum(fit$mass[o])[fit$mass[o] > 1e-8 & is.finite(fit$r[o])]
  theirs <- 1 - sf$surv
  dstep <- c(theirs[1], diff(theirs)); theirs <- theirs[dstep > 1e-8]
  if (!length(theirs) || !length(mine)) return(list(ok = FALSE, max_abs = NA_real_, note = "no positive-mass step to compare"))
  d1 <- max(vapply(theirs, function(v) min(abs(v - mine)), numeric(1)))
  d2 <- max(vapply(mine, function(v) min(abs(v - theirs)), numeric(1)))
  list(ok = TRUE, max_abs = max(d1, d2), note = NA_character_, n_points = length(sf$time))
}

# ---------------------------------------------------- group NPMLE + survival ---

#' NPMLE by group (or pooled when group is NULL) and survival at fixed times,
#' with percentile bootstrap intervals for the survfit-convention estimate.
ic_npmle_groups <- function(d, group = NULL, times, n_boot = 200L, alpha = 0.05, seed = 1L) {
  lv <- if (is.null(group)) "All participants" else levels(group)
  fits <- list(); rows <- list()
  set.seed(seed)
  for (g in lv) {
    idx <- if (is.null(group)) seq_len(nrow(d)) else which(group == g)
    L <- d$ic_L[idx]; R <- d$ic_R[idx]
    fit <- ic_turnbull(L, R)
    fits[[g]] <- c(fit, list(n = length(idx), n_events = sum(is.finite(R))))
    sv <- ic_turnbull_surv(fit, times)
    boot <- matrix(NA_real_, n_boot, length(times))
    for (b in seq_len(n_boot)) {
      ib <- sample.int(length(idx), replace = TRUE)
      fb <- tryCatch(ic_turnbull(L[ib], R[ib], tol = 1e-8, maxit = 5000L), error = function(e) NULL)
      if (!is.null(fb)) boot[b, ] <- ic_turnbull_surv(fb, times)["est", ]
    }
    qs <- apply(boot, 2, function(x) if (sum(is.finite(x)) >= 20) stats::quantile(x, c(alpha / 2, 1 - alpha / 2), na.rm = TRUE, names = FALSE)
                                     else c(NA_real_, NA_real_))
    rows[[g]] <- data.frame(group = g, time = times, n = length(idx), surv = sv["est", ],
                            ci_low = qs[1, ], ci_high = qs[2, ], bound_low = sv["lower", ],
                            bound_high = sv["upper", ], stringsAsFactors = FALSE)
  }
  list(fits = fits, table = do.call(rbind, rows), n_boot = n_boot, levels = lv)
}

# ---------------------------------------------------- generalised log-rank ---

#' Sun (1996) score for the proportional hazards model, evaluated at the
#' pooled NPMLE (the null), one value per observation. For an observation
#' known to lie in (L, R] it is
#'   [ Lambda(R) S(R) - Lambda(L) S(L) ] / [ S(L) - S(R) ],  Lambda = -log S.
#' It reduces to the ordinary log-rank (martingale-residual) score for exact
#' and right-censored data.
ic_logrank_scores <- function(L, R, fit) {
  # S just after / just before an endpoint, from the innermost-interval masses:
  #   P(T > L) for an open-left (L, R] observation and P(T >= L) for an exact time
  #   P(T > R) for the right end
  S_L <- vapply(seq_along(L), function(i) {
    if (L[i] == R[i]) sum(fit$mass[fit$q >= L[i]])
    else sum(fit$mass[fit$q > L[i] | (fit$q == L[i] & !fit$exact_j)])
  }, numeric(1))
  S_R <- vapply(seq_along(R), function(i) {
    if (is.infinite(R[i])) 0 else sum(fit$mass[fit$q > R[i] | (fit$q == R[i] & !fit$exact_j)])
  }, numeric(1))
  term <- function(S) ifelse(S > 1e-12, -log(S) * S, 0)
  den <- S_L - S_R
  den[den < 1e-12] <- NA_real_
  (term(S_R) - term(S_L)) / den
}

# Permutation reference distribution for the score statistic T = sum_g n_g
# (mean_g - mean)^2 (Fay and Shih 1998). Returns the chi-square-scaled
# statistic and the permutation P.
ic_score_perm_test <- function(U, group, n_perm = 2000L, seed = 1L) {
  ok <- is.finite(U)
  U <- U[ok]; g <- droplevels(factor(group[ok]))
  K <- nlevels(g); n <- length(U)
  if (K < 2) .ic_stop("MS_MODEL_FAILED", "fewer than two groups with data; the group test needs at least two.")
  stat_fun <- function(gg) {
    mg <- tapply(U, gg, mean); ng <- as.numeric(table(gg))
    sum(ng * (mg - mean(U))^2)
  }
  s2 <- stats::var(U)
  t_obs <- stat_fun(g)
  set.seed(seed)
  t_perm <- vapply(seq_len(n_perm), function(b) stat_fun(g[sample.int(n)]), numeric(1))
  p <- (1 + sum(t_perm >= t_obs - 1e-12)) / (n_perm + 1)
  list(statistic = t_obs / s2, df = K - 1L, p_value = p, n_perm = n_perm, n = n, groups = K,
       p_asymptotic = stats::pchisq(t_obs / s2, K - 1L, lower.tail = FALSE))
}

# Last-resort permutation test on the group NPMLEs: integrated squared
# difference between each group curve and the pooled curve over the observed
# follow-up (an L2 distance on the survival scale).
ic_l2_perm_test <- function(L, R, group, n_perm = 1000L, seed = 1L) {
  g <- droplevels(factor(group)); K <- nlevels(g)
  if (K < 2) .ic_stop("MS_MODEL_FAILED", "fewer than two groups with data; the group test needs at least two.")
  fin <- c(L, R[is.finite(R)]); tmax <- max(fin)
  grid <- seq(0, tmax, length.out = 200)
  curve <- function(idx) {
    f <- ic_turnbull(L[idx], R[idx], tol = 1e-8, maxit = 5000L)
    ic_turnbull_surv(f, grid)["est", ]
  }
  stat_fun <- function(gg) {
    pooled <- curve(seq_along(L)); tot <- 0
    for (lv in levels(gg)) { idx <- which(gg == lv); tot <- tot + length(idx) * mean((curve(idx) - pooled)^2) }
    tot * tmax
  }
  t_obs <- stat_fun(g)
  set.seed(seed)
  t_perm <- vapply(seq_len(n_perm), function(b) stat_fun(g[sample.int(length(g))]), numeric(1))
  list(statistic = t_obs, df = NA_integer_, p_value = (1 + sum(t_perm >= t_obs)) / (n_perm + 1),
       n_perm = n_perm, n = length(L), groups = K, p_asymptotic = NA_real_)
}

#' Group comparison with the typed fallback chain:
#'   1. interval::ictest   (when the interval package is installed)
#'   2. built-in generalised log-rank score test with a permutation reference
#'   3. permutation test on the NPMLE (L2 distance), if the score cannot be built
#' Every step that is skipped or fails leaves a typed note.
ic_group_test <- function(d, group, n_perm = 2000L, seed = 1L) {
  notes <- character(0)
  L <- d$ic_L; R <- d$ic_R
  if (ic_pkg_ok("interval")) {
    res <- tryCatch({
      df <- data.frame(ic_L = ifelse(L <= 0, NA_real_, L), ic_R = ifelse(is.infinite(R), NA_real_, R), g = group)
      it <- interval::ictest(survival::Surv(ic_L, ic_R, type = "interval2") ~ g, data = df, scores = "logrank1")
      list(method = "generalised log-rank test (Sun 1996) via interval::ictest",
           statistic = as.numeric(it$statistic), df = nlevels(group) - 1L,
           p_value = as.numeric(it$p.value), n_perm = NA_integer_, n = length(L), groups = nlevels(group),
           p_asymptotic = as.numeric(it$p.value), link = "interval::ictest")
    }, error = function(e) {
      notes <<- c(notes, sprintf("MS_MODEL_FAILED: interval::ictest failed (%s); the built-in score test was used.", conditionMessage(e)))
      NULL })
    if (!is.null(res)) return(c(res, list(notes = notes)))
  } else {
    notes <- c(notes, "MS_MISSING_PACKAGE: the 'interval' package is not installed; the built-in generalised log-rank score test was used. (icenReg exports no Sun 1996 test, so it is not a link in this chain.)")
  }
  res <- tryCatch({
    fit <- ic_turnbull(L, R)
    U <- ic_logrank_scores(L, R, fit)
    if (sum(is.finite(U)) < 10) stop("fewer than 10 finite scores")
    out <- ic_score_perm_test(U, group, n_perm = n_perm, seed = seed)
    c(list(method = "generalised log-rank score test (Sun 1996) at the pooled Turnbull estimate, with a permutation P value (Fay and Shih 1998)",
           link = "built-in score permutation"), out)
  }, error = function(e) {
    notes <<- c(notes, sprintf("MS_MODEL_FAILED: the score permutation test failed (%s); the NPMLE permutation test was used.", conditionMessage(e)))
    NULL })
  if (!is.null(res)) return(c(res, list(notes = notes)))
  out <- ic_l2_perm_test(L, R, group, n_perm = min(n_perm, 500L), seed = seed)
  c(list(method = "permutation test on the group Turnbull estimates (integrated squared difference)",
         link = "NPMLE permutation"), out, list(notes = notes))
}

# -------------------------------------------------------- regression tidying ---

# Wald table from a named coefficient vector (log-hazard or log-time scale).
ic_tidy_beta <- function(beta, V, varmap, alpha, tier, engine, measure, scale_note = NA_character_) {
  keep <- names(beta)[grepl("^ic_v[0-9]{2}", names(beta))]
  sp <- ic_split_coef(keep, varmap)
  se <- sqrt(diag(V)[keep])
  w <- ic_wald(unname(beta[keep]), unname(se), alpha)
  data.frame(tier = tier, engine = engine, measure = measure, var = sp$var, id = sp$id, level = sp$level,
             est = w$est, se = w$se, ratio = w$ratio, ci_low = w$ci_low, ci_high = w$ci_high,
             stat = w$stat, p_value = w$p_value, stringsAsFactors = FALSE)
}

# ---------------------------------------------------------- parametric fits ---

IC_DISTS <- c(weibull = "Weibull", lognormal = "Lognormal", loglogistic = "Loglogistic")
IC_DIST_PROSE <- c(weibull = "Weibull", lognormal = "lognormal", loglogistic = "loglogistic")

ic_fit_survreg <- function(ids, d, dist) {
  sa <- ic_surv_na(d)
  dd <- d; dd$.ic_Ls <- sa$L; dd$.ic_Rs <- sa$R
  fml <- stats::as.formula(sprintf("survival::Surv(.ic_Ls, .ic_Rs, type = \"interval2\") ~ %s", ic_rhs(ids)))
  fit <- tryCatch(survival::survreg(fml, data = dd, dist = dist, control = survival::survreg.control(maxiter = 100)),
                  error = function(e) e)
  if (inherits(fit, "error")) return(list(ok = FALSE, dist = dist, note = conditionMessage(fit)))
  if (!all(is.finite(stats::coef(fit))) || !all(is.finite(diag(stats::vcov(fit))))) {
    return(list(ok = FALSE, dist = dist, note = "the likelihood did not give finite estimates and standard errors (possible separation)"))
  }
  list(ok = TRUE, dist = dist, fit = fit, aic = stats::AIC(fit), loglik = as.numeric(stats::logLik(fit)),
       npar = length(stats::coef(fit)) + 1L, scale = fit$scale, note = NA_character_)
}

# Weibull PH re-parameterisation: log HR = -b / sigma with the delta-method
# variance over (b, log sigma). survreg's vcov carries Log(scale) as its last row.
ic_tidy_weibull_ph <- function(rec, varmap, alpha, tier) {
  fit <- rec$fit; b <- stats::coef(fit); V <- stats::vcov(fit); sg <- fit$scale
  keep <- names(b)[grepl("^ic_v[0-9]{2}", names(b))]
  ls_name <- grep("^Log\\(scale\\)$", rownames(V), value = TRUE)
  if (length(ls_name) != 1) ls_name <- rownames(V)[nrow(V)]
  est <- -b[keep] / sg
  se <- vapply(keep, function(k) {
    g <- c(-1 / sg, b[[k]] / sg)
    Vs <- V[c(k, ls_name), c(k, ls_name)]
    sqrt(as.numeric(t(g) %*% Vs %*% g))
  }, numeric(1))
  sp <- ic_split_coef(keep, varmap)
  w <- ic_wald(unname(est), unname(se), alpha)
  data.frame(tier = tier, engine = "weibull_ph", measure = "HR", var = sp$var, id = sp$id, level = sp$level,
             est = w$est, se = w$se, ratio = w$ratio, ci_low = w$ci_low, ci_high = w$ci_high,
             stat = w$stat, p_value = w$p_value, stringsAsFactors = FALSE)
}

ic_tidy_survreg_tr <- function(rec, varmap, alpha, tier, engine) {
  fit <- rec$fit; b <- stats::coef(fit); V <- stats::vcov(fit)
  ic_tidy_beta(b, V, varmap, alpha, tier, engine, "TR")
}

# ------------------------------------------------- semi-parametric (icenReg) ---

ic_fit_sp <- function(ids, d, n_boot, seed) {
  sa <- ic_surv_na(d)
  dd <- d
  dd$.ic_Ls <- ifelse(is.na(sa$L) & !is.na(sa$R), 0, sa$L)
  dd$.ic_Rs <- sa$R
  fml <- stats::as.formula(sprintf("survival::Surv(.ic_Ls, .ic_Rs, type = \"interval2\") ~ %s", ic_rhs(ids)))
  set.seed(seed)
  fit <- tryCatch(suppressWarnings(icenReg::ic_sp(fml, data = dd, model = "ph", bs_samples = n_boot)),
                  error = function(e) e)
  if (inherits(fit, "error")) return(list(ok = FALSE, note = conditionMessage(fit)))
  b <- stats::coef(fit); V <- stats::vcov(fit)
  if (!all(is.finite(b)) || !all(is.finite(V))) {
    return(list(ok = FALSE, note = "the semi-parametric fit returned non-finite estimates or bootstrap variances"))
  }
  list(ok = TRUE, fit = fit, beta = b, V = V, llk = fit$llk, n_boot = n_boot, note = NA_character_)
}

# ------------------------------------------------------- midpoint Cox (IC-04) ---

ic_fit_midpoint_cox <- function(ids, d) {
  mp <- ic_midpoint(d$ic_L, d$ic_R)
  dd <- d; dd$.ic_t <- mp$time; dd$.ic_e <- mp$event
  fml <- stats::as.formula(sprintf("survival::Surv(.ic_t, .ic_e) ~ %s", ic_rhs(ids)))
  fit <- tryCatch(survival::coxph(fml, data = dd, ties = "efron"), error = function(e) e)
  if (inherits(fit, "error")) return(list(ok = FALSE, note = conditionMessage(fit)))
  list(ok = TRUE, fit = fit, beta = stats::coef(fit), V = stats::vcov(fit), note = NA_character_)
}

# ------------------------------------------------- left truncation (entry) ---

ic_fit_cox_entry <- function(ids, d, use_entry = TRUE) {
  dd <- d
  fml <- if (use_entry) stats::as.formula(sprintf("survival::Surv(ic_entry, ic_time, ic_event) ~ %s", ic_rhs(ids)))
         else stats::as.formula(sprintf("survival::Surv(ic_time, ic_event) ~ %s", ic_rhs(ids)))
  fit <- tryCatch(survival::coxph(fml, data = dd, ties = "efron"), error = function(e) e)
  if (inherits(fit, "error")) return(list(ok = FALSE, note = conditionMessage(fit)))
  list(ok = TRUE, fit = fit, beta = stats::coef(fit), V = stats::vcov(fit), note = NA_character_)
}

# Number at risk after delayed entry: a subject is at risk at t when
# entry < t <= time (counting-process convention).
ic_risk_set <- function(entry, time, t) sum(entry < t & time >= t)

# Kaplan-Meier with delayed entry, by group, survival at fixed times.
ic_km_entry <- function(d, group = NULL, times, alpha = 0.05) {
  lv <- if (is.null(group)) "All participants" else levels(group)
  rows <- list(); curves <- list()
  for (g in lv) {
    idx <- if (is.null(group)) seq_len(nrow(d)) else which(group == g)
    sf <- survival::survfit(survival::Surv(d$ic_entry[idx], d$ic_time[idx], d$ic_event[idx]) ~ 1,
                            conf.int = 1 - alpha)
    sm <- summary(sf, times = times, extend = TRUE)
    rows[[g]] <- data.frame(group = g, time = times, n = length(idx),
                            n_events = sum(d$ic_event[idx]),
                            n_risk = vapply(times, function(t) ic_risk_set(d$ic_entry[idx], d$ic_time[idx], t), numeric(1)),
                            surv = sm$surv, ci_low = sm$lower, ci_high = sm$upper, stringsAsFactors = FALSE)
    curves[[g]] <- data.frame(group = g, time = c(0, sf$time), surv = c(1, sf$surv), stringsAsFactors = FALSE)
  }
  list(table = do.call(rbind, rows), curves = do.call(rbind, curves), levels = lv)
}

# Default evaluation times for the interval layout: the quartiles of the finite
# right end points, snapped to the nearest right end point of a Turnbull
# interval, where the survival function is identified by the data.
ic_default_times_ic <- function(R, fit) {
  x <- R[is.finite(R)]
  q <- stats::quantile(x, c(0.25, 0.5, 0.75), names = FALSE)
  cand <- sort(unique(fit$r[is.finite(fit$r)]))
  tt <- unique(vapply(q, function(v) cand[which.min(abs(cand - v))], numeric(1)))
  tt[tt > 0]
}

# default evaluation times: the quartiles of the observed finite follow-up
ic_default_times <- function(x) {
  x <- x[is.finite(x) & x > 0]
  if (!length(x)) return(1)
  q <- stats::quantile(x, c(0.25, 0.5, 0.75), names = FALSE)
  mag <- 10^floor(log10(max(q)))
  tt <- unique(round(q / (mag / 2)) * (mag / 2))
  tt <- tt[tt > 0]
  if (!length(tt)) unique(signif(q, 2)) else tt
}

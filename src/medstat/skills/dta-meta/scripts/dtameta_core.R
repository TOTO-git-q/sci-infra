#!/usr/bin/env Rscript
# dtameta_core.R -- estimation kernel for the dta-meta module: bivariate
# random-effects meta-analysis of diagnostic test accuracy (Reitsma 2005;
# Chu and Cole 2006 exact binomial formulation), the quantities derived from
# the bivariate parameters (likelihood ratios, diagnostic odds ratio, HSROC
# parameters after Harbord 2007, confidence and prediction regions), the
# threshold-effect check and the one-covariate meta-regression.
#
# This file holds estimation only. Rules live in dtameta_qc.R, tables, figures
# and drafted prose in dtameta_report.R, the command line in run_dtameta.R.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 1).
#
# Conventions used throughout
#   * Parameters are on the logit scale and ordered (sensitivity, specificity):
#       beta = c(se = logit sensitivity, sp = logit specificity)
#     V is the covariance matrix of beta (estimation uncertainty); Sigma is the
#     2 x 2 between-study covariance matrix of the study-level logit values.
#   * mada::reitsma() works on (logit sensitivity, logit false-positive rate);
#     dm_fit_mada() converts it to the (se, sp) parameterisation by flipping
#     the sign of every false-positive-rate coefficient, so both engines return
#     the same object.
#   * The glmer fit is the exact binomial likelihood and NEVER receives a
#     continuity correction. mada adds 0.5 to the four cells of a study that
#     has a zero cell (correction.control = "single"); that is intrinsic to its
#     normal approximation of the within-study variance.

# ------------------------------------------------------------------ errors ---

.dm_stop <- function(code, msg) {
  stop(structure(class = c("dtameta_error", "error", "condition"),
                 list(message = sprintf("%s: %s", code, msg), call = NULL,
                      dtameta_code = code)))
}

.dm_num <- function(x) suppressWarnings(as.numeric(x))

`%||%` <- function(a, b) {
  if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
}

# A package can be declared missing through MEDSTAT_DTAMETA_SIMULATE_MISSING (a
# comma-separated list). The smoke test uses this to exercise the typed
# dependency paths and the glmer-primary route on a platform where mada is in
# fact installed.
dm_pkg_ok <- function(pkg) {
  sim <- trimws(unlist(strsplit(Sys.getenv("MEDSTAT_DTAMETA_SIMULATE_MISSING", ""), ",", fixed = TRUE)))
  if (pkg %in% sim) return(FALSE)
  requireNamespace(pkg, quietly = TRUE)
}

dm_require <- function(pkgs, why = NULL) {
  miss <- pkgs[!vapply(pkgs, dm_pkg_ok, logical(1))]
  if (length(miss)) {
    .dm_stop("MS_MISSING_PACKAGE", sprintf(
      "the %s package%s required%s is not installed. Install with install.packages(%s).",
      paste(sprintf("'%s'", miss), collapse = ", "), if (length(miss) > 1) "s" else "",
      if (is.null(why)) "" else paste0(" for ", why),
      paste(sprintf("'%s'", miss), collapse = ", ")))
  }
  invisible(TRUE)
}

# --------------------------------------------------------------- arguments ---

dm_parse_args <- function(argv) {
  out <- list(); seen <- character(0); i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) {
      .dm_stop("MS_INVALID_PARAMETER",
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
      .dm_stop("MS_INVALID_PARAMETER", sprintf("--%s was given more than once.", key))
    }
    seen <- c(seen, key); out[[key]] <- val
  }
  out
}

# "a=x;b=y" -> c(a = "x", b = "y"); empty input gives an empty named vector.
dm_parse_kv <- function(x, what = "value") {
  if (is.null(x) || !nzchar(trimws(x))) return(stats::setNames(character(0), character(0)))
  v <- trimws(unlist(strsplit(x, ";", fixed = TRUE)))
  v <- v[nzchar(v)]
  parts <- regmatches(v, regexpr("=", v, fixed = TRUE), invert = TRUE)
  if (any(vapply(parts, length, integer(1)) != 2)) {
    .dm_stop("MS_INVALID_PARAMETER",
             sprintf("expected %s as 'name=value;name2=value2'; got '%s'.", what, x))
  }
  stats::setNames(trimws(vapply(parts, `[`, character(1), 2)),
                  trimws(vapply(parts, `[`, character(1), 1)))
}

dm_read_labels <- function(x) {
  if (is.null(x) || !nzchar(x)) return(stats::setNames(character(0), character(0)))
  if (file.exists(x)) {
    d <- utils::read.csv(x, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
    nm <- tolower(names(d))
    vi <- which(nm %in% c("variable", "var", "name"))
    li <- which(nm %in% c("label", "labels"))
    if (!length(vi) || !length(li)) {
      .dm_stop("MS_INVALID_PARAMETER", "--labels file needs 'variable' and 'label' columns.")
    }
    return(stats::setNames(as.character(d[[li[1]]]), as.character(d[[vi[1]]])))
  }
  dm_parse_kv(x, "labels")
}

# Reader-facing label with a tidied fallback (never a raw snake_case name).
dm_label <- function(labels, key, default = NULL) {
  if (!is.null(labels) && key %in% names(labels)) return(unname(labels[[key]]))
  if (!is.null(default)) return(default)
  k <- gsub("[_.]+", " ", key)
  paste0(toupper(substring(k, 1, 1)), substring(k, 2))
}

dm_read_data <- function(path) {
  if (!file.exists(path)) .dm_stop("MS_FILE_NOT_FOUND", path)
  d <- if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    readRDS(path)
  } else {
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                    na.strings = c("NA", ""), fileEncoding = "UTF-8")
  }
  if (!is.data.frame(d) || !nrow(d)) .dm_stop("MS_EMPTY_DATA", sprintf("%s has no rows.", path))
  as.data.frame(d, stringsAsFactors = FALSE)
}

dm_hash <- function(x) {
  s <- paste(utils::capture.output(utils::str(x, max.level = 3, list.len = 200)), collapse = "|")
  b <- as.integer(charToRaw(s)); h <- 5381
  for (v in b) h <- (h * 33 + v) %% 4294967296
  sprintf("%08x", as.integer(h %% 2147483647))
}

# -------------------------------------------------------------------- data ---

#' Validate and standardise the per-study 2 x 2 counts.
#'
#' Required columns study, tp, fp, fn, tn (matched case-insensitively). Optional:
#' year, threshold, and the --covariate column. Every count must be a
#' non-negative whole number; every study needs at least one diseased and one
#' non-diseased participant. Nothing is dropped silently.
dm_prepare <- function(dat, covariate = NULL) {
  names(dat) <- trimws(names(dat))
  low <- tolower(names(dat))
  need <- c("study", "tp", "fp", "fn", "tn")
  miss <- need[!need %in% low]
  if (length(miss)) {
    .dm_stop("MS_MISSING_COLUMNS", sprintf(
      "the data must have the columns study, tp, fp, fn, tn; missing: %s.", paste(miss, collapse = ", ")))
  }
  pick <- function(nm) dat[[names(dat)[match(nm, low)]]]
  cnt <- list(); for (k in c("tp", "fp", "fn", "tn")) cnt[[k]] <- .dm_num(pick(k))
  for (k in names(cnt)) {
    v <- cnt[[k]]
    if (any(is.na(v))) .dm_stop("MS_INVALID_INPUT", sprintf(
      "column '%s' has a missing or non-numeric value (row %s). Every study needs all four counts.",
      k, paste(utils::head(which(is.na(v)), 5), collapse = ", ")))
    if (any(v < 0) || any(abs(v - round(v)) > 1e-9)) .dm_stop("MS_INVALID_INPUT", sprintf(
      "column '%s' must hold non-negative whole numbers (row %s).", k,
      paste(utils::head(which(v < 0 | abs(v - round(v)) > 1e-9), 5), collapse = ", ")))
  }
  study_raw <- trimws(as.character(pick("study")))
  if (any(is.na(study_raw) | !nzchar(study_raw))) .dm_stop("MS_INVALID_INPUT", "every row needs a non-empty study name.")
  tp <- as.integer(round(cnt$tp)); fp <- as.integer(round(cnt$fp))
  fn <- as.integer(round(cnt$fn)); tn <- as.integer(round(cnt$tn))
  bad <- which(tp + fn == 0 | tn + fp == 0)
  if (length(bad)) .dm_stop("MS_INVALID_INPUT", sprintf(
    "study %s has no diseased (tp + fn = 0) or no non-diseased (tn + fp = 0) participants, so it cannot contribute to both sensitivity and specificity.",
    paste(sprintf("'%s'", study_raw[bad]), collapse = ", ")))
  dup <- unique(study_raw[duplicated(study_raw)])
  study <- study_raw
  if (length(dup)) {
    for (d in dup) {
      ix <- which(study_raw == d); study[ix] <- paste0(d, " (", seq_along(ix), ")")
    }
  }
  out <- data.frame(study = study, tp = tp, fp = fp, fn = fn, tn = tn,
                    n_dis = tp + fn, n_nodis = tn + fp, stringsAsFactors = FALSE)
  out$n <- out$n_dis + out$n_nodis
  yr <- if ("year" %in% low) .dm_num(pick("year")) else rep(NA_real_, nrow(out))
  out$year <- yr
  out$threshold <- if ("threshold" %in% low) .dm_num(pick("threshold")) else rep(NA_real_, nrow(out))
  out$covariate <- NA_character_
  if (!is.null(covariate)) {
    if (!covariate %in% names(dat)) .dm_stop("MS_MISSING_COLUMNS", sprintf("--covariate '%s' is not a column of the data.", covariate))
    out$covariate <- as.character(dat[[covariate]])
    out$covariate[!nzchar(trimws(out$covariate))] <- NA_character_
  }
  out$zero_cell <- out$tp == 0 | out$fp == 0 | out$fn == 0 | out$tn == 0
  out$row_in_file <- seq_len(nrow(out))
  list(data = out, duplicated_names = dup, has_year = any(is.finite(yr)),
       has_threshold = any(is.finite(out$threshold)))
}

.dm_wilson <- function(x, n, alpha = 0.05) {
  z <- stats::qnorm(1 - alpha / 2); p <- x / n
  den <- 1 + z^2 / n
  cen <- (p + z^2 / (2 * n)) / den
  hw <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / den
  cbind(lo = pmax(0, cen - hw), hi = pmin(1, cen + hw))
}

#' Per-study sensitivity and specificity for display. A study with any zero
#' cell has 0.5 added to all four cells (Haldane-Anscombe); this display
#' correction never reaches the glmer fit.
dm_study_table <- function(d, alpha = 0.05) {
  cc <- ifelse(d$zero_cell, 0.5, 0)
  tp <- d$tp + cc; fn <- d$fn + cc; fp <- d$fp + cc; tn <- d$tn + cc
  se <- tp / (tp + fn); sp <- tn / (tn + fp)
  ci_se <- .dm_wilson(tp, tp + fn, alpha); ci_sp <- .dm_wilson(tn, tn + fp, alpha)
  data.frame(study = d$study, year = d$year, tp = d$tp, fp = d$fp, fn = d$fn, tn = d$tn,
             n_dis = d$n_dis, n_nodis = d$n_nodis,
             sens = se, sens_lo = ci_se[, "lo"], sens_hi = ci_se[, "hi"],
             spec = sp, spec_lo = ci_sp[, "lo"], spec_hi = ci_sp[, "hi"],
             logit_sens = stats::qlogis(se), logit_fpr = stats::qlogis(1 - sp),
             continuity_corrected = d$zero_cell, stringsAsFactors = FALSE)
}

# ------------------------------------------------------------------ engines ---

.dm_cov01 <- function(cov_chr) {
  lv <- unique(stats::na.omit(cov_chr))
  num <- suppressWarnings(as.numeric(lv))
  lv <- if (!anyNA(num)) lv[order(num)] else sort(lv)
  list(levels = lv, ref = lv[1], other = lv[2],
       x = ifelse(is.na(cov_chr), NA_real_, as.numeric(cov_chr == lv[2])))
}

.dm_collect <- function(expr) {
  w <- character(0)
  val <- withCallingHandlers(expr, warning = function(c) {
    w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning")
  }, message = function(c) invokeRestart("muffleMessage"))
  list(value = val, warnings = unique(w))
}

#' Exact-binomial bivariate GLMM (Chu and Cole 2006): long format, one row per
#' study x (sensitivity, specificity), correlated random effects for the two.
dm_fit_glmer <- function(d, covx = NULL) {
  K <- nrow(d)
  L <- data.frame(sid = factor(rep(seq_len(K), 2)), y = c(d$tp, d$tn),
                  n = c(d$n_dis, d$n_nodis), sens = rep(c(1, 0), each = K),
                  spec = rep(c(0, 1), each = K))
  rhs <- "0 + sens + spec"
  if (!is.null(covx)) { L$dmcov <- rep(covx, 2); rhs <- paste(rhs, "+ sens:dmcov + spec:dmcov") }
  fml <- stats::as.formula(paste("cbind(y, n - y) ~", rhs, "+ (0 + sens + spec | sid)"))
  one <- function(opt) {
    .dm_collect(lme4::glmer(fml, data = L, family = stats::binomial(),
                            control = lme4::glmerControl(optimizer = opt, optCtrl = list(maxfun = 2e5))))
  }
  r <- tryCatch(one("bobyqa"), error = function(e) NULL)
  if (is.null(r)) r <- tryCatch(one("Nelder_Mead"), error = function(e) e)
  if (inherits(r, "error")) .dm_stop("MS_MODEL_FAILED", sprintf("the bivariate GLMM could not be fitted (%s).", conditionMessage(r)))
  fit <- r$value
  beta <- lme4::fixef(fit); nm <- names(beta)
  nm2 <- c(sens = "se", spec = "sp", "sens:dmcov" = "se_cov", "spec:dmcov" = "sp_cov")[nm]
  beta <- stats::setNames(as.numeric(beta), nm2)
  V <- as.matrix(stats::vcov(fit)); dimnames(V) <- list(nm2, nm2)
  vc <- lme4::VarCorr(fit)$sid
  Sig <- matrix(as.numeric(vc), 2, 2, dimnames = list(c("se", "sp"), c("se", "sp")))
  conv_msgs <- tryCatch(fit@optinfo$conv$lme4$messages, error = function(e) NULL)
  warn <- unique(c(r$warnings, conv_msgs))
  list(engine = "glmer", beta = beta, V = V[names(beta), names(beta)], Sigma = Sig,
       singular = isTRUE(lme4::isSingular(fit, tol = 1e-4)),
       converged = !any(grepl("converge|Hessian|gradient", warn, ignore.case = TRUE)),
       warnings = warn, loglik = as.numeric(stats::logLik(fit)), n_studies = K, fit = fit)
}

#' mada::reitsma() (REML, normal-normal approximation to the within-study
#' variance), converted to the (se, sp) parameterisation.
dm_fit_mada <- function(d, covx = NULL) {
  dd <- data.frame(TP = d$tp, FN = d$fn, FP = d$fp, TN = d$tn)
  fml <- cbind(tsens, tfpr) ~ 1
  if (!is.null(covx)) { dd$dmcov <- covx; fml <- cbind(tsens, tfpr) ~ dmcov }
  r <- tryCatch(.dm_collect(mada::reitsma(dd, formula = fml, correction = 0.5,
                                          correction.control = "single", method = "reml")),
                error = function(e) e)
  if (inherits(r, "error")) .dm_stop("MS_MODEL_FAILED", sprintf("mada::reitsma() failed (%s).", conditionMessage(r)))
  fit <- r$value
  cm <- stats::coef(fit); V0 <- as.matrix(stats::vcov(fit))
  cf <- stats::setNames(as.numeric(cm), paste(rep(colnames(cm), each = nrow(cm)), rownames(cm), sep = "."))
  key <- c("tsens.(Intercept)" = "se", "tfpr.(Intercept)" = "sp",
           "tsens.dmcov" = "se_cov", "tfpr.dmcov" = "sp_cov")
  sgn <- c("tsens.(Intercept)" = 1, "tfpr.(Intercept)" = -1, "tsens.dmcov" = 1, "tfpr.dmcov" = -1)
  nm <- names(cf)
  if (!all(nm %in% names(key))) .dm_stop("MS_MODEL_FAILED", sprintf("unexpected mada coefficient names: %s.", paste(nm, collapse = ", ")))
  beta <- stats::setNames(as.numeric(cf) * sgn[nm], key[nm])
  V <- V0[nm, nm] * outer(sgn[nm], sgn[nm]); dimnames(V) <- list(key[nm], key[nm])
  ord <- c("se", "sp", intersect(c("se_cov", "sp_cov"), names(beta)))
  P <- as.matrix(fit$Psi)
  Sig <- matrix(c(P[1, 1], -P[1, 2], -P[1, 2], P[2, 2]), 2, 2, dimnames = list(c("se", "sp"), c("se", "sp")))
  list(engine = "mada", beta = beta[ord], V = V[ord, ord], Sigma = Sig,
       singular = isTRUE(min(eigen(Sig, symmetric = TRUE, only.values = TRUE)$values) < 1e-6 * max(1e-12, max(diag(Sig)))),
       converged = isTRUE(fit$converged), warnings = r$warnings,
       loglik = as.numeric(fit$logLik), n_studies = nrow(d), fit = fit)
}

dm_fit <- function(engine, d, covx = NULL) {
  switch(engine, glmer = dm_fit_glmer(d, covx), mada = dm_fit_mada(d, covx),
         .dm_stop("MS_INVALID_PARAMETER", sprintf("unknown engine '%s'.", engine)))
}

# ----------------------------------------------------------- derived values ---

.dm_rmvn <- function(B, mu, V) {
  ev <- eigen(V, symmetric = TRUE)
  A <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), length(ev$values))
  Z <- matrix(stats::rnorm(B * length(mu)), B, length(mu))
  sweep(Z %*% t(A), 2, mu, "+")
}

#' Pooled sensitivity and specificity, likelihood ratios, diagnostic odds ratio
#' (parametric simulation intervals), marginal prediction intervals, the
#' between-study variance components and the HSROC-equivalent parameters.
dm_pooled <- function(fit, alpha = 0.05, B = 1000L, seed = 20250813) {
  z <- stats::qnorm(1 - alpha / 2)
  mu <- fit$beta[c("se", "sp")]; V <- fit$V[c("se", "sp"), c("se", "sp")]; Sig <- fit$Sigma
  se_hat <- stats::plogis(mu[["se"]]); sp_hat <- stats::plogis(mu[["sp"]])
  s_se <- sqrt(V["se", "se"]); s_sp <- sqrt(V["sp", "sp"])
  sens_ci <- stats::plogis(mu[["se"]] + c(-1, 1) * z * s_se)
  spec_ci <- stats::plogis(mu[["sp"]] + c(-1, 1) * z * s_sp)
  tau_se <- sqrt(max(Sig["se", "se"], 0)); tau_sp <- sqrt(max(Sig["sp", "sp"], 0))
  sens_pi <- stats::plogis(mu[["se"]] + c(-1, 1) * z * sqrt(s_se^2 + tau_se^2))
  spec_pi <- stats::plogis(mu[["sp"]] + c(-1, 1) * z * sqrt(s_sp^2 + tau_sp^2))
  lrp <- se_hat / (1 - sp_hat); lrn <- (1 - se_hat) / sp_hat; dor <- exp(mu[["se"]] + mu[["sp"]])
  set.seed(seed)
  dr <- .dm_rmvn(B, mu, V)
  ss <- stats::plogis(dr[, 1]); pp <- stats::plogis(dr[, 2])
  qs <- function(x) stats::quantile(x, c(alpha / 2, 1 - alpha / 2), names = FALSE, type = 7)
  ci_lrp <- qs(ss / (1 - pp)); ci_lrn <- qs((1 - ss) / pp); ci_dor <- qs(exp(dr[, 1] + dr[, 2]))
  widened <- character(0)
  fixci <- function(est, ci, nm) {
    if (est < ci[1] || est > ci[2]) { widened <<- c(widened, nm); ci <- c(min(ci[1], est), max(ci[2], est)) }
    ci
  }
  ci_lrp <- fixci(lrp, ci_lrp, "LR+"); ci_lrn <- fixci(lrn, ci_lrn, "LR-"); ci_dor <- fixci(dor, ci_dor, "DOR")
  rho <- if (tau_se > 1e-8 && tau_sp > 1e-8) Sig["se", "sp"] / (tau_se * tau_sp) else NA_real_
  # Harbord 2007 equivalences, on the (logit TPR, logit FPR) scale
  sY <- tau_se; sX <- tau_sp; muY <- mu[["se"]]; muX <- -mu[["sp"]]
  r_xy <- if (is.finite(rho)) -rho else NA_real_
  hs <- if (sY > 1e-6 && sX > 1e-6) {
    list(ok = TRUE, beta = log(sX / sY), slope = sY / sX,
         lambda = sqrt(sX / sY) * muY - sqrt(sY / sX) * muX,
         theta = (sqrt(sX / sY) * muY + sqrt(sY / sX) * muX) / 2,
         var_alpha = if (is.finite(r_xy)) 2 * sX * sY * (1 - r_xy) else NA_real_,
         var_theta = if (is.finite(r_xy)) sX * sY * (1 + r_xy) / 2 else NA_real_)
  } else list(ok = FALSE, beta = NA_real_, slope = NA_real_, lambda = NA_real_, theta = NA_real_,
              var_alpha = NA_real_, var_theta = NA_real_)
  list(sens = se_hat, sens_ci = sens_ci, spec = sp_hat, spec_ci = spec_ci,
       sens_pi = sens_pi, spec_pi = spec_pi,
       lr_pos = lrp, lr_pos_ci = ci_lrp, lr_neg = lrn, lr_neg_ci = ci_lrn, dor = dor, dor_ci = ci_dor,
       widened = widened, B = B, seed = seed, alpha = alpha,
       logit_sens = mu[["se"]], logit_spec = mu[["sp"]], se_logit_sens = s_se, se_logit_spec = s_sp,
       tau2_sens = Sig["se", "se"], tau2_spec = Sig["sp", "sp"], tau_sens = tau_se, tau_spec = tau_sp,
       cov_sesp = Sig["se", "sp"], rho = rho, hsroc = hs, V = V, Sigma = Sig)
}

#' Elliptical region around the summary point on the logit scale, mapped to
#' ROC space (x = 1 - specificity, y = sensitivity). `cov` is V (confidence
#' region) or V + Sigma (prediction region).
dm_region <- function(mu, cov, alpha = 0.05, n = 200L) {
  q <- stats::qchisq(1 - alpha, 2)
  ev <- eigen(cov, symmetric = TRUE)
  A <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), 2)
  t <- seq(0, 2 * pi, length.out = n)
  pts <- t(mu + sqrt(q) * A %*% rbind(cos(t), sin(t)))
  data.frame(fpr = 1 - stats::plogis(pts[, 2]), sens = stats::plogis(pts[, 1]))
}

#' HSROC curve implied by the bivariate parameters (Harbord 2007):
#' logit(sens) = mu_se + (sd_se / sd_sp) * (logit(fpr) - logit(fpr_hat)), drawn
#' only over the observed range of false-positive rates.
dm_sroc_curve <- function(pooled, fpr_range, n = 200L) {
  hs <- pooled$hsroc
  if (!isTRUE(hs$ok)) return(NULL)
  lo <- max(min(fpr_range), 1e-4); hi <- min(max(fpr_range), 1 - 1e-4)
  if (!is.finite(lo) || !is.finite(hi) || lo >= hi) return(NULL)
  x <- seq(stats::qlogis(lo), stats::qlogis(hi), length.out = n)
  muY <- pooled$logit_sens; muX <- -pooled$logit_spec
  data.frame(fpr = stats::plogis(x), sens = stats::plogis(muY + hs$slope * (x - muX)))
}

# ------------------------------------------------------------ threshold effect ---

.dm_spearman <- function(x, y) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]
  if (length(x) < 3 || length(unique(x)) < 2 || length(unique(y)) < 2) {
    return(list(rho = NA_real_, p = NA_real_, n = length(x)))
  }
  ties <- anyDuplicated(x) > 0 || anyDuplicated(y) > 0
  ct <- suppressWarnings(stats::cor.test(x, y, method = "spearman", exact = if (ties) FALSE else NULL))
  list(rho = unname(ct$estimate), p = ct$p.value, n = length(x))
}

#' Spearman correlation of logit sensitivity against logit false-positive rate
#' across studies (zero-cell studies use the display-corrected values). A
#' positive correlation is the threshold-effect pattern: studies that call more
#' people positive gain sensitivity and lose specificity.
dm_threshold <- function(st, d, cutoff = 0.6) {
  sp <- .dm_spearman(st$logit_sens, st$logit_fpr)
  out <- list(rho = sp$rho, p = sp$p, n = sp$n, cutoff = cutoff,
              flagged = is.finite(sp$rho) && abs(sp$rho) > cutoff, extra = NULL)
  if (any(is.finite(d$threshold))) {
    a <- .dm_spearman(d$threshold, st$logit_sens); b <- .dm_spearman(d$threshold, st$logit_fpr)
    out$extra <- data.frame(
      comparison = c("Reported threshold vs logit sensitivity", "Reported threshold vs logit false-positive rate"),
      rho = c(a$rho, b$rho), p_value = c(a$p, b$p), n_studies = c(a$n, b$n), stringsAsFactors = FALSE)
  }
  out
}

# ----------------------------------------------------------------- meta-regression ---

#' One binary covariate added to BOTH equations (sensitivity and specificity).
dm_metareg <- function(d, covariate, engine, alpha = 0.05, B = 1000L, seed = 20250813) {
  keep <- !is.na(d$covariate)
  dd <- d[keep, , drop = FALSE]
  cv <- .dm_cov01(dd$covariate)
  if (length(cv$levels) != 2) {
    .dm_stop("MS_INVALID_PARAMETER", sprintf(
      "--covariate must be binary: '%s' has %d distinct non-missing value(s) (%s). Recode to exactly two groups.",
      covariate, length(cv$levels), paste(utils::head(cv$levels, 6), collapse = ", ")))
  }
  fit <- dm_fit(engine, dd, cv$x)
  z <- stats::qnorm(1 - alpha / 2)
  b <- fit$beta; V <- fit$V
  rowfor <- function(nm, what) {
    est <- b[[nm]]; se <- sqrt(V[nm, nm]); p <- 2 * stats::pnorm(-abs(est / se))
    data.frame(outcome = what, log_or = est, se = se, or = exp(est),
               or_lo = exp(est - z * se), or_hi = exp(est + z * se), p_value = p, stringsAsFactors = FALSE)
  }
  coefs <- rbind(rowfor("se_cov", "Sensitivity"), rowfor("sp_cov", "Specificity"))
  cn <- c("se_cov", "sp_cov")
  chi <- as.numeric(t(b[cn]) %*% solve(V[cn, cn]) %*% b[cn])
  p_joint <- stats::pchisq(chi, 2, lower.tail = FALSE)
  # group-specific pooled values and the absolute difference (simulation interval)
  set.seed(seed)
  dr <- .dm_rmvn(B, b[c("se", "sp", "se_cov", "sp_cov")], V[c("se", "sp", "se_cov", "sp_cov"), c("se", "sp", "se_cov", "sp_cov")])
  grp <- function(i_main, i_cov, add) {
    est <- b[[i_main]] + if (add) b[[i_cov]] else 0
    vv <- V[i_main, i_main] + if (add) V[i_cov, i_cov] + 2 * V[i_main, i_cov] else 0
    se <- sqrt(vv); c(stats::plogis(est), stats::plogis(est - z * se), stats::plogis(est + z * se))
  }
  g1s <- grp("se", "se_cov", FALSE); g2s <- grp("se", "se_cov", TRUE)
  g1p <- grp("sp", "sp_cov", FALSE); g2p <- grp("sp", "sp_cov", TRUE)
  qs <- function(x) stats::quantile(x, c(alpha / 2, 1 - alpha / 2), names = FALSE)
  d_se <- stats::plogis(dr[, 1] + dr[, 3]) - stats::plogis(dr[, 1])
  d_sp <- stats::plogis(dr[, 2] + dr[, 4]) - stats::plogis(dr[, 2])
  n1 <- sum(dd$covariate == cv$ref); n2 <- sum(dd$covariate == cv$other)
  groups <- data.frame(
    group = c(cv$ref, cv$other, cv$ref, cv$other),
    measure = c("Sensitivity", "Sensitivity", "Specificity", "Specificity"),
    n_studies = c(n1, n2, n1, n2),
    estimate = c(g1s[1], g2s[1], g1p[1], g2p[1]), ci_low = c(g1s[2], g2s[2], g1p[2], g2p[2]),
    ci_high = c(g1s[3], g2s[3], g1p[3], g2p[3]), stringsAsFactors = FALSE)
  diffs <- data.frame(measure = c("Sensitivity", "Specificity"),
                      difference = c(g2s[1] - g1s[1], g2p[1] - g1p[1]),
                      ci_low = c(qs(d_se)[1], qs(d_sp)[1]), ci_high = c(qs(d_se)[2], qs(d_sp)[2]),
                      stringsAsFactors = FALSE)
  list(engine = engine, covariate = covariate, ref = cv$ref, other = cv$other, n_studies = nrow(dd),
       n_dropped = sum(!keep), n_ref = n1, n_other = n2, coefs = coefs, chi2 = chi, p_joint = p_joint,
       groups = groups, diffs = diffs, fit = fit, converged = fit$converged, singular = fit$singular,
       warnings = fit$warnings)
}

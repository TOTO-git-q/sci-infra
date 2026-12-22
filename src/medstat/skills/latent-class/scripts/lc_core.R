# lc_core.R -- fitting engines, model-selection tables, class-adequacy
# metrics, class relabeling, and 3-step pseudo-class-draw inference for the
# latent-class skill. ASCII only (see _shared/docs/CONVENTIONS.md rule 2).
#
# Method basis: research/phase2/P2-latent-class.md (sections 2-8). Every
# nonobvious numeric choice below cites the section of that report it comes
# from, so a reviewer of THIS code can trace a formula back to the evidence.
#
# This file defines pure(ish) functions; it does not read files or write
# output. run_lca.R sources this, orchestrates the CLI, and writes output.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# ============================================================ information criteria
# poLCA/glca/lcmm/mclust each expose SOME of these natively, but not all, and
# (mclust) with the wrong sign (see .lc_normalize_mclust_ic below). Every
# number that ends up in tables/model_selection.csv is recomputed here from
# (loglik, npar, n) so the whole table uses one textbook convention
# throughout: BIC = -2*logL + npar*log(n), lower is better, no exceptions
# (P2-latent-class.md sec 6.2/6.3).

lc_aic  <- function(loglik, npar) -2 * loglik + 2 * npar
lc_bic  <- function(loglik, npar, n) -2 * loglik + npar * log(n)
# aBIC / SABIC, sample-size-adjusted BIC. This exact formula must be
# hardcoded (P2 sec 2.4): poLCA and mclust provide no aBIC of their own, and
# lcmm's summarytable()/tidyLPA's get_fit() each compute it independently --
# all three must agree with this one so the number does not depend on which
# engine happened to fit the model (P2 sec 2.4's "three places compute it,
# must give the same number" requirement).
lc_abic <- function(loglik, npar, n) -2 * loglik + npar * log((n + 2) / 24)
lc_caic <- function(loglik, npar, n) -2 * loglik + npar * (log(n) + 1)

# mclust reports BIC = 2*logL - npar*log(n) (HIGHER is better) and ICL with
# the same inverted convention -- P2 sec 6.2/6.3, verified by
# all.equal(mclust_bic, 2*loglik - npar*log(n)). Never read $bic/$icl off a
# raw Mclust()/mclustICL() object anywhere else in this module; always route
# through this function first.
lc_normalize_mclust_ic <- function(loglik, npar, n) {
  list(bic = lc_bic(loglik, npar, n), aic = lc_aic(loglik, npar), abic = lc_abic(loglik, npar, n),
       caic = lc_caic(loglik, npar, n))
}

# ============================================================ entropy / APPA / OCC
# Relative entropy (Celeux-Soromenho normalization), P2 sec 3.1:
#   1 - ( -sum(P*log(P)) ) / ( n*log(K) )
# Cross-validated in P2 sec 3.1 against tidyLPA::get_fit()'s Entropy column
# on the same mclust fit (0.9941294 vs 0.9941 here) -- this is the
# normalization the field is actually using, not a from-scratch invention.
relative_entropy <- function(posterior) {
  posterior <- as.matrix(posterior)
  k <- ncol(posterior)
  n <- nrow(posterior)
  if (k <= 1 || n == 0) return(NA_real_)
  p <- posterior
  p[p <= 0] <- 1 # 0*log(0) := 0; avoid -Inf, contributes 0 to the sum
  raw <- -sum(posterior * log(p))
  1 - raw / (n * log(k))
}

#' Per-class APPA / OCC / mismatch / three prevalence columns.
#' posterior: n x k matrix of posterior class-membership probabilities.
#' Returns a data.frame with one row per class (P2 sec 3.2 / 8.3).
class_adequacy <- function(posterior) {
  posterior <- as.matrix(posterior)
  n <- nrow(posterior); k <- ncol(posterior)
  modal <- apply(posterior, 1, which.max)
  prop_model <- colMeans(posterior)
  out <- data.frame(class = seq_len(k), n_modal = NA_integer_, pct_modal_unweighted = NA_real_,
                     pct_model_unweighted = 100 * prop_model, appa = NA_real_, occ = NA_real_,
                     mismatch_pp = NA_real_, stringsAsFactors = FALSE)
  for (j in seq_len(k)) {
    idx <- modal == j
    nj <- sum(idx)
    out$n_modal[j] <- nj
    pct_modal <- 100 * nj / n
    out$pct_modal_unweighted[j] <- pct_modal
    appa_j <- if (nj > 0) mean(posterior[idx, j]) else NA_real_
    out$appa[j] <- appa_j
    pm <- prop_model[j]
    # OCC formula, P2 sec 3.1: (APPA/(1-APPA)) / (prop_model/(1-prop_model)).
    # Undefined (Inf/NaN) at the degenerate boundaries (APPA or prop_model in
    # {0,1}) -- left as NA/Inf rather than silently clamped, because a
    # boundary value there is itself diagnostic (P2 sec 2.3's zero-class
    # example has exactly this problem) and must not be hidden.
    occ_j <- if (!is.na(appa_j) && appa_j < 1 && pm > 0 && pm < 1) {
      (appa_j / (1 - appa_j)) / (pm / (1 - pm))
    } else NA_real_
    out$occ[j] <- occ_j
    out$mismatch_pp[j] <- pct_modal - 100 * pm
  }
  out
}

# ============================================================ small-class check
#' For every class under min_class_pct_warn (default 5%), test whether it is
#' driven by a single indicator (P2 sec 5.1's operationalization of Sinha
#' 2021's "often driven solely by extreme values of a single variable").
#' indicators: data.frame of the raw indicator columns, same row order as
#' `data` used to fit the model. modal_class: integer vector, same length.
#' scale: "continuous" (Cohen's d) or "binary"/"ordinal" (probability/level
#' difference), matching indicators.scale in spec.yaml.
small_class_check <- function(indicators, modal_class, min_class_pct_warn = 5,
                               d_threshold = 0.8, prob_threshold = 0.6, other_threshold = 0.3) {
  n <- length(modal_class)
  classes <- sort(unique(modal_class))
  pct <- 100 * table(factor(modal_class, levels = classes)) / n
  small <- classes[pct[as.character(classes)] < min_class_pct_warn]
  out <- list()
  for (cl in small) {
    in_cl <- modal_class == cl
    diffs <- setNames(numeric(ncol(indicators)), names(indicators))
    for (v in names(indicators)) {
      x <- indicators[[v]]
      if (is.numeric(x)) {
        pooled_sd <- stats::sd(x, na.rm = TRUE)
        d <- if (is.finite(pooled_sd) && pooled_sd > 0) {
          abs(mean(x[in_cl], na.rm = TRUE) - mean(x[!in_cl], na.rm = TRUE)) / pooled_sd
        } else NA_real_
        diffs[v] <- d
      } else {
        p1 <- mean(as.numeric(as.factor(x[in_cl])) == 1, na.rm = TRUE)
        p0 <- mean(as.numeric(as.factor(x[!in_cl])) == 1, na.rm = TRUE)
        diffs[v] <- abs(p1 - p0)
      }
    }
    ord <- sort(diffs, decreasing = TRUE, na.last = TRUE)
    top_is_cont <- is.numeric(indicators[[names(ord)[1]]])
    top_thr <- if (top_is_cont) d_threshold else prob_threshold
    driven <- length(ord) >= 2 && isTRUE(ord[1] >= top_thr) && all(ord[-1] < other_threshold, na.rm = TRUE)
    out[[as.character(cl)]] <- list(class = cl, pct = unname(pct[as.character(cl)]),
                                     top_indicator = names(ord)[1], top_diff = unname(ord[1]),
                                     single_indicator_driven = isTRUE(driven), diffs = diffs)
  }
  out
}

# ============================================================ Salsa detector
#' Pairwise class-mean sign concordance (P2 sec 5.3). class_means: k x p
#' matrix (rows = classes, cols = indicators, on a standardized/comparable
#' scale). Returns a data.frame, one row per class pair, with the
#' concordance proportion and a flag column (100% at p>=4, >=90% at p>=10).
salsa_detector <- function(class_means) {
  class_means <- as.matrix(class_means)
  k <- nrow(class_means); p <- ncol(class_means)
  rows <- list()
  if (k < 2) return(data.frame(class_a = integer(0), class_b = integer(0), concordance = numeric(0), flagged = logical(0)))
  for (a in 1:(k - 1)) for (b in (a + 1):k) {
    d <- class_means[a, ] - class_means[b, ]
    d <- d[d != 0]
    conc <- if (length(d)) mean(sign(d) == sign(d[1])) else NA_real_
    # concordance defined as "share the majority sign", not "match row a's
    # first element" -- recompute properly:
    if (length(d) > 0) {
      s <- sign(d)
      tab <- table(s)
      conc <- max(tab) / length(s)
    }
    thr <- if (p >= 10) 0.90 else if (p >= 4) 1.00 else NA_real_
    flagged <- !is.na(thr) && !is.na(conc) && conc >= thr
    rows[[length(rows) + 1]] <- data.frame(class_a = a, class_b = b, concordance = conc, flagged = flagged)
  }
  do.call(rbind, rows)
}

# ============================================================ class relabeling
# Deterministic post-hoc relabeling (P2 sec 6.6, MUST-5): label switching
# happens across engines AND across runs of the same engine, so nothing
# downstream (posterior columns, predclass, class-conditional tables) is
# comparable until this has run. Cross-sectional: ascending class-conditional
# mean/probability of the FIRST indicator (indicators.vars[1] in spec.yaml);
# ties broken by the 2nd, 3rd, ... indicator. Trajectory: ascending
# class-level intercept (predicted value at the earliest observed time);
# ties broken by slope.
#
# order_stat: a k x p matrix/data.frame (classes x indicators, in the SAME
# indicator order as spec.yaml's indicators.vars), giving the value used for
# ordering. Returns list(perm = <old class index in new class 1..k order>,
# ...) so that new_class_j <- old_class_perm[j].
compute_class_order <- function(order_stat) {
  order_stat <- as.matrix(order_stat)
  k <- nrow(order_stat)
  ord_args <- lapply(seq_len(ncol(order_stat)), function(j) order_stat[, j])
  perm <- do.call(order, ord_args)
  perm
}

#' Apply a relabeling permutation to a fitted-model result object (see the
#' fit_* functions below for the object shape). perm[j] = old class index
#' that becomes new class j.
apply_class_relabel <- function(fit, perm) {
  k <- length(perm)
  inv <- integer(k); inv[perm] <- seq_len(k) # inv[old] = new
  fit$posterior <- fit$posterior[, perm, drop = FALSE]
  fit$predclass <- inv[fit$predclass]
  if (!is.null(fit$class_order_stat)) fit$class_order_stat <- fit$class_order_stat[perm, , drop = FALSE]
  # poLCA fits carry $probs: a list (one element per indicator) of k x L
  # class-conditional response-probability matrices, ROWS = class. This was
  # previously left untouched by relabeling -- any downstream consumer of
  # sel_fit$probs after apply_class_relabel() (e.g. a class-conditional-
  # probability profile figure) would silently attach the OLD class's
  # probabilities to the NEW class number. Permute rows the same way
  # posterior's columns are permuted.
  if (!is.null(fit$probs)) fit$probs <- lapply(fit$probs, function(pm) pm[perm, , drop = FALSE])
  fit$class_relabel_map <- data.frame(new_class = seq_len(k), old_class = perm, stringsAsFactors = FALSE)
  fit
}

# ============================================================ poLCA (LCA) engine
#' Fit one k for cross-sectional categorical indicators via poLCA::poLCA().
#' data: data.frame already restricted to the analytic rows for `missing`
#' (MUST-3: the SAME rows for every k in a run; caller enforces this, not
#' this function). indicators: character vector of column names (must be
#' coded as positive integers 1..L, poLCA's own requirement -- coerce with
#' as.integer(factor(x)) upstream if needed). covariates: optional formula
#' RHS string for a 1-step class-membership model (sensitivity use only,
#' P2 sec 7.5); NULL fits the measurement model alone.
# E6: default maxiter raised 1000 -> 5000. poLCA's EM tolerance is 1e-10 and on
# weakly separated data k=3/k=4 fits routinely run 1700-3800 iterations; with
# numiter == maxiter now (correctly) counted as NOT converged, 1000 would reject
# ordinary solutions that the old code accepted unflagged.
fit_poLCA_k <- function(data, indicators, k, nrep = 50, maxiter = 5000, na_rm = TRUE,
                         covariates = NULL, verbose = FALSE, calc_se = TRUE, warn_nonconv = TRUE) {
  lhs <- sprintf("cbind(%s)", paste(indicators, collapse = ", "))
  rhs <- if (is.null(covariates) || !nzchar(covariates)) "1" else covariates
  f <- stats::as.formula(paste(lhs, "~", rhs))
  fit <- tryCatch(
    poLCA::poLCA(f, data = data, nclass = k, nrep = nrep, maxiter = maxiter,
                 na.rm = na_rm, verbose = verbose, calc.se = calc_se, graphs = FALSE),
    error = function(e) e)
  if (inherits(fit, "error")) {
    return(list(engine = "poLCA", k = k, converged = FALSE, error = conditionMessage(fit)))
  }
  # MUST-3 (P2 sec 6.4): report N (fit$N, the rows actually used), NEVER
  # Nobs (poLCA leaves Nobs at the complete-case count even under
  # na.rm=FALSE / FIML, so Nobs != N whenever there is any partial
  # observation -- verified P2 sec 6.4).
  n_analytic <- fit$N
  # E6 (verified defect): `converged = !isTRUE(fit$eflag)` reported every poLCA
  # fit as converged. poLCA signals non-convergence by numiter == maxiter
  # ("ALERT: iterations finished, MAXIMUM LIKELIHOOD NOT FOUND"; silenced by
  # verbose = FALSE) and leaves eflag FALSE in that case (verified: maxiter=3
  # gives numiter=3, eflag=FALSE). A fit that exhausted maxiter is therefore
  # NOT converged.
  numiter <- suppressWarnings(as.numeric(fit$numiter)[1])
  maxit <- suppressWarnings(as.numeric(fit$maxiter)[1])
  if (!is.finite(maxit)) maxit <- as.numeric(maxiter)
  hit_maxiter <- is.finite(numiter) && is.finite(maxit) && numiter >= maxit
  converged <- !isTRUE(fit$eflag) && !hit_maxiter
  if (!converged && isTRUE(warn_nonconv)) {
    # recorded in qc/<prefix>_conditions.csv by the shared run recorder
    warning(sprintf(paste0("MS_ENGINE_NONCONVERGENCE: poLCA k=%d did not converge (numiter=%s, maxiter=%s%s); ",
                           "the fit is marked non-converged in the model-selection table and cannot be selected. ",
                           "Raise --maxiter / --nrep."),
                    k, format(numiter), format(maxit), if (isTRUE(fit$eflag)) ", eflag set" else ""), call. = FALSE)
  }
  list(engine = "poLCA", k = k, loglik = fit$llik, npar = fit$npar, n_analytic = n_analytic,
       aic = lc_aic(fit$llik, fit$npar), bic = lc_bic(fit$llik, fit$npar, n_analytic),
       abic = lc_abic(fit$llik, fit$npar, n_analytic), caic = lc_caic(fit$llik, fit$npar, n_analytic),
       converged = converged, hit_maxiter = hit_maxiter, numiter = numiter, maxiter = maxit,
       posterior = fit$posterior, predclass = fit$predclass,
       probs = fit$probs, resid_df = fit$resid.df, raw = fit)
}

# ============================================================ mclust (LPA) engine
#' Fit one (k, covariance structure) for continuous indicators via
#' mclust::Mclust(). data: matrix/data.frame of indicators only, already
#' row-restricted per `missing` (mclust is complete-case only, P2 sec 6.1 --
#' there is no FIML option in this engine, unlike poLCA).
fit_mclust_k <- function(data, k, model_name) {
  X <- as.matrix(data)
  fit <- tryCatch(mclust::Mclust(X, G = k, modelNames = model_name, verbose = FALSE),
                   error = function(e) e)
  if (inherits(fit, "error") || is.null(fit)) {
    msg <- if (inherits(fit, "error")) conditionMessage(fit) else "Mclust() returned NULL (structure/k combination not estimable, e.g. more parameters than data support)"
    return(list(engine = "mclust", k = k, structure = model_name, converged = FALSE, error = msg))
  }
  n_analytic <- fit$n
  ic <- lc_normalize_mclust_ic(fit$loglik, fit$df, n_analytic)
  list(engine = "mclust", k = k, structure = model_name, loglik = fit$loglik, npar = fit$df,
       n_analytic = n_analytic, aic = ic$aic, bic = ic$bic, abic = ic$abic, caic = ic$caic,
       converged = TRUE, posterior = fit$z, predclass = fit$classification,
       class_order_stat = t(fit$parameters$mean), raw = fit)
}

#' LPA structure scan (P2 sec 6.7, MUST-6). full = mclust's full 14; default
#' = the 6-structure canonical subset the report benchmarked.
LC_LPA_STRUCTURES_DEFAULT <- c("EII", "VII", "EEI", "VVI", "EEE", "VVV")
LC_LPA_STRUCTURES_FULL <- c("EII", "VII", "EEI", "VEI", "EVI", "VVI", "EEE", "VEE", "EVE",
                             "VVE", "EEV", "VEV", "EVV", "VVV")

# ============================================================ lcmm (trajectory) engine
#' Fit one k for a longitudinal trajectory model via lcmm::hlme(), with
#' gridsearch()-based multistart PLUS n_extra_starts independent random
#' starts (MUST-4: gridsearch()'s own maxiter controls each start's WARM-UP,
#' not necessarily the best-converged start -- P2 sec 6.5). Records every
#' start's loglik so the caller can write qc/local_maxima.csv and compute a
#' "best-solution reproducibility rate".
#'
#' random_effects: "none" (LCGA/GBTM, random = ~-1) | "intercept" | "slope"
#'   (random intercept+slope) | "quadratic" (+ quadratic random term).
#' time_basis: "linear" | "linear+quadratic" -- the FIXED and class-varying
#'   (mixture=) polynomial order in time.
fit_hlme_k <- function(data, response, time, subject, k, random_effects = "none",
                        time_basis = "linear", gridsearch_rep = 50, gridsearch_maxiter = 30,
                        extra_starts = 10, classmb = NULL, seed = 20260814) {
  poly_terms <- if (identical(time_basis, "linear+quadratic")) {
    sprintf("%s + I(%s^2)", time, time)
  } else time
  fixed_f  <- stats::as.formula(sprintf("%s ~ %s", response, poly_terms))
  mixture_f <- stats::as.formula(sprintf("~ %s", poly_terms))
  random_f <- switch(random_effects,
    none = stats::as.formula("~ -1"),
    intercept = stats::as.formula("~ 1"),
    slope = stats::as.formula(sprintf("~ %s", time)),
    quadratic = stats::as.formula(sprintf("~ %s", poly_terms)),
    stop(sprintf("MS_INVALID_PARAMETER: unknown random_effects '%s' (expected none|intercept|slope|quadratic).", random_effects)))
  classmb_f <- if (is.null(classmb) || !nzchar(classmb)) NULL else stats::as.formula(paste("~", classmb))

  m1 <- tryCatch(
    lcmm::hlme(fixed = fixed_f, random = random_f, subject = subject, ng = 1, data = data),
    error = function(e) e)
  if (inherits(m1, "error")) {
    return(list(engine = "lcmm", k = k, converged = FALSE, error = sprintf("1-class initializer failed: %s", conditionMessage(m1))))
  }
  if (k == 1) {
    return(list(engine = "lcmm", k = 1, loglik = m1$loglik, npar = length(m1$best),
                n_analytic = m1$ns, aic = lc_aic(m1$loglik, length(m1$best)),
                bic = lc_bic(m1$loglik, length(m1$best), m1$ns),
                abic = lc_abic(m1$loglik, length(m1$best), m1$ns),
                caic = lc_caic(m1$loglik, length(m1$best), m1$ns),
                converged = identical(m1$conv, 1), posterior = matrix(1, nrow = m1$ns, ncol = 1),
                predclass = rep(1L, m1$ns), local_maxima = data.frame(start = "single", loglik = m1$loglik, conv = m1$conv),
                raw = m1))
  }

  # lcmm::gridsearch() inspects the UNEVALUATED hlme(...) expression it is
  # given (it repeatedly re-evaluates a modified copy with different random
  # starting values, NOT the fitted object) -- passing an already-eval()'d
  # fit, or a call object stored via substitute() one level removed, both
  # fail (the former with "Please specify initial values with argument
  # 'B'", the latter with "unused arguments", both verified while building
  # this module). The fix is to build the hlme(...) call as a real `call`
  # object with the ACTUAL formulas/data/etc as its elements (not symbols
  # naming variables in this function's environment) and hand that whole
  # call, still unevaluated, to gridsearch() -- gridsearch() then owns
  # evaluating it (repeatedly, with different B=).
  # NOTE: the function symbols below are deliberately UNQUALIFIED (hlme, not
  # lcmm::hlme) -- gridsearch() manipulates m[[1]] internally (verified: a
  # quote(lcmm::hlme) first element throws "'what' must be a function or
  # character string", because m[[1]] is then the `::` call itself, not a
  # bare function name gridsearch can dispatch on). This requires
  # library(lcmm) to be attached (not just namespace-loaded), which
  # run_lca.R does at startup for exactly this reason.
  hlme_args <- list(quote(hlme), fixed = fixed_f, mixture = mixture_f, random = random_f,
                     subject = subject, ng = k, data = data)
  if (!is.null(classmb_f)) hlme_args$classmb <- classmb_f
  hlme_call <- as.call(hlme_args)

  set.seed(seed)
  gs_call <- as.call(list(quote(gridsearch), m = hlme_call, rep = gridsearch_rep,
                           maxiter = gridsearch_maxiter, minit = m1))
  gs <- tryCatch(eval(gs_call), error = function(e) e)
  starts <- list()
  best_fit <- NULL
  best_ll <- -Inf
  if (!inherits(gs, "error") && !is.null(gs) && identical(gs$ng, k)) {
    starts[[length(starts) + 1]] <- data.frame(start = "gridsearch", loglik = gs$loglik, conv = gs$conv)
    if (gs$loglik > best_ll) { best_ll <- gs$loglik; best_fit <- gs }
  }
  # MUST-4: extra independent random starts on top of gridsearch(), because
  # gridsearch()'s maxiter is a per-start warm-up budget, not a guarantee of
  # finding the global optimum (P2 sec 6.5's set.seed(42) counter-example).
  # Implemented as additional rep=1 gridsearch() calls (each one random
  # start, a different random B= each time it is re-evaluated) under a
  # fresh seed -- gridsearch() is the only route this package exposes to a
  # legally-initialized ng>1 hlme() fit; a bare hlme(..., ng=k) with no B=
  # always errors.
  extra_call <- gs_call; extra_call[["rep"]] <- 1L
  for (s in seq_len(extra_starts)) {
    set.seed(seed + s)
    fi <- tryCatch(eval(extra_call), error = function(e) e)
    if (!inherits(fi, "error") && !is.null(fi)) {
      starts[[length(starts) + 1]] <- data.frame(start = sprintf("extra_%d", s), loglik = fi$loglik, conv = fi$conv)
      if (fi$loglik > best_ll) { best_ll <- fi$loglik; best_fit <- fi }
    }
  }
  local_maxima <- if (length(starts)) do.call(rbind, starts) else
    data.frame(start = character(0), loglik = numeric(0), conv = numeric(0))
  if (is.null(best_fit)) {
    return(list(engine = "lcmm", k = k, converged = FALSE, error = "no start converged",
                local_maxima = local_maxima))
  }
  tol <- 1e-4
  reproducibility <- if (nrow(local_maxima)) mean(abs(local_maxima$loglik - best_ll) < tol) else NA_real_

  # Class ordering statistic (MUST-5): predicted response at the earliest
  # observed time point, per class, from the modally-assigned individuals'
  # own observed values at their first visit -- a simple, robust proxy for
  # "class intercept" that does not require decoding hlme()'s internal beta
  # layout (documented simplification; see references/troubleshooting.md).
  pprob <- best_fit$pprob
  modal <- stats::setNames(pprob$class, pprob[[subject]])
  d2 <- merge(data, data.frame(.subj = names(modal), .class = as.integer(modal)),
              by.x = subject, by.y = ".subj")
  first_rows <- do.call(rbind, lapply(split(d2, d2[[subject]]), function(g) g[which.min(g[[time]]), , drop = FALSE]))
  k_seen <- sort(unique(first_rows$.class))
  order_stat <- matrix(NA_real_, nrow = k, ncol = 1)
  for (cl in k_seen) order_stat[cl, 1] <- mean(first_rows[[response]][first_rows$.class == cl], na.rm = TRUE)

  list(engine = "lcmm", k = k, loglik = best_fit$loglik, npar = length(best_fit$best),
       n_analytic = best_fit$ns, aic = lc_aic(best_fit$loglik, length(best_fit$best)),
       bic = lc_bic(best_fit$loglik, length(best_fit$best), best_fit$ns),
       abic = lc_abic(best_fit$loglik, length(best_fit$best), best_fit$ns),
       caic = lc_caic(best_fit$loglik, length(best_fit$best), best_fit$ns),
       converged = identical(best_fit$conv, 1), posterior = as.matrix(pprob[, grepl("^prob", names(pprob)), drop = FALSE]),
       predclass = as.integer(pprob$class), class_order_stat = order_stat,
       local_maxima = local_maxima, reproducibility = reproducibility, raw = best_fit,
       subject_ids = pprob[[subject]])
}

LC_TRAJECTORY_STRUCTURES_DEFAULT <- c("fixed", "intercept", "slope", "quadratic")

# ============================================================ BLRT
#' mclust's own bootstrap LRT (LPA path). Fast (P2 sec 4.4: ~1.6s for the
#' whole k range on n=145) -- default ON for LPA.
blrt_mclust <- function(data, model_name, k_max, nboot = 99) {
  X <- as.matrix(data)
  res <- tryCatch(mclust::mclustBootstrapLRT(X, modelName = model_name, maxG = k_max, nboot = nboot, verbose = FALSE),
                   error = function(e) e)
  if (inherits(res, "error")) return(list(error = conditionMessage(res)))
  p <- res$p.value
  floor_p <- 1 / (nboot + 1)
  data.frame(k_minus_1 = seq_along(p), k = seq_along(p) + 1, blrt_stat = res$obs,
             blrt_p = p, blrt_nboot = nboot,
             blrt_p_display = ifelse(abs(p - floor_p) < 1e-9, sprintf("<1/%d", nboot + 1), format(p, digits = 3)),
             stringsAsFactors = FALSE)
}

#' Hand-written parametric bootstrap LRT for poLCA (no native implementation,
#' P2 sec 4.3/4.4). Compares a fitted k-1 model against a fitted k model
#' (call once per adjacent pair you need, not the whole range -- cost is
#' roughly linear in k, P2 sec 4.4). Simulates nboot datasets from the
#' FITTED k-1 model's parameters, refits both k-1 and k classes on each
#' simulated dataset, and compares the observed 2*deltaLL to that null
#' distribution. NEVER report 1-pchisq(2*deltaLL, df) instead of this (P2
#' sec 4.3, NEVER-4): the boundary-parameter LRT is not chi-square
#' distributed and this module's own experiment found the naive chi-square
#' p-value can sit on EITHER side of the bootstrap p-value depending on the
#' data (P2 sec 4.3's chi-square-is-conservative-here counter-example) --
#' report both when a caller wants the contrast, never substitute one.
# E6 note on maxiter: with poLCA's strict EM tolerance (1e-10) the k-class fit on
# a bootstrap replicate regularly needs 600-5000 iterations (flat likelihood);
# at the old maxiter = 500 most replicates exhausted the cap and, now that
# numiter == maxiter counts as NOT converged, would all be excluded. The default
# is therefore 3000 (--blrt-maxiter); replicates that still do not converge are
# counted (n_nonconverged) and reported, never silently treated as converged.
blrt_poLCA <- function(data, indicators, fit_km1, fit_k, nrep = 5, maxiter = 3000, nboot = 99, seed = 20260814) {
  probs <- fit_km1$probs
  n <- fit_km1$n_analytic
  k_prev <- ncol(fit_km1$posterior)
  class_prior <- colMeans(fit_km1$posterior)
  obs_stat <- 2 * (fit_k$loglik - fit_km1$loglik)
  set.seed(seed)
  boot_stats <- numeric(nboot)
  for (b in seq_len(nboot)) {
    cls <- sample(seq_along(class_prior), n, replace = TRUE, prob = class_prior)
    sim <- data.frame(row.names = seq_len(n))
    for (v in seq_along(indicators)) {
      levs <- seq_len(ncol(probs[[v]]))
      sim[[indicators[v]]] <- vapply(cls, function(cl) sample(levs, 1, prob = probs[[v]][cl, ]), integer(1))
    }
    # E6: per-replicate non-convergence is counted and reported (n_nonconverged), not warned 99x
    f0 <- fit_poLCA_k(sim, indicators, k = k_prev, nrep = nrep, maxiter = maxiter, verbose = FALSE, warn_nonconv = FALSE)
    f1 <- fit_poLCA_k(sim, indicators, k = k_prev + 1, nrep = nrep, maxiter = maxiter, verbose = FALSE, warn_nonconv = FALSE)
    boot_stats[b] <- if (isTRUE(f0$converged) && isTRUE(f1$converged)) 2 * (f1$loglik - f0$loglik) else NA_real_
  }
  ok <- boot_stats[!is.na(boot_stats)]
  n_nonconverged <- sum(is.na(boot_stats))
  # Bootstrap p-value definition (P2 sec 4.2): p = (1 + #{boot >= obs}) /
  # (B + 1). The smallest value this can ever return is 1/(B+1) -- a floor,
  # not a precise small p, and callers MUST display it as "<1/(B+1)" rather
  # than the raw decimal (P2 sec 4.2, QC rule LC-05).
  # E6: the p-value is computed over the CONVERGED replicates only, so the
  # floor is 1/(n_valid+1); with no converged replicate there is no p-value.
  p <- if (length(ok)) (1 + sum(ok >= obs_stat)) / (length(ok) + 1) else NA_real_
  floor_p <- 1 / (length(ok) + 1)
  # Display the floor as the spec's literal "<1/(B+1)" fraction, not a
  # rounded decimal ("<0.0099") -- the fraction is exact and self-explanatory
  # about where the floor comes from; a decimal invites a reader to treat it
  # as a precise small p-value instead of a floor artefact of nboot.
  list(obs_stat = obs_stat, boot_stats = boot_stats, p = p, nboot = nboot,
       nboot_valid = length(ok), n_nonconverged = n_nonconverged,
       p_display = if (is.na(p)) "not computed (no converged bootstrap replicate)" else
         paste0(if (abs(p - floor_p) < 1e-9) sprintf("<1/%d", length(ok) + 1) else format(p, digits = 3),
                if (n_nonconverged > 0.2 * nboot) sprintf(" (unreliable: %d of %d replicates did not converge)", n_nonconverged, nboot) else ""),
       naive_chisq_p = stats::pchisq(obs_stat, df = fit_k$npar - fit_km1$npar, lower.tail = FALSE))
}

# ============================================================ weighted prevalence (route A, P2 sec 8)
#' Third prevalence column: modal-class prevalence extrapolated to the
#' population via survey weights (P2 sec 8.3's pct_modal_weighted).
#' design: a survey.design built by _shared/scripts/survey_design.R's
#' build_design() on the SAME rows the model was fit on (unweighted fitting,
#' weighted description only -- P2 sec 8.3 route A).
weighted_class_prevalence <- function(design, class_var = ".lc_class") {
  # This library's own documented lonely-PSU default (attr ms_lonely_psu_default,
  # set by _shared/scripts/survey_design.R's build_design(), normally "adjust")
  # MUST be honoured here, exactly as survey_design.R's own audit_design() does
  # internally -- base R's survey.lonely.psu default is "fail", under which
  # svymean() throws on the single-most-common NHANES/domain situation (a
  # stratum with only one PSU after subsetting). Never leave this at whatever
  # the caller's R session happens to have set.
  old_lonely <- getOption("survey.lonely.psu")
  on.exit(options(survey.lonely.psu = old_lonely), add = TRUE)
  options(survey.lonely.psu = attr(design, "ms_lonely_psu_default") %||% "adjust")
  f <- stats::as.formula(paste0("~factor(", class_var, ")"))
  sm <- survey::svymean(f, design, na.rm = TRUE)
  data.frame(class = seq_along(sm), pct_modal_weighted = 100 * as.numeric(sm), stringsAsFactors = FALSE)
}

# ============================================================ survey subpopulation (WP-D4)
#' lc_full_design(): the ONE design of a latent-class run, built on ALL sampled
#' rows (never on the rows the class model or an outcome model happened to use).
#' The class model is fitted unweighted on a complete-case subset (a
#' measurement-model choice, left alone); the class-to-outcome regressions are
#' then a SUBPOPULATION (domain) analysis of this design: rows without the
#' indicators / the outcome / a covariate are out of the domain, not out of the
#' design. Deleting them before svydesign() drops their PSUs and strata from
#' the variance estimator (West, Berglund, Heeringa 2008; Lumley 2010 sec 3.5)
#' and mis-states the SE whenever a stratum loses PSUs.
#' data: the full input data.frame. in_domain: logical vector (nrow(data)) of
#' rows that must stay available to a downstream domain. Rows whose own design
#' variables (weight/strata/PSU) are missing cannot be placed in any PSU; they
#' are dropped from the design ONLY when they are outside every domain
#' (in_domain FALSE) -- an in-domain row with a missing design variable still
#' reaches build_design() and fails exactly as before (MS_SVYDESIGN_FAILED).
#' Returns list(design = <build_design() object>, rows = logical(nrow(data))
#' marking the rows that entered the design).
lc_full_design <- function(data, in_domain, weights, svy_strata, svy_psu, svy_nest = TRUE) {
  design_ok <- stats::complete.cases(data[, c(weights, svy_strata, svy_psu), drop = FALSE])
  use <- design_ok | in_domain
  des <- build_design(data[use, , drop = FALSE], weights = weights, svy_strata = svy_strata,
                      svy_psu = svy_psu, svy_nest = svy_nest)
  list(design = des, rows = use)
}

#' lc_design_domain(): restrict an lc_full_design() result to an analysis
#' domain with subset() (safe_domain()), after attaching analysis columns
#' (`columns`: named list of vectors of length nrow(data); NA outside the
#' domain). Out-of-domain rows keep their sampling weight and contribute zero
#' to the domain estimating equations, so the point estimate is that of the
#' domain rows alone while their PSU/stratum stay in the variance. The weight
#' used here is the module's own sampling weight on every row (no product
#' weight is built in this module), so no out-of-domain weight rewrite is
#' needed.
lc_design_domain <- function(fd, in_domain, columns = list()) {
  des <- fd$design
  for (nm in names(columns)) des$variables[[nm]] <- columns[[nm]][fd$rows]
  flag <- .ms_unique_name(".lc_in_domain", names(des$variables))
  des$variables[[flag]] <- in_domain[fd$rows]
  safe_domain(des, expr = flag)
}

#' Stack the analytic data K times (once per class j = 1..k), attaching a
#' `.cls` factor (class j, on the SAME levels every caller uses for the
#' modal/PCD/survey arms so terms line up in the effect table) and a `.pw`
#' case weight equal to that subject's posterior probability of membership in
#' class j. Fitting one weighted regression on this stacked frame is the true
#' posterior-probability-weighted class -> outcome estimator (P2 sec 7.5,
#' MUST-9) -- distinct from a SURVEY-weighted (complex-sampling) fit, which is
#' a separate arm entirely. `.subj_id` is carried along so callers can pass a
#' cluster= argument for a subject-level-robust variance (each subject
#' contributes k correlated pseudo-rows, so the naive model-based SE from a
#' weighted glm/coxph on the stacked frame is anti-conservative otherwise).
posterior_weighted_rows <- function(data, posterior, class_f_levels) {
  posterior <- as.matrix(posterior)
  k <- ncol(posterior)
  out <- do.call(rbind, lapply(seq_len(k), function(j) {
    dd <- data
    dd$.cls <- factor(j, levels = class_f_levels)
    dd$.pw <- posterior[, j]
    dd$.subj_id <- seq_len(nrow(data))
    dd
  }))
  rownames(out) <- NULL
  out
}

# ============================================================ pseudo-class draws (3-step, P2 sec 7)
#' Rubin-combine D draws of class membership through a target regression
#' (P2 sec 7.5's default estimator for class -> outcome inference).
#' posterior: n x k matrix. fit_one(class_vec) -> list(coef, vcov) for the
#'   target regression with that draw's hard-assigned class as a factor
#'   covariate (caller supplies this closure so pseudo_class_draws() stays
#'   agnostic to glm/coxph/svyglm/svycoxph).
pseudo_class_draws <- function(posterior, fit_one, D = 20, seed = 20260814) {
  posterior <- as.matrix(posterior)
  n <- nrow(posterior); k <- ncol(posterior)
  set.seed(seed)
  coef_list <- list(); se_list <- list()
  for (d in seq_len(D)) {
    draw <- vapply(seq_len(n), function(i) sample.int(k, 1, prob = posterior[i, ]), integer(1))
    r <- fit_one(draw)
    coef_list[[d]] <- r$coef
    se_list[[d]] <- r$se
  }
  cn <- names(coef_list[[1]])
  qbar <- Reduce(`+`, coef_list) / D
  ubar <- Reduce(`+`, lapply(se_list, function(s) s^2)) / D
  bvar <- Reduce(`+`, lapply(coef_list, function(cf) (cf - qbar)^2)) / (D - 1)
  # Rubin's rule (P2 sec 7.5) -- structurally identical to multiple
  # imputation's combining rule (P2 sec 7.5's open_issue #4 flags this as a
  # candidate for a future _shared/scripts/utils.R helper; not migrated
  # here because that file does not exist yet and this module does not
  # create shared infrastructure unilaterally, see the _shared read-only
  # house rule).
  total_var <- ubar + (1 + 1 / D) * bvar
  data.frame(term = cn, estimate = qbar, se = sqrt(total_var), stringsAsFactors = FALSE)
}

# ============================================================ modal / posterior-weighted estimators (comparison arms)
#' Companion arms to pseudo_class_draws(): modal (naive classify-analyze)
#' and posterior-probability-weighted. Both take the SAME fit_one() closure
#' shape is not reused here because these are single-fit, not draw-based --
#' callers pass a pre-built class vector (modal) or case-weight vector
#' (posterior-weighted) straight to their own model call. This function only
#' documents the contract; see run_lca.R's outcome step for the concrete
#' glm/coxph/svyglm dispatch.
modal_class_vector <- function(posterior) apply(as.matrix(posterior), 1, which.max)

# ============================================================ model-selection table (LC-01, LC-02)
#' One row per fitted (k[, structure]) combination, with the disqualification
#' (LC-02, P2 sec 2.3) and IC-monotone-at-upper-bound (LC-01, P2 sec 2.2)
#' logic applied. Never drops a non-converged/disqualified row (MUST-14) --
#' it stays in the table with NA metric columns and a `notes` explanation.
#'
#' fits: a list of fit_* result objects (any k order; k=1 MUST be present,
#'   MUST-1). min_class_pct_floor/warn, entropy_floor: spec.yaml thresholds
#'   (P2 sec 2.3/5.1/3.4 defaults: 1, 5, 0.50).
build_model_selection_table <- function(fits, min_class_pct_floor = 1.0, min_class_pct_warn = 5.0,
                                         entropy_floor = 0.50, structure_col = FALSE) {
  rows <- list()
  for (fi in fits) {
    conv <- isTRUE(fi$converged)
    notes <- character(0)
    if (!conv) {
      notes <- c(notes, sprintf("model did not converge or was not estimable%s",
                                 if (!is.null(fi$error)) sprintf(" (%s)", fi$error)
                                 else if (isTRUE(fi$hit_maxiter)) sprintf(" (poLCA reached maxiter: numiter=%s of maxiter=%s, maximum likelihood not found; E6)", format(fi$numiter), format(fi$maxiter))
                                 else ""))
      row <- data.frame(k = fi$k, structure = fi$structure %||% NA_character_, loglik = NA_real_,
                         npar = NA_integer_, n_analytic = NA_integer_, AIC = NA_real_, BIC = NA_real_,
                         aBIC = NA_real_, CAIC = NA_real_, entropy = NA_real_, min_class_pct = NA_real_,
                         min_APPA = NA_real_, class_sizes = NA_character_, converged = FALSE,
                         disqualified = TRUE, notes = paste(notes, collapse = "; "), stringsAsFactors = FALSE)
      rows[[length(rows) + 1]] <- row
      next
    }
    ent <- relative_entropy(fi$posterior)
    ca <- class_adequacy(fi$posterior)
    min_pct <- if (nrow(ca)) min(ca$pct_modal_unweighted) else NA_real_
    min_appa <- if (nrow(ca)) min(ca$appa, na.rm = TRUE) else NA_real_
    class_sizes <- paste(ca$n_modal, collapse = "/")

    disq <- FALSE
    if (!is.na(min_pct) && min_pct < min_class_pct_floor) { disq <- TRUE; notes <- c(notes, sprintf("min class %% (%.2f) below the %.1f%% floor (LC-02)", min_pct, min_class_pct_floor)) }
    if (!is.na(min_appa) && min_appa < 0.70) { disq <- TRUE; notes <- c(notes, sprintf("min APPA (%.3f) below 0.70 (LC-02)", min_appa)) }
    if (!is.na(ent) && ent < entropy_floor) { disq <- TRUE; notes <- c(notes, sprintf("relative entropy (%.3f) below the %.2f floor (LC-02)", ent, entropy_floor)) }
    if (fi$k > 1 && !is.na(min_pct) && min_pct == 0) { disq <- TRUE; notes <- c(notes, "empty class (LC-02)") }
    if (!is.na(min_pct) && min_pct < min_class_pct_warn && min_pct >= min_class_pct_floor) {
      notes <- c(notes, sprintf("min class %% (%.2f) below the %.1f%% warn line -- single-indicator-driven check required (sec 5.1)", min_pct, min_class_pct_warn))
    }

    rows[[length(rows) + 1]] <- data.frame(
      k = fi$k, structure = fi$structure %||% NA_character_, loglik = fi$loglik, npar = fi$npar,
      n_analytic = fi$n_analytic, AIC = fi$aic, BIC = fi$bic, aBIC = fi$abic, CAIC = fi$caic,
      entropy = ent, min_class_pct = min_pct, min_APPA = min_appa, class_sizes = class_sizes,
      converged = TRUE, disqualified = disq, notes = paste(notes, collapse = "; "), stringsAsFactors = FALSE)
  }
  tab <- do.call(rbind, rows)
  rownames(tab) <- NULL
  if (!structure_col) tab$structure <- NULL
  tab
}

#' Collapse a k x structure grid of fit_* results down to ONE fit per k, for
#' engines that scan multiple covariance/random-effects structures (LPA,
#' trajectory). Preference order per k: lowest-BIC non-disqualified
#' converged fit; else lowest-BIC converged fit (even if disqualified --
#' MUST-14 forbids dropping the row entirely just because every structure at
#' this k was disqualified); else the first fit at all (not converged) so a
#' failed k still gets a row with NA metrics and a note, never silently
#' vanishes from the table.
select_best_fit_per_k <- function(fits) {
  ks <- sort(unique(vapply(fits, function(f) f$k, numeric(1))))
  out <- list()
  bic_of <- function(f) if (isTRUE(f$converged)) lc_bic(f$loglik, f$npar, f$n_analytic) else Inf
  for (kk in ks) {
    at_k <- Filter(function(f) f$k == kk, fits)
    conv_at_k <- Filter(function(f) isTRUE(f$converged), at_k)
    qual_at_k <- Filter(function(f) isTRUE(f$converged) && !isTRUE(class_adequacy_disqualified(f)), conv_at_k)
    pick <- if (length(qual_at_k)) qual_at_k[[which.min(vapply(qual_at_k, bic_of, numeric(1)))]]
            else if (length(conv_at_k)) conv_at_k[[which.min(vapply(conv_at_k, bic_of, numeric(1)))]]
            else at_k[[1]]
    out[[length(out) + 1]] <- pick
  }
  out
}

#' Cheap standalone re-derivation of build_model_selection_table()'s
#' disqualification test for a SINGLE fit object (used only by
#' select_best_fit_per_k() to rank candidates; the authoritative,
#' fully-documented disqualification decision -- with notes -- is still
#' build_model_selection_table() itself, called separately on the final kept
#' fits).
class_adequacy_disqualified <- function(fi, min_class_pct_floor = 1.0, entropy_floor = 0.50) {
  if (!isTRUE(fi$converged)) return(TRUE)
  ca <- class_adequacy(fi$posterior)
  ent <- relative_entropy(fi$posterior)
  min_pct <- if (nrow(ca)) min(ca$pct_modal_unweighted) else NA_real_
  min_appa <- if (nrow(ca)) min(ca$appa, na.rm = TRUE) else NA_real_
  (!is.na(min_pct) && min_pct < min_class_pct_floor) ||
    (!is.na(min_appa) && min_appa < 0.70) ||
    (!is.na(ent) && ent < entropy_floor) ||
    (fi$k > 1 && !is.na(min_pct) && min_pct == 0)
}

#' LC-01 (P2 sec 2.2): does the eligible (non-disqualified) minimum of each
#' IC sit at the largest k actually tested? If so, "take the minimum" cannot
#' answer the k question and the caller must expand k_max or fall back to an
#' elbow plot + qualitative judgement (never silently accept the boundary
#' minimum, NEVER-1).
detect_ic_at_upper_bound <- function(tab, ic_cols = c("AIC", "BIC", "aBIC")) {
  ok <- tab[!tab$disqualified & tab$converged, , drop = FALSE]
  if (!nrow(ok)) return(stats::setNames(rep(NA, length(ic_cols)), ic_cols))
  # k_max is the largest k actually TESTED in this run (every row of `tab`,
  # disqualified or not) -- NOT max(ok$k). Using the disqualified-filtered
  # subset's own max silently redefined "upper bound" as "upper bound among
  # rows that survived disqualification", which collapses to a low k whenever
  # every higher k was disqualified and makes this function assert an
  # interior minimum is a boundary minimum (verified: BIC minimum at k=2 of a
  # 1..7 tested range, with k>=3 all disqualified by min-APPA, was reported
  # as "at the tested k upper bound" because ok's own max was 2).
  k_max <- max(tab$k)
  out <- stats::setNames(logical(length(ic_cols)), ic_cols)
  for (col in ic_cols) {
    vals <- ok[[col]]
    if (all(is.na(vals))) { out[col] <- NA; next }
    k_at_min <- ok$k[which.min(vals)]
    out[col] <- identical(k_at_min, k_max)
  }
  out
}

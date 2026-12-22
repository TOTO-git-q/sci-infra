#!/usr/bin/env Rscript
# ordinal_core.R -- estimation kernel for the ordinal-regression module:
# proportional odds (cumulative logit) models, the proportional odds
# assumption checks, the partial proportional odds model, the multinomial
# (baseline-category) logit, the survey-weighted proportional odds model and
# the predicted-probability machinery.
#
# This file holds estimation only. Rules live in ordinal_qc.R, tables, figures
# and drafted prose in ordinal_report.R, the command line in run_ordinal.R.
#
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# Conventions used throughout
#   * Every predictor is copied into an internal column named or_v01, or_v02,
#     ... (exposure first). Formulas and coefficient names therefore never
#     depend on what the user called a column, and a coefficient name splits
#     back into (variable, level) by a fixed-width prefix.
#   * The outcome is copied into the column or_y.
#   * Cumulative-logit sign convention (clm, polr, svyolr all agree):
#       logit P(Y <= j) = theta_j - x'beta,
#     so exp(beta) is the odds ratio for being in a HIGHER outcome category.

# ------------------------------------------------------------------ errors ---

.or_stop <- function(code, msg) {
  stop(structure(class = c("ordinal_error", "error", "condition"),
                 list(message = sprintf("%s: %s", code, msg), call = NULL,
                      ordinal_code = code)))
}

.or_num <- function(x) suppressWarnings(as.numeric(x))

`%||%` <- function(a, b) {
  if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
}

# A package can be declared missing through MEDSTAT_ORDINAL_SIMULATE_MISSING (a
# comma-separated list). The smoke test uses this to exercise the typed
# dependency paths on a platform where the package is in fact installed.
or_pkg_ok <- function(pkg) {
  sim <- trimws(unlist(strsplit(Sys.getenv("MEDSTAT_ORDINAL_SIMULATE_MISSING", ""), ",", fixed = TRUE)))
  if (pkg %in% sim) return(FALSE)
  requireNamespace(pkg, quietly = TRUE)
}

or_require <- function(pkgs, why = NULL) {
  miss <- pkgs[!vapply(pkgs, or_pkg_ok, logical(1))]
  if (length(miss)) {
    .or_stop("MS_MISSING_PACKAGE", sprintf(
      "the %s package%s required%s is not installed. Install with install.packages(%s).",
      paste(sprintf("'%s'", miss), collapse = ", "), if (length(miss) > 1) "s" else "",
      if (is.null(why)) "" else paste0(" for ", why),
      paste(sprintf("'%s'", miss), collapse = ", ")))
  }
  invisible(TRUE)
}

# --------------------------------------------------------------- arguments ---

or_parse_args <- function(argv) {
  out <- list(); seen <- character(0); i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) {
      .or_stop("MS_INVALID_PARAMETER",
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
      .or_stop("MS_INVALID_PARAMETER", sprintf("--%s was given more than once.", key))
    }
    seen <- c(seen, key); out[[key]] <- val
  }
  out
}

or_csv_list <- function(x) {
  if (is.null(x) || !nzchar(x)) return(character(0))
  v <- trimws(unlist(strsplit(x, ",", fixed = TRUE)))
  v[nzchar(v)]
}

# "a=x;b=y" -> c(a = "x", b = "y"); empty input gives an empty named vector.
or_parse_kv <- function(x, what = "value") {
  if (is.null(x) || !nzchar(trimws(x))) return(stats::setNames(character(0), character(0)))
  v <- trimws(unlist(strsplit(x, ";", fixed = TRUE)))
  v <- v[nzchar(v)]
  parts <- regmatches(v, regexpr("=", v, fixed = TRUE), invert = TRUE)
  if (any(vapply(parts, length, integer(1)) != 2)) {
    .or_stop("MS_INVALID_PARAMETER",
             sprintf("expected %s as 'name=value;name2=value2'; got '%s'.", what, x))
  }
  stats::setNames(trimws(vapply(parts, `[`, character(1), 2)),
                  trimws(vapply(parts, `[`, character(1), 1)))
}

# Labels are optional (a missing one is reported by OR-07 and falls back to a
# tidied column name, never to a raw identifier with underscores).
or_read_labels <- function(x) {
  if (is.null(x) || !nzchar(x)) return(stats::setNames(character(0), character(0)))
  if (file.exists(x)) {
    d <- utils::read.csv(x, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
    nm <- tolower(names(d))
    vi <- which(nm %in% c("variable", "var", "name"))
    li <- which(nm %in% c("label", "labels"))
    if (!length(vi) || !length(li)) {
      .or_stop("MS_INVALID_PARAMETER", "--labels file needs 'variable' and 'label' columns.")
    }
    return(stats::setNames(as.character(d[[li[1]]]), as.character(d[[vi[1]]])))
  }
  or_parse_kv(x, "labels")
}

or_label <- function(labels, key) {
  if (!is.null(labels) && key %in% names(labels)) return(unname(labels[[key]]))
  k <- gsub("[_.]+", " ", key)
  paste0(toupper(substring(k, 1, 1)), substring(k, 2))
}

or_read_data <- function(path) {
  if (!file.exists(path)) .or_stop("MS_FILE_NOT_FOUND", path)
  d <- if (grepl("\\.rds$", path, ignore.case = TRUE)) {
    readRDS(path)
  } else {
    utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                    na.strings = c("NA", ""), fileEncoding = "UTF-8")
  }
  if (!is.data.frame(d) || !nrow(d)) .or_stop("MS_EMPTY_DATA", sprintf("%s has no rows.", path))
  as.data.frame(d, stringsAsFactors = FALSE)
}

or_hash <- function(x) {
  s <- paste(utils::capture.output(utils::str(x, max.level = 3, list.len = 200)), collapse = "|")
  b <- as.integer(charToRaw(s))
  sprintf("%08x", sum(b * ((seq_along(b) %% 251L) + 1L)) %% 4294967296)
}

or_ci_pct <- function(alpha) {
  v <- 100 * (1 - alpha)
  if (abs(v - round(v)) < 1e-8) sprintf("%d", as.integer(round(v))) else sprintf("%g", v)
}

# ----------------------------------------------------------- Wald summary ---

# Wald z interval and P (design df t for a survey fit). `est` is on the
# log scale; the returned or/ci columns are on the ratio scale.
or_wald <- function(est, se, alpha = 0.05, df = Inf) {
  crit <- if (is.finite(df)) stats::qt(1 - alpha / 2, df) else stats::qnorm(1 - alpha / 2)
  stat <- est / se
  p <- if (is.finite(df)) 2 * stats::pt(-abs(stat), df) else 2 * stats::pnorm(-abs(stat))
  data.frame(est = est, se = se, ratio = exp(est), ci_low = exp(est - crit * se),
             ci_high = exp(est + crit * se), stat = stat, p_value = p,
             stringsAsFactors = FALSE)
}

# ---------------------------------------------------------- data preparation ---

# Numeric-aware ordering of the distinct values of a vector held as strings.
.or_sort_values <- function(v) {
  v <- unique(v[!is.na(v)])
  num <- suppressWarnings(as.numeric(v))
  if (length(v) && all(is.finite(num))) v[order(num)] else sort(v)
}

#' Build the analysis frame.
#'
#' spec fields used: outcome, outcome_type, outcome_levels, reference_level,
#' exposure, covars (union of every tier), categorical, predictor_ref,
#' weights, svy_strata, svy_psu.
#' Returns the FULL data with derived columns (or_y, or_v01, ...) added, so a
#' survey design can be built once on all rows; the complete-case flag is
#' returned separately and never used to drop rows.
or_prepare <- function(dat, spec) {
  vars <- unique(c(spec$exposure, spec$covars))
  need <- unique(c(spec$outcome, vars, spec$weights, spec$svy_strata, spec$svy_psu))
  miss <- setdiff(need, names(dat))
  if (length(miss)) {
    .or_stop("MS_MISSING_COLUMNS", sprintf("column(s) not found in the data: %s.",
                                           paste(miss, collapse = ", ")))
  }
  if (spec$outcome %in% vars) {
    .or_stop("MS_INVALID_PARAMETER", "the outcome cannot also be listed as the exposure or a covariate.")
  }
  if (length(vars) > 99) .or_stop("MS_INVALID_PARAMETER", "at most 99 predictors are supported.")
  if (spec$exposure %in% spec$covars) {
    .or_stop("MS_INVALID_PARAMETER", "the exposure must not be repeated among the covariate lists.")
  }

  n_input <- nrow(dat)
  # ---- outcome ---------------------------------------------------------
  ychr <- trimws(as.character(dat[[spec$outcome]]))
  ychr[!nzchar(ychr)] <- NA_character_
  observed <- .or_sort_values(ychr)
  declared <- spec$outcome_levels
  notes <- character(0)
  if (!is.null(declared)) {
    if (anyDuplicated(declared)) {
      .or_stop("MS_INVALID_PARAMETER", "--outcome-levels lists a level more than once.")
    }
    unknown <- setdiff(observed, declared)
    if (length(unknown)) {
      .or_stop("MS_INVALID_PARAMETER", sprintf(
        "the outcome column holds value(s) not named in --outcome-levels: %s. Declared: %s.",
        paste(unknown, collapse = ", "), paste(declared, collapse = ", ")))
    }
    unused <- setdiff(declared, observed)
    lv <- declared[declared %in% observed]
    if (length(unused)) {
      notes <- c(notes, sprintf("declared level(s) with no observations were dropped: %s",
                                paste(unused, collapse = ", ")))
    }
  } else {
    lv <- observed
    unused <- character(0)
  }
  ref_level <- NULL
  if (identical(spec$outcome_type, "nominal")) {
    if (!is.null(spec$reference_level)) {
      if (!spec$reference_level %in% lv) {
        .or_stop("MS_INVALID_PARAMETER", sprintf(
          "--reference-level '%s' is not an observed outcome category (%s).",
          spec$reference_level, paste(lv, collapse = ", ")))
      }
      ref_level <- spec$reference_level
      ref_rule <- "declared with --reference-level"
    } else if (!is.null(declared)) {
      ref_level <- lv[1]
      ref_rule <- "first level of --outcome-levels"
    } else {
      cnt <- table(factor(ychr, levels = lv))
      ref_level <- names(cnt)[which.max(cnt)]
      ref_rule <- "most frequent category (no --reference-level was given)"
    }
    lv <- c(ref_level, setdiff(lv, ref_level))
  } else {
    ref_rule <- NA_character_
  }
  dat$or_y <- factor(ychr, levels = lv, ordered = identical(spec$outcome_type, "ordinal"))

  # ---- predictors ------------------------------------------------------
  varmap <- NULL
  for (i in seq_along(vars)) {
    v <- vars[i]; id <- sprintf("or_v%02d", i)
    x <- dat[[v]]
    force_cat <- v %in% spec$categorical
    ty <- if (force_cat) "categorical" else {
      cv <- tryCatch(classify_variable(x, var_name = v)$type,
                     error = function(e) .or_stop("MS_INVALID_PARAMETER", sprintf(
                       "predictor '%s' is not numeric, logical, character or factor.", v)))
      cv
    }
    if (identical(ty, "constant")) {
      .or_stop("MS_INVALID_PARAMETER", sprintf("predictor '%s' has a single distinct value.", v))
    }
    if (ty %in% c("continuous", "ordinal") && !is.numeric(x)) {
      # an ordered factor or numeric-looking text read as a linear term would be
      # a silent recoding; treat it as categorical unless it is plain numeric
      ty <- "categorical"
    }
    if (identical(ty, "continuous")) {
      dat[[id]] <- as.numeric(x)
      varmap <- rbind(varmap, data.frame(var = v, id = id, type = "continuous", ref = NA_character_,
                                         levels = NA_character_, stringsAsFactors = FALSE))
    } else {
      xc <- if (is.factor(x)) as.character(x) else as.character(x)
      xc[!nzchar(trimws(xc))] <- NA_character_
      if (is.factor(x)) {
        lvx <- levels(x)[levels(x) %in% xc]
      } else {
        lvx <- .or_sort_values(xc)
      }
      ref <- spec$predictor_ref[v]
      if (!is.na(ref) && length(ref)) {
        if (!ref %in% lvx) {
          .or_stop("MS_INVALID_PARAMETER", sprintf(
            "--predictor-ref gives '%s' for '%s', which is not one of its levels (%s).",
            ref, v, paste(lvx, collapse = ", ")))
        }
      } else {
        ref <- lvx[1]
      }
      lvx <- c(ref, setdiff(lvx, ref))
      dat[[id]] <- factor(xc, levels = lvx)
      varmap <- rbind(varmap, data.frame(var = v, id = id, type = "factor", ref = ref,
                                         levels = paste(lvx, collapse = "\r"),
                                         stringsAsFactors = FALSE))
    }
  }
  varmap$role <- ifelse(varmap$var == spec$exposure, "exposure", "covariate")

  all_ids <- c("or_y", varmap$id)
  cc <- stats::complete.cases(dat[, all_ids, drop = FALSE])
  list(data = dat, cc = cc, varmap = varmap, levels = lv, ref_level = ref_level,
       ref_rule = ref_rule, declared = declared, unused_levels = unused,
       observed = observed, n_input = n_input, n_complete = sum(cc),
       n_outcome_missing = sum(is.na(ychr)), notes = notes)
}

# fixed-width prefix lookup: coefficient name -> (variable, level)
or_split_coef <- function(cn, varmap) {
  out <- data.frame(var = NA_character_, id = NA_character_, level = NA_character_,
                    stringsAsFactors = FALSE)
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

or_formula <- function(ids) {
  stats::reformulate(ids, response = "or_y")
}

# ---------------------------------------------------------- cumulative logit ---

# Unified fit record. beta/theta named numeric vectors; V is the covariance
# matrix of c(beta, theta) in that order.
.or_cum_record <- function(engine, fit, beta, theta, V, loglik, n, df, notes) {
  idx <- c(names(beta), names(theta))
  list(engine = engine, family = "cumulative", fit = fit, beta = beta, theta = theta,
       V = V[idx, idx, drop = FALSE], loglik = loglik, n = n, df = df, notes = notes)
}

.or_check_rank <- function(formula, data, beta_names) {
  mm <- stats::model.matrix(formula, data)
  expect <- setdiff(colnames(mm), "(Intercept)")
  if (!setequal(expect, beta_names)) {
    .or_stop("MS_RANK_DEFICIENT", sprintf(
      "the design matrix is rank deficient (dropped: %s); remove the aliased covariate or a duplicated indicator.",
      paste(setdiff(expect, beta_names), collapse = ", ")))
  }
  invisible(TRUE)
}

or_fit_clm <- function(formula, data, weights = NULL) {
  or_require("ordinal", "the cumulative-logit model")
  caught <- character(0)
  args <- list(formula = formula, data = data, link = "logit")
  if (!is.null(weights)) args$weights <- weights
  fit <- withCallingHandlers(
    do.call(ordinal::clm, args),
    warning = function(w) { caught <<- c(caught, conditionMessage(w)); invokeRestart("muffleWarning") },
    message = function(m) { caught <<- c(caught, trimws(conditionMessage(m))); invokeRestart("muffleMessage") })
  if (!identical(as.integer(fit$convergence$code), 0L)) {
    .or_stop("MS_MODEL_FAILED", sprintf("ordinal::clm did not converge cleanly (%s).",
                                        paste(fit$convergence$messages, collapse = "; ")))
  }
  .or_check_rank(formula, data, names(fit$beta))
  .or_cum_record("clm", fit, fit$beta, fit$alpha, stats::vcov(fit),
                 as.numeric(stats::logLik(fit)), nrow(data), Inf, caught)
}

or_fit_polr <- function(formula, data, weights = NULL) {
  or_require("MASS", "the polr cumulative-logit model")
  caught <- character(0)
  args <- list(formula = formula, data = data, Hess = TRUE, method = "logistic")
  if (!is.null(weights)) args$weights <- weights
  fit <- withCallingHandlers(
    do.call(MASS::polr, args),
    warning = function(w) { caught <<- c(caught, conditionMessage(w)); invokeRestart("muffleWarning") })
  if (!identical(as.integer(fit$convergence), 0L)) {
    .or_stop("MS_MODEL_FAILED", "MASS::polr did not converge.")
  }
  beta <- fit$coefficients
  .or_check_rank(formula, data, names(beta))
  .or_cum_record("polr", fit, beta, fit$zeta, stats::vcov(fit),
                 -fit$deviance / 2, nrow(data), Inf, caught)
}

or_fit_svyolr <- function(formula, design) {
  or_require("survey", "the survey-weighted proportional odds model")
  old <- getOption("survey.lonely.psu")
  options(survey.lonely.psu = attr(design, "ms_lonely_psu_default") %||% "adjust")
  on.exit(options(survey.lonely.psu = old), add = TRUE)
  caught <- character(0)
  fit <- withCallingHandlers(
    survey::svyolr(formula, design = design),
    warning = function(w) { caught <<- c(caught, conditionMessage(w)); invokeRestart("muffleWarning") })
  if (!identical(as.integer(fit$convergence), 0L)) {
    .or_stop("MS_MODEL_FAILED", "survey::svyolr did not converge.")
  }
  beta <- fit$coefficients
  .or_check_rank(formula, design$variables, names(beta))
  V <- stats::vcov(fit)
  if (any(!is.finite(diag(V)))) {
    .or_stop("MS_MODEL_FAILED", "survey::svyolr returned a non-finite design-based variance.")
  }
  .or_cum_record("svyolr", fit, beta, fit$zeta, V, -fit$deviance / 2,
                 nrow(design$variables), survey::degf(design), caught)
}

# tidy coefficient table from a cumulative record
or_tidy_cum <- function(rec, varmap, alpha, tier) {
  se <- sqrt(diag(rec$V))[names(rec$beta)]
  w <- or_wald(unname(rec$beta), unname(se), alpha, rec$df)
  sp <- or_split_coef(names(rec$beta), varmap)
  data.frame(tier = tier, coef = names(rec$beta), var = sp$var, id = sp$id, level = sp$level,
             category = NA_character_, w, stringsAsFactors = FALSE)
}

# ------------------------------------------------------------- multinomial ---

or_fit_multinom <- function(formula, data) {
  or_require("nnet", "the multinomial logit model")
  caught <- character(0)
  fit <- withCallingHandlers(
    do.call(nnet::multinom, list(formula = formula, data = data, trace = FALSE, Hess = TRUE,
                                 maxit = 1000)),
    warning = function(w) { caught <<- c(caught, conditionMessage(w)); invokeRestart("muffleWarning") })
  if (!identical(as.integer(fit$convergence), 0L)) {
    .or_stop("MS_MODEL_FAILED", "nnet::multinom reached the iteration limit without converging.")
  }
  B <- stats::coef(fit)
  if (!is.matrix(B)) {
    .or_stop("MS_MODEL_FAILED", "the multinomial fit has a single non-reference category; use a binary model.")
  }
  .or_check_rank(formula, data, setdiff(colnames(B), "(Intercept)"))
  V <- stats::vcov(fit)
  list(engine = "multinom", family = "multinomial", fit = fit, B = B, V = V,
       loglik = -fit$deviance / 2, n = nrow(data), df = Inf, notes = caught)
}

or_tidy_multi <- function(rec, varmap, alpha, tier) {
  B <- rec$B; out <- NULL
  for (cat in rownames(B)) {
    for (cn in setdiff(colnames(B), "(Intercept)")) {
      key <- paste0(cat, ":", cn)
      se <- sqrt(rec$V[key, key])
      w <- or_wald(B[cat, cn], se, alpha, Inf)
      sp <- or_split_coef(cn, varmap)
      out <- rbind(out, data.frame(tier = tier, coef = cn, var = sp$var, id = sp$id, level = sp$level,
                                   category = cat, w, stringsAsFactors = FALSE))
    }
  }
  out
}

# ------------------------------------------------- proportional odds checks ---

#' Likelihood-ratio test of a nominal (non-proportional) effect for each term.
#' Returns a data.frame(var, id, df, lrt, p_value) or an error note.
or_nominal_tests <- function(formula, data, varmap) {
  if (!or_pkg_ok("ordinal")) {
    return(list(ok = FALSE, note = "the ordinal package is not installed", table = NULL))
  }
  res <- tryCatch({
    fit <- do.call(ordinal::clm, list(formula = formula, data = data, link = "logit"))
    nt <- suppressWarnings(ordinal::nominal_test(fit))
    nt <- as.data.frame(nt)
    nt <- nt[rownames(nt) != "<none>", , drop = FALSE]
    k <- match(rownames(nt), varmap$id)
    data.frame(var = varmap$var[k], id = rownames(nt), df = nt$Df, lrt = nt$LRT,
               p_value = nt[["Pr(>Chi)"]], stringsAsFactors = FALSE)
  }, error = function(e) e)
  if (inherits(res, "error")) {
    return(list(ok = FALSE, note = conditionMessage(res), table = NULL))
  }
  list(ok = TRUE, note = NA_character_, table = res)
}

#' Brant (1990) test through the brant package (polr fit). Typed note when the
#' package is absent; never an error.
or_brant_test <- function(formula, data, varmap) {
  if (!or_pkg_ok("brant")) {
    return(list(ok = FALSE, code = "MS_MISSING_PACKAGE",
                note = "MS_MISSING_PACKAGE: the brant package is not installed; the Brant test was not run (the likelihood-ratio tests of nominal effects were).",
                table = NULL))
  }
  if (!or_pkg_ok("MASS")) {
    return(list(ok = FALSE, code = "MS_MISSING_PACKAGE",
                note = "MS_MISSING_PACKAGE: MASS is needed by brant; the Brant test was not run.",
                table = NULL))
  }
  res <- tryCatch({
    fit <- do.call(MASS::polr, list(formula = formula, data = data, Hess = TRUE, method = "logistic"))
    b <- suppressWarnings(utils::capture.output(m <- brant::brant(fit)))
    m <- as.matrix(m)
    sp <- or_split_coef(rownames(m), varmap)
    var <- ifelse(rownames(m) == "Omnibus", "Omnibus", sp$var)
    lev <- ifelse(rownames(m) == "Omnibus", NA_character_, sp$level)
    data.frame(var = var, level = lev, df = m[, "df"], stat = m[, "X2"],
               p_value = m[, "probability"], stringsAsFactors = FALSE, row.names = NULL)
  }, error = function(e) e)
  if (inherits(res, "error")) {
    return(list(ok = FALSE, code = "MS_MODEL_FAILED",
                note = sprintf("MS_MODEL_FAILED: the Brant test could not be computed (%s).", conditionMessage(res)),
                table = NULL))
  }
  list(ok = TRUE, code = NA_character_, note = NA_character_, table = res)
}

#' Partial proportional odds: clm(nominal = ~ flagged terms). Returns the
#' per-threshold odds ratios (odds of a higher category) for the relaxed terms.
or_fit_ppo <- function(formula, data, flagged_ids, varmap, alpha) {
  if (!or_pkg_ok("ordinal")) {
    return(list(ok = FALSE, note = "the ordinal package is not installed", table = NULL))
  }
  res <- tryCatch({
    fit <- do.call(ordinal::clm, list(formula = formula, data = data, link = "logit",
                                      nominal = stats::reformulate(flagged_ids)))
    if (!identical(as.integer(fit$convergence$code), 0L)) {
      stop(paste(fit$convergence$messages, collapse = "; "))
    }
    am <- fit$alpha.mat
    V <- stats::vcov(fit)
    thr <- colnames(am)
    out <- NULL
    for (cn in setdiff(rownames(am), "(Intercept)")) {
      sp <- or_split_coef(cn, varmap)
      for (j in seq_along(thr)) {
        key <- paste0(thr[j], ".", cn)
        est <- -am[cn, j]                     # clm nominal effects enter with the opposite sign
        se <- sqrt(V[key, key])
        w <- or_wald(est, se, alpha, Inf)
        out <- rbind(out, data.frame(var = sp$var, id = sp$id, level = sp$level, threshold_index = j,
                                     threshold = thr[j], w, stringsAsFactors = FALSE))
      }
    }
    list(ok = TRUE, note = NA_character_, table = out, loglik = as.numeric(stats::logLik(fit)),
         edf = fit$edf)
  }, error = function(e) list(ok = FALSE, note = conditionMessage(e), table = NULL))
  res
}

#' Design-based counterpart of the partial proportional odds model: one
#' quasi-binomial logistic regression per cumulative split on the survey design,
#' reporting the flagged terms only.
or_svy_cutspecific <- function(ids, design, levels_y, flagged_ids, varmap, alpha) {
  or_require("survey", "the design-based cut-specific models")
  old <- getOption("survey.lonely.psu")
  options(survey.lonely.psu = attr(design, "ms_lonely_psu_default") %||% "adjust")
  on.exit(options(survey.lonely.psu = old), add = TRUE)
  rhs <- paste(ids, collapse = " + ")
  df <- survey::degf(design)
  out <- NULL
  for (j in seq_len(length(levels_y) - 1)) {
    fml <- stats::as.formula(sprintf("I(as.integer(or_y) > %d) ~ %s", j, rhs))
    fit <- tryCatch(survey::svyglm(fml, design = design, family = stats::quasibinomial()),
                    error = function(e) NULL, warning = function(w) suppressWarnings(
                      survey::svyglm(fml, design = design, family = stats::quasibinomial())))
    if (is.null(fit)) next
    b <- stats::coef(fit); V <- stats::vcov(fit)
    for (cn in names(b)) {
      sp <- or_split_coef(cn, varmap)
      if (is.na(sp$id) || !sp$id %in% flagged_ids) next
      w <- or_wald(b[[cn]], sqrt(V[cn, cn]), alpha, df)
      out <- rbind(out, data.frame(var = sp$var, id = sp$id, level = sp$level, threshold_index = j,
                                   threshold = paste(levels_y[j], levels_y[j + 1], sep = "|"),
                                   w, stringsAsFactors = FALSE))
    }
  }
  out
}

# ------------------------------------------------------ predicted probabilities ---

# numerical Jacobian by central differences (no extra package)
.or_jacobian <- function(f, par) {
  f0 <- f(par)
  J <- matrix(0, nrow = length(f0), ncol = length(par))
  for (i in seq_along(par)) {
    h <- 1e-6 * max(1, abs(par[i]))
    up <- par; dn <- par; up[i] <- up[i] + h; dn[i] <- dn[i] - h
    J[, i] <- (f(up) - f(dn)) / (2 * h)
  }
  J
}

# probability function for a cumulative record: par = c(beta, theta)
.or_cum_probfun <- function(X, p, K) {
  function(par) {
    beta <- par[seq_len(p)]; theta <- par[p + seq_len(K - 1)]
    eta <- as.numeric(X %*% beta)
    cum <- stats::plogis(outer(eta, theta, function(e, t) t - e))     # m x (K-1)
    pr <- cbind(cum, 1) - cbind(0, cum)
    as.vector(t(pr))                                                  # row-major: obs 1 categories, obs 2 ...
  }
}

.or_multi_probfun <- function(X, p, K) {
  function(par) {
    B <- matrix(par, nrow = K - 1, byrow = TRUE)                      # rows: non-reference categories
    Xa <- cbind(1, X)
    eta <- cbind(0, Xa %*% t(B))
    ex <- exp(eta - apply(eta, 1, max))
    pr <- ex / rowSums(ex)
    as.vector(t(pr))
  }
}

#' Predicted category probabilities with delta-method (or parametric
#' bootstrap) intervals.
#'
#' rec: a fit record from or_fit_clm/polr/svyolr/multinom. X: m x p matrix whose
#' columns are the model's coefficient columns (no intercept). Returns a
#' data.frame (row = scenario, category).
or_predict_probs <- function(rec, X, levels_y, alpha = 0.05, method = "delta",
                             boot = 500L, seed = 20250813L) {
  K <- length(levels_y)
  if (identical(rec$family, "cumulative")) {
    nm <- names(rec$beta)
    X <- X[, nm, drop = FALSE]
    par <- c(rec$beta, rec$theta)
    V <- rec$V
    pf <- .or_cum_probfun(X, length(nm), K)
  } else {
    cn <- setdiff(colnames(rec$B), "(Intercept)")
    X <- X[, cn, drop = FALSE]
    keys <- as.vector(t(outer(rownames(rec$B), colnames(rec$B), paste, sep = ":")))
    par <- as.vector(t(rec$B))
    V <- rec$V[keys, keys, drop = FALSE]
    pf <- .or_multi_probfun(X, length(cn), K)
  }
  m <- nrow(X)
  p_hat <- pf(par)
  crit <- if (is.finite(rec$df)) stats::qt(1 - alpha / 2, rec$df) else stats::qnorm(1 - alpha / 2)
  if (identical(method, "bootstrap")) {
    or_require("MASS", "the parametric bootstrap")
    set.seed(seed)
    draws <- MASS::mvrnorm(boot, par, V)
    pm <- t(apply(draws, 1, pf))
    lo <- apply(pm, 2, stats::quantile, probs = alpha / 2, names = FALSE)
    hi <- apply(pm, 2, stats::quantile, probs = 1 - alpha / 2, names = FALSE)
    se <- apply(pm, 2, stats::sd)
  } else {
    J <- .or_jacobian(pf, par)
    se <- sqrt(pmax(rowSums((J %*% V) * J), 0))
    # interval on the logit scale keeps it inside (0, 1)
    ok <- p_hat > 1e-8 & p_hat < 1 - 1e-8 & is.finite(se)
    lo <- hi <- rep(NA_real_, length(p_hat))
    sl <- se[ok] / (p_hat[ok] * (1 - p_hat[ok]))
    lo[ok] <- stats::plogis(stats::qlogis(p_hat[ok]) - crit * sl)
    hi[ok] <- stats::plogis(stats::qlogis(p_hat[ok]) + crit * sl)
  }
  data.frame(scenario = rep(seq_len(m), each = K), category = rep(levels_y, times = m),
             probability = p_hat, se = se, ci_low = lo, ci_high = hi, stringsAsFactors = FALSE)
}

#' Scenario rows for the predicted probabilities: the exposure contrast with
#' every other predictor at its mean (continuous) or reference level (factor).
or_scenarios <- function(prep, spec, d, design = NULL) {
  vm <- prep$varmap
  ex <- vm[vm$role == "exposure", ]
  cov_ids <- vm$id[vm$role == "covariate"]
  base <- list()
  for (i in seq_len(nrow(vm))) {
    r <- vm[i, ]
    if (r$id == ex$id) next
    if (identical(r$type, "continuous")) {
      base[[r$id]] <- if (!is.null(design)) {
        tryCatch(as.numeric(survey::svymean(stats::as.formula(paste0("~", r$id)), design,
                                            na.rm = TRUE)),
                 error = function(e) mean(d[[r$id]], na.rm = TRUE))
      } else mean(d[[r$id]], na.rm = TRUE)
    } else {
      lv <- strsplit(r$levels, "\r", fixed = TRUE)[[1]]
      base[[r$id]] <- factor(r$ref, levels = lv)
    }
  }
  if (identical(ex$type, "continuous")) {
    q <- NULL
    if (!is.null(design)) {
      q <- tryCatch({
        qq <- survey::svyquantile(stats::as.formula(paste0("~", ex$id)), design,
                                  c(0.25, 0.75), ci = FALSE, na.rm = TRUE)
        as.numeric(unlist(qq))[1:2]
      }, error = function(e) NULL)
    }
    if (is.null(q) || any(!is.finite(q))) {
      q <- as.numeric(stats::quantile(d[[ex$id]], c(0.25, 0.75), na.rm = TRUE, names = FALSE))
    }
    vals <- q
    labs <- c(sprintf("25th percentile (%s)", format(signif(q[1], 4))),
              sprintf("75th percentile (%s)", format(signif(q[2], 4))))
    exv <- list(vals)
  } else {
    lv <- strsplit(ex$levels, "\r", fixed = TRUE)[[1]]
    labs <- lv
    exv <- list(factor(lv, levels = lv))
  }
  nd <- data.frame(row.names = seq_along(labs))
  nd[[ex$id]] <- exv[[1]]
  for (id in names(base)) nd[[id]] <- rep(base[[id]], length(labs))
  list(newdata = nd, labels = labs, exposure_id = ex$id)
}

# model-matrix columns for a scenario frame, without the intercept
or_scenario_matrix <- function(nd, ids, xlev_source) {
  mf <- nd[, ids, drop = FALSE]
  mm <- stats::model.matrix(stats::reformulate(ids), mf)
  mm[, colnames(mm) != "(Intercept)", drop = FALSE]
}

# ======================================================================== #
# WP-M1 extensions (2026-10-04): marginal standardised probabilities with a
# bootstrap interval, factor-versus-score trend test, exposure-by-subgroup
# interaction tests with within-stratum ratios, and E-values. Everything
# below runs only when the matching flag is given; the default route never
# calls any of it.
# ======================================================================== #

# or_y ~ ids, with an intercept-only formula for an empty list
or_formula0 <- function(ids) {
  if (length(ids)) stats::reformulate(ids, response = "or_y") else stats::as.formula("or_y ~ 1")
}

#' Log-likelihood and effective number of parameters of a plain fit, for
#' likelihood-ratio tests. No covariance matrix, no rank check: used for the
#' null, score and interaction models only.
or_raw_fit <- function(formula, data, nominal, engine = "clm") {
  if (nominal) {
    or_require("nnet", "the multinomial logit model")
    fit <- suppressWarnings(do.call(nnet::multinom, list(formula = formula, data = data, trace = FALSE,
                                                         maxit = 1000)))
    if (!identical(as.integer(fit$convergence), 0L)) {
      .or_stop("MS_MODEL_FAILED", "nnet::multinom reached the iteration limit without converging.")
    }
    return(list(ll = -fit$deviance / 2, edf = fit$edf))
  }
  if (identical(engine, "polr")) {
    or_require("MASS", "the polr cumulative-logit model")
    fit <- suppressWarnings(do.call(MASS::polr, list(formula = formula, data = data, method = "logistic")))
    if (!identical(as.integer(fit$convergence), 0L)) .or_stop("MS_MODEL_FAILED", "MASS::polr did not converge.")
    return(list(ll = -fit$deviance / 2, edf = length(fit$coefficients) + length(fit$zeta)))
  }
  or_require("ordinal", "the cumulative-logit model")
  fit <- suppressWarnings(suppressMessages(do.call(ordinal::clm, list(formula = formula, data = data, link = "logit"))))
  if (!identical(as.integer(fit$convergence$code), 0L)) {
    .or_stop("MS_MODEL_FAILED", sprintf("ordinal::clm did not converge cleanly (%s).",
                                        paste(fit$convergence$messages, collapse = "; ")))
  }
  list(ll = as.numeric(stats::logLik(fit)), edf = as.numeric(fit$edf))
}

# likelihood-ratio test of a nested pair of raw fits
or_lrt <- function(big, small) {
  chisq <- max(2 * (big$ll - small$ll), 0)
  df <- big$edf - small$edf
  list(chisq = chisq, df = df, p = if (df > 0) stats::pchisq(chisq, df, lower.tail = FALSE) else NA_real_)
}

#' The order of a categorical exposure's levels, lowest first, used to build
#' an integer score. A declared --exposure-order wins; otherwise the levels
#' must all be numbers and are sorted numerically. Anything else is refused:
#' the order of the levels is a scientific declaration (compare OR-04).
or_exposure_order <- function(varmap, declared = NULL) {
  ex <- varmap[varmap$role == "exposure", , drop = FALSE]
  lv <- strsplit(ex$levels, "\r", fixed = TRUE)[[1]]
  if (length(declared)) {
    if (anyDuplicated(declared) || !setequal(declared, lv)) {
      .or_stop("MS_INVALID_PARAMETER", sprintf(
        "--exposure-order must list every level of the exposure exactly once. Observed levels: %s; given: %s.",
        paste(lv, collapse = ", "), paste(declared, collapse = ", ")))
    }
    return(declared)
  }
  num <- suppressWarnings(as.numeric(lv))
  if (all(is.finite(num))) return(lv[order(num)])
  .or_stop("MS_INVALID_PARAMETER", sprintf(paste0(
    "the levels of the exposure (%s) are not numbers, so the engine cannot infer their order for the integer score. ",
    "Declare it with --exposure-order lowest,...,highest."), paste(lv, collapse = ", ")))
}

# integer score 1..K of a factor column given the declared order
or_score_column <- function(x, ord) match(as.character(x), ord)

#' Coefficient rows of one model term, on the ratio scale. `term` is either a
#' coefficient-name prefix (an exposure column) or an exact name (the score).
#' Returns one row per outcome category (nominal) or a single row (cumulative).
or_term_ratio <- function(rec, term, alpha = 0.05) {
  one <- function(b, se, cat, df) {
    w <- or_wald(b, se, alpha, df)
    data.frame(category = cat, w, stringsAsFactors = FALSE)
  }
  if (identical(rec$family, "multinomial")) {
    B <- rec$B
    cn <- colnames(B)[substr(colnames(B), 1, nchar(term)) == term & !grepl(":", colnames(B), fixed = TRUE)]
    if (length(cn) != 1) return(NULL)
    do.call(rbind, lapply(rownames(B), function(cat) {
      key <- paste0(cat, ":", cn)
      one(B[cat, cn], sqrt(rec$V[key, key]), cat, Inf)
    }))
  } else {
    cn <- names(rec$beta)[substr(names(rec$beta), 1, nchar(term)) == term & !grepl(":", names(rec$beta), fixed = TRUE)]
    if (length(cn) != 1) return(NULL)
    one(unname(rec$beta[cn]), sqrt(rec$V[cn, cn]), NA_character_, rec$df)
  }
}

or_fit_by_engine <- function(formula, data, nominal, engine) {
  if (nominal) or_fit_multinom(formula, data)
  else if (identical(engine, "svyolr")) .or_stop("MS_NOT_IMPLEMENTED", "this fit is not available under a survey design.")
  else if (identical(engine, "clm")) or_fit_clm(formula, data)
  else or_fit_polr(formula, data)
}

# ------------------------------------------------ marginal standardisation ---

# the exposure scenario's model matrix over every analysis row
or_marginal_X <- function(d, ids, ex_id, val) {
  nd <- d[, ids, drop = FALSE]
  nd[[ex_id]] <- rep(val, nrow(nd))
  mm <- stats::model.matrix(stats::reformulate(ids), nd)
  mm[, colnames(mm) != "(Intercept)", drop = FALSE]
}

.or_marg_pars <- function(rec, K) {
  if (identical(rec$family, "cumulative")) {
    cols <- names(rec$beta)
    list(par = c(rec$beta, rec$theta), V = rec$V,
         mk = function(X) .or_cum_probfun(X[, cols, drop = FALSE], length(cols), K))
  } else {
    cn <- setdiff(colnames(rec$B), "(Intercept)")
    keys <- as.vector(t(outer(rownames(rec$B), colnames(rec$B), paste, sep = ":")))
    list(par = as.vector(t(rec$B)), V = rec$V[keys, keys, drop = FALSE],
         mk = function(X) .or_multi_probfun(X[, cn, drop = FALSE], length(cn), K))
  }
}

# weighted average of the predicted category probabilities, scenario-major
.or_marg_fun <- function(rec, Xs, K, w) {
  mp <- .or_marg_pars(rec, K)
  pfs <- lapply(Xs, mp$mk)
  f <- function(par) unlist(lapply(pfs, function(pf) {
    P <- matrix(pf(par), ncol = K, byrow = TRUE)
    colSums(P * w) / sum(w)
  }))
  list(f = f, par = mp$par, V = mp$V)
}

#' Marginally standardised category probabilities: every analysis row's
#' exposure is set to each scenario value in turn, the model's category
#' probabilities are predicted, and they are averaged over the rows
#' (weighted when `w` is given). Interval: delta method on the logit scale
#' (ci = "delta") or none (the bootstrap interval is added by the caller).
or_marginal_probs <- function(rec, Xs, levels_y, w = NULL, alpha = 0.05, ci = c("delta", "none")) {
  ci <- match.arg(ci)
  K <- length(levels_y); S <- length(Xs)
  if (is.null(w)) w <- rep(1, nrow(Xs[[1]]))
  mf <- .or_marg_fun(rec, Xs, K, w)
  est <- mf$f(mf$par)
  se <- rep(NA_real_, length(est)); lo <- hi <- se
  if (identical(ci, "delta")) {
    J <- .or_jacobian(mf$f, mf$par)
    se <- sqrt(pmax(rowSums((J %*% mf$V) * J), 0))
    crit <- if (is.finite(rec$df)) stats::qt(1 - alpha / 2, rec$df) else stats::qnorm(1 - alpha / 2)
    ok <- est > 1e-8 & est < 1 - 1e-8 & is.finite(se)
    sl <- se[ok] / (est[ok] * (1 - est[ok]))
    lo[ok] <- stats::plogis(stats::qlogis(est[ok]) - crit * sl)
    hi[ok] <- stats::plogis(stats::qlogis(est[ok]) + crit * sl)
  }
  data.frame(scenario = rep(seq_len(S), each = K), category = rep(levels_y, times = S),
             probability = est, se = se, ci_low = lo, ci_high = hi, stringsAsFactors = FALSE)
}

#' Nonparametric bootstrap of the marginal probabilities: resample the
#' analysis rows with replacement, refit the primary model, re-standardise on
#' the resample. A resample whose fit fails or does not converge is not
#' counted (n_ok). Returns the matrix of converged resamples (rows) by
#' scenario-major probabilities (columns).
or_marginal_boot <- function(fit_fun, d, ids, ex_id, vals, K, w, B, seed) {
  set.seed(seed)
  n <- nrow(d)
  if (is.null(w)) w <- rep(1, n)
  arr <- matrix(NA_real_, nrow = B, ncol = length(vals) * K)
  for (b in seq_len(B)) {
    idx <- sample.int(n, replace = TRUE)
    db <- d[idx, , drop = FALSE]
    pr <- tryCatch({
      rec <- fit_fun(db)
      Xs <- lapply(seq_along(vals), function(s) or_marginal_X(db, ids, ex_id, vals[s]))
      .or_marg_fun(rec, Xs, K, w[idx])$f(.or_marg_pars(rec, K)$par)
    }, error = function(e) NULL)
    if (!is.null(pr) && all(is.finite(pr))) arr[b, ] <- pr
  }
  # test hook (like MEDSTAT_ORDINAL_SIMULATE_MISSING): treat the first share of
  # the resamples as non-converged so the 90% refusal rule can be exercised
  sim <- suppressWarnings(as.numeric(Sys.getenv("MEDSTAT_ORDINAL_SIMULATE_BOOT_FAIL", "0")))
  if (is.finite(sim) && sim > 0) arr[seq_len(min(B, ceiling(sim * B))), ] <- NA_real_
  ok <- !is.na(arr[, 1])
  list(draws = arr[ok, , drop = FALSE], n_ok = sum(ok), n_boot = B)
}

# ------------------------------------------------------------- trend test ---

#' Factor-versus-score likelihood-ratio test of departure from a log-linear
#' trend, for every covariate tier, on the same complete-case rows.
#'
#' d: analysis rows with the score column `or_score` already added.
#' tiers: list(name = covariate ids). Returns one row per tier and outcome
#' category (nominal) or one row per tier (cumulative).
or_trend_test <- function(d, ex_id, tiers, nominal, engine, K_ex, J, alpha = 0.05) {
  out <- NULL
  for (tn in names(tiers)) {
    cov <- tiers[[tn]]
    f_fac <- or_raw_fit(or_formula0(c(ex_id, cov)), d, nominal, engine)
    f_scr <- or_raw_fit(or_formula0(c("or_score", cov)), d, nominal, engine)
    f_nul <- or_raw_fit(or_formula0(cov), d, nominal, engine)
    mult <- if (nominal) J - 1 else 1
    dep <- or_lrt(f_fac, f_scr); ovr <- or_lrt(f_fac, f_nul); trd <- or_lrt(f_scr, f_nul)
    if (!isTRUE(all.equal(dep$df, (K_ex - 2) * mult)) || !isTRUE(all.equal(ovr$df, (K_ex - 1) * mult)) ||
        !isTRUE(all.equal(trd$df, mult))) {
      .or_stop("MS_MODEL_FAILED", sprintf(paste0(
        "the likelihood-ratio degrees of freedom (%g, %g, %g) differ from the expected (%g, %g, %g); ",
        "a level of the exposure or an outcome category is probably empty or aliased."),
        dep$df, ovr$df, trd$df, (K_ex - 2) * mult, (K_ex - 1) * mult, mult))
    }
    rec <- or_fit_by_engine(or_formula0(c("or_score", cov)), d, nominal, engine)
    tr <- or_term_ratio(rec, "or_score", alpha)
    out <- rbind(out, data.frame(
      tier = tn, category = tr$category, n = nrow(d), ratio = tr$ratio, ci_low = tr$ci_low, ci_high = tr$ci_high,
      p_value = tr$p_value, lrt_departure_chisq = dep$chisq, lrt_departure_df = dep$df, lrt_departure_p = dep$p,
      lrt_overall_chisq = ovr$chisq, lrt_overall_df = ovr$df, lrt_overall_p = ovr$p,
      lrt_trend_chisq = trd$chisq, lrt_trend_df = trd$df, lrt_trend_p = trd$p, stringsAsFactors = FALSE))
  }
  out
}

# -------------------------------------------------------------- subgroups ---

#' Validate --subgroups columns before any model is fitted (same contract as
#' assoc-workflow: a continuous column is refused).
or_check_subgroups <- function(dat, subgroups, exposure, outcome, categorical = character(0)) {
  for (sv in subgroups) {
    if (!sv %in% names(dat)) .or_stop("MS_MISSING_COLUMNS", sprintf("--subgroups column '%s' was not found in the data.", sv))
    if (identical(sv, exposure) || identical(sv, outcome)) {
      .or_stop("MS_INVALID_PARAMETER", sprintf("--subgroups must not name the exposure or the outcome ('%s').", sv))
    }
    x <- dat[[sv]]
    nu <- length(unique(x[!is.na(x)]))
    if (nu < 2) .or_stop("MS_INVALID_PARAMETER", sprintf("--subgroups column '%s' has fewer than two levels.", sv))
    cl <- tryCatch(classify_variable(x, var_name = sv)$type, error = function(e) NA_character_)
    if (!sv %in% categorical && identical(cl, "continuous") && nu > 6L) {
      .or_stop("MS_INVALID_PARAMETER", sprintf(paste0(
        "--subgroups column '%s' is continuous; subgroup analyses need a categorical column ",
        "(create it first, for example %s_group = ifelse(%s < cut, 'low', 'high'), or pass a column with at most 6 levels, ",
        "or name it in --categorical)."), sv, sv, sv))
    }
    if (nu > 12L) {
      .or_stop("MS_INVALID_PARAMETER", sprintf("--subgroups column '%s' has %d levels; collapse it to at most 12 first.", sv, nu))
    }
  }
  invisible(TRUE)
}

#' Exposure-by-subgroup interaction tests (likelihood ratio, one per subgroup
#' variable, Benjamini-Hochberg across variables) and within-stratum ratios of
#' the exposure's single-df term.
#'
#' d: analysis rows. varmap describes the predictors. `cov_vars` are the
#' variable names of the primary tier's covariates. `ex_term` is the column
#' carrying the exposure as one coefficient (the exposure itself when it is
#' continuous or two-level, else `or_score`).
or_subgroups <- function(d, subgroups, varmap, cov_vars, ex_term, nominal, engine, J, alpha = 0.05,
                         min_cat_n = 5L) {
  cov_ids_all <- varmap$id[match(cov_vars, varmap$var)]
  inter <- list(); strata <- list()
  prune <- function(ids, ds) ids[vapply(ids, function(id) length(unique(ds[[id]][!is.na(ds[[id]])])) > 1, logical(1))]
  dropl <- function(ds) {
    for (nm in names(ds)) if (is.factor(ds[[nm]]) && !identical(nm, "or_y")) ds[[nm]] <- droplevels(ds[[nm]])
    ds
  }
  rec_all <- tryCatch(or_fit_by_engine(or_formula0(c(ex_term, cov_ids_all)), dropl(d), nominal, engine),
                      error = function(e) NULL)
  overall <- if (is.null(rec_all)) NULL else or_term_ratio(rec_all, ex_term, alpha)
  cats <- if (nominal) levels(d$or_y)[-1] else NA_character_
  for (sv in subgroups) {
    raw <- trimws(as.character(d[[sv]])); raw[!nzchar(raw)] <- NA_character_
    keep <- !is.na(raw)
    lv <- .or_sort_values(raw)
    ds <- d[keep, , drop = FALSE]
    ds$or_sg <- factor(raw[keep], levels = lv)
    n_missing <- sum(!keep)
    sv_cov <- cov_ids_all[!(cov_vars %in% sv)]
    ds <- dropl(ds)
    S <- nlevels(ds$or_sg)
    f0 <- or_formula0(c(ex_term, sv_cov, "or_sg"))
    f1 <- or_formula0(c(ex_term, sv_cov, "or_sg", paste0(ex_term, ":or_sg")))
    it <- tryCatch({
      a <- or_raw_fit(f0, ds, nominal, engine); b <- or_raw_fit(f1, ds, nominal, engine)
      r <- or_lrt(b, a)
      want <- (S - 1) * (if (nominal) J - 1 else 1)
      if (!isTRUE(all.equal(r$df, want))) {
        list(chisq = NA_real_, df = r$df, p = NA_real_,
             note = sprintf("the interaction model is rank deficient (df %g instead of %g); an empty cell is likely", r$df, want))
      } else c(r, list(note = NA_character_))
    }, error = function(e) list(chisq = NA_real_, df = NA_real_, p = NA_real_, note = conditionMessage(e)))
    inter[[sv]] <- data.frame(subgroup = sv, n = nrow(ds), n_missing = n_missing, levels = S, lrt_chisq = it$chisq,
                              lrt_df = it$df, p_interaction = it$p, note = it$note, stringsAsFactors = FALSE)
    for (l in lv) {
      dl <- dropl(ds[ds$or_sg == l, , drop = FALSE])
      cnt <- table(factor(as.character(dl$or_y), levels = levels(d$or_y)))
      ids_s <- prune(c(ex_term, sv_cov), dl)
      note <- NA_character_; tr <- NULL
      if (!ex_term %in% ids_s) {
        note <- "the exposure has a single value in this stratum"
      } else {
        if (any(cnt < min_cat_n)) note <- sprintf("an outcome category has fewer than %d observations in this stratum", min_cat_n)
        rec <- tryCatch(or_fit_by_engine(or_formula0(ids_s), dl, nominal, engine), error = function(e) e)
        if (inherits(rec, "error")) {
          note <- paste0(if (is.na(note)) "" else paste0(note, "; "), "fit failed: ", conditionMessage(rec))
        } else {
          tr <- or_term_ratio(rec, ex_term, alpha)
        }
      }
      if (is.null(tr)) {
        tr <- data.frame(category = cats, ratio = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
                         p_value = NA_real_, stringsAsFactors = FALSE)
      }
      strata[[length(strata) + 1]] <- cbind(
        data.frame(subgroup = sv, level = l, n_stratum = nrow(dl), stringsAsFactors = FALSE),
        as.data.frame(as.list(stats::setNames(as.integer(cnt), paste0("n_", names(cnt)))), check.names = FALSE),
        tr[, c("category", "ratio", "ci_low", "ci_high", "p_value")], note = note, stringsAsFactors = FALSE)
    }
  }
  inter <- do.call(rbind, inter); rownames(inter) <- NULL
  inter$p_bh <- NA_real_
  ok <- is.finite(inter$p_interaction)
  inter$p_bh[ok] <- stats::p.adjust(inter$p_interaction[ok], method = "BH")
  strata <- do.call(rbind, strata)
  list(interaction = inter, strata = strata, overall = overall)
}

# ---------------------------------------------------------------- E-values ---

# E-value of a ratio (VanderWeele and Ding 2017, eq. 1); a ratio below 1 is inverted first
.or_ev_rr <- function(rr) { rr <- ifelse(rr < 1, 1 / rr, rr); rr + sqrt(rr * (rr - 1)) }

#' E-value for a point estimate and the confidence limit closer to the null.
#' rare = TRUE: the odds ratio is used as the risk ratio. rare = FALSE: the
#' approximate risk ratio is sqrt(OR). The EValue package is used when it is
#' installed (and not simulated missing), else the closed form; both give the
#' same numbers and or_evalue_engine() says which ran.
or_evalue_one <- function(est, lo, hi, rare, use_pkg = TRUE) {
  if (!all(is.finite(c(est, lo, hi))) || est <= 0 || lo <= 0 || hi <= 0) {
    return(c(point = NA_real_, ci = NA_real_))
  }
  if (use_pkg && or_pkg_ok("EValue")) {
    e <- suppressMessages(suppressWarnings(EValue::evalues.OR(est, lo, hi, rare = rare)))
    lw <- e["E-values", "lower"]; up <- e["E-values", "upper"]
    ci <- if (!is.na(up)) up else lw
    return(c(point = unname(e["E-values", "point"]), ci = unname(ci)))
  }
  cv <- function(x) if (rare) x else sqrt(x)
  e <- cv(est); l <- cv(lo); h <- cv(hi)
  ci <- if (l <= 1 && h >= 1) 1 else if (e >= 1) .or_ev_rr(l) else .or_ev_rr(h)
  c(point = .or_ev_rr(e), ci = ci)
}

or_evalue_engine <- function() if (or_pkg_ok("EValue")) "EValue" else "closed form"

#' E-value table for the primary tier's exposure contrasts (and the per-level
#' score ratio when the trend test ran). res: the results object.
or_build_evalues <- function(res, rare) {
  prim <- res$tiers[[res$primary]]$tidy
  ex <- prim[prim$var == res$exposure, , drop = FALSE]
  k <- match(res$exposure, res$varmap$var)
  per_unit <- identical(res$varmap$type[k], "continuous")
  rows <- data.frame(
    category = ex$category,
    contrast = if (per_unit) rep("per 1-unit increase", nrow(ex)) else sprintf("%s vs %s", ex$level, res$varmap$ref[k]),
    kind = "level contrast", estimate = ex$ratio, ci_low = ex$ci_low, ci_high = ex$ci_high, stringsAsFactors = FALSE)
  if (!is.null(res$trend)) {
    t <- res$trend[res$trend$tier == res$primary, , drop = FALSE]
    rows <- rbind(rows, data.frame(category = t$category, contrast = "per level (integer score)", kind = "per-level score",
                                   estimate = t$ratio, ci_low = t$ci_low, ci_high = t$ci_high, stringsAsFactors = FALSE))
  }
  ev <- t(vapply(seq_len(nrow(rows)), function(i) or_evalue_one(rows$estimate[i], rows$ci_low[i], rows$ci_high[i], rare),
                 numeric(2)))
  rows$rare_assumed <- rare
  rows$evalue_point <- ev[, 1]
  rows$evalue_ci <- ev[, 2]
  rows$tier <- res$primary
  rows
}

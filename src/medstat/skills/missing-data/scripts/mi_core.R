#!/usr/bin/env Rscript
# mi_core.R -- the multiple-imputation engine behind run_mi.R.
#
# ASCII only on purpose (_shared/docs/CONVENTIONS.md rule 2).
#
# Everything in this file is a plain function: no I/O, no global state, no
# printing except explicit progress callbacks passed in by the caller. The
# CLI layer (run_mi.R) owns the filesystem; the QC layer (mi_qc.R) owns the
# guardrail rules; the report layer (mi_report.R) owns prose. This file owns
# numbers only.
#
# Method basis: research/phase2/P1-missing-data.md ("the spec" below).

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# ---------------------------------------------------------------- helpers ----

csv_list <- function(v) {
  if (is.null(v)) return(character(0))
  v <- trimws(strsplit(as.character(v), ",", fixed = TRUE)[[1]])
  v[nzchar(v)]
}

# apply_var_labels(): raw column name -> reader-facing display name.
# Same convention as assoc-workflow/baseline-table's --labels. Anything with
# no mapping falls back to its raw name unchanged; this NEVER errors, because
# a missing label must not be able to block a run (it is a cosmetic concern,
# flagged by QC rule MD-15 instead).
apply_var_labels <- function(x, var_labels) {
  if (is.null(var_labels) || !length(var_labels)) return(x)
  out <- as.character(x)
  hit <- out %in% names(var_labels)
  out[hit] <- unname(var_labels[out[hit]])
  out
}

# fmt_ci_v(): vectorised wrapper around report_engine.R's fmt_ci(), which
# deliberately takes two SCALARS (it errors on a vector, so a caller cannot
# accidentally format a whole column with one interval's separator rule).
# Table builders need a column at a time, hence this wrapper; NA in either
# bound renders as the render layer's own missing marker.
fmt_ci_v <- function(lo, hi, digits = 2, na_string = "--") {
  vapply(seq_along(lo), function(i) {
    if (is.na(lo[i]) || is.na(hi[i])) na_string else fmt_ci(lo[i], hi[i], digits = digits)
  }, character(1))
}

# Reader-facing names for imputation methods. The engine works in mice's own
# method vocabulary ("pmm", "logreg", ...); a published Methods section and a
# table a reviewer reads must not, so every reader-facing surface goes
# through this map (a previous acceptance review of a sibling module flagged
# exactly this class of leak).
METHOD_LABELS <- c(
  pmm = "predictive mean matching", midastouch = "predictive mean matching (midastouch)",
  logreg = "logistic regression", logreg.boot = "bootstrap logistic regression",
  polyreg = "polytomous regression", polr = "proportional-odds regression",
  cart = "classification and regression tree", rf = "random forest",
  norm = "Bayesian linear regression", norm.nob = "linear regression, no parameter uncertainty",
  norm.boot = "bootstrap linear regression", sample = "random draw from observed values",
  lda = "linear discriminant analysis", ri = "random indicator")

method_display <- function(m) {
  out <- as.character(m)
  out[!nzchar(out)] <- "not imputed"
  hit <- out %in% names(METHOD_LABELS)
  out[hit] <- unname(METHOD_LABELS[out[hit]])
  out
}

# parse_level_labels(): "VAR=1:Male,2:Female;VAR2=1:A,2:B" ->
#   list(VAR = c(`1` = "Male", `2` = "Female"), VAR2 = c(`1` = "A", `2` = "B")).
#
# Companion to run_mi.R's parse_kv_list(), but two levels deep: variables are
# separated by ";", then within a variable, level:label pairs by ",", then
# code and label by the FIRST ":" (so a label containing ":" is not
# truncated -- same rule parse_kv_list() applies to "="). Pure parsing, no
# I/O, so this belongs here rather than in the CLI layer.
parse_level_labels <- function(s) {
  if (is.null(s) || !nzchar(s)) return(NULL)
  var_parts <- trimws(strsplit(s, ";", fixed = TRUE)[[1]])
  var_parts <- var_parts[nzchar(var_parts)]
  if (!length(var_parts)) return(NULL)
  out <- list()
  for (vp in var_parts) {
    eq <- regexpr("=", vp, fixed = TRUE)
    if (eq < 0) {
      stop(sprintf("MS_INVALID_PARAMETER: could not parse '%s' in --level-labels; expected VAR=code:Label,code:Label.", vp), call. = FALSE)
    }
    vname <- trimws(substr(vp, 1, eq - 1))
    rest <- substr(vp, eq + 1, nchar(vp))
    lvl_parts <- trimws(strsplit(rest, ",", fixed = TRUE)[[1]])
    lvl_parts <- lvl_parts[nzchar(lvl_parts)]
    if (!length(lvl_parts)) {
      stop(sprintf("MS_INVALID_PARAMETER: --level-labels entry for '%s' has no code:Label pairs.", vname), call. = FALSE)
    }
    codes <- character(length(lvl_parts)); labs <- character(length(lvl_parts))
    for (i in seq_along(lvl_parts)) {
      lp <- lvl_parts[i]
      j <- regexpr(":", lp, fixed = TRUE)
      if (j < 0) {
        stop(sprintf("MS_INVALID_PARAMETER: could not parse '%s' in --level-labels for '%s'; expected code:Label.", lp, vname), call. = FALSE)
      }
      codes[i] <- trimws(substr(lp, 1, j - 1)); labs[i] <- trimws(substr(lp, j + 1, nchar(lp)))
    }
    out[[vname]] <- stats::setNames(labs, codes)
  }
  out
}

# term_display_map(): model coefficient name -> reader-facing text.
#
# A fitted model names a factor's coefficients by pasting the level onto the
# variable ("raceHispanic", "sexMale" -- or, when the source column was a
# NUMERIC code turned into a factor via --factor-vars, "race2", "sex2": the
# level text IS the raw code, because factor() has nothing else to name it).
# Printing that in a table or a Methods paragraph exposes the raw code with
# no way for the user to fix it (audit F-02 / acceptance T2), so every
# reader-facing surface maps them to "Label: Level" first, and the LEVEL half
# of that also goes through level_labels when the caller supplied one (see
# parse_level_labels() / --level-labels). A level with no entry in
# level_labels falls back to the raw level text, same as apply_var_labels()
# falls back to the raw column name. The .csv files keep the raw coefficient
# names, because that is what a downstream program re-parsing this run needs.
term_display_map <- function(prep, var_labels = NULL, level_labels = NULL) {
  map <- c("(Intercept)" = "Intercept")
  vars <- unique(c(prep$analysis_vars, prep$outcome_cols, prep$aux_vars))
  for (v in vars) {
    x <- prep$work[[v]]
    if (is.null(x)) next
    lbl <- apply_var_labels(v, var_labels)
    if (is.factor(x)) {
      lv_map <- if (!is.null(level_labels)) level_labels[[v]] else NULL
      for (lv in levels(x)) {
        lv_disp <- if (!is.null(lv_map) && lv %in% names(lv_map)) unname(lv_map[[lv]]) else lv
        map[paste0(v, lv)] <- sprintf("%s: %s", lbl, lv_disp)
      }
    }
    map[v] <- lbl
  }
  map
}

display_terms <- function(terms, map) {
  out <- as.character(terms)
  hit <- out %in% names(map)
  out[hit] <- unname(map[out[hit]])
  out
}

# forest_panel_label(): the CC-vs-MI forest plot's per-arm panel/legend
# label, with that arm's own unweighted N folded directly into the text.
#
# Why here and not inline in run_mi.R: forest.R's multi-model/multi-method
# preset is specified to show ONE shared N per model term across panels (the
# P0 spec's rule that compared models/methods share one complete-case
# sample), so its built-in N column silently collapses to the first panel's
# value when the panels genuinely differ -- which they do BY CONSTRUCTION in
# this module's one use of that preset (audit F-01 / acceptance T1: the
# figure printed "1,605" under the Multiple-imputation series too, while the
# comparison table, the draft text and the figure's own footnote all say
# 2,340). Rather than feed the shared renderer a per-panel N it is not built
# to show correctly, both arms' true N are carried in the panel label
# instead (which forest.R renders verbatim as the legend/column header), and
# the caller sets n_unweighted to NA so the built-in column stays blank
# rather than printing a number that is wrong for one of the two series.
forest_panel_label <- function(analysis_id, n_cc, n_mi) {
  is_cc <- identical(analysis_id, "cca")
  n <- if (is_cc) n_cc else n_mi
  base <- if (is_cc) "Complete case" else "Multiple imputation"
  sprintf("%s (n = %s)", base, format(as.integer(n), big.mark = ","))
}

# ms_rhat(): rstan-free convergence diagnostic for a mids object.
#
# BUG HISTORY / WHY NOT mice::convergence(): mice::convergence(diagnostic =
# "psrf") calls rstan::Rhat() internally. On this machine rstan 2.32.7
# installs but its DLL will not load ("unable to load shared object
# .../rstan/libs/x64/rstan.dll"), so that entire code path is dead (spec
# Sec 3.2, blocker B1). posterior::rhat() is the same split-chain,
# rank-normalised statistic rstan wraps, and posterior loads fine, so this
# function goes straight to it with imp$chainMean, a
# [variable, iteration, chain] array.
#
# Do NOT replace this with a hand-rolled Gelman-Rubin formula: the naive
# sqrt(varplus/W) version returns values BELOW 1 when between-chain variance
# is tiny, which cannot be compared against the conventional 1.05 threshold
# at all (spec Sec 3.2).
ms_rhat <- function(imp) {
  if (!requireNamespace("posterior", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: convergence diagnostics need the posterior package (install.packages('posterior')).", call. = FALSE)
  }
  cm <- imp$chainMean
  vars <- dimnames(cm)[[1]]
  rows <- lapply(vars, function(v) {
    M <- cm[v, , , drop = TRUE]
    if (is.null(dim(M))) M <- matrix(M, ncol = 1)
    if (all(is.na(M))) {
      return(data.frame(variable = v, rhat = NA_real_, ess_bulk = NA_real_,
                        n_iterations = nrow(M), n_chains = ncol(M), stringsAsFactors = FALSE))
    }
    data.frame(variable = v,
               rhat = tryCatch(as.numeric(posterior::rhat(M)), error = function(e) NA_real_),
               ess_bulk = tryCatch(as.numeric(posterior::ess_bulk(M)), error = function(e) NA_real_),
               n_iterations = nrow(M), n_chains = ncol(M), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# ms_m_needed(): von Hippel (2020) two-stage quadratic rule for how many
# imputations the observed FMI actually calls for.
#
# This is an exact re-implementation of the formula shipped in
# howManyImputations 0.2.5 (verified digit-for-digit against the package on
# this machine: 2 vs 2, 64 vs 64, 109 vs 109). It exists as a local function
# because how_many_imputations() refuses a mitools MIcombine result -- it
# errors with "No `tidy()` method recognized for this list." -- which is
# exactly the object the survey path produces (spec Sec 2.3, blocker B3).
#
# Treat the answer as a red/green light on "is m=5 enough", not as a precise
# target: feeding it pilots of m = 5 / 10 / 20 on ONE dataset gave 41 / 22 /
# 30, because it consumes the UPPER confidence limit of an FMI that is itself
# poorly estimated at small m (spec Sec 2.3).
ms_m_needed <- function(fmi_max, m, cv = 0.05, alpha = 0.05) {
  if (!is.finite(fmi_max) || fmi_max <= 0) return(NA_integer_)
  fmi_max <- min(fmi_max, 0.999)
  z <- stats::qnorm(1 - alpha / 2)
  fmiu <- stats::plogis(stats::qlogis(fmi_max) + z * sqrt(2 / m))
  as.integer(ceiling(1 + 0.5 * (fmiu / cv)^2))
}

# ms_mi_wald(): multi-degree-of-freedom Wald test on a pooled MI result.
#
# mice::D1/D2/D3 and survey::regTermTest() BOTH refuse the survey+mitools
# path -- D1 errors with "object '.design' not found", regTermTest with "no
# terms component nor attribute" (spec Sec 4.4) -- so an overall test for a
# multi-level categorical term has to be assembled here.
#
# The denominator df is the SMALLEST Barnard-Rubin df among the tested
# coefficients. That is a deliberately conservative engineering choice, not a
# published formula: there is no multivariate Barnard-Rubin pooled df. The
# choice is stated in the drafted Methods text and printed in the diagnostics
# table, per the spec's MUST rule 12.
ms_mi_wald <- function(estimates, vcov_mat, df_vec, idx) {
  if (!length(idx)) stop("MS_INVALID_PARAMETER: no coefficient matched the term being tested.", call. = FALSE)
  b <- estimates[idx]
  V <- vcov_mat[idx, idx, drop = FALSE]
  Vi <- tryCatch(solve(V), error = function(e) NULL)
  if (is.null(Vi)) {
    return(list(statistic = NA_real_, df1 = length(idx), df2 = NA_real_, p_value = NA_real_,
                df2_source = "not estimable (singular covariance)"))
  }
  f <- as.numeric(t(b) %*% Vi %*% b) / length(idx)
  df2 <- suppressWarnings(min(df_vec[idx], na.rm = TRUE))
  if (!is.finite(df2)) df2 <- Inf
  list(statistic = f, df1 = length(idx), df2 = df2,
       p_value = stats::pf(f, length(idx), df2, lower.tail = FALSE),
       df2_source = "smallest Barnard-Rubin df among the tested coefficients")
}

# Deterministic fingerprint of an imputation specification. Downstream
# modules put this in effect_table's model_spec_hash column so "the figure
# and the table came from the same imputation" is machine-checkable.
mi_spec_hash <- function(impute_vars, method, predictor_matrix, m, maxit, seed) {
  payload <- paste(
    paste(sort(impute_vars), collapse = ","),
    paste(names(method), method, sep = "=", collapse = ";"),
    paste(rownames(predictor_matrix), apply(predictor_matrix, 1, paste, collapse = ""), sep = ":", collapse = "|"),
    m, maxit, seed, sep = "||")
  if (requireNamespace("digest", quietly = TRUE)) {
    return(substr(digest::digest(payload, algo = "sha1"), 1, 16))
  }
  # No digest package: a stable, dependency-free 64-bit-ish fold. Good enough
  # for "did these two artefacts come from the same spec", which is all this
  # column is ever compared for.
  b <- utils::head(as.integer(charToRaw(payload)), 100000L)
  h1 <- sum(b * seq_along(b)) %% 2147483647
  h2 <- sum(b * rev(seq_along(b))) %% 2147483647
  sprintf("%08x%08x", h1, h2)
}

# --------------------------------------------------- imputation model prep ----

CONTINUOUS_METHODS <- c("pmm", "midastouch", "sample", "cart", "rf", "norm", "norm.nob",
                        "norm.boot", "norm.predict", "quadratic", "ri", "lasso.norm",
                        "lasso.select.norm")
CATEGORICAL_METHODS <- c("logreg", "logreg.boot", "polyreg", "polr", "lda", "cart", "rf",
                         "sample", "lasso.logreg", "lasso.select.logreg")
# Deterministic / single-imputation methods: these produce ONE value per
# missing cell with no between-imputation variability, which collapses
# Rubin's between-imputation variance to (near) zero and understates the
# standard error. Refused outright (spec NEVER rule 4).
SINGLE_IMPUTATION_METHODS <- c("mean", "norm.predict", "constant")

MS_STRATA_COL <- ".ms_strata_f"
MS_LOGWT_COL  <- ".ms_logwt"
MS_CC_COL     <- ".ms_cc"
MS_NA_COL     <- ".ms_cumhaz"
# MS_AN_COL marks, inside a survey design's frame, the rows that were actually
# analysed (outcome observed). It exists only on the frames handed to
# build_design() (see ms_design_frame()), never in mice's working data.
MS_AN_COL     <- ".ms_analysed"
MS_INTERNAL_COLS <- c(MS_STRATA_COL, MS_LOGWT_COL, MS_CC_COL, MS_NA_COL, MS_AN_COL)

# prep_mi_inputs(): assemble the working data frame, the method vector and
# the predictor matrix that mice() will be handed, plus every book-keeping
# number the tables and QC rules need.
#
# The three structural rules encoded here, each with its measured
# justification in the spec:
#
#  * The OUTCOME is always a predictor in the imputation model (spec Sec 5.1:
#    leaving it out pulled the exposure coefficient 3.2% toward the null, in
#    the direction a complete-case comparison cannot reveal). No switch.
#  * DESIGN variables enter as a stratum FACTOR and a LOG weight, and are
#    never themselves imputed (spec Sec 5.2: under informative sampling,
#    omitting the weight from the imputation model inflated bias by 56%).
#  * CATEGORICAL variables never get a continuous method. Imputing a 0/1
#    variable with "norm" and rounding raised its prevalence by 9.1% relative
#    (spec Sec 5.4).
prep_mi_inputs <- function(dat, outcome, outcome_type, exposure, impute_vars,
                           covars = character(0), aux_vars = character(0),
                           time_var = NULL, status_var = NULL,
                           weights = NULL, svy_strata = NULL, svy_psu = NULL,
                           method = "pmm", impute_outcome = FALSE,
                           bounds = list(), factor_vars = character(0)) {

  need_cols <- unique(c(outcome, exposure, impute_vars, covars, aux_vars,
                        time_var, status_var, weights, svy_strata, svy_psu))
  need_cols <- need_cols[!is.na(need_cols) & nzchar(need_cols)]
  absent <- setdiff(need_cols, names(dat))
  if (length(absent)) {
    stop(sprintf("MS_MISSING_COLUMNS: %s not present in the data.", paste(absent, collapse = ", ")), call. = FALSE)
  }
  internal_clash <- intersect(MS_INTERNAL_COLS, names(dat))
  if (length(internal_clash)) {
    stop(sprintf("MS_INVALID_PARAMETER: the input data already has column(s) %s, which this engine reserves for its own bookkeeping. Rename them before running.",
                 paste(internal_clash, collapse = ", ")), call. = FALSE)
  }

  # Analysis-model right-hand side. The outcome is deliberately NOT in it.
  analysis_vars <- unique(c(exposure, covars, impute_vars))
  analysis_vars <- setdiff(analysis_vars[nzchar(analysis_vars)], c(outcome, time_var, status_var))
  if (!length(analysis_vars)) {
    stop("MS_INVALID_PARAMETER: the analysis model has no right-hand-side variables. Give at least --exposure or --covars.", call. = FALSE)
  }

  d <- dat
  # Declared categorical codes (e.g. race coded 1..4) become factors before
  # anything else looks at them -- var_typing.R's rule is that a numeric
  # column is NEVER guessed to be categorical from its number of distinct
  # values, so the caller has to say so.
  for (v in intersect(factor_vars, names(d))) d[[v]] <- factor(d[[v]])
  # mice cannot impute a character column; convert to factor for the run and
  # remember which ones to convert back afterwards, so the imputed datasets
  # handed downstream have the same column types as the input.
  chr_cols <- names(d)[vapply(d, is.character, logical(1))]
  chr_cols <- intersect(chr_cols, need_cols)
  for (v in chr_cols) d[[v]] <- factor(d[[v]])

  n_total <- nrow(d)

  # Rows with a missing OUTCOME (or missing survival time/status) leave the
  # analysis file before imputation unless --impute-outcome was given. This
  # is the conventional analysis-set definition, not a shortcut: with no
  # auxiliary information about the outcome, imputing it adds noise and no
  # information relative to dropping those rows (spec Sec 12, --impute-outcome).
  outcome_cols <- c(if (!is.null(time_var)) time_var, if (!is.null(status_var)) status_var,
                    if (is.null(status_var)) outcome)
  outcome_cols <- outcome_cols[!is.na(outcome_cols) & nzchar(outcome_cols)]
  n_dropped_outcome <- 0L
  # WP-D2: a record with a missing outcome leaves the ANALYSIS DOMAIN, not the
  # survey DESIGN. Its design columns (weight, stratum, PSU) are kept aside so
  # the design can be built on every sampled row and the analysis rows reached
  # with subset(); a PSU whose rows ALL lack the outcome would otherwise vanish
  # from the variance calculation (West, Berglund & Heeringa, Stata J 2008;8:520;
  # Lumley, Complex Surveys, Wiley 2010, domain estimation). Records whose own
  # design columns are missing cannot be placed in a design and are counted.
  design_only_rows <- NULL
  n_design_only_unplaceable <- 0L
  if (!isTRUE(impute_outcome)) {
    keep <- stats::complete.cases(d[, outcome_cols, drop = FALSE])
    n_dropped_outcome <- sum(!keep)
    dcols <- c(weights, svy_strata, svy_psu)
    if (length(dcols) && any(!keep)) {
      dd <- d[!keep, dcols, drop = FALSE]
      okd <- stats::complete.cases(dd)
      design_only_rows <- dd[okd, , drop = FALSE]
      rownames(design_only_rows) <- NULL
      n_design_only_unplaceable <- sum(!okd)
    }
    d <- d[keep, , drop = FALSE]
  }
  if (!nrow(d)) stop("MS_EMPTY_DATA: no rows left after removing records with a missing outcome.", call. = FALSE)
  n_analysis <- nrow(d)

  # Design columns must be complete: svydesign() cannot use a row whose
  # weight/stratum/PSU is missing, and imputing a sampling weight is not a
  # defensible operation.
  design_cols <- c(weights, svy_strata, svy_psu)
  design_cols <- design_cols[!vapply(list(weights, svy_strata, svy_psu), is.null, logical(1))]
  for (v in design_cols) {
    if (anyNA(d[[v]])) {
      stop(sprintf("MS_MISSING_DESIGN_VALUE: the survey design column '%s' has %d missing value(s). Design variables are never imputed; drop or repair those rows upstream.",
                   v, sum(is.na(d[[v]]))), call. = FALSE)
    }
  }

  # The complete-case indicator is computed HERE, before imputation, and
  # carried into every imputed dataset. After imputation complete.cases() is
  # identically TRUE, so a downstream module that recomputes it silently gets
  # the whole sample instead of the complete-case subset (spec Sec 4.2).
  cc_flag <- stats::complete.cases(d[, unique(c(analysis_vars, outcome_cols)), drop = FALSE])

  work_cols <- unique(c(outcome_cols, analysis_vars, aux_vars, design_cols))
  work <- d[, work_cols, drop = FALSE]

  # Nelson-Aalen cumulative hazard: the standard White & Royston device for
  # imputing covariates under a survival outcome. Without it the imputation
  # model does not carry the outcome's time information and the covariate
  # associations are attenuated (spec Sec 7 point 3).
  used_nelson_aalen <- FALSE
  if (!is.null(time_var) && !is.null(status_var)) {
    # mice::nelsonaalen() captures its timevar/statusvar arguments with
    # substitute(), so a column NAME held in a variable has to be passed as a
    # symbol -- get(time_var) reaches the function as the literal expression
    # `get(time_var)` and fails with "undefined columns selected".
    work[[MS_NA_COL]] <- do.call(mice::nelsonaalen,
                                 list(data = d, timevar = as.name(time_var),
                                      statusvar = as.name(status_var)))
    used_nelson_aalen <- TRUE
  }

  if (length(design_cols)) {
    work[[MS_STRATA_COL]] <- factor(d[[svy_strata]])
    w <- as.numeric(d[[weights]])
    pos <- w[is.finite(w) & w > 0]
    floor_w <- if (length(pos)) min(pos) / 2 else 1
    # Zero and negative weights are real in survey files (a respondent not
    # selected into a subsample carries weight 0). log(0) would put an NA
    # into a predictor that is never imputed, which mice rejects outright, so
    # non-positive weights are floored at half the smallest positive weight
    # and the substitution is reported in the diagnostics table.
    n_floored <- sum(!(is.finite(w) & w > 0))
    work[[MS_LOGWT_COL]] <- log(ifelse(is.finite(w) & w > 0, w, floor_w))
  } else {
    n_floored <- 0L
    floor_w <- NA_real_
  }

  # An AUXILIARY variable with missing values has to be imputed too: mice
  # cannot use a predictor that still carries NA, and refusing to impute it
  # would mean silently dropping the auxiliary information the user asked
  # for. Auxiliary variables are therefore added to the imputation targets
  # automatically -- they still never enter the analysis model, which is the
  # property that makes them auxiliary. The missing-values table reports them
  # with role "auxiliary" and the method actually used, so this is visible
  # rather than implicit.
  na_cols <- names(work)[vapply(work, anyNA, logical(1))]
  aux_with_na <- intersect(aux_vars, na_cols)
  imputable <- unique(c(impute_vars, aux_with_na, if (isTRUE(impute_outcome)) outcome_cols))
  # Anything else still carrying NA would be refused as a predictor or
  # quietly logged away by mice. Caught here with an actionable message.
  orphan <- setdiff(na_cols, imputable)
  if (length(orphan)) {
    stop(sprintf("MS_UNIMPUTED_MISSING: column(s) %s still contain missing values but are not on the --vars imputation list. Either add them to --vars, or remove them from the analysis/auxiliary variable lists.",
                 paste(orphan, collapse = ", ")), call. = FALSE)
  }

  # An imputable variable with ZERO observed values gives mice nothing to
  # build an imputation model from. mice does not error on this: it logs the
  # variable into loggedEvents and silently drops it from every imputed
  # dataset instead, so the NA travels unnoticed all the way to the analysis
  # model and crashes there with an opaque native error far downstream
  # (audit F-03: `Error in lm.fit(...): 0 (non-NA) cases`, deep inside
  # fit_mi() with no MS_* error type). Caught here, at the point "imputable"
  # is finalised, naming the variable while there is still enough context to
  # say what to do about it.
  all_na_vars <- imputable[vapply(imputable, function(v) v %in% names(work) && all(is.na(work[[v]])), logical(1))]
  if (length(all_na_vars)) {
    stop(sprintf("MS_ALL_MISSING: column(s) %s have zero observed values among the %d analysed record(s), so mice has no data to learn an imputation model from for them. Remove %s from --vars/--aux (and from --covars/--exposure/--outcome if listed there too), or check whether the data file was read correctly.",
                 paste(all_na_vars, collapse = ", "), n_analysis, paste(all_na_vars, collapse = ", ")), call. = FALSE)
  }

  # Zero complete cases is its own dead end even when no single variable is
  # entirely missing (e.g. two variables that are never jointly observed):
  # the complete-case arm has no rows to fit on and several diagnostics
  # divide by n_cc. Reported here as a typed error naming the variables
  # involved rather than left to surface downstream as a near-empty-model
  # warning or a silent NaN (audit F-03's second half).
  if (!sum(cc_flag)) {
    stop(sprintf("MS_ZERO_COMPLETE_CASES: none of the %d analysed record(s) are complete on the analysis variables and outcome (%s). No single imputable variable is 100%% missing (that would have been caught above), so this usually means two or more variables are never jointly observed, or a variable outside --vars still has missing values. Complete-case fitting and several diagnostics in this module need at least one complete record.",
                 n_analysis, paste(unique(c(analysis_vars, outcome_cols)), collapse = ", ")), call. = FALSE)
  }
  no_missing <- setdiff(impute_vars, na_cols)

  meth <- mice::make.method(work)
  pred <- mice::make.predictorMatrix(work)

  # 1. Nothing outside the impute list is ever imputed.
  meth[setdiff(names(meth), imputable)] <- ""
  # 2. Requested method applies to numeric targets only.
  if (method %in% SINGLE_IMPUTATION_METHODS) {
    stop(sprintf("MS_INVALID_PARAMETER: --method '%s' is a deterministic single-imputation rule. It gives every imputed dataset the same value, collapses the between-imputation variance Rubin's rules depend on, and understates the standard error. Use 'pmm' (the default) or another proper method.", method), call. = FALSE)
  }
  if (!method %in% CONTINUOUS_METHODS) {
    stop(sprintf("MS_INVALID_PARAMETER: --method '%s' is not a numeric-target imputation method known to this engine (%s). Categorical variables are routed automatically and cannot be set here.",
                 method, paste(CONTINUOUS_METHODS, collapse = ", ")), call. = FALSE)
  }
  method_overrides <- character(0)
  for (v in intersect(imputable, names(work))) {
    if (!nzchar(meth[[v]])) next   # nothing missing in this column
    if (is.numeric(work[[v]])) {
      meth[[v]] <- method
    } else if (is.factor(work[[v]])) {
      k <- nlevels(droplevels(work[[v]]))
      auto <- if (k <= 2) "logreg" else if (is.ordered(work[[v]])) "polr" else "polyreg"
      if (!identical(meth[[v]], auto)) method_overrides <- c(method_overrides, v)
      meth[[v]] <- auto
    }
  }
  # 3. Design/bookkeeping columns are predictors, never targets.
  meth[intersect(c(design_cols, MS_STRATA_COL, MS_LOGWT_COL, MS_NA_COL), names(meth))] <- ""
  # 4. The raw weight and the PSU id are not predictors: the weight enters on
  #    the log scale and the PSU id is a label, not a covariate.
  drop_pred <- intersect(c(weights, svy_psu, svy_strata), colnames(pred))
  if (length(drop_pred)) pred[, drop_pred] <- 0
  diag(pred) <- 0

  post <- mice::make.post(work)
  bounded <- character(0)
  for (v in names(bounds)) {
    if (!v %in% names(work)) next
    b <- as.numeric(bounds[[v]])
    if (length(b) != 2 || any(!is.finite(b))) {
      stop(sprintf("MS_INVALID_PARAMETER: --bounds for '%s' must be two finite numbers, low,high.", v), call. = FALSE)
    }
    post[[v]] <- sprintf("imp[[j]][, i] <- mice::squeeze(imp[[j]][, i], c(%.10g, %.10g))", b[1], b[2])
    bounded <- c(bounded, v)
  }

  list(work = work, data_used = d, cc_flag = cc_flag,
       method = meth, predictor_matrix = pred, post = post,
       analysis_vars = analysis_vars, outcome = outcome, outcome_type = outcome_type,
       outcome_cols = outcome_cols, exposure = exposure, impute_vars = impute_vars,
       imputable = imputable, aux_vars = aux_vars, aux_imputed = aux_with_na, covars = covars,
       time_var = time_var, status_var = status_var,
       weights = weights, svy_strata = svy_strata, svy_psu = svy_psu,
       design_cols = design_cols, chr_cols = chr_cols, factor_vars = factor_vars,
       n_total = n_total, n_analysis = n_analysis, n_dropped_outcome = n_dropped_outcome,
       design_only_rows = design_only_rows, n_design_only_unplaceable = n_design_only_unplaceable,
       n_cc = sum(cc_flag), no_missing_vars = no_missing,
       method_overrides = method_overrides, bounded_vars = bounded,
       used_nelson_aalen = used_nelson_aalen,
       weight_floor = floor_w, n_weights_floored = n_floored)
}

# ------------------------------------------------------------- imputation ----

# run_mice(): seed goes through mice(seed=), never an outer set.seed().
# Only the former is recorded inside the mids object, and provenance that
# cannot be read back off the object is provenance that will eventually
# disagree with the run it claims to describe (spec Sec 8).
run_mice <- function(prep, m = 20L, maxit = 20L, seed) {
  if (!is.numeric(seed) || !is.finite(seed)) {
    stop("MS_INVALID_PARAMETER: --seed is required and must be an integer (spec Sec 8: the seed must travel inside the mids object).", call. = FALSE)
  }
  imp <- mice::mice(prep$work, m = as.integer(m), maxit = as.integer(maxit),
                    method = prep$method, predictorMatrix = prep$predictor_matrix,
                    post = prep$post, seed = as.integer(seed), printFlag = FALSE)
  imp
}

# completed_datasets(): mids -> list of data.frames, with the pre-imputation
# complete-case flag re-attached to each and character columns restored.
completed_datasets <- function(imp, prep) {
  cmp <- mice::complete(imp, action = "all")
  lapply(cmp, function(x) {
    for (v in prep$chr_cols) if (v %in% names(x)) x[[v]] <- as.character(x[[v]])
    x[[MS_CC_COL]] <- prep$cc_flag
    x
  })
}

# ------------------------------------------------------ survey design frames --

# ms_design_frame(): the analysed rows plus the design-only rows.
#
# WP-D2. `df` holds the analysed records (one completed dataset, or the
# complete-case file); the records dropped for a missing outcome come back as
# extra rows that carry ONLY their design columns (everything else NA, typed
# like `df`), flagged MS_AN_COL = FALSE and MS_CC_COL = FALSE. The frame is
# handed to build_design() ONCE, and the analysis rows are then reached with
# safe_domain() (= subset()). Out-of-domain rows contribute zero to the domain
# estimating equations, so the point estimates are unchanged; keeping them
# keeps their PSU and stratum in the variance and in the design df (West,
# Berglund & Heeringa, Stata J 2008;8(4):520-531; Lumley, Complex Surveys,
# Wiley 2010). With no dropped rows (or no design) the frame is returned
# untouched, so those runs are byte-identical to the former code path.
ms_design_frame <- function(df, prep) {
  ex <- prep$design_only_rows
  if (is.null(ex) || !nrow(ex)) return(df)
  tmpl <- df[rep(NA_integer_, nrow(ex)), , drop = FALSE]
  rownames(tmpl) <- NULL
  for (v in names(ex)) tmpl[[v]] <- ex[[v]]
  df[[MS_AN_COL]] <- TRUE
  tmpl[[MS_AN_COL]] <- FALSE
  if (MS_CC_COL %in% names(df)) tmpl[[MS_CC_COL]] <- FALSE
  rownames(df) <- NULL
  rbind(df, tmpl)
}

# ms_mi_domain_expr(): the safe_domain() expression for the multiply-imputed
# arm: analysed rows (outcome observed), AND the user's --domain if any.
ms_mi_domain_expr <- function(prep, domain_expr = NULL) {
  has_extra <- !is.null(prep$design_only_rows) && nrow(prep$design_only_rows) > 0
  if (!has_extra) return(domain_expr)
  if (is.null(domain_expr)) MS_AN_COL else sprintf("(%s) & (%s)", MS_AN_COL, domain_expr)
}

# build_mi_designs(): design over the imputation list (full rows) restricted
# to the analysis domain. `cmp` = completed_datasets(); the returned
# svyimputationList carries the ms_domain_n_kept/... attributes of the
# safe_domain() call (no restriction call when neither a domain nor
# design-only rows exist, exactly as before).
build_mi_designs <- function(cmp, prep, weights, svy_strata, svy_psu, svy_nest = TRUE,
                             domain_expr = NULL, domain_label = NULL) {
  frames <- lapply(cmp, ms_design_frame, prep = prep)
  des <- build_design(mitools::imputationList(frames), weights = weights,
                      svy_strata = svy_strata, svy_psu = svy_psu, svy_nest = svy_nest)
  dexpr <- ms_mi_domain_expr(prep, domain_expr)
  if (!is.null(dexpr)) {
    des <- safe_domain(des, expr = dexpr, label = domain_label %||% domain_expr %||% "analysed records (outcome observed)")
  }
  des
}

# build_cc_design(): the complete-case domain of the full design. The design
# is built on all sampled rows (analysed + design-only); complete cases (and
# the user's --domain, if any) are reached with subset().
build_cc_design <- function(prep, weights, svy_strata, svy_psu, svy_nest = TRUE, domain_expr = NULL) {
  base <- cbind(prep$data_used, stats::setNames(data.frame(prep$cc_flag), MS_CC_COL))
  full <- build_design(ms_design_frame(base, prep), weights = weights, svy_strata = svy_strata,
                       svy_psu = svy_psu, svy_nest = svy_nest)
  cc_expr <- if (is.null(domain_expr)) MS_CC_COL else sprintf("(%s) & (%s)", MS_CC_COL, domain_expr)
  safe_domain(full, expr = cc_expr, label = "complete cases")
}

# ------------------------------------------------------------- model fitting --

# The analysis model that every effect estimate in this module comes from.
# One formula, built once, used by both the complete-case arm and the
# multiple-imputation arm -- the two arms cannot drift apart.
reference_formula <- function(prep) {
  rhs <- paste(prep$analysis_vars, collapse = " + ")
  if (identical(prep$outcome_type, "survival")) {
    stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", prep$time_var, prep$status_var, rhs))
  } else {
    stats::as.formula(sprintf("%s ~ %s", prep$outcome, rhs))
  }
}

effect_scale <- function(outcome_type) {
  switch(outcome_type,
         continuous = list(abbr = "beta", ratio = FALSE, family = stats::gaussian()),
         binary     = list(abbr = "OR",   ratio = TRUE,  family = stats::binomial()),
         count      = list(abbr = "IRR",  ratio = TRUE,  family = stats::quasipoisson()),
         survival   = list(abbr = "HR",   ratio = TRUE,  family = NULL),
         stop(sprintf("MS_INVALID_PARAMETER: unknown --outcome-type '%s' (continuous|binary|count|survival).", outcome_type), call. = FALSE))
}

.fit_one <- function(f, data = NULL, design = NULL, outcome_type) {
  if (!is.null(design)) {
    # A stratum with only one sampled PSU after a --domain restriction (a
    # narrow age band, a rare subgroup, a single survey cycle -- all
    # ordinary NHANES analyses, not edge cases) makes the survey package's
    # DEFAULT variance estimator abort outright: survey::onestrat()'s native
    # error, no MS_* type, no suggestion (audit F-05). This library's own
    # documented convention -- set on the design object by
    # _shared/build_design() as the ms_lonely_psu_default attribute, and
    # already applied, but only for the DURATION of audit_design()'s own
    # call, by _shared/survey_design.R -- is options(survey.lonely.psu =
    # "adjust"): centre the lonely PSU at the stratum grand mean, the
    # standard remedy for exactly this situation. The same option is
    # reapplied here, scoped to just this one model fit (restored on exit,
    # never left set for the caller's session), so the crash this audit
    # found does not happen for the conventional case. Whether any stratum
    # actually needed it is already visible: audit_design()'s
    # lonely_psu_count / lonely_psu_strata / adjust_domain_lonely_sensitivity
    # checks run before this function is ever called and are written into
    # qc/mi_diagnostics.md's survey design audit section regardless.
    old_lonely <- getOption("survey.lonely.psu")
    on.exit(options(survey.lonely.psu = old_lonely), add = TRUE)
    options(survey.lonely.psu = attr(design, "ms_lonely_psu_default") %||% "adjust")
  }
  if (identical(outcome_type, "survival")) {
    if (is.null(design)) return(survival::coxph(f, data = data))
    return(survey::svycoxph(f, design = design))
  }
  fam <- effect_scale(outcome_type)$family
  if (is.null(design)) {
    if (identical(outcome_type, "continuous")) return(stats::lm(f, data = data))
    return(stats::glm(f, data = data, family = fam))
  }
  survey::svyglm(f, design = design, family = fam)
}

# .pooled_frame(): the one shape every downstream table consumes.
# Columns: term, estimate (link scale), se, df, p_value, ci_low, ci_high
# (link scale), fmi. Ratio-scale exponentiation happens at the very end, in
# .to_display_scale(), so the pooling arithmetic is always done where the
# normal approximation actually holds.
.pooled_frame <- function(term, estimate, se, df, fmi = NA_real_, alpha = 0.05) {
  tcrit <- stats::qt(1 - alpha / 2, df = df)
  p <- 2 * stats::pt(-abs(estimate / se), df = df)
  data.frame(term = term, estimate = estimate, se = se, df = df, p_value = p,
             ci_low = estimate - tcrit * se, ci_high = estimate + tcrit * se,
             fmi = fmi, stringsAsFactors = FALSE)
}

.to_display_scale <- function(pf, ratio) {
  if (!ratio) return(pf)
  pf$estimate <- exp(pf$estimate); pf$ci_low <- exp(pf$ci_low); pf$ci_high <- exp(pf$ci_high)
  pf
}

# fit_mi(): pooled estimates across the M imputed datasets.
#
# Survey path -- fits one design-based model per imputation and combines with
# ms_mi_combine(), which forces df.complete = degf(design). mitools's own
# default is df.complete = Inf, which silently reports the unbounded Rubin
# (1987) df instead of the Barnard-Rubin df: on a degf=15 design that put
# df in the tens of thousands and narrowed every CI by 10-12% while leaving
# the point estimate and SE untouched (spec Sec 4.3). The same run also
# computes what the Inf default WOULD have given, so QC rule MD-03 can show
# the reader the size of the trap that was avoided rather than assert it.
#
# Non-survey path -- mice::pool(), which fills dfcom from df.residual() by
# itself and therefore does not have this problem.
fit_mi <- function(imp, prep, designs = NULL, alpha = 0.05) {
  f <- reference_formula(prep)
  sc <- effect_scale(prep$outcome_type)

  if (!is.null(designs)) {
    fits <- lapply(designs$designs, function(dd) .fit_one(f, design = dd, outcome_type = prep$outcome_type))
    df_complete <- survey::degf(designs$designs[[1]])
    mc <- ms_mi_combine(fits, design = designs)
    est <- stats::coef(mc)
    V <- stats::vcov(mc)
    se <- sqrt(diag(V))
    pf <- .pooled_frame(names(est), as.numeric(est), as.numeric(se), as.numeric(mc$df),
                        fmi = as.numeric(mc$missinfo), alpha = alpha)
    mc_inf <- mitools::MIcombine(fits)   # for the MD-03 demonstration only
    attr(pf, "df_default_inf") <- as.numeric(mc_inf$df)
    attr(pf, "vcov") <- V
    attr(pf, "df_complete") <- df_complete
    attr(pf, "n_unweighted") <- nrow(designs$designs[[1]]$variables)
    attr(pf, "pool_engine") <- "mitools"
    attr(pf, "test_name") <- if (identical(prep$outcome_type, "survival")) "svycoxph" else "svyglm"
    return(list(pooled = .to_display_scale(pf, sc$ratio), link = pf, fits = fits, ratio = sc$ratio,
                effect_type = sc$abbr, df_complete = df_complete))
  }

  cmp <- completed_datasets(imp, prep)
  fits <- lapply(cmp, function(x) .fit_one(f, data = x, outcome_type = prep$outcome_type))
  po <- mice::pool(fits)
  s <- summary(po, conf.int = TRUE, conf.level = 1 - alpha)
  pf <- data.frame(term = as.character(s$term), estimate = s$estimate, se = s$std.error,
                   df = s$df, p_value = s$p.value, ci_low = s$conf.low, ci_high = s$conf.high,
                   fmi = po$pooled$fmi, stringsAsFactors = FALSE)
  attr(pf, "df_default_inf") <- rep(NA_real_, nrow(pf))
  attr(pf, "vcov") <- NULL
  attr(pf, "df_complete") <- unique(po$pooled$dfcom)[1]
  attr(pf, "n_unweighted") <- nrow(cmp[[1]])
  attr(pf, "pool_engine") <- "mice"
  attr(pf, "test_name") <- switch(prep$outcome_type, continuous = "lm", survival = "coxph", "glm")
  list(pooled = .to_display_scale(pf, sc$ratio), link = pf, fits = fits, ratio = sc$ratio,
       effect_type = sc$abbr, df_complete = attr(pf, "df_complete"))
}

# fit_cc(): the complete-case arm. Same formula, same weighting, same CI
# construction (Wald with the relevant df) as the MI arm -- so any difference
# in the comparison table is a difference in how missing data were handled,
# not an artefact of two different inference machineries.
#
# Coefficients are read off coef()/vcov(), never summary(): survey's
# summary.svycoxph() PRINTS the whole design object as a side effect (the
# same class of trap as summary.MIresult(), spec NEVER rule 11), which would
# dump thousands of cluster ids into a run's console output.
.coef_se <- function(fit) {
  est <- stats::coef(fit)
  se <- sqrt(diag(as.matrix(stats::vcov(fit))))
  list(term = names(est), estimate = as.numeric(est), se = as.numeric(se[names(est)]))
}

fit_cc <- function(prep, cc_design = NULL, alpha = 0.05) {
  f <- reference_formula(prep)
  sc <- effect_scale(prep$outcome_type)
  if (!is.null(cc_design)) {
    fit <- .fit_one(f, design = cc_design, outcome_type = prep$outcome_type)
    co <- .coef_se(fit)
    df <- survey::degf(cc_design)
    n <- sum(stats::weights(cc_design, "sampling") > 0)
    tn <- if (identical(prep$outcome_type, "survival")) "svycoxph" else "svyglm"
  } else {
    d <- prep$data_used[prep$cc_flag, , drop = FALSE]
    fit <- .fit_one(f, data = d, outcome_type = prep$outcome_type)
    co <- .coef_se(fit)
    # WP-F3.4: the reference distribution follows assoc-workflow's convention
    # for the same fit, so the complete-case arm of this module and the
    # assoc-workflow table of the same model agree to the printed digit:
    # linear model -> t on the residual df; logistic / Poisson (quasi) / Cox
    # -> Wald z (df = Inf). The old code used t(n - p) for the three
    # likelihood-based families too, which is neither the printed convention
    # of assoc-workflow nor the asymptotic Wald interval those estimators
    # justify. The design-based arm above is untouched (design df is the
    # survey package's own reference for svyglm/svycoxph).
    df <- if (identical(prep$outcome_type, "continuous")) stats::df.residual(fit) else Inf
    n <- nrow(d)
    tn <- switch(prep$outcome_type, continuous = "lm", survival = "coxph", "glm")
  }
  pf <- .pooled_frame(co$term, co$estimate, co$se, rep(df, length(co$estimate)),
                      fmi = NA_real_, alpha = alpha)
  attr(pf, "n_unweighted") <- n
  attr(pf, "test_name") <- tn
  list(pooled = .to_display_scale(pf, sc$ratio), link = pf, fit = fit, ratio = sc$ratio,
       effect_type = sc$abbr, n_unweighted = n, design_df = df)
}

# ------------------------------------------------------- cc vs mi comparison --

# build_cc_vs_mi(): the module's number-one artefact.
#
# Both arms' numbers sit side by side on every row, because "results were
# similar" with no numbers is precisely the defect the methodological
# literature measures: of 69 studies that ran a secondary missing-data
# analysis, 68 (99%) gave no clear justification, and only 3 (5%) observed a
# substantial difference (Mainzer 2024, PMID 39232661). The direction and
# significance agreement flags are computed, never asserted.
build_cc_vs_mi <- function(cc, mi, alpha = 0.05) {
  terms <- union(cc$pooled$term, mi$pooled$term)
  null_value <- if (isTRUE(mi$ratio)) 1 else 0
  get <- function(pf, tm, col) { i <- match(tm, pf$term); if (is.na(i)) NA_real_ else pf[[col]][i] }
  rows <- lapply(terms, function(tm) {
    ce <- get(cc$pooled, tm, "estimate"); cl <- get(cc$pooled, tm, "ci_low")
    ch <- get(cc$pooled, tm, "ci_high");  cp <- get(cc$pooled, tm, "p_value")
    me <- get(mi$pooled, tm, "estimate"); ml <- get(mi$pooled, tm, "ci_low")
    mh <- get(mi$pooled, tm, "ci_high");  mp <- get(mi$pooled, tm, "p_value")
    fm <- get(mi$pooled, tm, "fmi")
    dir_ok <- if (any(is.na(c(ce, me)))) NA else sign(ce - null_value) == sign(me - null_value)
    sig_ok <- if (any(is.na(c(cp, mp)))) NA else (cp < alpha) == (mp < alpha)
    data.frame(term = tm,
               cc_estimate = ce, cc_ci_low = cl, cc_ci_high = ch, cc_p_value = cp,
               mi_estimate = me, mi_ci_low = ml, mi_ci_high = mh, mi_p_value = mp,
               fmi = fm,
               relative_change_pct = if (any(is.na(c(ce, me))) || abs(ce - null_value) < .Machine$double.eps^0.5)
                 NA_real_ else 100 * (me - ce) / abs(ce - null_value),
               direction_consistent = dir_ok, significance_consistent = sig_ok,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out$n_cc <- attr(cc$pooled, "n_unweighted") %||% cc$n_unweighted
  out$n_mi <- attr(mi$pooled, "n_unweighted")
  rownames(out) <- NULL
  out[, c("term", "cc_estimate", "cc_ci_low", "cc_ci_high", "cc_p_value", "n_cc",
          "mi_estimate", "mi_ci_low", "mi_ci_high", "mi_p_value", "n_mi",
          "fmi", "relative_change_pct", "direction_consistent", "significance_consistent")]
}

# --------------------------------------------------- descriptive missingness --

missing_summary_table <- function(prep) {
  d <- prep$data_used
  vars <- unique(c(prep$outcome_cols, prep$analysis_vars, prep$aux_vars))
  role_of <- function(v) {
    if (v %in% prep$outcome_cols) return("outcome")
    if (identical(v, prep$exposure)) return("exposure")
    if (v %in% prep$aux_vars) return("auxiliary")
    "covariate"
  }
  n <- nrow(d)
  out <- do.call(rbind, lapply(vars, function(v) {
    nm <- sum(is.na(d[[v]]))
    data.frame(variable = v, role = role_of(v),
               n_missing = as.integer(nm), pct_missing = 100 * nm / n,
               imputation_method = if (v %in% names(prep$method) && nzchar(prep$method[[v]])) prep$method[[v]] else "not imputed",
               used_as_predictor = v %in% colnames(prep$predictor_matrix) &&
                 any(prep$predictor_matrix[, v] != 0),
               stringsAsFactors = FALSE)
  }))
  out <- out[order(-out$pct_missing, out$variable), ]
  rownames(out) <- NULL
  out
}

# missing_pattern_table(): mice::md.pattern()'s matrix, turned into a plain
# data frame. Real analyses with 8-15 incomplete variables reach 30-60
# distinct patterns, at which point the grid is unreadable, so anything past
# `max_patterns` is collapsed into one "all remaining patterns" row rather
# than printed in full (spec Sec 3.5).
missing_pattern_table <- function(prep, max_patterns = 25L, top_n = 10L) {
  vars <- unique(c(prep$outcome_cols, prep$analysis_vars, prep$aux_vars))
  mp <- mice::md.pattern(prep$data_used[, vars, drop = FALSE], plot = FALSE)
  counts <- suppressWarnings(as.integer(rownames(mp)))
  n_pat <- nrow(mp) - 1L
  body <- mp[seq_len(n_pat), , drop = FALSE]
  cnt <- counts[seq_len(n_pat)]
  ord <- order(-cnt)
  body <- body[ord, , drop = FALSE]; cnt <- cnt[ord]
  # md.pattern()'s last column is unnamed and holds the number of missing
  # variables in that pattern; give it a name so it does not reach a rendered
  # table as a blank header.
  col_names <- colnames(mp)
  col_names[length(col_names)] <- "n_missing_in_pattern"

  truncated <- n_pat > max_patterns
  if (truncated) {
    keep <- seq_len(min(top_n, n_pat))
    rest <- setdiff(seq_len(n_pat), keep)
    grid <- as.data.frame(body[keep, , drop = FALSE])
    names(grid) <- col_names
    other <- as.data.frame(matrix(NA_integer_, nrow = 1L, ncol = ncol(body)))
    names(other) <- col_names
    grid <- rbind(grid, other)
    out <- cbind(data.frame(pattern_rank = c(keep, NA_integer_),
                            n_records = c(cnt[keep], sum(cnt[rest])),
                            stringsAsFactors = FALSE), grid)
    attr(out, "n_patterns_shown") <- length(keep)
  } else {
    grid <- as.data.frame(body)
    names(grid) <- col_names
    out <- cbind(data.frame(pattern_rank = seq_len(n_pat), n_records = cnt,
                            stringsAsFactors = FALSE), grid)
    attr(out, "n_patterns_shown") <- n_pat
  }
  attr(out, "n_patterns") <- n_pat
  attr(out, "truncated") <- truncated
  rownames(out) <- NULL
  out
}

# missingness_predictors(): the defensible, writable-up mechanism check --
# a logistic regression of each variable's missingness indicator on the fully
# observed analysis variables, plus Little's MCAR test as a single line.
#
# Little's test can only REJECT MCAR. It can never establish MAR, and the
# drafted text is built so that it cannot say otherwise (spec NEVER rule 5).
missingness_predictors <- function(prep, min_missing = 1L) {
  d <- prep$data_used
  targets <- prep$impute_vars[vapply(prep$impute_vars, function(v) sum(is.na(d[[v]])) >= min_missing, logical(1))]
  observed <- setdiff(unique(c(prep$analysis_vars, prep$outcome_cols)), targets)
  observed <- observed[vapply(observed, function(v) !anyNA(d[[v]]) && length(unique(d[[v]])) > 1, logical(1))]
  rows <- list()
  if (length(targets) && length(observed)) {
    for (v in targets) {
      y <- as.integer(is.na(d[[v]]))
      f <- stats::as.formula(sprintf("y ~ %s", paste(observed, collapse = " + ")))
      fit <- tryCatch(stats::glm(f, data = cbind(d, y = y), family = stats::binomial()),
                      error = function(e) NULL)
      if (is.null(fit)) next
      co <- summary(fit)$coefficients
      keep <- rownames(co) != "(Intercept)"
      rows[[length(rows) + 1L]] <- data.frame(
        missing_variable = v, predictor = rownames(co)[keep],
        log_odds = co[keep, 1], se = co[keep, 2], p_value = co[keep, 4],
        stringsAsFactors = FALSE)
    }
  }
  tab <- if (length(rows)) do.call(rbind, rows) else
    data.frame(missing_variable = character(0), predictor = character(0), log_odds = numeric(0),
               se = numeric(0), p_value = numeric(0), stringsAsFactors = FALSE)
  rownames(tab) <- NULL

  mcar <- tryCatch({
    vars <- unique(c(prep$analysis_vars, prep$outcome_cols))
    m <- naniar::mcar_test(d[, vars, drop = FALSE])
    list(statistic = as.numeric(m$statistic), df = as.numeric(m$df),
         p_value = as.numeric(m$p.value), n_patterns = as.integer(m$missing.patterns),
         note = "Little's test can reject MCAR; it can never establish MAR.")
  }, error = function(e) list(statistic = NA_real_, df = NA_real_, p_value = NA_real_,
                              n_patterns = NA_integer_,
                              note = paste("not estimable:", conditionMessage(e))))

  compare <- NULL
  if (length(targets) && length(observed) && requireNamespace("finalfit", quietly = TRUE)) {
    compare <- tryCatch({
      cmp <- finalfit::missing_compare(d, dependent = targets[1], explanatory = observed)
      cmp <- as.data.frame(lapply(cmp, as.character), stringsAsFactors = FALSE)
      attr(cmp, "target") <- targets[1]
      cmp
    }, error = function(e) NULL)
  }

  list(table = tab, mcar = mcar, compare = compare, targets = targets, observed = observed)
}

# ------------------------------------------------------------- MNAR delta ----

# mnar_delta_analysis(): pattern-mixture delta adjustment, off unless asked.
#
# Occurrence in the wild is essentially zero -- 1 of 130 studies in Mainzer
# 2024 (PMID 39232661), 3 of 103 in Hayati Rezvan 2015 (PMID 25880850) -- and
# on this module's headline estimand it is close to inert: shifting an
# imputed outcome by a full outcome SD moved the marginal mean 4.5 mmHg but
# the adjusted regression coefficient only 3.9% (spec Sec 6). It is offered
# on a switch, restricted to the outcome or the exposure, and it reports a
# tipping point rather than a verdict.
mnar_delta_analysis <- function(prep, target, deltas, m, maxit, seed, designs_builder = NULL,
                                alpha = 0.05, focal_term = NULL) {
  if (!target %in% c(prep$outcome, prep$exposure)) {
    stop(sprintf("MS_INVALID_PARAMETER: --mnar-target must be the outcome ('%s') or the exposure ('%s'). Shifting an imputed COVARIATE is measurable noise: +/-1 unit moved the coefficient by 1.0%% and even a biologically absurd +/-8 units left P < 1e-37 (spec Sec 6).",
                 prep$outcome, prep$exposure %||% "none declared"), call. = FALSE)
  }
  if (!target %in% names(prep$method) || !nzchar(prep$method[[target]])) {
    stop(sprintf("MS_INVALID_PARAMETER: '%s' is not imputed in this run, so shifting its imputed values is a no-op. Add it to --vars first.", target), call. = FALSE)
  }
  sd_target <- stats::sd(prep$data_used[[target]], na.rm = TRUE)
  focal <- focal_term %||% prep$exposure
  rows <- list()
  for (dl in deltas) {
    prep_d <- prep
    shift <- dl * sd_target
    prep_d$post[[target]] <- sprintf("imp[[j]][, i] <- imp[[j]][, i] + (%.10g)", shift)
    imp_d <- run_mice(prep_d, m = m, maxit = maxit, seed = seed)
    designs <- if (is.null(designs_builder)) NULL else designs_builder(imp_d, prep_d)
    fit <- fit_mi(imp_d, prep_d, designs = designs, alpha = alpha)
    i <- match(focal, fit$pooled$term)
    if (is.na(i)) i <- 2L   # first non-intercept term
    # Marginal mean of the shifted variable, averaged over ALL imputations.
    # Reading it off imputation 1 alone is the "never take a descriptive
    # statistic from the first imputed dataset" error (spec NEVER rule 6).
    marg <- mean(vapply(seq_len(m), function(k) mean(mice::complete(imp_d, k)[[target]], na.rm = TRUE),
                        numeric(1)))
    rows[[length(rows) + 1L]] <- data.frame(
      delta_sd = dl, delta_raw = shift, target = target,
      marginal_mean = marg,
      term = fit$pooled$term[i], estimate = fit$pooled$estimate[i],
      ci_low = fit$pooled$ci_low[i], ci_high = fit$pooled$ci_high[i],
      p_value = fit$pooled$p_value[i], stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, rows)
  ref <- out$estimate[which.min(abs(out$delta_sd))]
  out$relative_change_pct <- 100 * (out$estimate - ref) / abs(ref)
  out$significant <- out$p_value < alpha
  ref_sig <- out$significant[which.min(abs(out$delta_sd))]
  out$flips_significance <- out$significant != ref_sig
  rownames(out) <- NULL
  attr(out, "sd_target") <- sd_target
  attr(out, "tipping_point") <- if (any(out$flips_significance))
    min(abs(out$delta_sd[out$flips_significance])) else NA_real_
  out
}

# survey_design.R -- complex-sampling design construction and audit layer,
# shared by every medstat skill that touches NHANES-style survey data.
# ASCII only on purpose: R on Windows with a GBK locale mangles UTF-8 source.
#
# This file is a library, not a CLI: it is meant to be source()-d by a
# skill's own scripts (see rcs-analysis/scripts/rcs_core.R for the pattern),
# with each function's return value fed into that skill's own report/CLI
# code. It performs no file I/O of its own except the optional
# write_audit_json() convenience helper.
#
# Every MUST/NEVER rule below is cited against a section of the source
# report: research/phase2/P0-survey-design.md (read that file for the full
# NCHS citations; this file only carries the short pointers).
#
#   MUST  build the design from the COMPLETE data, reach any domain (a
#         subgroup, a complete-case set, an age band, ...) via
#         subset(design, ...), never by filtering the data.frame first and
#         rebuilding svydesign() on the filtered rows. (Sec 2, Sec 6 #1)
#   MUST  recompute design degrees of freedom (degf()) for every domain
#         separately; never reuse the full-sample df or the domain's row
#         count. (Sec 1.5)
#   MUST  when cycles are pooled, compute the merge coefficient explicitly
#         (1/N for N standard 2-year cycles; 3.2/5.2 for the 2017-March2020
#         pre-pandemic file combined with 2015-2016) rather than averaging
#         raw per-cycle weights. (Sec 1.2, 1.3)
#   MUST  report lonely-PSU sensitivity across all five documented
#         `survey.lonely.psu` values whenever a domain empties a stratum
#         down to one PSU; never silently pick one setting. (Sec 4, Sec 6 #2)
#   MUST  build multiply-imputed designs INSIDE each imputed data.frame
#         (svydesign() on an imputationList), never average/stack the
#         imputations first. (Sec 5, Sec 6 #5)
#   NEVER use AIC/BIC/plain logLik to compare svyglm/svycoxph models, or
#         plain chisq.test()/t.test() to test significance on survey data.
#         (Sec 3.3, 3.4, Sec 6 #11, #12)
#   NEVER analyze the 2019-March 2020 pre-pandemic component as if it were a
#         standalone standard 2-year cycle, or trend it against 2017-2018 as
#         a separate data point; it only exists combined with 2017-2018 into
#         the single span-3.2 pre-pandemic cycle. (Sec 1.3)

suppressPackageStartupMessages({
  if (!requireNamespace("survey", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: the survey package is required (install.packages('survey')).")
  }
})

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# Return a column name not already present in `nms`, so injected bookkeeping
# columns (adjusted weight, domain-keep flag) can never silently collide
# with and overwrite a user column of the same name.
.ms_unique_name <- function(base, nms) {
  nm <- base
  while (nm %in% nms) nm <- paste0(nm, "_")
  nm
}

# ============================================================ 1. cycles ====
# NCHS combining-cycles rules (P0-survey-design.md Sec 1.2 / 1.3):
#   - N standard 2-year continuous-NHANES cycles combine as weight/N each
#     (equivalently: coefficient_i = span_i / sum(span), span_i = 2 for
#     every ordinary cycle, so this collapses to 1/N).
#   - The 2017-March 2020 pre-pandemic file spans 3.2 years (not 2) and its
#     documented merge coefficient with 2015-2016 (span 2) is 3.2/5.2 and
#     2/5.2 respectively -- exactly the same span_i/sum(span) formula, which
#     is why one function handles both the ordinary and the special case.
#   - 1999-2000 and 2001-2002 are the one true exception: NCHS does not
#     define a span-proportional coefficient for them (the sample design
#     changed between the two), so they refuse to auto-resolve and require
#     an explicit cycle_weight_map entry (or a pre-combined official
#     4-year weight supplied directly as `weights`, with no cycle_var).

# Canonicalise a cycle label for matching: lower-case, strip everything but
# letters/digits, then drop the word "march"/"mar" so "2017-March 2020",
# "2017-2020" and "2017_Mar2020" all normalise to the same token.
.ms_canon_cycle <- function(code) {
  x <- tolower(trimws(as.character(code)))
  x <- gsub("[^a-z0-9]", "", x)
  x <- gsub("march|mar", "", x)
  x
}

# Default span (in years) NCHS assigns a cycle code, or NA if the code is
# not auto-resolvable (caller must supply cycle_weight_map for it).
nchs_cycle_span <- function(code) {
  canon <- .ms_canon_cycle(code)
  if (identical(canon, "20172020")) {
    return(list(span = 3.2, note = paste0(
      "2017-March 2020 pre-pandemic file (Akinbami et al., Vital Health Stat 2(190), 2022; ",
      "PMID 35593699): fixed 3.2-year span, not a standard 2-year cycle. Do not analyze its ",
      "2017-2018 and 2019-March 2020 components separately or compare them as a trend.")))
  }
  if (identical(canon, "20192020")) {
    stop(sprintf(paste0(
      "MS_CYCLE_FORBIDDEN_SPLIT: cycle code '%s' names the 2019-March 2020 pre-pandemic component ",
      "as if it were its own standard 2-year cycle. NCHS explicitly prohibits analyzing this partial ",
      "file (collected Aug 2019 - March 2020, interrupted by COVID) on its own or trending it against ",
      "2017-2018 as a separate data point (Akinbami et al., Vital Health Stat 2(190), 2022, PMID ",
      "35593699; NHANES '2017-March 2020 Pre-pandemic' overviewbrief). It exists only combined with ",
      "2017-2018 into the single span-3.2 pre-pandemic cycle -- pass the combined cycle as ",
      "'2017-2020' or '2017-March 2020' instead (P0-survey-design.md Sec 3.2/5.2 give the correct ",
      "merge). If you genuinely intend to treat '%s' as standalone for a documented reason, supply an ",
      "explicit cycle_weight_map entry for it to override this check."), code, code), call. = FALSE)
  }
  if (canon %in% c("19992000", "20012002")) {
    return(list(span = NA_real_, note = paste0(
      "'", code, "' is one of the two earliest continuous-NHANES cycles; NCHS does not define ",
      "a span-proportional merge coefficient for them because the sample design changed between ",
      "1999-2000 and 2001-2002 (P0-survey-design.md Sec 1.2). Supply an explicit span via ",
      "cycle_weight_map, or supply the NCHS-provided 4-year weight directly as `weights` and omit ",
      "cycle_var for this cycle.")))
  }
  m <- regmatches(canon, regexec("^(19|20)([0-9]{2})(19|20)([0-9]{2})$", canon))[[1]]
  if (length(m) == 5) {
    y1 <- as.integer(paste0(m[2], m[3])); y2 <- as.integer(paste0(m[4], m[5]))
    if (y2 - y1 == 1) {
      return(list(span = 2, note = sprintf("standard NHANES 2-year continuous cycle ('%s').", code)))
    }
  }
  list(span = NA_real_, note = sprintf(paste0(
    "cycle code '%s' is not a recognized standard 2-year cycle or the 2017-March 2020 special ",
    "case; supply its span (in years) explicitly via cycle_weight_map."), code))
}

# Merge coefficients for a set of cycle codes actually present in the data.
# coefficient_i = span_i / sum(span_j); for N ordinary 2-year cycles this is
# 1/N, and for 2015-2016 + 2017-March2020 it is exactly the documented
# 2/5.2 and 3.2/5.2 (P0-survey-design.md Sec 1.3, quoting the NCHS
# overviewbrief page verbatim).
cycle_merge_coefficients <- function(codes, cycle_weight_map = NULL) {
  codes <- unique(as.character(codes))
  codes <- codes[!is.na(codes) & nzchar(codes)]
  if (!length(codes)) stop("MS_INVALID_PARAMETER: cycle_var has no non-missing values.")
  spans <- stats::setNames(rep(NA_real_, length(codes)), codes)
  notes <- stats::setNames(character(length(codes)), codes)
  sources <- stats::setNames(character(length(codes)), codes)
  for (cd in codes) {
    if (!is.null(cycle_weight_map) && cd %in% names(cycle_weight_map)) {
      spans[cd] <- as.numeric(cycle_weight_map[[cd]])
      notes[cd] <- "user-supplied span (cycle_weight_map)."
      sources[cd] <- "user"
    } else {
      d <- nchs_cycle_span(cd)
      spans[cd] <- d$span
      notes[cd] <- d$note
      sources[cd] <- "auto"
    }
  }
  if (anyNA(spans)) {
    bad <- names(spans)[is.na(spans)]
    stop(sprintf(paste0(
      "MS_CYCLE_SPAN_UNKNOWN: cannot determine a merging span for cycle(s): %s. Supply ",
      "cycle_weight_map=c(%s) with the span (in years) NCHS assigns each cycle. See ",
      "P0-survey-design.md Sec 1.2/1.3. Detail: %s"),
      paste(bad, collapse = ", "),
      paste(sprintf("\"%s\"=<span>", bad), collapse = ", "),
      paste(notes[bad], collapse = " | ")))
  }
  total <- sum(spans)
  coefficients <- spans / total
  hit_2017_2020 <- any(vapply(codes, function(cd) identical(.ms_canon_cycle(cd), "20172020"), logical(1)))
  list(codes = codes, spans = spans, coefficients = coefficients, total_span = total,
       notes = notes, sources = sources, hit_2017_2020 = hit_2017_2020)
}

# ======================================================= 2. build_design ===
# Construct the design from the FULL data (single data.frame, a list of
# imputed data.frames, or an mitools::imputationList). If cycle_var is
# given, the merge coefficient is computed and baked into an adjusted
# weight column automatically -- this is the single design decision this
# report calls out as the one that most reliably prevents "forgot to
# divide by the number of cycles" (Sec 6 #10): the caller never has a
# chance to skip it because there is no code path that hands svydesign() the
# raw per-cycle weight when cycle_var is supplied.
build_design <- function(data, weights, svy_strata = NULL, svy_psu = NULL, svy_nest = TRUE,
                         cycle_var = NULL, cycle_weight_map = NULL) {
  if (missing(weights) || is.null(weights) || !nzchar(weights)) {
    stop("MS_INVALID_PARAMETER: 'weights' (the weight column name) is required.")
  }

  mi_mode <- FALSE
  if (inherits(data, "imputationList")) {
    imp_list <- data$imputations
    mi_mode <- TRUE
  } else if (is.data.frame(data)) {
    imp_list <- list(data)
  } else if (is.list(data)) {
    if (!requireNamespace("mitools", quietly = TRUE)) {
      stop("MS_MISSING_PACKAGE: a list of imputed data.frames needs the mitools package (install.packages('mitools')).")
    }
    imp_list <- data
    mi_mode <- TRUE
  } else {
    stop("MS_INVALID_PARAMETER: 'data' must be a data.frame, a list of data.frames (multiple imputations), or an mitools::imputationList.")
  }
  if (!length(imp_list)) stop("MS_EMPTY_DATA: no data.frames supplied.")
  for (i in seq_along(imp_list)) {
    if (!is.data.frame(imp_list[[i]]) || !nrow(imp_list[[i]])) {
      stop(sprintf("MS_EMPTY_DATA: imputation %d has no rows or is not a data.frame.", i))
    }
  }

  needed <- unique(c(weights, svy_strata, svy_psu, cycle_var))
  needed <- needed[!is.na(needed) & nzchar(needed)]
  for (i in seq_along(imp_list)) {
    miss <- setdiff(needed, names(imp_list[[i]]))
    if (length(miss)) {
      stop(sprintf("MS_MISSING_COLUMNS: imputation %d is missing column(s): %s",
                   i, paste(miss, collapse = ", ")))
    }
  }

  cycle_info <- NULL
  if (!is.null(cycle_var)) {
    codes_present <- unlist(lapply(imp_list, function(d) unique(as.character(d[[cycle_var]]))))
    cycle_info <- cycle_merge_coefficients(codes_present, cycle_weight_map = cycle_weight_map)
  }

  wt_col <- .ms_unique_name(".ms_weight", unique(unlist(lapply(imp_list, names))))
  imp_list <- lapply(imp_list, function(d) {
    if (!is.null(cycle_info)) {
      coef_i <- cycle_info$coefficients[as.character(d[[cycle_var]])]
      if (anyNA(coef_i)) {
        stop("MS_CYCLE_SPAN_UNKNOWN: a row's cycle_var value has no merge coefficient (unexpected; check for values outside the upfront scan).")
      }
      d[[wt_col]] <- as.numeric(d[[weights]]) * as.numeric(coef_i)
    } else {
      d[[wt_col]] <- as.numeric(d[[weights]])
    }
    d
  })

  ids_f <- if (is.null(svy_psu)) stats::as.formula("~1") else stats::as.formula(paste0("~", svy_psu))
  strata_f <- if (is.null(svy_strata)) NULL else stats::as.formula(paste0("~", svy_strata))
  weights_f <- stats::as.formula(paste0("~", wt_col))

  build_one <- function(data_source) {
    tryCatch(
      survey::svydesign(ids = ids_f, strata = strata_f, weights = weights_f, nest = svy_nest, data = data_source),
      error = function(e) stop(sprintf("MS_SVYDESIGN_FAILED: %s", conditionMessage(e)), call. = FALSE)
    )
  }

  if (mi_mode) {
    il <- if (requireNamespace("mitools", quietly = TRUE)) {
      mitools::imputationList(imp_list)
    } else {
      structure(list(imputations = imp_list, call = match.call()), class = "imputationList")
    }
    des <- build_one(il)
  } else {
    des <- build_one(imp_list[[1]])
  }

  # Metadata the rest of this file (and downstream skills) rely on. These
  # attributes survive subset()/[.survey.design2 in the survey package
  # (verified: subset() returns a modified copy, not a fresh construction),
  # which is what lets audit_design() tell a proper domain from a design
  # nobody ever subsetted.
  attr(des, "ms_provenance")         <- "full"
  attr(des, "ms_weight_var")         <- weights
  attr(des, "ms_svy_strata")         <- svy_strata
  attr(des, "ms_svy_psu")            <- svy_psu
  attr(des, "ms_svy_nest")           <- svy_nest
  attr(des, "ms_cycle_info")         <- cycle_info
  attr(des, "ms_lonely_psu_default") <- "adjust"
  attr(des, "ms_mi")                 <- mi_mode
  attr(des, "ms_n_imputations")      <- length(imp_list)
  des
}

# ========================================================= 3. safe_domain =
# The ONLY sanctioned way to reach a subgroup / complete-case set from a
# design built by build_design(). Internally always subset(design, ...);
# there is deliberately no argument that lets a caller filter the
# data.frame first (P0-survey-design.md Sec 2, Sec 12.2's "--domain" note:
# no filter-first equivalent is offered on purpose).
#
# complete_vars: character vector -> domain = complete.cases() on those
#   columns, evaluated on FULL rows so the stratum/PSU bookkeeping of the
#   excluded rows is retained (Sec 2.4's fix for the rcs_core.R pattern).
# expr: a string R expression (e.g. "age>=18 & sex=='F'"), evaluated
#   against the design's own $variables, mirroring SAS DOMAIN / SUDAAN
#   SUBPOPN semantics.
# Both may be supplied together (combined with AND).
safe_domain <- function(design, complete_vars = NULL, expr = NULL, label = NULL) {
  if (is.null(complete_vars) && is.null(expr)) {
    stop("MS_INVALID_PARAMETER: safe_domain() requires complete_vars and/or expr.")
  }
  is_mi <- inherits(design, "svyimputationList")
  if (!is_mi && !inherits(design, "survey.design")) {
    stop("MS_INVALID_PARAMETER: 'design' must be a survey.design or svyimputationList object (build one with build_design()).")
  }
  # Captured once, at the point safe_domain() itself was called -- this is
  # what expr= is evaluated against (see .ms_domain_keep() below). Passing
  # this explicitly (rather than relying on eval()'s own default enclos)
  # matters: eval(parse(text=expr), envir=vdf)'s default enclos is
  # parent.frame() *of the eval() call*, which inside this function is
  # safe_domain()'s own execution frame -- so an expr that references a
  # nonexistent column used to silently resolve against this function's own
  # local variables (e.g. expr="keep" would quietly find the `keep` local
  # below and return a domain that keeps every row, with no error). Naming
  # the real caller's frame here closes that leak and, as a side benefit,
  # lets expr reference a genuine variable in the caller's own environment.
  caller_env <- parent.frame()

  # Computes the keep/drop logical vector against one imputation's (or the
  # single design's) $variables data.frame. Pulled into a closure so
  # safe_domain() can run it once per imputation for a svyimputationList --
  # each imputed data.frame has its own values for any imputed column, so
  # complete_vars/expr can legitimately keep a different set of rows in each
  # imputation (survey's own subset.svyimputationList expects and warns
  # about exactly this; see the MI branch below).
  .ms_domain_keep <- function(vdf) {
    n <- nrow(vdf)
    keep <- rep(TRUE, n)
    parts <- character(0)
    if (!is.null(complete_vars)) {
      miss_v <- setdiff(complete_vars, names(vdf))
      if (length(miss_v)) {
        stop(sprintf("MS_MISSING_COLUMNS: complete_vars not found in design: %s", paste(miss_v, collapse = ", ")))
      }
      cc <- stats::complete.cases(vdf[, complete_vars, drop = FALSE])
      keep <- keep & cc
      parts <- c(parts, sprintf("complete.cases(%s)", paste(complete_vars, collapse = ", ")))
    }
    if (!is.null(expr)) {
      ok <- tryCatch(eval(parse(text = expr), envir = vdf, enclos = caller_env),
                     error = function(e) stop(sprintf(
                       "MS_INVALID_EXPR: could not evaluate expr '%s' against the design's variables: %s",
                       expr, conditionMessage(e)), call. = FALSE))
      if (!is.logical(ok) || length(ok) != n) {
        stop("MS_INVALID_EXPR: expr must evaluate to a logical vector the same length as the design.")
      }
      keep <- keep & (ok & !is.na(ok))
      parts <- c(parts, expr)
    }
    list(keep = keep, parts = parts)
  }

  if (is_mi) {
    n_imp <- length(design$designs)
    keep_list <- vector("list", n_imp)
    parts <- character(0)
    for (i in seq_len(n_imp)) {
      res_i <- .ms_domain_keep(design$designs[[i]]$variables)
      keep_list[[i]] <- res_i$keep
      if (i == 1) parts <- res_i$parts
    }
    key <- .ms_unique_name(".ms_keep", names(design$designs[[1]]$variables))
    for (i in seq_len(n_imp)) design$designs[[i]]$variables[[key]] <- keep_list[[i]]
    # do.call() + as.name() builds the call subset(design, `.ms_keep`).
    # survey:::subset.svyimputationList re-evaluates that expression against
    # EACH imputation's own $variables and warns "subset differed between
    # imputations" when the resulting logical vectors differ -- since
    # .ms_keep now genuinely differs by imputation (previous versions of this
    # function copied imputation 1's keep vector onto every imputation,
    # which silently produced identical, wrong domains for every imputation
    # after M=1 and suppressed that warning), that native warning is now
    # free to fire when it should.
    sub <- do.call(subset, list(design, as.name(key)))
    n_kept <- vapply(keep_list, sum, numeric(1))
    n_dropped <- vapply(keep_list, function(k) sum(!k), numeric(1))
  } else {
    res <- .ms_domain_keep(design$variables)
    parts <- res$parts
    key <- .ms_unique_name(".ms_keep", names(design$variables))
    design$variables[[key]] <- res$keep
    # do.call() + as.name() builds the call subset(design, `.ms_keep`) so that
    # subset()'s own NSE (it does eval(substitute(subset), design$variables))
    # resolves the flag from the column just injected, exactly like
    # rcs_core.R's `subset(des_full, .rcs_cc)`.
    sub <- do.call(subset, list(design, as.name(key)))
    n_kept <- sum(res$keep)
    n_dropped <- sum(!res$keep)
  }

  attr(sub, "ms_provenance")      <- "subset_of_full"
  attr(sub, "ms_domain_desc")     <- label %||% paste(parts, collapse = " & ")
  # Scalar for a single design; a length-M vector (one count per imputation)
  # for a svyimputationList, since complete_vars/expr touching an imputed
  # column can legitimately keep a different number of rows per imputation
  # (see the MI branch above) -- collapsing that to one number would hide
  # exactly the divergence the native "subset differed between imputations"
  # warning is trying to surface.
  attr(sub, "ms_domain_n_kept")   <- n_kept
  attr(sub, "ms_domain_n_dropped") <- n_dropped
  sub
}

# ========================================================= 4. audit_design =
# The module's main deliverable: the Sec 7 "design health check", as a list
# of fields with PASS/WARN/FAIL status baked in. Pure function -- writes
# nothing; use write_audit_json()/render_audit_md() (below) if a caller
# wants files.
#
# `design` may be a survey.design (full or a safe_domain() subset) or a
# svyimputationList; for the latter every check runs on the first
# imputation's design as a screening diagnostic (imputations share the
# same strata/PSU/complete-case-independent structure by construction --
# see docs/survey_design.md for the caveat when complete_vars includes an
# imputed column).
audit_design <- function(design, original_data = NULL, known_pop_total = NULL, deff_vars = NULL,
                          cycle_scan_var = "SDDSRVYR") {
  is_mi <- inherits(design, "svyimputationList")
  if (!is_mi && !inherits(design, "survey.design")) {
    stop("MS_INVALID_PARAMETER: 'design' must be a survey.design or svyimputationList object.")
  }
  rep_design <- if (is_mi) design$designs[[1]] else design
  n_imputations <- if (is_mi) length(design$designs) else 1L

  # Every field below that depends on lonely-PSU handling (n_weighted,
  # implied_population_total, deff_table) must be computed under this
  # library's own documented default (attr ms_lonely_psu_default, normally
  # "adjust"), not whatever survey.lonely.psu happens to be set to in the
  # caller's R session. Base R's own default is survey.lonely.psu="fail",
  # under which svytotal(~1)/deff() on a design with a genuine lonely PSU
  # throw and were previously caught by tryCatch() into a bare NA that still
  # got reported PASS below -- silently skipping the +-5% population-total
  # check and the DEFF table instead of visibly failing to compute them.
  old_lonely_opt <- getOption("survey.lonely.psu")
  on.exit(options(survey.lonely.psu = old_lonely_opt), add = TRUE)
  options(survey.lonely.psu = attr(design, "ms_lonely_psu_default") %||% "adjust")

  checks <- list()
  add <- function(name, value, status, note = "") checks[[name]] <<- list(value = value, status = status, note = note)

  # -- weight_var --------------------------------------------------------
  wv <- attr(design, "ms_weight_var")
  if (is.null(wv)) {
    add("weight_var", NA_character_, "WARN",
        "no ms_weight_var attribute found; this design was not built by build_design(). Cannot verify the weight choice against the least-common-denominator rule -- run weight_advisor() separately.")
  } else {
    looks_like_wt <- grepl("^wt", wv, ignore.case = TRUE)
    add("weight_var", wv, if (looks_like_wt) "PASS" else "WARN",
        if (looks_like_wt) "" else sprintf("'%s' does not match the usual NHANES WT* naming convention; double-check this is a sampling weight, not an analysis variable.", wv))
  }

  # -- weight_scale_note / cycle_combination ------------------------------
  cyc <- attr(design, "ms_cycle_info")
  if (is.null(cyc)) {
    # No cycle_var was supplied to build_design(). That is a legitimate
    # single-cycle analysis MOST of the time, but it is also exactly the
    # silent-failure shape Sec 6 #10 warns about: pooled multi-cycle data
    # run through build_design() without cycle_var uses the raw per-cycle
    # weight unmodified, inflating the implied population by roughly the
    # number of cycles pooled. Scan the design's own data for the standard
    # NHANES release-cycle column (SDDSRVYR by default; pass
    # cycle_scan_var=NULL, or a different column name, to change this) and
    # FAIL rather than assume single-cycle if it has more than one value.
    scan_vals <- character(0)
    if (!is.null(cycle_scan_var) && cycle_scan_var %in% names(rep_design$variables)) {
      scan_vals <- unique(as.character(rep_design$variables[[cycle_scan_var]]))
      scan_vals <- scan_vals[!is.na(scan_vals)]
    }
    if (length(scan_vals) > 1) {
      add("cycle_combination",
          list(cycle_scan_var = cycle_scan_var, distinct_values = scan_vals),
          "FAIL",
          sprintf(paste0(
            "no cycle_var was supplied to build_design(), but this design's own '%s' column has %d ",
            "distinct values (%s) -- this looks like pooled multi-cycle data analyzed with the raw, ",
            "un-divided weight, which inflates population totals by roughly the number of cycles ",
            "pooled (Sec 1.2/1.3, Sec 6 #10). Rebuild with build_design(..., cycle_var=<the column ",
            "that identifies each cycle>) so the 1/N (or 3.2/5.2) merge coefficient is applied, or, if ",
            "this genuinely is single-cycle data with an incidental extra value in '%s', pass ",
            "cycle_scan_var=NULL to audit_design() to silence this check."),
            cycle_scan_var, length(scan_vals), paste(scan_vals, collapse = ", "), cycle_scan_var))
      add("weight_scale_note",
          "cycle_combination FAILED (see above): weight was used as-is despite what looks like pooled multi-cycle data.",
          "FAIL", "")
    } else {
      add("cycle_combination", NULL, "PASS",
          "no cycle_var supplied to build_design(), and no evidence of pooled multi-cycle data was found in this design (single-cycle analysis, no merge coefficient needed).")
      add("weight_scale_note", "single cycle; weight used as-is.", "PASS", "")
    }
  } else {
    coef_txt <- paste(sprintf("%s: span=%.4g, coef=%.6f (%s)", cyc$codes, cyc$spans, cyc$coefficients, cyc$sources), collapse = "; ")
    add("cycle_combination",
        list(codes = cyc$codes, spans = unname(cyc$spans), coefficients = unname(cyc$coefficients),
            total_span = cyc$total_span, hit_2017_march2020 = cyc$hit_2017_2020),
        "PASS", coef_txt)
    add("weight_scale_note",
        sprintf("adjusted weight = raw weight * coefficient, per cycle; %s", coef_txt),
        "PASS",
        if (cyc$hit_2017_2020) "2017-March 2020 special case detected: coefficient computed as 3.2/total_span (or equivalent span ratio), not 1/N. Do not compare 2017-2018 vs 2019-March2020 as a trend." else "")
  }

  # -- n_unweighted / n_weighted / implied population total --------------
  # idx marks rows that currently carry non-zero sampling weight. A plain
  # nrow(rep_design$variables) counts zero-weight rows too (e.g. NHANES
  # sample persons who were selected but did not participate in the exam,
  # WTMEC2YR=0) -- those rows contribute nothing to any estimate and must
  # not inflate the reported n=, strata_n, or psu_n. .ms_lonely_strata()
  # below already uses this exact filter; kept in sync deliberately.
  idx <- tryCatch(stats::weights(rep_design, "sampling") != 0,
                  error = function(e) rep(TRUE, nrow(rep_design$variables)))
  n_unweighted <- sum(idx)
  pop_est <- tryCatch(.ms_pop_total(rep_design), error = function(e) NULL)
  n_weighted <- if (!is.null(pop_est)) unname(stats::coef(pop_est)[1]) else NA_real_
  n_weighted_se <- if (!is.null(pop_est)) unname(survey::SE(pop_est)[1]) else NA_real_
  add("n_unweighted", n_unweighted, "PASS",
      "unweighted row count with non-zero sampling weight in this design/domain (zero-weight rows, e.g. non-participants, are excluded); report this as 'n=', never n_weighted.")
  nweighted_status <- if (is.finite(n_weighted)) "PASS" else "WARN"
  nweighted_note <- if (is.finite(n_weighted)) {
    "svytotal(~1, design): the implied population size, NOT a sample size."
  } else {
    "svytotal(~1, design) could not be computed even under this library's own default survey.lonely.psu setting; this field is NOT AVAILABLE, which is not the same as zero or PASS."
  }
  add("n_weighted", n_weighted, nweighted_status, nweighted_note)

  if (is.null(known_pop_total)) {
    add("implied_population_total",
        list(estimate = n_weighted, se = n_weighted_se, known = NA_real_, pct_diff = NA_real_),
        "not_checked", "no known_pop_total supplied; pass one to sanity-check the weight choice (Sec 6 #7).")
  } else if (!is.finite(n_weighted)) {
    add("implied_population_total",
        list(estimate = n_weighted, se = n_weighted_se, known = known_pop_total, pct_diff = NA_real_),
        "WARN",
        "known_pop_total was supplied, but svytotal(~1) could not be computed (see n_weighted) -- this check did not run; it is not within tolerance, it is unavailable.")
  } else {
    pct_diff <- 100 * (n_weighted - known_pop_total) / known_pop_total
    status <- if (abs(pct_diff) > 5) "WARN" else "PASS"
    add("implied_population_total",
        list(estimate = n_weighted, se = n_weighted_se, known = known_pop_total, pct_diff = pct_diff),
        status,
        sprintf("svytotal(~1) vs known population: %+.2f%% (flag threshold +-5%%, Sec 6 #7/#10).", pct_diff))
  }

  if (!is.null(original_data)) {
    if (!is.data.frame(original_data)) stop("MS_INVALID_PARAMETER: 'original_data' must be a data.frame.")
    n_orig <- nrow(original_data)
    pct_kept <- if (n_orig > 0) 100 * n_unweighted / n_orig else NA_real_
    add("domain_retention", list(n_original = n_orig, n_domain = n_unweighted, pct_kept = pct_kept), "PASS",
        sprintf("%.1f%% of the %d rows in original_data are present as non-zero-weight rows in this design/domain.",
                pct_kept, n_orig))
  } else {
    add("domain_retention", NULL, "not_checked",
        "no original_data supplied; pass the pre-design data.frame to see how much of it survives to this design/domain.")
  }

  # -- strata_n / psu_n ----------------------------------------------------
  has_strata <- !is.null(rep_design$strata)
  strata_n <- if (has_strata) length(unique(as.character(rep_design$strata[idx, 1]))) else NA_integer_
  psu_n <- tryCatch({
    if (has_strata) {
      nrow(unique(data.frame(s = rep_design$strata[idx, 1], c = rep_design$cluster[idx, 1])))
    } else {
      length(unique(rep_design$cluster[idx, 1]))
    }
  }, error = function(e) NA_integer_)

  # A design built by build_design() carries ms_svy_strata/ms_svy_psu
  # attributes recording what the caller actually passed in (NULL when
  # omitted, in which case build_design() defaulted ids=~1, i.e. one PSU
  # code per row) -- that is a reliable, structural signal that strata_n/
  # psu_n/design_df have degenerated to the row-count scale rather than
  # carrying real design information (Sec 1.5, Sec 6 #8: a worked example
  # showed SE ratios of 0.99x-1.6x moving between the full design and the
  # PSU-omitted/strata-omitted variants -- silently understating precision,
  # never overstating it, which is the dangerous direction). For a design
  # NOT built by build_design(), fall back to a structural heuristic: psu_n
  # equal to n_unweighted (one PSU per row) is the same red flag.
  built_by_lib <- !is.null(attr(design, "ms_provenance"))
  strata_degenerate <- if (built_by_lib) is.null(attr(design, "ms_svy_strata")) else !has_strata
  psu_degenerate <- if (built_by_lib) {
    is.null(attr(design, "ms_svy_psu"))
  } else {
    isTRUE(!is.na(psu_n) && n_unweighted > 1 && psu_n == n_unweighted)
  }

  strata_status <- if (strata_degenerate) "WARN" else "PASS"
  strata_note <- if (strata_degenerate) {
    "no svy_strata was supplied to build_design(): this design has no real stratification; strata_n and design_df below are degenerate, not genuine design information."
  } else ""
  add("strata_n", strata_n, strata_status, strata_note)

  psu_status <- if (psu_degenerate) "WARN" else "PASS"
  psu_note <- if (psu_degenerate) {
    "no svy_psu was supplied to build_design() (or this design's PSU codes are one-per-row): psu_n is really a row count, not a PSU count with design information, and design_df below is unreliable (Sec 1.5, Sec 6 #8)."
  } else ""
  add("psu_n", psu_n, psu_status, psu_note)

  # -- design_df -----------------------------------------------------------
  design_df <- tryCatch(survey::degf(rep_design), error = function(e) NA_real_)
  design_degenerate <- strata_degenerate || psu_degenerate
  df_status <- if (!is.finite(design_df)) "WARN" else if (design_degenerate) "WARN" else if (design_df < 8) "WARN" else "PASS"
  df_note <- if (!is.finite(design_df)) {
    "degf() failed; check that svy_strata/svy_psu are set."
  } else if (design_degenerate) {
    "design df has degenerated toward the row-count scale because svy_strata and/or svy_psu was not supplied to build_design() -- this is not a genuine design degrees of freedom and must not be reported as one (Sec 1.5, Sec 6 #8)."
  } else if (design_df < 8) {
    "design df < 8: NCHS Data Presentation Standards recommend clearance-official review for proportion estimates this imprecise (Sec 1.5)."
  } else ""
  if (is_mi) df_note <- paste0(df_note, if (nzchar(df_note)) " " else "", "This is the single-imputation design df; MI-combined inference should report the Barnard-Rubin df from MIcombine(..., df.complete = degf(design)) -- mitools::MIcombine()'s OWN default is df.complete = Inf, which silently gives the unbounded Rubin (1987) df instead, not the Barnard-Rubin df (P1-missing-data.md Sec 4.3: this inflates df into the hundreds/thousands on a design with degf() in the teens and narrows the CI by roughly 10-12%). Use ms_mi_combine(results, design = this_design) below instead of calling mitools::MIcombine() directly.")
  add("design_df", design_df, df_status, df_note)

  # -- lonely PSU ------------------------------------------------------------
  lonely <- .ms_lonely_strata(rep_design)
  add("lonely_psu_count", lonely$n, if (lonely$n > 0) "WARN" else "PASS",
      if (lonely$n > 0) "at least one stratum in this design/domain has only one PSU represented; see adjust_domain_lonely_sensitivity for the SE spread across survey.lonely.psu settings (Sec 4, Sec 6 #2)." else "")
  add("lonely_psu_strata", lonely$strata, if (lonely$n > 0) "WARN" else "PASS", "")

  if (lonely$n > 0) {
    sens <- .ms_lonely_sensitivity(rep_design)
    add("adjust_domain_lonely_sensitivity", sens$table, "WARN",
        sprintf("SE(total) of a constant across lonely.psu x adjust.domain.lonely settings: min=%.6g max=%.6g (ratio %.3gx). Default used elsewhere in this library is lonely.psu='adjust' (attr ms_lonely_psu_default). Report the full table, do not silently pick one row.",
                sens$se_min, sens$se_max, sens$se_max / sens$se_min))
  } else {
    add("adjust_domain_lonely_sensitivity", NULL, "PASS", "no lonely PSUs detected; sensitivity table not applicable.")
  }

  # -- nest_check --------------------------------------------------------
  declared_nest <- attr(design, "ms_svy_nest")
  if (is.null(declared_nest)) {
    add("nest_check", NA, "WARN", "design has no ms_svy_nest attribute (not built by build_design()); cannot verify nest=TRUE/FALSE was appropriate.")
  } else if (isTRUE(declared_nest)) {
    add("nest_check", TRUE, "PASS", "nest=TRUE: PSU codes are interpreted as nested within strata (Sec 1.4).")
  } else {
    reused <- tryCatch(
      if (has_strata) .ms_psu_reused_across_strata(rep_design$cluster[, 1], rep_design$strata[, 1]) else FALSE,
      error = function(e) NA)
    if (isTRUE(reused)) {
      add("nest_check", FALSE, "FAIL", "nest=FALSE but the same PSU code is reused across multiple strata: PSUs from different strata are being treated as the same cluster (Sec 1.4). Rebuild with svy_nest=TRUE or re-code PSU ids to be globally unique.")
    } else {
      add("nest_check", FALSE, "PASS", "nest=FALSE and PSU codes are not reused across strata, so this is a documented and harmless (if verbose) equivalent to nest=TRUE.")
    }
  }

  # -- DEFF table ----------------------------------------------------------
  reserved <- c(wv %||% "", attr(design, "ms_svy_strata") %||% "", attr(design, "ms_svy_psu") %||% "")
  cand_vars <- deff_vars %||% {
    nm <- names(rep_design$variables)
    nm <- nm[!nm %in% reserved & !grepl("^\\.ms_", nm)]
    nm <- nm[vapply(nm, function(v) is.numeric(rep_design$variables[[v]]), logical(1))]
    utils::head(nm, 10L)
  }
  deff_rows <- lapply(cand_vars, function(v) {
    # Backtick the variable name and wrap as.formula() itself in tryCatch: a
    # column name that is not a syntactic R name (e.g. "5yr risk", picked up
    # automatically by the is.numeric() scan above) previously reached
    # as.formula(paste0("~", v)) unguarded and threw a raw R parse error
    # ("unexpected symbol") that aborted the whole audit_design() call with
    # no MS_ error code and no indication it was the DEFF step or which
    # column caused it. Now that one column degrades to NA in its own row
    # instead.
    f <- tryCatch(stats::as.formula(paste0("~`", v, "`")), error = function(e) NULL)
    if (is.null(f)) {
      return(data.frame(variable = v, deff_true = NA_real_, deff_replace = NA_real_, stringsAsFactors = FALSE))
    }
    d1 <- tryCatch(survey::deff(survey::svymean(f, rep_design, deff = TRUE, na.rm = TRUE)), error = function(e) NA_real_)
    d2 <- tryCatch(survey::deff(survey::svymean(f, rep_design, deff = "replace", na.rm = TRUE)), error = function(e) NA_real_)
    data.frame(variable = v, deff_true = unname(d1)[1], deff_replace = unname(d2)[1], stringsAsFactors = FALSE)
  })
  deff_table <- if (length(deff_rows)) do.call(rbind, deff_rows) else NULL
  deff_all_na <- is.null(deff_table) || !nrow(deff_table) ||
    all(is.na(deff_table$deff_true) & is.na(deff_table$deff_replace))
  deff_status <- if (is.null(deff_table) || !nrow(deff_table)) "not_checked" else if (deff_all_na) "WARN" else "PASS"
  deff_note <- if (identical(deff_status, "WARN")) {
    "deff could not be computed for any candidate variable even under this library's own default survey.lonely.psu setting -- this field is NOT AVAILABLE, not zero; see lonely_psu_count."
  } else if (identical(deff_status, "not_checked")) {
    "no numeric candidate variables found (or deff_vars= was empty)."
  } else {
    "deff=TRUE and deff=\"replace\" are NOT the same definition (Sec 3.2); both are reported so the reader can see which convention was used downstream."
  }
  add("deff_table", deff_table, deff_status, deff_note)

  # -- subset_provenance ---------------------------------------------------
  prov <- attr(design, "ms_provenance")
  if (is.null(prov)) {
    add("subset_provenance", list(built_via_subset = NA), "WARN",
        "no ms_provenance attribute: this design object was not produced by build_design()/safe_domain(). Cannot verify it was not built by filter-then-svydesign(); if its data.frame was filtered before svydesign(), rebuild via build_design() + safe_domain().")
  } else if (identical(prov, "subset_of_full")) {
    add("subset_provenance", list(built_via_subset = TRUE, domain_desc = attr(design, "ms_domain_desc")), "PASS",
        "built via safe_domain()/subset() on a full design (Sec 2).")
  } else {
    add("subset_provenance", list(built_via_subset = NA), "PASS",
        "this is the full (unsubsetted) design, not itself a domain.")
  }

  # -- mi_order_check -------------------------------------------------------
  if (is_mi) {
    add("mi_order_check", list(mi_detected = TRUE, n_imputations = n_imputations), "PASS",
        sprintf("input is a svyimputationList (M=%d); design was built inside each imputed data.frame via build_design(), consistent with Sec 5's required order.", n_imputations))
  } else {
    add("mi_order_check", list(mi_detected = FALSE), "not_applicable", "single design, no multiple imputation detected.")
  }

  # -- df_source_for_ci (fixed reminder, cannot be verified from the design
  #    object alone -- it depends on how a DOWNSTREAM script builds its CI) --
  add("df_source_for_ci",
      "qt(1 - alpha/2, degf(design))",
      "INFO",
      "Reminder only (Sec 6 #9): any hand-rolled confidence interval must use this design df, not qnorm(). svyciprop()/most survey:: functions already default to it; a bare confint() on a non-survey fit does not.")

  statuses <- vapply(checks, function(x) x$status, character(1))
  overall <- if (any(statuses == "FAIL")) "FAIL" else if (any(statuses == "WARN")) "WARN" else "PASS"

  list(status = overall,
       generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %z"),
       n_imputations = n_imputations,
       is_mi = is_mi,
       checks = checks)
}

# svytotal(~1, design) errors ("subscript out of bounds") on this survey
# version regardless of lonely-PSU status -- formula ~1 (no variable) is not
# the same code path as a formula naming an actual constant column. A
# uniquely-named column of 1s sidesteps it and gives the population total
# with no caller-supplied variable required.
.ms_pop_total <- function(design) {
  nm <- .ms_unique_name(".ms_one", names(design$variables))
  design$variables[[nm]] <- 1
  survey::svytotal(stats::as.formula(paste0("~", nm)), design)
}

# TRUE if any PSU code in `cluster` appears under more than one distinct
# stratum in `strata` -- the exact ambiguity nest=TRUE exists to resolve
# (Sec 1.4). Takes plain vectors (not a design object) so it is unit-
# testable without going through svydesign()'s own nest=FALSE refusal.
.ms_psu_reused_across_strata <- function(cluster, strata) {
  tab <- data.frame(psu = cluster, strata = strata)
  any(vapply(split(tab$strata, tab$psu), function(s) length(unique(s)) > 1, logical(1)))
}

# Strata in `design` with exactly one PSU represented among the rows that
# currently carry non-zero sampling weight. This is computed directly from
# the design's own cluster/strata bookkeeping (not by re-tabulating the raw
# data.frame), so it is correct for both the full design and any
# safe_domain() subset -- see docs/survey_design.md for why survey's own
# lonely.psu="fail" trap does NOT catch this for a subset() domain (the
# subset's $fpc$sampsize is inherited from the full design and does not
# reflect how many PSUs actually survive in the domain).
.ms_lonely_strata <- function(design) {
  if (is.null(design$strata)) return(list(n = 0L, strata = character(0)))
  idx <- stats::weights(design, "sampling") != 0
  if (!any(idx)) return(list(n = 0L, strata = character(0)))
  st <- as.character(design$strata[idx, 1])
  cl <- as.character(design$cluster[idx, 1])
  tab <- table(st, cl)
  nclust <- rowSums(tab > 0)
  lonely <- names(nclust)[nclust == 1]
  list(n = length(lonely), strata = lonely)
}

# SE(svytotal(~1, design)) across all 5 documented survey.lonely.psu values
# (Sec 4: fail/remove/adjust/average/certainty) x adjust.domain.lonely
# TRUE/FALSE. svytotal(~1) needs no caller-supplied variable, which keeps
# this usable purely from `design` (audit_design()'s only required arg).
.ms_lonely_sensitivity <- function(design) {
  old_lonely <- getOption("survey.lonely.psu")
  old_adj <- getOption("survey.adjust.domain.lonely")
  on.exit(options(survey.lonely.psu = old_lonely, survey.adjust.domain.lonely = old_adj), add = TRUE)
  settings <- c("fail", "remove", "adjust", "average", "certainty")
  rows <- list()
  for (lp in settings) for (adj in c(FALSE, TRUE)) {
    options(survey.lonely.psu = lp, survey.adjust.domain.lonely = adj)
    se <- suppressWarnings(tryCatch(survey::SE(.ms_pop_total(design))[1], error = function(e) NA_real_))
    rows[[length(rows) + 1]] <- data.frame(lonely_psu = lp, adjust_domain_lonely = adj, se = unname(se))
  }
  tab <- do.call(rbind, rows)
  finite_se <- tab$se[is.finite(tab$se)]
  list(table = tab,
       se_min = if (length(finite_se)) min(finite_se) else NA_real_,
       se_max = if (length(finite_se)) max(finite_se) else NA_real_)
}

# ======================================================= 5. weight_advisor =
# Least-common-denominator weight recommendation (P0-survey-design.md Sec
# 1.1). Deliberately EMPIRICAL rather than guessing a variable's NHANES
# component from its name: for each analysis variable, find which candidate
# weight column's non-missing/positive rows fully contain that variable's
# non-missing rows, and prefer the tightest (smallest-population) such
# weight. The weight belonging to the variable with the smallest covering
# population is the analysis-wide recommendation, which is exactly what
# "the variable with the fewest responses decides the weight" means in
# practice. Candidate weight columns are labelled by name (WTINT*, WTMEC*,
# WTSAF*, ...) purely for readability -- that labelling IS reliable because
# NCHS weight-variable names follow a fixed convention, unlike arbitrary
# analysis-variable names.
weight_advisor <- function(data, vars, weight_candidates = NULL) {
  if (!is.data.frame(data)) stop("MS_INVALID_PARAMETER: 'data' must be a data.frame.")
  if (missing(vars) || !length(vars)) stop("MS_INVALID_PARAMETER: 'vars' (analysis variable names) is required.")
  miss_v <- setdiff(vars, names(data))
  if (length(miss_v)) stop(sprintf("MS_MISSING_COLUMNS: analysis variable(s) not found in data: %s", paste(miss_v, collapse = ", ")))

  if (is.null(weight_candidates)) {
    weight_candidates <- grep("^wt[a-z0-9_]*$", names(data), ignore.case = TRUE, value = TRUE)
  } else {
    miss_w <- setdiff(weight_candidates, names(data))
    if (length(miss_w)) stop(sprintf("MS_MISSING_COLUMNS: weight_candidates not found in data: %s", paste(miss_w, collapse = ", ")))
  }
  weight_candidates <- unique(weight_candidates)

  label_weight <- function(w) {
    wu <- toupper(w)
    if (grepl("^WTINT", wu)) return("interview")
    if (grepl("^WTMEC", wu)) return("mec")
    if (grepl("^WTSAF", wu)) return("fasting_subsample")
    if (grepl("^WTSOG", wu) || grepl("OGTT", wu)) return("ogtt_subsample")
    if (grepl("^WTDRD1", wu)) return("dietary_day1")
    if (grepl("^WTDR2D", wu)) return("dietary_day2")
    if (grepl("^WTPH", wu)) return("phlebotomy")
    if (grepl("^WTS", wu)) return("other_subsample")
    "unclassified"
  }

  wt_summary <- NULL
  if (length(weight_candidates)) {
    wt_summary <- data.frame(
      weight_var = weight_candidates,
      component = vapply(weight_candidates, label_weight, character(1)),
      n_positive = vapply(weight_candidates, function(w) sum(!is.na(data[[w]]) & data[[w]] > 0), integer(1)),
      stringsAsFactors = FALSE, row.names = NULL)
  }

  var_rows <- lapply(vars, function(v) {
    obs <- !is.na(data[[v]])
    n_obs <- sum(obs)
    # A variable with zero observations in this dataset (common after
    # pooling cycles: a variable introduced in a later cycle is entirely NA
    # in earlier ones) makes `all(!obs | wpos)` vacuously TRUE for every
    # candidate weight -- it "covers" everything by covering nothing. Flag
    # it WARN and keep it out of the least-common-denominator race below
    # rather than let it silently look like the tightest-fitting variable.
    if (n_obs == 0) {
      return(data.frame(var = v, n_observed = n_obs, recommended_weight = NA_character_,
                        recommended_component = NA_character_, weight_n_positive = NA_integer_,
                        fully_covers = NA, status = "WARN", stringsAsFactors = FALSE))
    }
    if (is.null(wt_summary) || !nrow(wt_summary)) {
      return(data.frame(var = v, n_observed = n_obs, recommended_weight = NA_character_,
                        recommended_component = NA_character_, weight_n_positive = NA_integer_,
                        fully_covers = NA, status = "WARN", stringsAsFactors = FALSE))
    }
    covers <- vapply(weight_candidates, function(w) {
      wpos <- !is.na(data[[w]]) & data[[w]] > 0
      all(!obs | wpos)
    }, logical(1))
    cand <- wt_summary
    cand$covers <- covers
    fully <- cand[cand$covers, , drop = FALSE]
    if (nrow(fully)) {
      pick <- fully[which.min(fully$n_positive), ]
      data.frame(var = v, n_observed = n_obs, recommended_weight = pick$weight_var,
                recommended_component = pick$component, weight_n_positive = pick$n_positive,
                fully_covers = TRUE, status = "PASS", stringsAsFactors = FALSE)
    } else {
      overlap <- vapply(weight_candidates, function(w) sum(obs & !is.na(data[[w]]) & data[[w]] > 0), integer(1))
      pick <- cand[which.max(overlap), ]
      data.frame(var = v, n_observed = n_obs, recommended_weight = pick$weight_var,
                recommended_component = pick$component, weight_n_positive = pick$n_positive,
                fully_covers = FALSE, status = "WARN", stringsAsFactors = FALSE)
    }
  })
  var_table <- do.call(rbind, var_rows)

  # The LCD race only runs over variables that actually have observations;
  # a zero-observation variable is excluded (see above), not treated as a
  # blocking failure for the others.
  nonzero <- var_table[var_table$n_observed > 0, , drop = FALSE]
  zero_vars <- var_table$var[var_table$n_observed == 0]

  recommended_weight <- NA_character_
  overall_status <- "WARN"
  backtest <- NULL
  if (nrow(nonzero) && all(nonzero$status == "PASS")) {
    worst <- nonzero[which.min(nonzero$weight_n_positive), ]
    recommended_weight <- worst$recommended_weight
    overall_status <- "PASS"
    note <- sprintf(paste0(
      "Least-common-denominator rule (Sec 1.1): '%s' has the smallest covering weight population ",
      "(n=%d, weight='%s', component=%s); use that weight for the whole analysis."),
      worst$var, worst$weight_n_positive, worst$recommended_weight, worst$recommended_component)
    if (length(zero_vars)) {
      note <- paste0(note, sprintf(
        " Excluded from this recommendation (zero observations in this dataset, so no weight can be checked against it): %s.",
        paste(zero_vars, collapse = ", ")))
    }
    # Back-check: does the picked weight actually cover every OTHER
    # variable's observed rows, not just the one that happened to set the
    # LCD floor? Two variables drawn from disjoint subsamples (e.g. two
    # non-overlapping 1/3 fasting subsamples) can each individually satisfy
    # "fully_covers" against their OWN tightest weight while the single
    # weight this rule recommends (chosen only by smallest n_positive)
    # leaves the OTHER variable's rows completely uncovered -- silently
    # combining incompatible subsamples is exactly what the note below (and
    # Sec 1.1) warns against, so this must downgrade to WARN, not stay PASS.
    rec_pos <- !is.na(data[[recommended_weight]]) & data[[recommended_weight]] > 0
    backtest <- data.frame(
      var = nonzero$var,
      n_observed = nonzero$n_observed,
      n_covered_by_recommended = vapply(nonzero$var, function(v) sum((!is.na(data[[v]])) & rec_pos), integer(1)),
      stringsAsFactors = FALSE)
    backtest$pct_covered <- ifelse(backtest$n_observed > 0,
                                   100 * backtest$n_covered_by_recommended / backtest$n_observed, NA_real_)
    uncovered <- backtest$var[backtest$n_covered_by_recommended == 0]
    if (length(uncovered)) {
      overall_status <- "WARN"
      note <- paste0(note, sprintf(paste0(
        " WARNING: back-check shows the recommended weight '%s' has ZERO overlap with %s's observed ",
        "rows -- these variables come from incompatible/non-overlapping subsamples and cannot share a ",
        "single weight; do not silently combine them (see backtest). Analyze them with separate weights ",
        "or drop one from this combined analysis."),
        recommended_weight, paste(uncovered, collapse = ", ")))
    }
  } else {
    note <- paste0(
      "At least one variable's non-missing rows are not fully covered by any single candidate ",
      "weight column; inspect var_table before picking a weight. Do not silently combine ",
      "variables from incompatible subsamples (e.g. fasting + full dietary day) without checking ",
      "NCHS guidance -- see recommended_weight per variable for the closest match found.")
    if (length(zero_vars) && !nrow(nonzero)) {
      note <- paste0(note, sprintf(" All of %s had zero observations in this dataset.",
                                   paste(zero_vars, collapse = ", ")))
    }
  }

  list(var_table = var_table, weight_candidates = wt_summary,
       recommended_weight = recommended_weight, status = overall_status, backtest = backtest, note = note,
       source = "NCHS Analytic Guidelines 2011-2014/2015-2016 Sec 3.1.1 (least common denominator rule); see P0-survey-design.md Sec 1.1.")
}

# ========================================================= 6. MI pooling ==
# Thin, opinionated wrapper around mitools::MIcombine() that closes the
# df.complete footgun documented in research/phase2/P1-missing-data.md Sec
# 4.3: mitools::MIcombine()'s OWN default is df.complete = Inf, which
# silently computes the old, unbounded Rubin (1987) df instead of the
# (Barnard & Rubin, 1999) shrunk df -- on a design with degf() in the teens
# (typical for a single NHANES domain) this inflates the reported df into
# the hundreds or thousands and narrows the reported CI by roughly 10-12%
# (reproduced numerically in tests/test_survey_design.R Sec 10). mice::pool()
# does not have this problem because it auto-fills dfcom from
# df.residual(fit); mitools::MIcombine() has no equivalent auto-fill.
#
# ms_mi_combine() refuses to fall back to mitools's Inf default: the caller
# must supply either `design` (the survey.design/svyimputationList the MI
# estimates were computed on -- degf() is taken from its first/only
# imputation) or an explicit `df.complete`.
ms_mi_combine <- function(results, design = NULL, df.complete = NULL, ...) {
  if (!requireNamespace("mitools", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: ms_mi_combine() needs mitools (install.packages('mitools')).")
  }
  if (is.null(df.complete)) {
    if (is.null(design)) {
      stop(paste0(
        "MS_INVALID_PARAMETER: ms_mi_combine() needs either df.complete= (a finite complete-data ",
        "df) or design= (the survey.design/svyimputationList the MI estimates were computed on, so ",
        "degf() can be taken from it). mitools::MIcombine()'s own default is df.complete = Inf, ",
        "which gives the unbounded Rubin (1987) df instead of the Barnard-Rubin df and narrows CIs ",
        "by roughly 10-12% on a small-degf design (P1-missing-data.md Sec 4.3) -- this wrapper will ",
        "not silently fall back to that default the way mitools::MIcombine() does."))
    }
    if (!inherits(design, "svyimputationList") && !inherits(design, "survey.design")) {
      stop("MS_INVALID_PARAMETER: design= must be a survey.design or svyimputationList (build one with build_design()).")
    }
    rep_design <- if (inherits(design, "svyimputationList")) design$designs[[1]] else design
    df.complete <- survey::degf(rep_design)
    if (!is.finite(df.complete)) {
      stop("MS_INVALID_PARAMETER: survey::degf(design) was not finite; pass df.complete= explicitly.")
    }
  }
  mitools::MIcombine(results, df.complete = df.complete, ...)
}

# ======================================================== 7. render/write ==
# Convenience-only; audit_design() itself performs no I/O. A skill's own
# CLI script (e.g. a future run_survey_audit.R) is expected to call these
# and write the result under its own --outdir.

render_audit_md <- function(audit) {
  lines <- c(sprintf("# Survey design audit -- %s", audit$status),
            sprintf("Generated %s%s", audit$generated_at,
                    if (audit$is_mi) sprintf(" (multiply-imputed design, M=%d)", audit$n_imputations) else ""),
            "")
  for (nm in names(audit$checks)) {
    ck <- audit$checks[[nm]]
    val <- ck$value
    val_txt <- if (is.null(val)) {
      ""
    } else if (is.data.frame(val)) {
      paste(utils::capture.output(print(val, row.names = FALSE)), collapse = "\n")
    } else if (is.list(val)) {
      paste(utils::capture.output(utils::str(val, give.attr = FALSE)), collapse = "\n")
    } else {
      paste(format(val), collapse = ", ")
    }
    lines <- c(lines, sprintf("## %s [%s]", nm, ck$status), "", val_txt)
    if (nzchar(ck$note)) lines <- c(lines, "", ck$note)
    lines <- c(lines, "")
  }
  lines
}

write_audit_json <- function(audit, path) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("MS_MISSING_PACKAGE: write_audit_json() needs jsonlite (install.packages('jsonlite')).")
  }
  writeLines(jsonlite::toJSON(audit, auto_unbox = TRUE, digits = 6, pretty = TRUE, null = "null", na = "null"), path)
  invisible(path)
}

# Split a long, already-imputed file into completed datasets. No row stacking
# is passed to an estimator; no imputation values or records are averaged.
# With weights, build_design creates a full-sample svyimputationList before
# each downstream model/domain is selected.
ms_mi_sets <- function(data, imputation_var, weights = NULL, svy_strata = NULL,
                       svy_psu = NULL, svy_nest = TRUE) {
  fail <- function(x) stop(paste0("MS_MI_INVALID: ", x), call. = FALSE)
  if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data))) fail("nonempty uniquely named data frame required")
  if (length(imputation_var) != 1L || is.na(imputation_var) || !imputation_var %in% names(data)) fail("imputation-var must name one input column")
  ids <- data[[imputation_var]]
  if (anyNA(ids) || any(!nzchar(trimws(as.character(ids))))) fail("missing imputation identifiers are forbidden")
  if (is.numeric(ids) && any(!is.finite(ids) | ids <= 0 | ids != floor(ids))) fail("numeric imputation identifiers must be positive integers; exclude original/set zero explicitly")
  lev <- sort(unique(as.character(ids)))
  if (length(lev) < 2L) fail("at least two completed imputations are required")
  sets <- lapply(lev, function(id) data[as.character(ids) == id, setdiff(names(data), imputation_var), drop = FALSE])
  names(sets) <- lev
  if (!requireNamespace("mitools", quietly = TRUE)) stop("MS_MISSING_PACKAGE: mitools is required")
  out <- mitools::imputationList(sets)
  out$levels <- lev
  out$n_by_imputation <- vapply(sets, nrow, integer(1))
  out$n_unweighted <- if (length(unique(out$n_by_imputation)) == 1L) unname(out$n_by_imputation[1]) else NA_integer_
  out$designs <- if (is.null(weights)) NULL else build_design(out, weights, svy_strata, svy_psu, svy_nest)
  out
}

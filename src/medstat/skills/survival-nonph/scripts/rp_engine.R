#!/usr/bin/env Rscript
# rp_engine.R -- the --engine rp entry point of survival-nonph. Sourced (and
# called) by run_nonph.R ONLY when the user asked for the Royston-Parmar
# second engine; the default engine never reaches this file, which is what
# makes "default engine, zero behaviour change" a structural property rather
# than a promise. ASCII only on purpose.
#
# Contract: appendix B-3 of acceptance/exemplars/flexparam-survival/PACK.md.
#   1. the entry point does not change (--engine rp switches inside it);
#   2. PH diagnostics are the EXISTING module's implementation, called, never
#      reimplemented here;
#   3. the continuous HR(t) curve and the default engine's piecewise HR table
#      may coexist, and when they do their numbers have to agree;
#   4. relative survival and cure are this engine's alone;
#   5. terminology stays separated: hazard ratio vs excess hazard ratio.

rp_engine_main <- function(opt, here) {

  `%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
  msg <- function(...) cat(sprintf(...), "\n", sep = "")
  num_opt <- function(k, default) if (is.null(opt[[k]])) default else as.numeric(opt[[k]])
  bool_opt <- function(k, default) if (is.null(opt[[k]])) default else tolower(opt[[k]]) %in% c("true", "1", "yes")
  csv_list <- function(s) if (is.null(s) || !nzchar(s)) character(0) else trimws(strsplit(s, ",", fixed = TRUE)[[1]])
  csv_num <- function(s) if (is.null(s) || !nzchar(s)) numeric(0) else as.numeric(csv_list(s))

  suppressWarnings(suppressPackageStartupMessages({
    for (p in c("rstpm2", "flexsurv")) {
      if (!requireNamespace(p, quietly = TRUE)) {
        stop(sprintf("MS_MISSING_PACKAGE: package '%s' is required for --engine rp (install.packages('%s')).", p, p), call. = FALSE)
      }
    }
    library(rstpm2)
  }))

  # ------------------------------------------------------------- inputs ----
  need <- c("data", "time", "event", "exposure")
  miss <- need[!need %in% names(opt)]
  if (length(miss)) {
    stop(sprintf("MS_INVALID_PARAMETER: --engine rp needs %s.", paste0("--", miss, collapse = ", ")), call. = FALSE)
  }
  if (!file.exists(opt[["data"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["data"]]), call. = FALSE)
  dat <- if (grepl("\\.rds$", opt[["data"]], ignore.case = TRUE)) readRDS(opt[["data"]]) else
    utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = TRUE, na.strings = c("NA", ""))
  if (!nrow(dat)) stop("MS_EMPTY_DATA: the input file has no rows.", call. = FALSE)

  time_var <- opt[["time"]]; event_var <- opt[["event"]]; exposure <- opt[["exposure"]]
  model1 <- csv_list(opt[["model1"]]); model2 <- csv_list(opt[["model2"]]); model3 <- csv_list(opt[["model3"]])
  outdir <- opt[["outdir"]] %||% "nonph_output"
  prefix <- opt[["prefix"]] %||% "nonph"
  source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
  ms_content_init(opt,"survival-nonph",outdir,prefix)
  alpha <- num_opt("alpha", 0.05)
  seed <- num_opt("seed", 20250814); set.seed(seed)
  force_flag <- !is.null(opt[["force"]])
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  for (sub in c("tables", "figures", "draft", "qc", "provenance")) {
    dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
  }

  # spline / time-varying configuration (PACK V-1, V-2, appendix D rules 1-3)
  df <- as.integer(num_opt("df", 4))
  knots_by <- opt[["knots-by"]] %||% "fixed"
  if (!knots_by %in% c("fixed", "aic", "bic")) {
    stop(sprintf("MS_INVALID_PARAMETER: --knots-by must be fixed|aic|bic, got '%s'.", knots_by), call. = FALSE)
  }
  dftvc_given <- !is.null(opt[["dftvc"]])
  dftvc <- if (dftvc_given) as.integer(num_opt("dftvc", NA)) else rp_default_dftvc(df)
  tvc_vars <- csv_list(opt[["tvc"]]); if (!length(tvc_vars)) tvc_vars <- exposure
  rp_scale <- opt[["rp-scale"]] %||% "hazard"
  if (!rp_scale %in% RP_SCALES) {
    stop(sprintf("MS_INVALID_PARAMETER: --rp-scale must be hazard|odds|normal, got '%s'.", rp_scale), call. = FALSE)
  }
  hr_axis <- opt[["hr-axis"]] %||% "ratio"
  if (!hr_axis %in% c("ratio", "linear")) {
    stop(sprintf("MS_INVALID_PARAMETER: --hr-axis must be ratio|linear, got '%s'.", hr_axis), call. = FALSE)
  }
  ci_opts <- list(sep = opt[["ci-sep"]] %||% "dash", brackets = opt[["ci-brackets"]] %||% "round")
  if (!ci_opts$sep %in% c("dash", "to", "comma")) stop("MS_INVALID_PARAMETER: --ci-sep must be dash|to|comma.", call. = FALSE)
  if (!ci_opts$brackets %in% c("round", "square")) stop("MS_INVALID_PARAMETER: --ci-brackets must be round|square.", call. = FALSE)
  # PACK W-8: "effect" is the word a PLoS Med reviewer objected to in writing;
  # "association" is the default and "effect" stays available as a switch.
  association_word <- opt[["effect-word"]] %||% "association"
  if (!association_word %in% c("association", "effect")) {
    stop("MS_INVALID_PARAMETER: --effect-word must be association|effect.", call. = FALSE)
  }
  time_unit <- opt[["time-unit"]] %||% ""
  ph_test <- opt[["ph-test"]] %||% "on"
  if (!ph_test %in% c("on", "off", "main")) stop("MS_INVALID_PARAMETER: --ph-test must be on|off|main.", call. = FALSE)
  second_engine <- bool_opt("second-engine", TRUE)
  risk_table_opt <- opt[["risk-table"]] %||% "on"
  if (!risk_table_opt %in% c("on", "off")) stop("MS_INVALID_PARAMETER: --risk-table must be on|off.", call. = FALSE)

  # labels
  var_labels <- if (!is.null(opt[["labels"]])) parse_kv_list(opt[["labels"]]) else NULL
  level_labels <- if (!is.null(opt[["level-labels"]])) as.list(parse_kv_list(opt[["level-labels"]])) else NULL
  lbl <- function(x) if (!is.null(var_labels) && x %in% names(var_labels)) unname(var_labels[[x]]) else x
  exposure_label <- if (!is.null(var_labels) && exposure %in% names(var_labels)) unname(var_labels[[exposure]]) else exposure
  outcome_label <- if (!is.null(var_labels) && event_var %in% names(var_labels)) unname(var_labels[[event_var]]) else "the outcome"

  # complete cases
  bh_col_direct <- opt[["bhazard"]]
  needed <- unique(c(time_var, event_var, exposure, model3, bh_col_direct))
  needed <- needed[!is.null(needed) & needed %in% c(names(dat), needed)]
  miss_cols <- setdiff(needed, names(dat))
  if (length(miss_cols)) stop(sprintf("MS_MISSING_COLUMNS: %s", paste(miss_cols, collapse = ", ")), call. = FALSE)
  n_total <- nrow(dat)
  dat <- dat[stats::complete.cases(dat[, needed, drop = FALSE]), , drop = FALSE]
  n_cc <- nrow(dat); n_dropped <- n_total - n_cc
  if (any(dat[[time_var]] < 0, na.rm = TRUE)) {
    stop("MS_INVALID_TIME: negative follow-up time is a data-integrity error, not an edge case this module papers over.", call. = FALSE)
  }
  n_zero_time <- sum(dat[[time_var]] == 0, na.rm = TRUE)
  if (n_zero_time > 0) {
    eps <- min(dat[[time_var]][dat[[time_var]] > 0], na.rm = TRUE) / 1000
    if (!is.finite(eps) || eps <= 0) eps <- 1e-6
    dat[[time_var]][dat[[time_var]] == 0] <- eps
    msg("      NOTE: %d row(s) had %s == 0 -- nudged to %.3g (the spline basis is built on log time).", n_zero_time, time_var, eps)
  }
  max_observed <- max(dat[[time_var]], na.rm = TRUE)
  exp_levels <- sort(unique(dat[[exposure]]))
  if (length(exp_levels) < 2) stop(sprintf("MS_INVALID_ARM: %s has fewer than two levels.", exposure), call. = FALSE)
  level_hi <- exp_levels[length(exp_levels)]; level_lo <- exp_levels[1]

  # ------------------------------------------------- exposure coding (R-03) --
  # --exposure-type is the default engine's own switch and it now reaches this
  # engine too. Three S3 findings close here at once:
  #   * a character/factor exposure with the default dftvc used to die inside
  #     rstpm2's tvc machinery ("contrasts can be applied only to factors with
  #     2 or more levels");
  #   * the same exposure supplied as a NUMERIC code fitted happily and
  #     silently reported a per-code slope as if it were a group contrast --
  #     the default engine's MS_INVALID_ARM guard did not exist here;
  #   * with --dftvc 0 the T-1 time slices were written into row 1 whatever
  #     level they belonged to.
  exposure_type <- opt[["exposure-type"]] %||% "binary"
  if (!exposure_type %in% c("binary", "multilevel")) {
    stop(sprintf("MS_INVALID_PARAMETER: --exposure-type must be binary|multilevel, got '%s'.", exposure_type), call. = FALSE)
  }
  is_num_exp <- is.numeric(dat[[exposure]])
  if (exposure_type == "binary" && length(exp_levels) > 2) {
    # The guard the default engine has and this engine did not: three or more
    # numeric codes used to fit as a CONTINUOUS slope and report "per one step
    # up the code" as if it were a group contrast. Two levels stay a two-level
    # contrast whatever they are coded as, which is the pre-existing behaviour.
    stop(sprintf(paste("MS_INVALID_ARM: --exposure-type binary requires %s to have at most two levels; got {%s}.",
                       "Pass --exposure-type multilevel for a categorical exposure with 3 or more groups",
                       "(PACK T-1 reports one contrast per row, not a slope across the codes)."),
                 exposure, paste(sort(unique(as.character(dat[[exposure]]))), collapse = ",")), call. = FALSE)
  }
  # A numeric {0,1} exposure keeps its own column and its own coefficient name,
  # so the binary path is byte-identical to before. Everything else -- any
  # multilevel exposure, and any character/factor exposure at all, including a
  # two-level one, which failed in the same tvc machinery -- goes through the
  # indicator expansion.
  exp_terms <- exposure; level_map <- NULL; term_level <- NULL
  if (exposure_type == "multilevel" || !is_num_exp) {
    xp <- rp_expand_exposure(dat, exposure, exp_levels)
    dat <- xp$data; exp_terms <- xp$terms; level_map <- xp$level_map; term_level <- xp$term_level
    level_lo <- xp$reference
    exp_levels <- xp$levels
    level_hi <- exp_levels[length(exp_levels)]
    msg("      exposure '%s' expanded to %d indicator term(s) against reference '%s' (%s)",
        exposure, length(exp_terms), xp$reference, paste(exp_terms, collapse = ", "))
  }
  n_by_level <- table(as.character(dat[[exposure]]))
  if (!length(csv_list(opt[["tvc"]]))) tvc_vars <- exp_terms
  msg("[1/8] engine=rp  n_total=%d n_complete_case=%d dropped=%d  levels={%s}",
      n_total, n_cc, n_dropped, paste(exp_levels, collapse = ","))

  # reporting time points
  hr_times <- csv_num(opt[["hr-times"]])
  if (!length(hr_times)) hr_times <- sort(unique(signif(max_observed * c(0.1, 0.25, 0.5, 0.75, 1.0), 2)))
  surv_times <- csv_num(opt[["surv-times"]])
  if (!length(surv_times)) surv_times <- sort(unique(signif(max_observed * c(0.25, 0.5, 1.0), 2)))
  projection_max <- num_opt("projection-max", max(c(hr_times, surv_times, max_observed)))

  # ----------------------------------------------- background mortality ----
  bhazard_source <- opt[["bhazard-source"]]
  bhazard_strata <- csv_list(opt[["bhazard-strata"]])
  lifetable_path <- opt[["bhazard-lifetable"]]
  bh_match <- if (!is.null(opt[["bhazard-match"]])) parse_kv_list(opt[["bhazard-match"]]) else NULL
  rate_col <- opt[["bhazard-rate-col"]] %||% "rate"
  rs_method <- opt[["rs-method"]] %||% "ederer2"
  if (!rs_method %in% c("ederer1", "ederer2", "pohar-perme")) {
    stop("MS_INVALID_PARAMETER: --rs-method must be ederer1|ederer2|pohar-perme.", call. = FALSE)
  }
  rs_rationale <- opt[["rs-rationale"]]
  bg_sensitivity <- bool_opt("bg-sensitivity", FALSE)
  relsurv_rt <- opt[["relsurv-ratetable"]]
  relsurv_rmap_raw <- opt[["relsurv-rmap"]]
  rs_requested <- !is.null(bh_col_direct) || !is.null(lifetable_path) || !is.null(relsurv_rt)

  # appendix D rule 10 / PACK V-7: a relative survival estimate with no
  # declared background-mortality source is meaningless. Hard error at the
  # command line, before any model is fitted.
  if (rs_requested && (is.null(bhazard_source) || !nzchar(bhazard_source))) {
    stop(paste("MS_MISSING_BHAZARD_SOURCE: relative / net survival was requested but --bhazard-source is empty.",
               "Every one of the 12 relative survival exemplars in this module's pack names its life table source;",
               "the estimate has no meaning without one. Pass --bhazard-source 'the Swiss Federal Statistical Office'",
               "(or whichever registry supplied the table) and --bhazard-strata 'age,sex,calendar year'."), call. = FALSE)
  }
  if (rs_requested && !length(bhazard_strata)) bhazard_strata <- c("age", "sex", "calendar year")

  bh_col <- NULL; lt_obj <- NULL
  if (!is.null(bh_col_direct)) {
    bh_col <- bh_col_direct
  } else if (!is.null(lifetable_path)) {
    if (!file.exists(lifetable_path)) stop(sprintf("MS_FILE_NOT_FOUND: %s", lifetable_path), call. = FALSE)
    if (is.null(bh_match)) stop("MS_INVALID_PARAMETER: --bhazard-lifetable also needs --bhazard-match 'age=agecol;sex=sexcol;year=yearcol'.", call. = FALSE)
    lt <- utils::read.csv(lifetable_path, stringsAsFactors = FALSE, check.names = TRUE)
    lt_obj <- rp_lifetable_bhazard(dat, lt, as.list(bh_match), rate_col = rate_col,
                                   time_var = time_var, time_scale = num_opt("bhazard-time-scale", 1))
    dat[[".rp_bhazard"]] <- lt_obj$bhazard
    bh_col <- ".rp_bhazard"
    msg("      background hazard merged from the life table (%d of %d rows had no matching cell; median-imputed).",
        lt_obj$n_unmatched, nrow(dat))
  }

  # ----------------------------------------------------- branch 1: RP fit --
  msg("[2/8] Royston-Parmar fit (scale=%s, df=%s, dftvc=%s, knots-by=%s)", rp_scale,
      if (identical(knots_by, "fixed")) df else "search", dftvc, knots_by)
  df_sel <- NULL
  if (knots_by %in% c("aic", "bic")) {
    df_sel <- rp_select_df(dat, time_var, event_var, exposure, model3, criterion = knots_by,
                           scale = rp_scale, bhazard_col = bh_col,
                           exposure_terms = exp_terms, level_map = level_map, tvc_vars = tvc_vars)
    df <- df_sel$best_df
    if (!dftvc_given) dftvc <- rp_default_dftvc(df)
    msg("      %s selected df=%d", toupper(knots_by), df)
  }
  df_notes <- rp_check_df(df, dftvc)
  for (nt in df_notes) msg("      NOTE: %s", nt)

  rpf <- rp_fit(dat, time_var, event_var, exposure, model3, df = df, dftvc = dftvc,
                tvc_vars = tvc_vars, scale = rp_scale, bhazard_col = bh_col,
                exposure_terms = exp_terms, level_map = level_map)
  tvc_fitted <- dftvc > 0
  relative_model <- !is.null(bh_col)

  # PACK W-2 / 42440318's own procedure: a likelihood-ratio test of the
  # time-dependent spline against the constant-ratio model. Two DIFFERENT
  # things hang off this, and conflating them is how a P = .65 term ended up
  # described as "a significant time-dependent association" in a first draft:
  #   tvc_fitted    -> a time-dependent term was requested, so the HR(t) curve
  #                    and its slices are produced (they always are);
  #   time_varying  -> the test SUPPORTS time-dependence, which is what PACK
  #                    T-1/T-2 key their "report a range, never a single
  #                    number" convention on, and what appendix D rule 4 is
  #                    actually about.
  itest_p <- NA_real_
  rpf_const <- NULL
  if (tvc_fitted) {
    rpf_const <- tryCatch(rp_fit(dat, time_var, event_var, exposure, model3, df = df, dftvc = 0,
                                 scale = rp_scale, bhazard_col = bh_col,
                                 exposure_terms = exp_terms, level_map = level_map), error = function(e) NULL)
    if (!is.null(rpf_const)) {
      lr <- rp_m2loglik(rpf_const) - rp_m2loglik(rpf)
      ddf <- length(.rp_coef(rpf$fit)) - length(.rp_coef(rpf_const$fit))
      itest_p <- if (ddf > 0) as.numeric(stats::pchisq(lr, ddf, lower.tail = FALSE)) else NA_real_
    }
  }
  time_varying <- tvc_fitted && is.finite(itest_p) && itest_p < alpha
  # PACK V-6 / appendix D rule 8: the moment a background hazard enters the
  # model, every ratio it produces is an EXCESS hazard ratio.
  ratio_label <- if (relative_model)
    list(abbr = "EHR", long = "Excess hazard ratio", long_plural = "Excess hazard ratios")
  else list(abbr = "HR", long = "Hazard ratio", long_plural = "Hazard ratios")
  rs_label <- rp_rs_label(rs_method)

  # The constant (proportional) ratio a reader can interpret comes from the
  # dftvc = 0 model, NOT from the main-effect coefficient of the model that
  # also carries time-dependent spline terms -- in that model the exposure
  # coefficient is the log ratio at the spline basis origin, which is not the
  # overall hazard ratio and can be wildly different from it (measured on this
  # module's own fixture: 0.38 from the time-dependent model's main effect,
  # 0.99 from the proportional model and from Cox). Table 1's constant column
  # and the effect table therefore both read the proportional fit; the
  # time-dependent information reaches the reader as the HR(t) curve and its
  # slices, which is what PACK V-4 says it should be.
  rpf_report <- if (tvc_fitted && !is.null(rpf_const)) rpf_const else rpf
  coef_tab <- rp_coef_table(rpf_report, alpha = alpha)
  m2ll <- rp_m2loglik(rpf)
  msg("      -2 log L = %.4f ; AIC = %.4f ; %s for %s = %.4f", m2ll, rp_aic(rpf), ratio_label$abbr,
      exposure, coef_tab$hr[coef_tab$term == exp_terms[1]][1] %||% NA_real_)

  # One contrast for a binary exposure, one per non-reference level otherwise.
  # Every downstream artefact (table row, figure curve, effect-table row) is
  # keyed on the contrast's own TERM, which is what stops a four-level
  # exposure's slices from all landing in row 1 (S3 R-03).
  contrasts <- rp_contrast_set(rpf, level_hi, level_lo)
  hr_curve <- rp_hr_curve_multi(rpf, contrasts, t_max = max(projection_max, max_observed), level = 1 - alpha)
  hr_slices <- rp_hr_slices_multi(rpf, hr_times, contrasts, level = 1 - alpha, max_observed = max_observed)
  # the single-contrast curve the shape word, the plateau clause and the
  # piecewise cross-check read (they are statements about ONE contrast)
  hr_curve_ref <- hr_curve[hr_curve$term == contrasts[[1]]$term, , drop = FALSE]
  hr_slices_ref <- hr_slices[hr_slices$term == contrasts[[1]]$term, , drop = FALSE]
  baseline_haz <- rp_baseline_hazard(rpf, level_lo = level_lo, level = 1 - alpha)
  surv_curve <- rp_surv_curve(rpf, levels = exp_levels, t_max = max(projection_max, max_observed),
                              level = 1 - alpha, max_observed = max_observed)
  surv_slices <- rp_surv_slices(rpf, surv_times, levels = exp_levels, level = 1 - alpha, max_observed = max_observed)

  # ------------------------------------- shared PH diagnostics (B-3 no. 2) --
  # The existing module's zph_diagnostics()/zph_classify() are CALLED here.
  # This engine does not carry its own proportional-hazards diagnostic.
  zph_diag <- NULL; zph_cl <- NULL
  if (!identical(ph_test, "off")) {
    msg("[3/8] proportional-hazards diagnostics (reusing the default engine's implementation)")
    covar_txt <- if (length(model3)) paste0(" + ", paste(model3, collapse = " + ")) else ""
    f_cox <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s%s", time_var, event_var, exposure, covar_txt))
    fit_cox <- tryCatch(survival::coxph(f_cox, data = dat), error = function(e) NULL)
    if (!is.null(fit_cox)) {
      zph_diag <- zph_diagnostics(fit_cox)
      zph_cl <- zph_classify(zph_diag, exposure)
      msg("      PH classification for %s: %s", exposure, zph_cl$severity)
    }
  } else {
    msg("[3/8] --ph-test off: no proportional-hazards diagnostic produced")
  }

  # ----------------------- cross-engine consistency with the piecewise HR --
  pw_consistency <- list(passed = NA, reason = "no --cuts given; the piecewise comparison was not requested.")
  pw_tab <- NULL
  cuts <- csv_num(opt[["cuts"]])
  if (length(cuts) && !relative_model) {
    ds <- piecewise_split(dat, time_var, event_var, cuts = cuts)
    pw_tab <- piecewise_hr(ds, exp_terms[1], covars = model3)
    attr(pw_tab, "period_bounds") <- c(0, sort(cuts), max_observed)
    pw_consistency <- rp_check_piecewise_consistency(hr_curve_ref, pw_tab)
  }

  # ------------------------------------- branch 2: relative / net survival --
  rs_np <- NULL; rs_grid <- NULL; r_identity <- list(passed = NA, reason = "no life table supplied; S*(t) could not be computed independently.")
  sexp_chk <- list(passed = NA, reason = "no life table supplied; there is no expected survival curve to certify.")
  ehr_dir <- list(passed = NA, reason = "not a relative survival fit.")
  bg_sens_tab <- NULL; bg_sens_chk <- list(passed = NA, reason = "--bg-sensitivity false: no sensitivity table to reconcile.")
  if (rs_requested) {
    msg("[4/8] relative / net survival (%s -> reported as %s)", rs_label$estimator, rs_label$noun)
    if (!is.null(relsurv_rt)) {
      if (!requireNamespace("relsurv", quietly = TRUE)) {
        stop("MS_MISSING_PACKAGE: package 'relsurv' is required for --relsurv-ratetable.", call. = FALSE)
      }
      rt <- eval(parse(text = relsurv_rt))
      if (is.null(relsurv_rmap_raw)) {
        stop("MS_INVALID_PARAMETER: --relsurv-ratetable also needs --relsurv-rmap 'age=agecol;sex=sexcol;year=yearcol'.", call. = FALSE)
      }
      rmap_kv <- parse_kv_list(relsurv_rmap_raw)
      rmap <- as.list(rmap_kv)
      rs_np <- rp_relsurv_nonparam(dat, time_var, event_var,
                                   group = if (length(exp_levels) > 1) exposure else NULL,
                                   ratetable = rt, rmap = rmap, method = rs_method,
                                   times = surv_times, add_times = surv_times)
      msg("      non-parametric %s at %s: %s", rs_label$noun, paste(.rp_num(surv_times), collapse = "/"),
          paste(sprintf("%.4f", rs_np$table$surv), collapse = " "))
    }
    if (relative_model) {
      ehr_dir <- rp_check_ehr_direction(rpf, dat, rpf_excess_const = rpf_const)
      if (isTRUE(ehr_dir$passed)) msg("      EHR <= HR held for %d/%d terms (rule 9).", ehr_dir$n_terms, ehr_dir$n_terms)
      else if (identical(ehr_dir$passed, FALSE))
        msg("      WARNING (RP-09, not blocking): %d of %d excess hazard ratios exceed their all-cause counterpart. %s",
            sum(!ehr_dir$table$ehr_below_hr), nrow(ehr_dir$table), RP_EHR_DIRECTION_NOTE)
    }
    # ------------------------------------------------------------- R-01 ----
    # The shared grid the identity check, the table, the figure and the prose
    # all read from -- one object, never recomputed (PACK C-1). Its three
    # series now come from THREE SOURCES:
    #   surv_relative  R(t)  <- the excess-hazard Royston-Parmar fit
    #   surv_expected  S*(t) <- the life table, walked forward independently
    #   surv_all_cause S(t)  <- Kaplan-Meier on the data, no model involved
    # The previous build built surv_all_cause as surv_relative * surv_expected,
    # which reduced the check to x == x; S3 proved it by pointing at a run
    # where S*(t) was NA on 199 of 200 grid points and the check still said
    # PASS. Verified object: the parametric R(t) against the non-parametric
    # ratio, over the follow-up where the risk set is still large.
    if (!is.null(lt_obj)) {
      g <- surv_curve[surv_curve$level == as.character(level_lo), ]
      g <- g[order(g$time), ]
      keep_lo <- if (is.null(level_map)) dat[[exposure]] == level_lo else
        as.character(dat[[exposure]]) == as.character(level_lo)
      # S*(t) is averaged over the SAME subjects the numerator covers
      sexp <- lt_obj$expected_surv(g$time, subset = keep_lo)
      sexp_chk <- rp_check_expected_surv(sexp)
      km <- rp_km_surv(dat, time_var, event_var, g$time, subset = keep_lo, level = 1 - alpha)
      rs_grid <- data.frame(time = g$time, surv_relative = g$surv, surv_expected = sexp,
                            surv_all_cause = if (is.null(km)) NA_real_ else km$surv,
                            km_low = if (is.null(km)) NA_real_ else km$ci_low,
                            km_high = if (is.null(km)) NA_real_ else km$ci_high,
                            n_risk = if (is.null(km)) NA_real_ else km$n_risk,
                            stringsAsFactors = FALSE)
      rs_grid$surv_relative_empirical <- rs_grid$surv_all_cause / rs_grid$surv_expected
      r_identity <- if (isTRUE(sexp_chk$passed)) rp_check_relsurv_wiring(rs_grid) else
        list(passed = FALSE, reason = sexp_chk$reason)
      if (!isTRUE(sexp_chk$passed)) msg("      WARNING: %s", sexp_chk$reason)
    }
    if (bg_sensitivity && !is.null(lt_obj)) {
      # PACK V-7's documented sensitivity analysis (39912859, 42257779): rerun
      # with the background rates scaled up and down, and report how far the
      # excess hazard ratio moves.
      #
      # R-02: the refit is PROPORTIONAL (dftvc = 0), so the quantity in this
      # table is the SAME ESTIMAND as the main table's constant EHR. The S3
      # build refitted with the run's dftvc and read the exposure coefficient
      # of a model that also carried time-dependent spline terms -- the exact
      # number this module's own hard rule forbids reading as "the hazard
      # ratio" -- so the multiplier = 1 row said 3.38 beside a main table that
      # said 2.60, under a footnote calling that row the primary analysis.
      bg_rows <- lapply(c(0.8, 1.0, 1.2), function(k) {
        d2 <- dat; d2[[bh_col]] <- dat[[bh_col]] * k
        f2 <- tryCatch(rp_fit(d2, time_var, event_var, exposure, model3, df = df, dftvc = 0,
                              scale = rp_scale, bhazard_col = bh_col,
                              exposure_terms = exp_terms, level_map = level_map), error = function(e) NULL)
        if (is.null(f2)) return(NULL)
        ct <- rp_coef_table(f2, alpha = alpha)
        do.call(rbind, lapply(exp_terms, function(tm) {
          r <- ct[ct$term == tm, ]
          if (!nrow(r)) return(NULL)
          data.frame(background_rate_multiplier = k, term = tm, ehr = r$hr[1], ci_low = r$ci_low[1],
                     ci_high = r$ci_high[1], stringsAsFactors = FALSE)
        }))
      })
      bg_sens_tab <- do.call(rbind, bg_rows[!vapply(bg_rows, is.null, logical(1))])
      if (!is.null(bg_sens_tab)) {
        # the reconciliation S3 asked for, as a real assertion: multiplier 1.0
        # must reproduce the main table, term by term
        ref <- bg_sens_tab[abs(bg_sens_tab$background_rate_multiplier - 1) < 1e-12, ]
        d_max <- max(vapply(seq_len(nrow(ref)), function(i) {
          m <- coef_tab$hr[coef_tab$term == ref$term[i]]
          if (!length(m) || !is.finite(m[1])) return(NA_real_)
          abs(ref$ehr[i] - m[1]) / max(abs(m[1]), 1e-12)
        }, numeric(1)), na.rm = TRUE)
        bg_sens_chk <- list(passed = is.finite(d_max) && d_max < 1e-6, max_rel_diff = d_max, tol = 1e-6,
                            n_terms = nrow(ref))
      }
    }
  } else {
    msg("[4/8] no background mortality supplied: all-cause analysis only")
  }

  # ------------------------------------------------------ branch 3: cure ---
  cure_on <- bool_opt("cure", FALSE)
  cure_mixture <- !identical(opt[["cure-model"]] %||% "mixture", "non-mixture")
  cure_dist <- opt[["cure-dist"]] %||% "weibullPH"
  cure_link <- opt[["cure-link"]] %||% "logistic"
  cure_extras <- bool_opt("cure-extras", FALSE)
  ttc_window <- num_opt("cure-ttc-window", max_observed / 4)
  ttc_threshold <- num_opt("cure-ttc-threshold", 0.95)
  cf_obj <- NULL; cf_table <- NULL; cure_curves <- NULL; ttc <- NULL; cure_prev <- NULL; cure_aac <- NULL
  cure_plateau <- list(passed = NA, reason = "no cure model in this run.")
  if (cure_on) {
    if (!requireNamespace("flexsurvcure", quietly = TRUE)) {
      stop("MS_MISSING_PACKAGE: package 'flexsurvcure' is required for --cure true.", call. = FALSE)
    }
    msg("[5/8] cure model (%s, dist=%s, link=%s)", if (cure_mixture) "mixture" else "non-mixture", cure_dist, cure_link)
    # WP-F2 F2.3: with a background hazard the cure model is fitted on the excess-hazard
    # (net survival) likelihood; without one it stays the all-cause fit (RP-13 warns).
    cf_obj <- rp_cure_fit(dat, time_var, event_var, exposure, model3,
                          dist = cure_dist, link = cure_link, mixture = cure_mixture,
                          bhazard_col = if (relative_model) bh_col else NULL)
    cf_table <- rp_cure_fraction(cf_obj, exp_levels, level = 1 - alpha)
    cure_curves <- rp_cure_curves(cf_obj, exp_levels, cf_table, t_max = max_observed, level = 1 - alpha)
    cure_plateau <- rp_check_cure_plateau(cure_curves, cf_table)
    msg("      cure fraction: %s", paste(sprintf("%s=%.4f", cf_table$level, cf_table$cf), collapse = " "))
    # PACK T-5's AAC_S column, over the reported observed window
    aac_times <- sort(unique(surv_times[surv_times <= max_observed]))
    if (length(aac_times) >= 2) {
      cure_aac <- rp_cure_aac(cf_obj, exp_levels, min(aac_times), max(aac_times), level = 1 - alpha)
    }
    if (cure_extras) {
      ttc <- rp_time_to_cure(cure_curves, window = ttc_window, threshold = ttc_threshold, horizon = max_observed)
      prev_times <- surv_times[surv_times <= max_observed]
      cure_prev <- do.call(rbind, lapply(prev_times, function(tt) {
        do.call(rbind, lapply(unique(cure_curves$level), function(lv) {
          g <- cure_curves[cure_curves$level == lv, ]; g <- g[order(g$time), ]
          i <- which.min(abs(g$time - tt))
          data.frame(level = lv, time = tt, cure_prevalence = g$cure_prevalence[i], stringsAsFactors = FALSE)
        }))
      }))
    }
  } else {
    msg("[5/8] --cure false: no cure model")
  }

  # ------------------------------------------------------- self-checks -----
  msg("[6/8] numerical self-consistency checks")
  chk_deg <- tryCatch(rp_check_tvc_degenerate(dat, time_var, event_var, exposure, model3,
                                              df = df, scale = rp_scale, bhazard_col = bh_col,
                                              exposure_terms = exp_terms, level_map = level_map,
                                              level_hi = level_hi, level_lo = level_lo),
                      error = function(e) list(passed = NA, reason = conditionMessage(e)))
  chk_cox <- tryCatch(rp_check_vs_cox(rpf, dat), error = function(e) list(passed = NA, reason = conditionMessage(e)))
  # Slices beyond observed follow-up are model-based extrapolations and are
  # labelled as such everywhere; their intervals are expected to be wide, so
  # they are not judged for estimability.
  chk_est <- tryCatch(rp_check_ratio_estimable(
                        coef_tab, terms = exp_terms,
                        slices = hr_slices[!hr_slices$is_projection, , drop = FALSE]),
                      error = function(e) list(passed = NA, reason = conditionMessage(e)))
  chk_2nd <- if (second_engine) tryCatch(rp_check_second_engine(rpf, dat), error = function(e) list(passed = NA, reason = conditionMessage(e)))
             else list(passed = NA, reason = "--second-engine false: the flexsurv cross-check was not run.")
  selfchecks <- data.frame(
    check = c("tvc_df0_hrt_is_constant", "rp_vs_cox_hr", "rstpm2_vs_flexsurv", "reported_ratios_estimable",
              "R_equals_S_over_Sexpected",
              "expected_survival_grid_usable", "bg_sensitivity_matches_main_table",
              "ehr_below_all_cause_hr", "cure_plateau_matches_table", "piecewise_hr_within_hrt_range"),
    passed = c(.rp_lgl(chk_deg$passed), .rp_lgl(chk_cox$passed), .rp_lgl(chk_2nd$passed),
               .rp_lgl(chk_est$passed),
               .rp_lgl(r_identity$passed), .rp_lgl(sexp_chk$passed), .rp_lgl(bg_sens_chk$passed),
               .rp_lgl(ehr_dir$passed), .rp_lgl(cure_plateau$passed),
               .rp_lgl(pw_consistency$passed)),
    detail = c(
      if (is.na(chk_deg$passed)) chk_deg$reason %||% "" else sprintf("max relative difference %.3g over %d contrast(s) (tolerance %.0e)", chk_deg$max_rel_diff, chk_deg$n_contrasts, chk_deg$tol),
      if (is.na(chk_cox$passed)) chk_cox$reason %||% "" else sprintf("max absolute log-ratio difference %.3g (tolerance %.0e); on the ratio scale %.3g relative", chk_cox$max_abs_diff, chk_cox$tol, chk_cox$max_rel_diff),
      if (is.na(chk_2nd$passed)) chk_2nd$reason %||% "" else sprintf("max absolute log-ratio difference %.3g (tolerance %.0e, k=%d)", chk_2nd$max_abs_diff, chk_2nd$tol, chk_2nd$k),
      if (is.na(chk_est$passed)) chk_est$reason %||% "" else if (isTRUE(chk_est$passed))
        sprintf("all %d reported ratios have a positive, ordered 95%% CI", chk_est$n) else chk_est$reason,
      if (is.na(r_identity$passed)) (r_identity$reason %||% "") else
        sprintf("max relative difference %.3g between the model's R(t) and S(t)/S*(t) over %d grid points (tolerance %.2f); S from Kaplan-Meier, S* from the life table (Ederer I expected survival, cohort average), R from the excess-hazard fit -- three independent sources; the model curve also lies inside the non-parametric 95%% band at %d of %d points",
                r_identity$max_rel_diff, r_identity$n, r_identity$tol, r_identity$n_inside, r_identity$n),
      if (is.na(sexp_chk$passed)) sexp_chk$reason %||% "" else sprintf("Ederer I expected survival S*(t) (cohort average) usable on %d of %d grid points (%.1f%% missing, monotone=%s)", sexp_chk$n_usable, sexp_chk$n, 100 * sexp_chk$na_frac, sexp_chk$monotone),
      if (is.na(bg_sens_chk$passed)) bg_sens_chk$reason %||% "" else sprintf("the multiplier = 1 row reproduces the main table for %d term(s); max relative difference %.3g (tolerance %.0e)", bg_sens_chk$n_terms, bg_sens_chk$max_rel_diff, bg_sens_chk$tol),
      if (is.na(ehr_dir$passed)) ehr_dir$reason %||% "" else sprintf("%d/%d excess hazard ratios at or below the all-cause value%s", sum(ehr_dir$table$ehr_below_hr), nrow(ehr_dir$table), if (isTRUE(ehr_dir$passed)) "" else " -- WARNING only, see RP-09"),
      if (is.na(cure_plateau$passed)) cure_plateau$reason %||% "" else sprintf("figure/table cure fraction differ by %.3g; min(S(t) - CF) = %.3g", cure_plateau$max_abs_diff, cure_plateau$min_surv_minus_cf),
      if (is.na(pw_consistency$passed)) pw_consistency$reason %||% "" else sprintf("%d of %d piecewise periods overlap the HR(t) range over the same period",
                                                                                   sum(pw_consistency$table$ci_overlaps_range), nrow(pw_consistency$table))),
    stringsAsFactors = FALSE)
  for (i in seq_len(nrow(selfchecks))) {
    msg("      [%s] %s -- %s", if (is.na(selfchecks$passed[i])) "n/a" else if (selfchecks$passed[i]) "ok" else "FAIL",
        selfchecks$check[i], selfchecks$detail[i])
  }
  utils::write.csv(selfchecks, file.path(outdir, "qc", paste0(prefix, "_rp_selfchecks.csv")), row.names = FALSE)

  # --------------------------------------------------- tables and figures --
  msg("[7/8] writing tables and figures")
  # R-13: table and figure numbers are COUNTED, not keyed on a slot. The S3
  # build shipped "Table 1 / Table 3 / Table 5 / Table 6" and
  # "Figure 1 / Figure 3" from one run, because a conditional artefact left a
  # gap where its number would have been. No real paper skips a number.
  .tn <- 0L; .fn <- 0L; .sn <- 0L
  next_tab <- function() { .tn <<- .tn + 1L; as.character(.tn) }
  next_fig <- function() { .fn <<- .fn + 1L; as.character(.fn) }
  next_sup <- function() { .sn <<- .sn + 1L; as.character(.sn) }

  # --labels reaches the table Term column (R-11). For a multi-level exposure
  # the model TERM is an indicator (`stageRegional`), so the label a reader
  # sees is the exposure's own label plus that level's --level-labels entry --
  # the same two strings the figures and the prose use.
  term_labels <- list()
  for (v in unique(c(exposure, model3))) term_labels[[v]] <- lbl(v)
  if (!is.null(term_level)) {
    for (tm in names(term_level)) {
      lvv <- as.character(term_level[[tm]])
      disp <- if (!is.null(level_labels) && !is.null(level_labels[[lvv]])) unname(level_labels[[lvv]]) else lvv
      term_labels[[tm]] <- sprintf("%s: %s", exposure_label, disp)
    }
  }

  # Rule 11's explanatory sentence is a claim ABOUT THE NUMBERS IN FRONT OF THE
  # READER, so it is emitted when a number actually exceeds 100% -- not
  # whenever a relative survival analysis was requested. The re-cut demo2
  # (main-session ruling 2026-08-28) made the old behaviour visible: a table in
  # which nothing exceeds 100% carried a footnote explaining values above 100%.
  # One flag per artefact, because the table and the figure show different
  # sets of numbers.
  above100_tab <- any(surv_slices$surv > 1, na.rm = TRUE)
  above100_fig <- any(surv_curve$surv > 1, na.rm = TRUE)
  above100_np <- !is.null(rs_np) && any(rs_np$table$surv > 1, na.rm = TRUE)

  curve_shape <- rp_curve_shape(hr_curve_ref)
  # W-5's plateau clause is chosen from the CI band's late behaviour AND from
  # whether the last reported interval still excludes the null -- see
  # rp_plateau_phrase(). "changed" is the neutral connective for a curve that
  # is still moving at the end of follow-up.
  plateau_phrase <- if (curve_shape %in% c("L-shaped", "essentially flat"))
    rp_plateau_phrase(hr_curve_ref, slices = hr_slices_ref) else "changed"

  tab_main <- next_tab()
  t_main <- rp_table_main(coef_tab, hr_slices, ratio_label, ci_opts, time_unit = time_unit,
                          time_varying = time_varying, exposure_label = exposure_label,
                          term_labels = term_labels)
  utils::write.csv(coef_tab, file.path(outdir, "tables", paste0(prefix, "_rp_main.csv")), row.names = FALSE)
  render_md_table(t_main,
    title = sprintf("Table %s. %s for %s, overall and at fixed follow-up times",
                    tab_main, ratio_label$long_plural, exposure_label),
    footnote = sprintf(paste("%s from a Royston-Parmar flexible parametric survival model on the log cumulative %s",
                             "scale (%d d.f. for the baseline, %d for the time-dependent term). Confidence intervals and P values",
                             "for the constant estimates are Wald-based (estimate +/- z x standard error on the log scale). %s%s"),
                       ratio_label$long_plural,
                       switch(rp_scale, hazard = "hazard", odds = "odds", normal = "normal"),
                       df, dftvc,
                       paste0(
                         if (tvc_fitted) "The constant estimate column is from the proportional version of the same model (no time-dependent term); the time-dependent estimates are read off the fitted spline at each follow-up time. " else "",
                         if (relative_model) sprintf("Background mortality was taken from %s life tables stratified by %s, so the ratios are excess hazard ratios. ",
                                                     bhazard_source, paste(bhazard_strata, collapse = ", ")) else ""),
                       if (any(hr_slices$is_projection)) "Columns marked [projection] lie beyond the observed follow-up and are model-based extrapolations." else ""),
    path = file.path(outdir, "tables", paste0(prefix, "_rp_main.md")))

  tab_tv <- next_tab()
  t_tv <- rp_table_timevarying(exposure_label, time_varying, hr_slices_ref, itest_p, ratio_label)
  utils::write.csv(t_tv, file.path(outdir, "tables", paste0(prefix, "_rp_timevarying.csv")), row.names = FALSE)
  render_md_table(t_tv, title = sprintf("Table %s. Summary of results", tab_tv),
    footnote = paste("Terms with a time-varying association are reported as a range of ratios over follow-up rather",
                     "than as a single number; the P value is a likelihood-ratio test of the time-varying spline",
                     "against the constant-ratio model."),
    path = file.path(outdir, "tables", paste0(prefix, "_rp_timevarying.md")))

  # PACK V-4: the point-by-point curve goes to the supplement, never the body
  utils::write.csv(hr_curve, file.path(outdir, "tables", paste0(prefix, "_rp_hrt_pointwise.csv")), row.names = FALSE)
  utils::write.csv(baseline_haz, file.path(outdir, "tables", paste0(prefix, "_rp_baseline_hazard.csv")), row.names = FALSE)

  if (!is.null(df_sel)) {
    utils::write.csv(df_sel$table, file.path(outdir, "tables", paste0(prefix, "_rp_df_selection.csv")), row.names = FALSE)
    dsd <- df_sel$table
    dsd[, c("m2loglik", "aic", "bic")] <- lapply(dsd[, c("m2loglik", "aic", "bic")], function(x) formatC(x, format = "f", digits = 2))
    render_md_table(dsd, title = sprintf("Supplementary Table %s. Degrees-of-freedom selection", next_sup()),
      footnote = sprintf("Selected by %s: df = %d.", toupper(df_sel$criterion), df_sel$best_df),
      path = file.path(outdir, "tables", paste0(prefix, "_rp_df_selection.md")))
  }

  tab_surv <- next_tab()
  surv_table <- rp_table_survival(surv_slices, ci_opts, if (rs_requested) rs_label else list(noun = "survival"),
                                  level_names = level_labels, n_by_level = n_by_level, time_unit = time_unit)
  utils::write.csv(surv_slices, file.path(outdir, "tables", paste0(prefix, "_rp_survival.csv")), row.names = FALSE)
  render_md_table(surv_table,
    title = sprintf("Table %s. Model-based %s by %s", tab_surv, if (rs_requested) rs_label$noun else "survival", exposure_label),
    footnote = paste(
      if (rs_requested) sprintf("%s was estimated using the %s with expected survival from %s life tables stratified by %s.",
                                .rp_ucfirst(rs_label$noun), rs_label$estimator, bhazard_source, paste(bhazard_strata, collapse = ", ")) else
        "Survival was estimated from the fitted Royston-Parmar model.",
      if (rs_requested && above100_tab) "Proportions greater than 100% represent better survival compared with the general population and are reported without truncation." else "",
      if (any(surv_slices$is_projection)) "Columns marked [projection] lie beyond the observed follow-up." else ""),
    path = file.path(outdir, "tables", paste0(prefix, "_rp_survival.md")))

  tab_np <- NULL
  if (!is.null(rs_np)) {
    utils::write.csv(rs_np$table, file.path(outdir, "tables", paste0(prefix, "_rp_relsurv_nonparam.csv")), row.names = FALSE)
    tab_np <- next_tab()
    # R-05: T-3's shape is one row per stratum with the time points as columns,
    # and --level-labels applies here as it does to the model-based table.
    np_disp <- rp_table_relsurv_nonparam(rs_np$table, ci_opts, rs_label, exposure = exposure,
                                         level_names = level_labels, n_by_level = n_by_level,
                                         time_unit = time_unit)
    render_md_table(np_disp, title = sprintf("Table %s. Non-parametric %s", tab_np, rs_label$noun),
      footnote = sprintf("%s estimated with the %s; expected mortality from %s life tables stratified by %s.%s",
                         .rp_ucfirst(rs_label$noun), rs_label$estimator, bhazard_source,
                         paste(bhazard_strata, collapse = ", "),
                         if (!is.null(rs_np$diff)) sprintf(" Test of equality across strata: statistic %.6f on %s df, %s.",
                                                           rs_np$diff$statistic, rs_np$diff$df, rp_fmt_p(rs_np$diff$p_value)) else ""),
      path = file.path(outdir, "tables", paste0(prefix, "_rp_relsurv_nonparam.md")))
  }
  if (!is.null(rs_grid)) {
    # F2.6: the expected-survival column is the Ederer I (cohort-average) quantity; the file's
    # header says so (the in-memory name surv_expected is kept for the checks that read it).
    rs_out <- rs_grid
    names(rs_out)[names(rs_out) == "surv_expected"] <- "surv_expected_ederer1"
    utils::write.csv(rs_out, file.path(outdir, "tables", paste0(prefix, "_rp_relsurv_identity.csv")), row.names = FALSE)
  }
  if (!is.null(bg_sens_tab)) {
    utils::write.csv(bg_sens_tab, file.path(outdir, "tables", paste0(prefix, "_rp_bg_sensitivity.csv")), row.names = FALSE)
    bs <- bg_sens_tab
    bs[, c("ehr", "ci_low", "ci_high")] <- lapply(bs[, c("ehr", "ci_low", "ci_high")], function(x) rp_fmt_ratio(x))
    render_md_table(bs, title = sprintf("Supplementary Table %s. Background-mortality sensitivity analysis", next_sup()),
      footnote = paste("The background rate table was scaled by each multiplier and the model refitted without a",
                       "time-dependent term, so every row reports the same constant excess hazard ratio as the main",
                       sprintf("table; the row with multiplier 1 reproduces Table %s exactly.", tab_main)),
      path = file.path(outdir, "tables", paste0(prefix, "_rp_bg_sensitivity.md")))
  }

  tab_cure <- NULL
  if (!is.null(cf_table)) {
    utils::write.csv(cf_table, file.path(outdir, "tables", paste0(prefix, "_rp_cure.csv")), row.names = FALSE)
    utils::write.csv(cure_curves, file.path(outdir, "tables", paste0(prefix, "_rp_cure_curves.csv")), row.names = FALSE)
    # R-08: the SS columns carry their 95% CI -- the bounds were already in
    # cure_curves.csv and only the table dropped them.
    cure_surv_sl <- do.call(rbind, lapply(surv_times[surv_times <= max_observed], function(tt) {
      do.call(rbind, lapply(unique(cure_curves$level), function(lv) {
        g <- cure_curves[cure_curves$level == lv, ]; i <- which.min(abs(g$time - tt))
        data.frame(level = lv, time = tt, surv = g$surv[i],
                   ci_low = g$ci_low[i], ci_high = g$ci_high[i], stringsAsFactors = FALSE)
      }))
    }))
    if (!is.null(cure_aac)) {
      utils::write.csv(cure_aac, file.path(outdir, "tables", paste0(prefix, "_rp_cure_aac.csv")), row.names = FALSE)
    }
    tab_cure <- next_tab()
    render_md_table(rp_table_cure(cf_table, cure_surv_sl, ci_opts, n_by_level, level_names = level_labels,
                                  time_unit = time_unit, max_observed = max_observed, aac = cure_aac),
      title = sprintf("Table %s. Survival at mean covariate values and cure fraction", tab_cure),
      # C1: the survival columns and CF are evaluated at ONE covariate profile
      # (numeric covariates at their mean, categorical at their first level);
      # they are not covariate-standardised averages, so they are not called that.
      footnote = sprintf(paste("SS, survival at the mean covariate values (numeric covariates at their mean, categorical",
                               "covariates at their reference level; not a covariate-standardised average); CF, cure",
                               "fraction at the same covariate values: the proportion of patients who are no",
                               "longer at risk of dying%s, estimated from a %s cure model (%s baseline, %s link).%s",
                               "Survival of the uncured cases is shown in the accompanying figure."),
                         if (isTRUE(cf_obj$net)) sprintf(" (%s scale; the background hazard entered the likelihood)", rs_label$noun)
                         else " from any cause over the modelled horizon (all-cause model; no background mortality used)",
                         if (cure_mixture) "mixture" else "non-mixture", cure_dist, cure_link,
                         if (!is.null(cure_aac)) sprintf(paste(" AAC_S, annual average change in survival at the mean covariate values between",
                                                               "%s and %s, in percentage points per %s, with a parametric bootstrap",
                                                               "95%% CI."),
                                                         .rp_unit(cure_aac$t_from[1], time_unit),
                                                         .rp_unit(cure_aac$t_to[1], time_unit),
                                                         if (nzchar(time_unit)) sub("s$", "", time_unit) else "time unit") else ""),
      path = file.path(outdir, "tables", paste0(prefix, "_rp_cure.md")))
    if (!is.null(ttc)) {
      utils::write.csv(ttc, file.path(outdir, "tables", paste0(prefix, "_rp_cure_extras.csv")), row.names = FALSE)
      render_md_table(rp_table_cure_extras(ttc, cure_prev, level_names = level_labels, time_unit = time_unit),
        title = sprintf("Table %s. Time to cure and cure prevalence", next_tab()),
        footnote = sprintf(paste("TTC, time to cure: the time to reach a %s conditional %s of more than %s%%.",
                                 "A TTC of the form >%s means the threshold was not reached inside the observed",
                                 "follow-up. Cure prevalence is the proportion of those still alive who are already cured."),
                           .rp_unit_adj(ttc_window, time_unit), if (isTRUE(cf_obj$net)) rs_label$noun else "survival",
                           .rp_num(100 * ttc_threshold), .rp_num(max_observed)),
        path = file.path(outdir, "tables", paste0(prefix, "_rp_cure_extras.md")))
    }
  }

  # ------------------------------------------------------------- figures ---
  if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE) }
  fig_flags <- list(hrt = FALSE, baseline_hazard = FALSE, survival = FALSE, cure = FALSE)
  fig_hrt_n <- NULL; fig_bh_n <- NULL; fig_surv_n <- NULL; fig_cure_n <- NULL
  # R-10: the extrapolation marker is keyed on where the CURVE ends, not on
  # whether a reported slice happens to be a projection. In the S3 run the
  # survival figure was marked and the HR(t) figure -- drawn from the same
  # --projection-max 12 over a 10-year follow-up -- was not.
  has_projection <- any(hr_slices$is_projection) || any(surv_slices$is_projection) ||
    max(hr_curve$time, na.rm = TRUE) > max_observed + 1e-9 ||
    max(surv_curve$time, na.rm = TRUE) > max_observed + 1e-9
  proj_start <- if (has_projection) max_observed else NULL
  sub_hrt <- sprintf("Royston-Parmar model, %d d.f. baseline / %d d.f. time-dependent%s",
                     df, dftvc, if (length(model3)) sprintf("; adjusted for %s", .rp_oxford(model3)) else "")
  fig_hrt_n <- next_fig()
  p_hrt <- rp_fig_hrt(hr_curve, exposure_label,
                      y_label = if (relative_model) "Excess Hazard Ratio" else "Hazard Ratio",
                      hr_axis = hr_axis, time_unit = time_unit, slices = hr_slices,
                      projection_start = proj_start,
                      subtitle = sub_hrt, level_names = level_labels)
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_rp_hrt.png")), p_hrt, width = 7, height = 5, dpi = 300, bg = "white")
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_rp_hrt.pdf")), p_hrt, width = 7, height = 5)
  fig_flags$hrt <- TRUE

  fig_bh_n <- next_fig()
  p_bh <- rp_fig_baseline_hazard(baseline_haz, time_unit = time_unit, subtitle = sub_hrt)
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_rp_baseline_hazard.png")), p_bh, width = 7, height = 5, dpi = 300, bg = "white")
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_rp_baseline_hazard.pdf")), p_bh, width = 7, height = 5)
  fig_flags$baseline_hazard <- TRUE

  # PACK F-3 / rule 6: the survival curve keeps its numbers-at-risk block.
  # R-09: the block has to line up with the x-axis TICKS, so the counts are
  # recomputed at whatever break vector the figure draws rather than at
  # --surv-times (which is what the S3 build tabulated, giving a left-aligned
  # monospace block whose columns landed nowhere near the axis).
  risk_at <- function(times) {
    # WP-N3: the counting itself lives in nonph_risk_at() (nonph_core.R), shared
    # with the descriptive Kaplan-Meier route.
    nonph_risk_at(dat, time_var, exposure, exp_levels, times, as_chr = !is.null(level_map))
  }
  risk_tab <- risk_at(surv_times[surv_times <= max_observed])
  fig_surv_n <- next_fig()
  p_surv <- rp_fig_survival(surv_curve, if (rs_requested) rs_label else list(noun = "survival"),
                            risk_table = risk_tab, time_unit = time_unit, level_names = level_labels,
                            projection_start = proj_start,
                            subtitle = sub_hrt, show_risk_table = identical(risk_table_opt, "on"),
                            risk_at = if (identical(risk_table_opt, "on")) risk_at else NULL)
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_rp_survival.png")), p_surv, width = 7, height = 6, dpi = 300, bg = "white")
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_rp_survival.pdf")), p_surv, width = 7, height = 6)
  fig_flags$survival <- TRUE

  if (!is.null(cure_curves)) {
    fig_cure_n <- next_fig()
    p_cure <- rp_fig_cure(cure_curves, cf_table, level_names = level_labels, time_unit = time_unit, subtitle = sub_hrt)
    (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_rp_cure.png")), p_cure, width = 8, height = 5, dpi = 300, bg = "white")
    (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_rp_cure.pdf")), p_cure, width = 8, height = 5)
    fig_flags$cure <- TRUE
  }

  # ---------------------------------------------------------------- prose --
  packages <- c("rstpm2")
  if (second_engine) packages <- c(packages, "flexsurv")
  if (!is.null(rs_np)) packages <- c(packages, "relsurv")
  if (!is.null(cf_obj)) packages <- c(packages, "flexsurvcure")
  res <- list(exposure_label = exposure_label, outcome_label = outcome_label, model3 = model3,
              df = df, dftvc = dftvc, knots_by = knots_by, alpha = alpha, packages = packages,
              time_varying = time_varying, tvc_fitted = tvc_fitted, itest_p = itest_p,
              ratio_label = ratio_label, rs_label = rs_label,
              association_word = association_word, ci_opts = ci_opts, time_unit = time_unit,
              slices = hr_slices_ref, curve_shape = curve_shape, plateau_phrase = plateau_phrase,
              constant_estimate = local({
                r <- coef_tab[coef_tab$term == exp_terms[1], , drop = FALSE]
                if (!nrow(r)) NULL else list(hr = r$hr[1], ci_low = r$ci_low[1], ci_high = r$ci_high[1])
              }),
              has_projection = has_projection, rs_above_100 = above100_fig,
              tab_main = tab_main, tab_surv = tab_surv, tab_np = tab_np, tab_cure = tab_cure,
              fig_hrt = fig_hrt_n, fig_baseline_hazard = fig_bh_n,
              fig_survival = fig_surv_n, fig_cure = fig_cure_n,
              surv_slices = surv_slices, surv_times = surv_times,
              ph_test_done = !is.null(zph_diag), has_model = relative_model,
              bhazard_source = bhazard_source %||% "", bhazard_strata = bhazard_strata,
              rs_rationale = rs_rationale, bg_sensitivity = bg_sensitivity,
              rs_diff = if (!is.null(rs_np)) rs_np$diff else NULL,
              cf_table = cf_table, ttc = ttc, level_names = level_labels,
              cure_mixture = cure_mixture, cure_dist = cure_dist, cure_link = cure_link,
              cure_net = !is.null(cf_obj) && isTRUE(cf_obj$net),
              cure_extras = cure_extras, ttc_window = ttc_window, ttc_threshold = ttc_threshold,
              has_relative = rs_requested, has_cure = !is.null(cf_obj),
              uncured_note = if (!is.null(cure_curves) && cure_mixture) {
                tail_u <- cure_curves$surv_uncured[cure_curves$time == max(cure_curves$time)]
                if (all(is.finite(tail_u)) && max(tail_u) < 0.05)
                  sprintf("The survival of the uncured was almost 0%% beyond %s%s since entry.",
                          .rp_num(max(cure_curves$time)), if (nzchar(time_unit)) paste0(" ", time_unit) else "")
                else ""
              } else "")
  methods_txt <- rp_methods_rp(res)
  if (rs_requested) methods_txt <- paste(methods_txt, rp_methods_relative(res))
  if (!is.null(cf_obj)) methods_txt <- paste(methods_txt, rp_methods_cure(res))
  results_txt <- rp_results_hrt(res)
  if (rs_requested || TRUE) {
    rt <- rp_results_survival(res); if (nzchar(rt)) results_txt <- paste(results_txt, rt)
  }
  if (!is.null(cf_obj)) { ct <- rp_results_cure(res); if (nzchar(ct)) results_txt <- paste(results_txt, ct) }
  discussion_txt <- rp_discussion(res)
  legend_txt <- rp_legend(res)

  # ------------------------------------------------------------------ QC ---
  wording_chk <- rp_check_rs_wording(c(methods_txt, results_txt, legend_txt), rs_method)
  qc_ctx <- list(
    df = df, dftvc = dftvc, knots_by = knots_by, time_varying = time_varying, tvc_fitted = tvc_fitted,
    hrt_figure = isTRUE(fig_flags$hrt), hrt_refline_and_band = isTRUE(fig_flags$hrt),
    hrt_has_risk_table = FALSE,
    cure_run = !is.null(cf_obj), cure_has_bhazard = !is.null(cf_obj) && isTRUE(cf_obj$net),
    surv_figure = isTRUE(fig_flags$survival), surv_has_risk_table = identical(risk_table_opt, "on"),
    rs_run = rs_requested,
    rs_wording_ok = if (rs_requested) isTRUE(wording_chk$passed) else TRUE,
    rs_forbidden_term = wording_chk$forbidden_term, rs_estimator = rs_label$estimator, rs_noun = rs_label$noun,
    relative_model = relative_model,
    ehr_wording_ok = if (relative_model) identical(ratio_label$abbr, "EHR") else TRUE,
    ehr_direction = ehr_dir$passed,
    ehr_n_terms = if (!is.null(ehr_dir$table)) nrow(ehr_dir$table) else NA_integer_,
    ehr_n_violations = if (!is.null(ehr_dir$table)) sum(!ehr_dir$table$ehr_below_hr) else NA_integer_,
    bhazard_source_declared = !is.null(bhazard_source) && nzchar(bhazard_source %||% ""),
    bhazard_source = bhazard_source %||% "", bhazard_strata = bhazard_strata,
    rs_above_100 = above100_tab || above100_fig || above100_np,
    has_projection = has_projection,
    projection_labelled = grepl("projection", paste(c(methods_txt, results_txt, legend_txt), collapse = " "), fixed = TRUE) ||
      !has_projection)
  checks <- run_rp_qc(qc_ctx)
  blocked <- rp_qc_blocks_draft(checks, force = force_flag)
  n_trig <- sum(checks$triggered); n_block <- sum(checks$triggered & checks$blocking)
  msg("[8/8] QC: %d/%d rule(s) triggered ; %d blocking%s", n_trig, nrow(checks), n_block,
      if (n_block && force_flag) " (overridden by --force)" else if (n_block) " -- draft withheld" else "")
  extra <- c("| Check | Result | Detail |", "|---|---|---|",
             sprintf("| %s | %s | %s |", selfchecks$check,
                     ifelse(is.na(selfchecks$passed), "not applicable", ifelse(selfchecks$passed, "PASS", "FAIL")),
                     selfchecks$detail))
  if (length(df_notes)) extra <- c(extra, "", paste("-", df_notes))
  writeLines(enc2utf8(render_rp_qc_md(checks, force = force_flag, extra = extra)),
             file.path(outdir, "qc", paste0(prefix, "_rp_warnings.md")), useBytes = TRUE)
  utils::write.csv(checks[, c("id", "severity", "triggered", "blocking", "message")],
                   file.path(outdir, "qc", paste0(prefix, "_rp_warnings.csv")), row.names = FALSE)
  if (!is.null(zph_diag)) {
    utils::write.csv(zph_diag, file.path(outdir, "qc", paste0(prefix, "_rp_ph_diagnostics.csv")), row.names = FALSE)
  }
  if (!is.null(pw_consistency$table)) {
    utils::write.csv(pw_consistency$table, file.path(outdir, "qc", paste0(prefix, "_rp_piecewise_consistency.csv")), row.names = FALSE)
  }

  # ------------------------------------------------------------- drafts ----
  draft <- c(sprintf("# survival-nonph (--engine rp) draft -- %s", prefix), "",
             "Numbers below come from the fitted flexible parametric model. Edit wording freely, but re-run",
             "rather than retype if any estimate changes.", "")
  if (blocked) {
    draft <- c(draft, "## DRAFT WITHHELD", "",
               "One or more blocking rules in RP-01..RP-13 triggered (see qc/*_rp_warnings.md) and --force was not given.")
  } else {
    draft <- c(draft, "## Methods", "", methods_txt, "", "## Results", "", results_txt,
               "", "## Discussion", "", discussion_txt, "", "## Figure legends", "", legend_txt)
  }
  writeLines(enc2utf8(draft), file.path(outdir, "draft", paste0(prefix, "_rp_draft.md")), useBytes = TRUE)
  if (!blocked) {
    writeLines(enc2utf8(c("# Methods", "", methods_txt)), file.path(outdir, "draft", "methods.md"), useBytes = TRUE)
    writeLines(enc2utf8(c("# Results", "", results_txt)), file.path(outdir, "draft", "results.md"), useBytes = TRUE)
  }

  # ------------------------------------------------- effect table / spec ---
  et <- new_effect_table()
  model_spec_hash <- format(sum(utf8ToInt(paste(c(exposure, model3, "rp", df, dftvc), collapse = "|"))) %% 1e8)
  et <- rp_to_effect_table(et, coef_tab, analysis_id = if (relative_model) "rp_excess_hazard" else "rp_hazard",
                           effect_type = "HR", n_unweighted = n_cc, n_events = sum(dat[[event_var]]),
                           model_spec_hash = model_spec_hash,
                           notes = sprintf("Royston-Parmar %s scale, df=%d, dftvc=%d%s", rp_scale, df, dftvc,
                                           if (relative_model) "; excess hazard ratio (bhazard supplied)" else ""))
  for (i in seq_len(nrow(hr_slices))) {
    et <- add_effect_rows(et, term = hr_slices$term[i] %||% exposure,
                          level = sprintf("%st=%s%s",
                                          if (is.null(level_map)) "" else sprintf("%s vs %s, ", hr_slices$level[i], level_lo),
                                          .rp_num(hr_slices$time[i]),
                                          if (isTRUE(hr_slices$is_projection[i])) " (projection)" else ""),
                          analysis_id = "rp_hr_over_time", effect_type = "HR", estimate = hr_slices$hr[i],
                          ci_low = hr_slices$ci_low[i], ci_high = hr_slices$ci_high[i],
                          n_unweighted = n_cc, model_spec_hash = model_spec_hash,
                          notes = "time-dependent ratio read off the fitted spline")
  }
  if (!is.null(cf_table)) {
    for (i in seq_len(nrow(cf_table))) {
      et <- add_effect_rows(et, term = exposure, level = cf_table$level[i], analysis_id = "rp_cure_fraction",
                            effect_type = "other", estimate = cf_table$cf[i], ci_low = cf_table$ci_low[i],
                            ci_high = cf_table$ci_high[i], n_unweighted = n_cc, model_spec_hash = model_spec_hash,
                            notes = sprintf("%s cure model, %s link", if (cure_mixture) "mixture" else "non-mixture", cure_link))
    }
  }
  v <- validate_effect_table(et)
  if (!v$ok) msg("      WARNING: effect table failed validation: %s", paste(v$errors, collapse = "; "))
  utils::write.csv(et, file.path(outdir, paste0(prefix, "_rp_effect_table.csv")), row.names = FALSE)

  utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "provenance", "session_info.txt"))
  .sq <- function(s) sprintf("'%s'", gsub("'", "''", as.character(s), fixed = TRUE))
  .lst <- function(v) if (!length(v)) "[]" else sprintf("[%s]", paste(vapply(v, .sq, character(1)), collapse = ", "))
  spec_used <- c("# Replayable spec for --engine rp (survival-nonph second engine).",
    sprintf("data: %s", .sq(normalizePath(opt[["data"]], mustWork = FALSE))),
    sprintf("exposure: {var: %s, type: %s}", .sq(exposure), .sq(exposure_type)),
    sprintf("outcome: {time: %s, event: %s}", .sq(time_var), .sq(event_var)),
    "models:", sprintf("  model1: {covars: %s}", .lst(model1)),
    sprintf("  model2: {covars: %s}", .lst(model2)), sprintf("  model3: {covars: %s}", .lst(model3)),
    "nonph:", "  engine: 'rp'", sprintf("  df: %d", df), sprintf("  dftvc: %d", dftvc),
    sprintf("  tvc: %s", .lst(tvc_vars)), sprintf("  rp_scale: %s", .sq(rp_scale)),
    sprintf("  knots_by: %s", .sq(knots_by)), sprintf("  hr_axis: %s", .sq(hr_axis)),
    sprintf("  hr_times: %s", .lst(as.character(hr_times))),
    sprintf("  surv_times: %s", .lst(as.character(surv_times))),
    sprintf("  ph_test: %s", .sq(ph_test)), sprintf("  risk_table: %s", .sq(risk_table_opt)),
    sprintf("  second_engine: %s", if (second_engine) "true" else "false"),
    sprintf("  effect_word: %s", .sq(association_word)),
    sprintf("  ci_sep: %s", .sq(ci_opts$sep)), sprintf("  ci_brackets: %s", .sq(ci_opts$brackets)),
    if (length(cuts)) sprintf("  cuts: %s", .lst(as.character(cuts))),
    if (rs_requested) sprintf("  bhazard_source: %s", .sq(bhazard_source)),
    if (rs_requested) sprintf("  bhazard_strata: %s", .lst(bhazard_strata)),
    # the inputs a replay actually needs to rebuild the background hazard --
    # without them the spec round-trips the LABELS of a relative survival run
    # but not its life table, and the replay would silently become all-cause
    if (!is.null(bh_col_direct)) sprintf("  bhazard: %s", .sq(bh_col_direct)),
    if (!is.null(lifetable_path)) sprintf("  bhazard_lifetable: %s", .sq(normalizePath(lifetable_path, mustWork = FALSE))),
    if (!is.null(bh_match)) sprintf("  bhazard_match: %s",
                                    .sq(paste(sprintf("%s=%s", names(bh_match), unname(bh_match)), collapse = ";"))),
    if (!is.null(lifetable_path)) sprintf("  bhazard_rate_col: %s", .sq(rate_col)),
    if (!is.null(relsurv_rt)) sprintf("  relsurv_ratetable: %s", .sq(relsurv_rt)),
    if (!is.null(relsurv_rmap_raw)) sprintf("  relsurv_rmap: %s", .sq(relsurv_rmap_raw)),
    if (rs_requested) sprintf("  rs_method: %s", .sq(rs_method)),
    if (!is.null(rs_rationale)) sprintf("  rs_rationale: %s", .sq(rs_rationale)),
    sprintf("  bg_sensitivity: %s", if (bg_sensitivity) "true" else "false"),
    sprintf("  cure: %s", if (cure_on) "true" else "false"),
    if (cure_on) sprintf("  cure_model: %s", .sq(if (cure_mixture) "mixture" else "non-mixture")),
    if (cure_on) sprintf("  cure_dist: %s", .sq(cure_dist)),
    if (cure_on) sprintf("  cure_link: %s", .sq(cure_link)),
    if (cure_on) sprintf("  cure_extras: %s", if (cure_extras) "true" else "false"),
    if (!is.null(var_labels)) sprintf("  labels: {%s}", paste(sprintf("%s: %s", names(var_labels), .sq(var_labels)), collapse = ", ")),
    if (!is.null(level_labels)) sprintf("  level_labels: {%s}", paste(sprintf("%s: %s", names(level_labels), .sq(unlist(level_labels))), collapse = ", ")),
    if (nzchar(time_unit)) sprintf("  time_unit: %s", .sq(time_unit)),
    sprintf("output: {outdir: %s, prefix: %s, seed: %d}", .sq(outdir), .sq(prefix), as.integer(seed)),
    "", sprintf("# force_override_used: %s  (audit trail only)", force_flag))
  writeLines(spec_used, file.path(outdir, "provenance", paste0(prefix, "_rp_spec_used.yaml")))

  results_json <- list(engine = "rp", exposure = exposure, exposure_type = exposure_type,
                       time = time_var, event = event_var,
                       n_total = n_total, n_cc = n_cc, n_dropped = n_dropped,
                       df = df, dftvc = dftvc, scale = rp_scale, knots_by = knots_by,
                       time_varying = time_varying, relative_survival = rs_requested,
                       relative_model = relative_model, rs_method = if (rs_requested) rs_method else NULL,
                       rs_noun = if (rs_requested) rs_label$noun else NULL,
                       ratio_label = ratio_label$abbr, m2loglik = m2ll, aic = rp_aic(rpf),
                       cure = cure_on, qc_triggered = n_trig, qc_blocking_triggered = n_block,
                       draft_blocked = blocked, force_override = force_flag,
                       selfchecks = stats::setNames(as.list(selfchecks$passed), selfchecks$check))
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    writeLines(jsonlite::toJSON(results_json, auto_unbox = TRUE, digits = 6, pretty = TRUE, null = "null", na = "null"),
               file.path(outdir, paste0(prefix, "_rp_results.json")))
  }

  msg("")
  msg("Done (--engine rp). Wrote files to %s", normalizePath(outdir))
  msg("Read draft/%s_rp_draft.md first, and qc/%s_rp_warnings.md for the guardrail findings.", prefix, prefix)
  ms_content_finish()
  invisible(TRUE)
}

.rp_lgl <- function(x) if (is.null(x) || length(x) != 1) NA else as.logical(x)

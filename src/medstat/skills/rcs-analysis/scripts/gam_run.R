# gam_run.R -- driver for `run_rcs.R --engine gam` (penalised thin-plate spline).
# ASCII only (see rcs_core.R). Sourced lazily by run_rcs.R AFTER gam_preflight() has
# passed; everything it needs from the default engine (fit_rcs, classify_shape,
# point_contrasts, plot_rcs_curve, the QC engine, the shared effect table) is reused,
# not copied. Writes the same file names as the default engine so downstream readers
# need no special case; `engine = "gam"` is recorded in _results.json.

run_gam_engine <- function(opt) {
  csv_list <- function(v, num = FALSE) {
    if (is.null(v)) return(NULL)
    p <- trimws(strsplit(v, ",", fixed = TRUE)[[1]]); p <- p[nzchar(p)]
    if (num) as.numeric(p) else p
  }
  num_opt <- function(k, default) if (is.null(opt[[k]])) default else as.numeric(opt[[k]])
  msg <- function(...) cat(sprintf(...), "\n", sep = "")

  outdir <- opt[["outdir"]] %||% "rcs_output"
  prefix <- opt[["prefix"]] %||% "rcs"
  force  <- !is.null(opt[["force"]])
  stale_files <- if (dir.exists(outdir)) grep(sprintf("^%s_", prefix), list.files(outdir), value = TRUE) else character(0)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  ms_run_start(outdir, prefix, module = "rcs-analysis")
  alpha <- num_opt("alpha", 0.05)
  seed  <- num_opt("seed", 20250813)
  set.seed(seed)

  dat <- if (grepl("\\.rds$", opt[["data"]], ignore.case = TRUE)) readRDS(opt[["data"]]) else
    utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = TRUE)
  if (!nrow(dat)) .gam_stop("MS_INVALID_PARAMETER", "the input file has no rows.")
  covars <- csv_list(opt[["covars"]]) %||% character(0)
  trunc  <- csv_list(opt[["trunc"]], num = TRUE) %||% c(0.01, 0.99)
  k      <- as.integer(num_opt("gam-k", 10))
  offset <- opt[["offset"]]

  # ---- display labels: same contract as the default engine -------------------
  labels_missing <- character(0)
  exposure_label <- opt[["exposure-label"]]
  if (is.null(exposure_label)) {
    labels_missing <- c(labels_missing, "exposure"); exposure_label <- opt[["exposure"]]
    msg("      WARNING: no --exposure-label given; Methods/Results/legend will read '%s' (the raw", opt[["exposure"]])
    msg("               column name) instead of a human-readable name. Pass --exposure-label before submission.")
  }
  outcome_label <- opt[["outcome-label"]]
  if (is.null(outcome_label)) {
    labels_missing <- c(labels_missing, "outcome"); outcome_label <- opt[["outcome"]]
    msg("      WARNING: no --outcome-label given; Methods/Results/legend will read '%s' (the raw", opt[["outcome"]])
    msg("               column name) instead of a human-readable name. Pass --outcome-label before submission.")
  }
  covar_labels <- csv_list(opt[["covar-labels"]])
  if (!is.null(covar_labels)) {
    if (length(covar_labels) != length(covars)) {
      .gam_stop("MS_INVALID_PARAMETER",
                sprintf("--covar-labels has %d entries but --covars has %d; they must match 1:1.",
                        length(covar_labels), length(covars)))
    }
  } else {
    covar_labels <- covars
    if (length(covars)) {
      labels_missing <- c(labels_missing, "covars")
      msg("      WARNING: no --covar-labels given; Methods/legend will list raw column names (%s).",
          paste(covars, collapse = ", "))
    }
  }
  labels <- list(exposure = exposure_label, outcome = outcome_label, covars = covar_labels)

  # ---- 1. fits -----------------------------------------------------------------
  msg("[1/8] fitting %s model: %s ~ s(%s, bs = tp, k = %d)%s  [REML]", opt[["model"]], opt[["outcome"]],
      opt[["exposure"]], k, if (length(covars)) paste0(" + ", paste(covars, collapse = " + ")) else "")
  g <- fit_gam(dat, opt[["exposure"]], opt[["outcome"]], opt[["model"]], time = opt[["time"]],
               covars = covars, k = k, offset = offset)
  ms_flow_input(nrow(dat), analysis_id = "gam_*")
  ms_flow_exclude(g$n_dropped, "Incomplete model variables", analysis_id = "gam_*")
  ms_flow_analysed(g$n, analysis_id = "gam_*", n_events = g$n_events)
  msg("      n = %d (%d dropped for missingness); events = %s; EDF of the smooth = %.2f",
      g$n, g$n_dropped, ifelse(is.na(g$n_events), "-", g$n_events), g$edf)
  msg("      P-overall = %s ; P-non-linearity = %s (%s)", .pbare(g$p_overall$p), .pbare(g$p_nonlinear$p),
      g$p_nonlinear$test)

  nk_cmp <- as.integer(num_opt("knots", 4))
  rcs_obj <- gam_fit_rcs_comparator(dat, g, nk = nk_cmp, knot_values = csv_list(opt[["knot-values"]], num = TRUE))
  if (is.null(rcs_obj)) msg("      note: the restricted-cubic-spline comparator could not be fitted; the cross-engine check is skipped.")

  ref <- if (!is.null(opt[["ref"]])) {
    rv <- suppressWarnings(as.numeric(opt[["ref"]]))
    if (!is.finite(rv)) .gam_stop("MS_INVALID_PARAMETER", sprintf("--ref must be a number, got %s.", shQuote(opt[["ref"]])))
    rv
  } else stats::median(g$x, na.rm = TRUE)
  p_nl <- g$p_nonlinear$p

  # ---- 2. curve and shape ------------------------------------------------------
  msg("[2/8] building the exposure-response curve (referent = %.4g)", ref)
  curve <- gam_curve(g, ref = ref, trunc = trunc)
  shape <- classify_shape(curve, p_nl, alpha = alpha, ratio = isTRUE(attr(curve, "ratio")))
  msg("      shape: %s", shape$shape)

  msg("[3/8] diagnostics")
  diag <- gam_diagnostics(g, rcs_obj)
  if (!diag$epp_ok) {
    msg("      WARNING: %.1f events per effective parameter (<15). Consider a smaller --gam-k; note it in Limitations.",
        diag$events_per_parameter)
  }
  if (isTRUE(is.finite(diag$ph_global_p)) && diag$ph_global_p < 0.05) {
    msg("      WARNING: proportional hazards questionable (global Schoenfeld P = %s).", .pbare(diag$ph_global_p))
  }
  if (isTRUE(is.finite(diag$dispersion)) && diag$dispersion > 1.5) {
    msg("      WARNING: Poisson dispersion = %.2f (>1.5). Model-based standard errors are too small;", diag$dispersion)
    msg("               every P value below is anti-conservative.")
  }

  msg("[4/8] point contrasts")
  points <- gam_point_contrasts(g, ref = ref, at = csv_list(opt[["contrast-at"]], num = TRUE),
                                exposure_label = labels$exposure)

  thr_mode <- opt[["threshold"]] %||% "auto"
  tp <- NULL
  if (thr_mode %in% c("no", "FALSE")) {
    msg("[5/8] turning-point interval skipped (--threshold %s)", thr_mode)
  } else if (is.finite(p_nl) && p_nl < alpha) {
    msg("[5/8] turning point of the fitted curve")
    tp <- gam_turning_point(g, curve, shape, nsim = 1000L, seed = seed)
    if (!is.null(tp)) {
      msg("      %s at %.4g (95%% interval %.4g to %.4g; %.0f%% of draws at the plotted-range edge)",
          tp$kind, tp$location, tp$ci[1], tp$ci[2], 100 * tp$share_at_boundary)
    } else msg("      no interior extremum (shape: %s)", shape$shape)
  } else {
    msg("[5/8] turning point skipped (P-non-linearity = %s)", .pbare(p_nl))
  }

  sens <- NULL
  if (is.null(opt[["no-sensitivity"]])) {
    msg("[6/8] basis-dimension sensitivity")
    ks <- csv_list(opt[["sensitivity"]], num = TRUE) %||% c(5, 10, 20)
    ks <- sort(unique(c(as.integer(ks), g$k)))
    sens <- tryCatch(gam_basis_sensitivity(g, curve, ks = ks, ref = ref, trunc = trunc, seed = seed),
                     error = function(e) { msg("      sensitivity failed: %s", conditionMessage(e)); NULL })
    if (!is.null(sens) && isTRUE(sens$k_flag)) {
      msg("      WARNING: k-index < 1 with a small P while EDF is near k-1: the basis dimension may be too low.")
    }
  }

  msg("[7/8] cross-engine check against the restricted cubic spline fit")
  cross <- gam_cross_engine(g, rcs_obj, ref)
  if (isTRUE(cross$available)) {
    msg("      curves agree at %d of %d evaluation points (rule: >= %d)", cross$n_agree, cross$n_points, cross$min_agree)
  }

  # ---- canonical effect table ------------------------------------------------
  model_hash <- rcs_model_spec_hash(list(
    exposure = g$exposure, outcome = g$outcome, model = g$model, time = g$time, covars = g$covars,
    knots = g$k, weights_col = NULL, robust = FALSE, quasi = FALSE, survey = FALSE, svy_strata = NULL,
    svy_psu = NULL, has_offset = !is.null(g$offset), complete_case_index = g$complete_case_index))
  effect_kind <- .effect_abbr(g$model)
  event_count <- if (length(g$n_events) && is.finite(g$n_events)) as.integer(g$n_events) else NA_integer_
  nl <- g$p_nonlinear; po <- g$p_overall
  effect_table <- new_effect_table()
  effect_table <- add_effect_rows(
    effect_table,
    term = rep(g$exposure, nrow(points)), level = as.character(points$label),
    analysis_id = "gam_point_contrast", effect_type = effect_kind,
    estimate = as.numeric(points$estimate), ci_low = as.numeric(points$lower), ci_high = as.numeric(points$upper),
    ci_level = 0.95, p_value = as.numeric(points$p_value), n_unweighted = as.integer(g$n),
    n_events = event_count, weighted = FALSE, test_name = "mgcv::gam (REML) Wald z",
    model_spec_hash = model_hash,
    notes = paste0(as.character(points$comparison), "; Bayesian covariance with smoothing-parameter correction where available."),
    validate = FALSE)
  effect_table <- add_effect_rows(
    effect_table, term = g$exposure, level = "overall", analysis_id = "gam_overall", effect_type = "other",
    estimate = as.numeric(po$stat), p_value = as.numeric(po$p), n_unweighted = as.integer(g$n), n_events = event_count,
    weighted = FALSE, test_name = sprintf("approximate Wald-type %s test of the smooth term",
                                          if (identical(po$stat_name, "F")) "F" else "chi-square"),
    model_spec_hash = model_hash,
    notes = sprintf("Test that the smooth is zero; reference df=%.3f (EDF=%.3f).", po$ref_df, po$edf), validate = FALSE)
  effect_table <- add_effect_rows(
    effect_table, term = g$exposure, level = "nonlinearity", analysis_id = "gam_nonlinearity", effect_type = "other",
    estimate = as.numeric(nl$stat), p_value = as.numeric(nl$p), n_unweighted = as.integer(g$n), n_events = event_count,
    weighted = FALSE, test_name = paste("nested-model", nl$test, "(smooth vs linear term)"),
    model_spec_hash = model_hash,
    notes = sprintf("Reference df=%.3f (EDF difference %.3f%s).", nl$df_used, nl$df,
                    if (isTRUE(nl$floored)) ", floored at 1" else ""), validate = FALSE)
  effect_table <- add_effect_rows(
    effect_table, term = g$exposure, level = "edf", analysis_id = "gam_edf", effect_type = "other",
    estimate = as.numeric(g$edf), n_unweighted = as.integer(g$n), n_events = event_count, weighted = FALSE,
    test_name = "effective degrees of freedom of the smooth", model_spec_hash = model_hash,
    notes = sprintf("Basis dimension k=%d; REML.", g$k), validate = FALSE)
  if (!is.null(tp)) {
    effect_table <- add_effect_rows(
      effect_table, term = g$exposure, level = "turning_point", analysis_id = "gam_turning_point", effect_type = "other",
      estimate = as.numeric(tp$location), ci_low = tp$ci[1], ci_high = tp$ci[2], ci_level = 0.95,
      n_unweighted = as.integer(g$n), n_events = event_count, weighted = FALSE,
      test_name = "posterior-draw interval for the curve extremum", model_spec_hash = model_hash,
      notes = sprintf("Fitted-curve %s; %d draws; %.1f%% at the plotted-range edge.", tp$kind, tp$nsim, 100 * tp$share_at_boundary),
      validate = FALSE)
  }
  assert_effect_table(effect_table, label = "rcs gam canonical effect table")
  utils::write.csv(effect_table, file.path(outdir, paste0(prefix, "_effect_table.csv")), row.names = FALSE)

  # ---- figures ---------------------------------------------------------------
  msg("[8/8] figures, tables, QC and draft")
  xlab <- opt[["x-label"]] %||% labels$exposure
  W <- num_opt("width", 6.0); H <- num_opt("height", 4.6)
  layout <- opt[["layout"]] %||% "overlay"
  annotate_p <- { v <- opt[["annotate-p"]]; if (is.null(v)) TRUE else !(tolower(v) %in% c("false", "0", "no")) }
  show_hist <- { v <- opt[["show-hist"]]; if (is.null(v)) TRUE else !(tolower(v) %in% c("false", "0", "no")) }
  gg <- plot_rcs_curve(curve, raw_x = g$x, obj = NULL, threshold = if (!is.null(tp)) list(cut = tp$location) else NULL,
                       shape = shape, x_label = xlab, layout = layout, knot_style = "none",
                       p_overall = po$p, p_nonlinear = p_nl, annotate_p = annotate_p, show_hist = show_hist)
  fig <- file.path(outdir, paste0(prefix, "_curve"))
  ggplot2::ggsave(paste0(fig, ".pdf"), gg, width = W, height = H, device = grDevices::cairo_pdf)
  ggplot2::ggsave(paste0(fig, ".png"), gg, width = W, height = H, dpi = 300)
for (.ms_ext in c("png", "pdf")) ms_figure_record(paste0(prefix, "_curve.", .ms_ext),
  if (show_hist) "curve_with_histogram" else "gam_curve_ci",
  if (show_hist) NA_integer_ else g$n,
  if (show_hist) "Histogram bins are not minimum-count suppressed; withhold composite figure" else
    paste0(prefix, "_effect_table.csv:n_unweighted; fitted aggregate curve with confidence band"))

  curve_out <- curve; attr(curve_out, "L") <- NULL
  if (!is.null(sens) && !is.null(sens$curves)) {
    cvs <- sens$curves; cvs$nk <- cvs$k
    gs <- plot_knot_sensitivity(cvs, ratio = isTRUE(attr(curve, "ratio")), x_label = xlab,
                                y_label = sprintf("%s (95%% CI)", attr(curve, "effect_label")),
                                legend_title = "Basis dimension k")
    ggplot2::ggsave(file.path(outdir, paste0(prefix, "_basis_sensitivity.png")), gs, width = W, height = H, dpi = 300)
    utils::write.csv(sens$table, file.path(outdir, paste0(prefix, "_basis_sensitivity.csv")), row.names = FALSE)
  }
  utils::write.csv(curve_out, file.path(outdir, paste0(prefix, "_curve_data.csv")), row.names = FALSE)
  utils::write.csv(points, file.path(outdir, paste0(prefix, "_point_contrasts.csv")), row.names = FALSE)
  if (!is.null(cross$table)) utils::write.csv(cross$table, file.path(outdir, paste0(prefix, "_cross_engine.csv")), row.names = FALSE)
  if (!is.null(tp)) utils::write.csv(gam_turning_table(g, tp, labels), file.path(outdir, paste0(prefix, "_turning_point.csv")), row.names = FALSE)
  utils::write.csv(gam_smooth_table(g), file.path(outdir, paste0(prefix, "_smooth_table.csv")), row.names = FALSE)

  # ---- prose, then QC (RC-19 scans the finished sentences) --------------------
  methods_txt <- gam_methods(g, curve, tp, diag, sens, cross, ref_basis = opt[["ref-basis"]] %||% "the median",
                             labels = labels, alpha = alpha)
  results_txt <- gam_results(g, curve, shape, tp, points, sens, cross, alpha = alpha, labels = labels)
  legend_txt  <- gam_legend(g, curve, tp, layout = layout, labels = labels, show_hist = show_hist)

  # No thr/thr_mode in this ctx on purpose: `ctx$thr` partial-matches `ctx$thr_mode`, and the
  # threshold rules are not part of the gam rule set.
  qc_ctx <- list(
    exposure = g$exposure, outcome = g$outcome, model = g$model, prefix = prefix, x = g$x,
    ref = ref, trunc_range = unname(attr(curve, "trunc_range")),
    outcome_values = unique(g$data[[g$outcome]][!is.na(g$data[[g$outcome]])]),
    diag = diag, alpha = alpha, p_nl = p_nl, p_overall = po$p, shape = shape,
    survey = FALSE, labels_missing = labels_missing, stale_files = stale_files, covars = covars,
    absolute_produced = FALSE, draft_text = c(methods_txt, results_txt, legend_txt), cross = cross)
  checks <- run_gam_qc(qc_ctx)
  blocked <- rcs_qc_blocks_draft(checks, force = force)
  n_trig <- sum(checks$triggered); n_block <- sum(checks$triggered & checks$blocking)
  msg("      %d/%d rule(s) triggered ; %d blocking%s", n_trig, nrow(checks), n_block,
      if (n_block && force) " (overridden by --force)" else if (n_block) " -- Methods/Results withheld" else "")
  writeLines(enc2utf8(render_rcs_qc_md(checks, force = force,
                                       title = "QC guardrail report, penalised-spline engine (RC-03..05, RC-14, RC-15, RC-17..19, RC-21)")),
             file.path(outdir, paste0(prefix, "_qc.md")), useBytes = TRUE)
  utils::write.csv(checks, file.path(outdir, paste0(prefix, "_qc.csv")), row.names = FALSE)

  cross_json <- list(available = cross$available, n_agree = cross$n_agree, n_points = cross$n_points,
                     min_agree = cross$min_agree, rcs_knots = cross$n_knots, reason = cross$reason,
                     points = cross$table)
  results_json <- list(
    engine = "gam", exposure = g$exposure, outcome = g$outcome, model = g$model,
    exposure_label = labels$exposure, outcome_label = labels$outcome, covar_labels = labels$covars,
    n = g$n, n_events = g$n_events, n_dropped = g$n_dropped, gam_k = g$k, edf = g$edf, edf_total = g$edf_total,
    smoothing = "REML", basis = "tp", survey_weighted = FALSE, reference_value = ref,
    p_overall = po$p, p_overall_statistic = po$stat, p_overall_ref_df = po$ref_df,
    p_nonlinear_reported = p_nl, p_nonlinear_test = nl$test, p_nonlinear_statistic = nl$stat,
    p_nonlinear_df = nl$df, p_nonlinear_df_used = nl$df_used, p_nonlinear_df_floored = isTRUE(nl$floored),
    aic = g$aic, reml_score = g$reml_score, vcov_smoothing_uncertainty = isTRUE(g$vcov_unconditional),
    shape = shape$shape, shape_evidence = shape$evidence, nadir = shape$nadir, peak = shape$peak,
    plot_range = unname(attr(curve, "trunc_range")), diagnostics = diag,
    turning_point = if (is.null(tp)) NULL else list(kind = tp$kind, location = tp$location, ci = tp$ci,
                                                    nsim = tp$nsim, share_at_boundary = tp$share_at_boundary),
    point_contrasts = points,
    basis_sensitivity = if (!is.null(sens)) list(verdict = sens$verdict, k_flag = sens$k_flag, table = sens$table) else NULL,
    cross_engine = cross_json,
    qc = list(n_rules = nrow(checks), n_triggered = n_trig, n_blocking = n_block, blocked = blocked,
              force_override_used = force, triggered_ids = as.character(checks$id[checks$triggered])))
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    writeLines(jsonlite::toJSON(results_json, auto_unbox = TRUE, digits = 6, pretty = TRUE, null = "null", na = "null"),
               file.path(outdir, paste0(prefix, "_results.json")))
  } else {
    utils::capture.output(str(results_json), file = file.path(outdir, paste0(prefix, "_results.txt")))
  }

  draft <- c("# RCS analysis - draft text (penalised thin-plate spline engine)", "",
             "Numbers below are generated from the fitted model. Edit the wording freely, but",
             "re-run rather than retype if any estimate changes.", "")
  if (blocked) {
    draft <- c(draft, "## METHODS/RESULTS WITHHELD", "",
               sprintf("%d blocking QC rule(s) triggered (see %s_qc.md) and --force was not given.", n_block, prefix),
               "The Methods, Results and figure-legend prose are NOT included below.",
               "Address the finding(s), or re-run with --force to produce them anyway.", "")
  } else {
    draft <- c(draft, "## Methods", "", methods_txt, "", "## Results", "", results_txt, "", "## Figure legend", "", legend_txt)
  }
  draft <- c(draft, "", "## Point contrasts", "", md_table(format_points_table(points, isTRUE(attr(points, "ratio")))),
             "", "## Smooth term", "", md_table(gam_smooth_table(g)))
  if (!is.null(tp)) draft <- c(draft, "", "## Turning point", "", md_table(gam_turning_table(g, tp, labels)))
  if (!is.null(sens) && !is.null(sens$table)) {
    draft <- c(draft, "", "## Basis-dimension sensitivity", "", md_table(gam_sensitivity_display(sens$table)))
  }
  cd <- gam_cross_display(cross)
  if (!is.null(cd)) draft <- c(draft, "", "## Cross-engine check (penalised spline vs restricted cubic spline)", "", md_table(cd))
  writeLines(enc2utf8(draft), file.path(outdir, paste0(prefix, "_draft.md")), useBytes = TRUE)

  utils::capture.output(print(summary(g$fit)), file = file.path(outdir, paste0(prefix, "_model_summary.txt")))
  utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "session_info.txt"))

  msg("")
  msg("Done. Wrote %d files to %s", length(list.files(outdir)), normalizePath(outdir))
  msg("Read %s_draft.md first: it contains the Methods/Results/legend text with the numbers filled in.", prefix)
  msg("Then read %s_qc.md: %d of %d guardrail rule(s) triggered on this run.", prefix, n_trig, nrow(checks))
  invisible(results_json)
}

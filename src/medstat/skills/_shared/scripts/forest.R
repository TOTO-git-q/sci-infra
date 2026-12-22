# forest.R -- shared forest-plot renderer for the medstat skill suite.
# ASCII only (see rcs-analysis/scripts/rcs_core.R for why: R on Windows with a
# GBK locale mangles UTF-8 source files).
#
# Consumed by: assoc-workflow (subgroup forest), interaction-analysis
# (stratified forest), propensity-score (multi-method forest), causal-mediation
# (multi-mediator forest), meta-engine. This file is a *library*, not a skill:
# it has no SKILL.md and is source()'d with a relative path from each skill's
# own driver script (see rcs-analysis/scripts/run_rcs.R for the sourcing
# pattern this follows).
#
# ---------------------------------------------------------------------------
# INPUT CONTRACT
# ---------------------------------------------------------------------------
# forest_plot() reads a single tidy data.frame, "effect_table", one row per
# plotted quantity. Column names are fixed by research/phase2/P0-assoc-workflow.md
# section 7 (the shared effect_table.R schema all modules are expected to
# produce) -- do not rename these on the caller side, and this file does not
# rename them either, so that a caller can pipe effect_table.R's output
# straight into forest_plot() with zero glue code:
#
#   term            character   row label as computed by the exposure model
#                                (e.g. "age_lt60", "Q4_vs_Q1")
#   estimate        numeric     point estimate (HR/OR/RR/beta), NATURAL scale,
#                                NA for header and reference rows
#   ci_low          numeric     lower 95% CI bound, natural scale
#   ci_high         numeric     upper 95% CI bound, natural scale
#   p_value         numeric     optional, not drawn, kept for round-tripping
#   p_adjusted      numeric     optional, not drawn, kept for round-tripping
#   n_unweighted    integer     unweighted row N (NHANES convention: N is
#                                always reported unweighted, see
#                                05-reporting-norms.md)
#   n_events        integer     optional, event count for survival/binary
#                                outcomes; omit entirely for continuous ones
#   design_df       numeric     optional, pass-through, not used here
#   model_spec_hash character   optional, pass-through, not used here
#
# On top of that base schema, the subgroup layout (P0-assoc-workflow.md
# section 3.3) needs a small amount of presentation metadata that
# effect_table.R's generic schema has no reason to carry. These columns are
# recognised ONLY by this file and are optional -- forest_plot() infers them
# when absent, see .infer_row_type() below:
#
#   group           character   the subgroup VARIABLE's display name, e.g.
#                                "Age, y"; NA on the Overall row
#   p_interaction   numeric     P for interaction; present ONLY on the one
#                                header row per subgroup variable (the spec's
#                                "only fill it once per category" rule), NA
#                                everywhere else
#   row_type        character   "overall" | "header" | "reference" | "level";
#                                supply this to bypass inference entirely
#   label           character   exact left-column text; supply this to
#                                bypass the default indent-by-term rule
#
# preset = "multi-model" / "multi-method" additionally require:
#   panel           character   which series a row belongs to (e.g.
#                                "Model 1"/"Model 2"/"Model 3", or
#                                "PSM"/"IPTW"/"Overlap weighting"). Panel
#                                order is the order panel first appears in
#                                the table (or factor level order) -- rows
#                                are never resorted by significance, per the
#                                spec's "subgroup order must be pre-declared"
#                                rule (section 3.3, point 3).
#
# Row order is never changed by this file. If the caller wants a specific
# subgroup or panel order, it must already be that order in effect_table.
#
# effect_table.R (this suite's shared tidy-table builder)'s columns already
# match the names above -- pipe its output straight into forest_plot(), no
# rename step needed (see docs/CONVENTIONS.md). as_forest_input() still
# exists but is now a deprecated no-op passthrough kept only so old call
# sites do not break; new code should skip it. add_effect_rows()
# (validate=TRUE, the default) only WARNS, not errors, when estimate is NA
# without an explanation -- the actual rejection happens later, at
# validate_effect_table()/assert_effect_table(), and estimate MAY be NA if
# `notes` explains why (a reference-group row). A header row (no point
# estimate, only p_interaction, and typically no term of its own to explain
# an NA) still cannot come from add_effect_rows() in one call together with
# real data rows, though -- build header rows as a plain data.frame and
# dplyr::bind_rows() them onto the effect_table before calling
# forest_plot(). Full worked example in docs/forest.md section 7 (confirmed
# working end-to-end).
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({
  if (!requireNamespace("forestploter", quietly = TRUE)) {
    stop(paste0("MS_MISSING_PACKAGE: the 'forestploter' package is required by forest.R ",
                "(validated against forestploter 1.1.4). Install it with ",
                "install.packages('forestploter', repos='https://cloud.r-project.org')."),
         call. = FALSE)
  }
  if (!requireNamespace("gtable", quietly = TRUE)) {
    stop(paste0("MS_MISSING_PACKAGE: the 'gtable' package is required by forest.R (it ships as a ",
                "dependency of ggplot2/forestploter, so this should not normally happen). Install ",
                "with install.packages('gtable', repos='https://cloud.r-project.org')."),
         call. = FALSE)
  }
  library(forestploter)
  library(grid)
})

# No exists()-guard here (unlike an earlier version of this file): R >=4.4
# ships its own base::`%||%` with narrower semantics (NULL-coalescing only,
# not "NULL or zero-length or a bare NA"), and a guarded definition silently
# skips defining this file's own version when base's already exists --
# making build_forest_footnote() and friends behave differently depending on
# what else has been source()'d/loaded first in the same session (e.g.
# custom_method_text=NA rendering as the literal text "NA" instead of "").
# This suite deliberately overrides base's version, unconditionally, exactly
# like every other _shared script (effect_table.R/render_md.R/
# render_docx.R/report_engine.R/var_typing.R/spec.R/survey_design.R) already
# does -- see docs/CONVENTIONS.md sec 5.
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# Colour palette. Subgroup forests are monochrome black-square-on-white, which
# is the near-universal NHANES house style (2020-2025 corpus); multi-series
# forests (multi-model / multi-method) need one colour per series and reuse
# the same teal/red/gold family rcs_plot.R already established for this
# package family, so a reader sees one visual identity across the suite.
MS_FOREST_PALETTE <- c("#00798c", "#d1495b", "#edae49", "#66a182", "#2e4057", "#8d5524")
MS_FOREST_PCH     <- c(15, 16, 17, 18, 3, 4)

# ---------------------------------------------------------------- helpers ----

.p_cell <- function(p) {
  ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

# grid::textGrob() never wraps text on its own, so a footnote sized to fit its
# own natural width has no relationship to the table's width -- long spec-
# mandated footnotes (adjustment list, survey declaration, interaction-test
# method, multiplicity note) reliably ran off the right edge of the figure
# until this wrapped them first. char_width_factor is an average-glyph-width
# heuristic (fraction of the font's point size) for a normal-weight sans
# font; it does not need to be exact, only conservative enough that wrapped
# lines do not overflow the column they are given.
.wrap_text <- function(text, width_in, fontsize, char_width_factor = 0.55) {
  if (is.null(text) || !nzchar(text)) return(text)
  avail_in <- max(width_in - 4 / 25.4, 1)
  chars <- max(20, floor(avail_in * 72 / (fontsize * char_width_factor)))
  paras <- strsplit(text, "\n", fixed = TRUE)[[1]]
  wrapped <- vapply(paras, function(pp) paste(strwrap(pp, width = chars), collapse = "\n"), character(1))
  paste(wrapped, collapse = "\n")
}

# Point size proportional to precision (inverse variance), per the P0 spec's
# validated formula: size ~ 1 / SE^2, SE = CI half-width / 1.96 collapsed to
# full-width / 3.92. On the ratio (log) scale the width is taken in log space
# so a symmetric-on-log-scale HR/OR CI gives a symmetric size penalty.
# Rescaled onto [min_size, max_size] because forestploter's `sizes` is a box
# height in a "reasonable point size" unit, not a raw statistical weight --
# feeding it 1/var directly produces boxes that are either invisible or the
# size of the whole row depending on the model's variance scale.
.ci_size <- function(lo, hi, ratio, min_size = 0.2, max_size = 0.6) {
  se <- if (ratio) (log(hi) - log(lo)) / 3.92 else (hi - lo) / 3.92
  se[!is.finite(se) | se <= 0] <- NA
  w <- 1 / se^2
  if (!any(is.finite(w))) return(rep(0.4, length(lo)))
  rng <- range(w, finite = TRUE)
  if (diff(rng) <= 0 || !is.finite(diff(rng))) {
    out <- rep((min_size + max_size) / 2, length(w))
  } else {
    out <- min_size + (max_size - min_size) * (w - rng[1]) / diff(rng)
  }
  out[!is.finite(out)] <- NA
  out
}

# Auto x-axis range from the union of all CIs actually being drawn (never
# from the whole effect_table, since header/reference rows carry NA and must
# not distort the range). This is a plain min/max-with-padding default; if a
# single wide subgroup CI would compress every other row into an unreadable
# sliver, the spec (section 3.3) requires a deliberate, disclosed truncation
# -- that is a judgement call for the calling skill's QC layer, not something
# this renderer should silently decide. Pass `xlim=` (and `arrow_lab=`) to
# forest_plot() to truncate on purpose; a message() below flags when the
# auto-range looks like a candidate for that.
# FIX (2026-08-14, gate-flagged on real propensity-score HR forests): the
# auto-computed range used to be taken from the CIs alone, so a table where
# every single CI sits on one side of the null (e.g. every HR > 1, common on
# a well-separated propensity-score-matched comparison) produced an x-axis
# that never reaches 1 -- the dashed reference line at ref_line=1 then either
# gets clipped off the left edge of the plot entirely or sits pinned at the
# very edge with no padding, making the null value impossible to read off
# the axis even though ref_line was drawn. Folding the null value (1 for
# ratio scales, 0 for difference scales -- always derived from `ratio`
# itself, never from a caller's possibly-customised `ref_line`, matching the
# wording of the fix as commissioned) into the range BEFORE padding guarantees
# the null is always inside the visible axis, with its own share of the
# padding on whichever side it was missing from.
# .auto_ticks(): a short, non-overlapping tick set for the effect axis when
# the caller gave no ticks_at. forestploter's own default on a log axis
# printed every data-derived break (1, 1.1, 1.84, 2, 2.5, 2.7, 2.83 ...)
# on top of each other -- 2026-08-22 figure audit. Ratio scales pick from
# the conventional 1-2-5 ladder inside xlim; additive scales use pretty().
.auto_ticks <- function(xlim, ratio, n = 6) {
  if (is.null(xlim) || any(!is.finite(xlim))) return(NULL)
  if (isTRUE(ratio)) {
    ladder <- c(0.01, 0.02, 0.05, 0.1, 0.2, 0.25, 0.5, 1, 2, 3, 4, 5, 10, 20, 50, 100)
    t <- ladder[ladder >= xlim[1] & ladder <= xlim[2]]
    if (length(t) > n) t <- ladder[ladder >= xlim[1] & ladder <= xlim[2] & !ladder %in% c(0.02, 0.25, 3, 4, 20)]
    if (length(t) < 2) {
      t <- signif(exp(seq(log(xlim[1]), log(xlim[2]), length.out = 4)), 2)
      t <- t[t >= xlim[1] & t <= xlim[2]]   # signif() can round just past xlim
      if (length(t) < 2) t <- xlim
    }
    return(unique(t))
  }
  t <- pretty(xlim, n = n)
  t[t >= xlim[1] & t <= xlim[2]]
}

# .ratio_drawable(): a row whose estimate or CI bound is non-finite or <= 0
# (e.g. a sparse subgroup whose OR lower bound underflows to 0) cannot be
# placed on a log axis, and forestploter aborts the whole figure on it. Such
# rows keep their numeric text column; only the drawn CI is left out, and the
# omission is reported. Called after the text columns are built.
.ratio_drawable <- function(est, lower, upper, labels = NULL) {
  bad <- !is.na(est) & (!is.finite(est) | est <= 0 |
                        !is.finite(lower) | lower <= 0 | !is.finite(upper) | upper <= 0)
  if (any(bad)) {
    message(sprintf(paste0("MS_NOTE: %d row(s) have a non-positive or non-finite estimate/CI bound ",
                           "and cannot be drawn on the log axis; their CI is not plotted but the ",
                           "numbers stay in the table column (%s)."),
                    sum(bad), paste(if (is.null(labels)) which(bad) else trimws(labels[bad]), collapse = ", ")))
    est[bad] <- NA_real_; lower[bad] <- NA_real_; upper[bad] <- NA_real_
  }
  list(est = est, lower = lower, upper = upper)
}

.auto_xlim <- function(lower, upper, ratio, pad = 0.08) {
  lv <- unlist(lower, use.names = FALSE); uv <- unlist(upper, use.names = FALSE)
  lv <- lv[is.finite(lv)]; uv <- uv[is.finite(uv)]
  if (!length(lv) || !length(uv)) return(NULL)
  null_value <- if (ratio) 1 else 0
  if (ratio) {
    rng <- range(log(c(lv, uv, null_value)))
    d <- diff(rng); if (!is.finite(d) || d <= 0) d <- 1
    rng <- rng + c(-pad, pad) * d
    if (exp(diff(rng)) > 50) {
      message("MS_NOTE: the auto-computed x-axis spans a >50-fold range on the ratio scale. ",
              "Consider setting xlim= and arrow_lab= explicitly and disclosing the truncation ",
              "in the figure legend (P0-assoc-workflow.md section 3.3).")
    }
    exp(rng)
  } else {
    rng <- range(c(lv, uv, null_value))
    d <- diff(rng); if (!is.finite(d) || d <= 0) d <- 1
    rng + c(-pad, pad) * d
  }
}

# Classify each row as overall / header / reference / level from term,
# group, p_interaction, and whether an estimate is present. Priority order
# matters: overall is decided first (by name match, falling back to "first
# row with no group"), then header (has its own p_interaction, no estimate
# -- the spec's rule that P-interaction is filled once per category, on the
# row that also has no point estimate to plot), then reference (no estimate,
# not a header), then everything else is a level row.
.infer_row_type <- function(term, group, p_interaction, estimate, overall_label) {
  n <- length(term)
  out <- rep(NA_character_, n)
  is_ov <- tolower(trimws(as.character(term))) == tolower(trimws(overall_label))
  # The "first row with no group is Overall" fallback only makes sense when
  # this table actually HAS subgroup structure somewhere (some row's group
  # is non-empty) -- otherwise it fires on an ordinary flat list with no
  # group column at all (forest_plot() sets group to all-NA in that case and
  # already prints an MS_NOTE saying so) and silently overwrites row 1's own
  # term text with "Overall", drawing a spurious summary diamond for
  # whatever the first row happened to be.
  has_group_info <- any(!is.na(group) & nzchar(trimws(as.character(group))))
  if (!any(is_ov) && n > 0 && has_group_info &&
      (is.na(group[1]) || !nzchar(trimws(as.character(group[1]))))) {
    is_ov[1] <- TRUE
  }
  out[is_ov] <- "overall"
  rem <- is.na(out)
  grp_ok <- rem & !is.na(group) & nzchar(trimws(as.character(group)))
  has_pint <- !is.na(p_interaction)
  has_est <- !is.na(estimate)
  out[grp_ok & has_pint & !has_est] <- "header"
  rem <- is.na(out)
  out[rem & !has_est] <- "reference"
  rem <- is.na(out)
  out[rem] <- "level"
  out
}

# forestploter's own title=/footnote= arguments position that text as a
# FLOATING annotation anchored a fixed distance from the plot, not as a row
# inside the gtable's own height budget -- so its position is independent of
# whatever total canvas size save_forest() asks for, and a 2+ line footnote
# reliably overlaps the x-axis tick labels above it (confirmed empirically:
# rendering the same plot object at 1.6in vs 4.0in tall moves nothing but the
# surrounding whitespace; the footnote-vs-axis overlap is pixel-identical at
# both sizes). The fix is to not use forest()'s title=/footnote= at all: build
# the plot without them, then append title/footnote as genuine extra ROWS on
# the returned gtable (gtable::gtable_add_rows), sized from the actual text's
# grobHeight. That makes their height part of the table's real layout, and the
# table's own natural size (sum of $widths / $heights, converted to inches) is
# then the exact figure size to save at -- no guessing, no overlap.
.finalize_forest <- function(p, title = NULL, footnote = NULL, base_size = 10) {
  base_width_in <- grid::convertWidth(sum(p$widths), "in", valueOnly = TRUE)
  if (!is.null(footnote) && nzchar(footnote)) {
    footnote <- .wrap_text(footnote, base_width_in, max(6, base_size - 2))
    foot_grob <- grid::textGrob(footnote, x = grid::unit(2, "mm"), y = grid::unit(1, "npc"),
                                just = c("left", "top"),
                                gp = grid::gpar(fontsize = max(6, base_size - 2), col = "grey20"))
    foot_h <- grid::convertHeight(grid::grobHeight(foot_grob), "mm") + grid::unit(3, "mm")
    p <- gtable::gtable_add_rows(p, heights = foot_h, pos = -1)
    p <- gtable::gtable_add_grob(p, foot_grob, t = nrow(p), l = 1, r = ncol(p), name = "ms_footnote")
  }
  if (!is.null(title) && nzchar(title)) {
    ## Wrap the title to the panel width exactly as the footnote is wrapped:
    ## a long title was clipped at the right canvas edge because the canvas
    ## width is the sum of the column widths, never the title's (2026-08-23
    ## figure audit, assoc-workflow subgroup forests).
    title <- .wrap_text(title, base_width_in, base_size + 3)
    title_gp <- grid::gpar(fontsize = base_size + 3, fontface = "bold")
    # FIX (2026-08-14, gate-flagged: top of the title glyphs was rendering
    # clipped). The title row is inserted at pos=0 -- it becomes the
    # TOPMOST row of the whole gtable, i.e. its own top padding is the ONLY
    # margin between the title text and the physical edge of the saved
    # PNG/PDF canvas (there is no row above it to borrow whitespace from,
    # unlike the footnote above, which always has the plot body above it).
    # A fixed 4mm was not enough headroom for a bold, base_size+3 title --
    # grid::grobHeight() gives nominal font-metric ascent/descent, and actual
    # glyph ink (particularly for a bold weight) can render slightly beyond
    # that nominal box. Scale the margin with the title's own font size
    # instead of a flat constant, and never go below the old 4mm floor, so
    # small-base_size callers keep at least as much headroom as before and
    # larger ones (base_size > 10) get proportionately more.
    top_margin <- grid::unit(max(4, (base_size + 3) * 0.35), "mm")
    # FIX (descender clipping): grobHeight() of a text grob EXCLUDES
    # descenders, so with the text anchored at the row bottom the tails of
    # y/g/p/j hung below the title row into the table header row and were
    # clipped/overdrawn. The title row is therefore built as
    #   top_margin + grobHeight + bottom_allowance
    # and the text baseline is lifted to y = bottom_allowance, so all glyph
    # ink stays inside the row. bottom_allowance = the larger of the grob's
    # own descent and a font-proportional fallback ((base_size + 3) * 0.2 mm),
    # never below 1.5 mm.
    title_grob0 <- grid::textGrob(title, gp = title_gp)
    desc_mm <- tryCatch(grid::convertHeight(grid::grobDescent(title_grob0), "mm", valueOnly = TRUE),
                        error = function(e) 0)
    if (!length(desc_mm) || !is.finite(desc_mm)) desc_mm <- 0
    bottom_allowance <- grid::unit(max(1.5, desc_mm, (base_size + 3) * 0.2), "mm")
    title_grob <- grid::textGrob(title, x = grid::unit(2, "mm"), y = bottom_allowance,
                                 just = c("left", "bottom"), gp = title_gp)
    title_h <- grid::convertHeight(grid::grobHeight(title_grob), "mm") + top_margin + bottom_allowance
    p <- gtable::gtable_add_rows(p, heights = title_h, pos = 0)
    p <- gtable::gtable_add_grob(p, title_grob, t = 1, l = 1, r = ncol(p), name = "ms_title")
  }
  list(plot = p,
      width_in = grid::convertWidth(sum(p$widths), "in", valueOnly = TRUE),
      ## + 0.15 in: grobHeight() of a text grob excludes descenders, so a
      ## bold title's "g"/"y" was shaved off at the page edge (2026-08-22
      ## figure audit).
      height_in = grid::convertHeight(sum(p$heights), "in", valueOnly = TRUE) + 0.15)
}

.validate_effect_table <- function(d, preset) {
  base <- c("term", "estimate", "ci_low", "ci_high")
  miss <- base[!base %in% names(d)]
  if (length(miss)) {
    stop(sprintf(paste0("MS_SCHEMA_MISMATCH: effect_table is missing required column(s): %s. ",
                        "Expected the shared effect_table.R tidy schema (term, estimate, ci_low, ",
                        "ci_high, ...); see P0-assoc-workflow.md section 7."),
                 paste(miss, collapse = ", ")), call. = FALSE)
  }
  if (!nrow(d)) stop("MS_EMPTY_DATA: effect_table has zero rows.", call. = FALSE)
  if (preset %in% c("multi-model", "multi-method") && !"panel" %in% names(d)) {
    stop(sprintf(paste0("MS_SCHEMA_MISMATCH: preset '%s' requires a 'panel' column identifying ",
                        "which series each row belongs to (e.g. 'Model 1'/'Model 2'/'Model 3', ",
                        "or 'PSM'/'IPTW'/'Overlap weighting')."), preset), call. = FALSE)
  }
  invisible(TRUE)
}

# ---------------------------------------------------------------- footnote ----

#' Assemble the four mandatory footnote lines the P0 spec requires (section
#' 3.3): adjustment set (+ the stratifying-variable-not-adjusted-for-itself
#' rule, which is a linear-algebra necessity, not a style choice -- see
#' P0-assoc-workflow.md section 3.2), the complex-survey weighting
#' declaration, the P-interaction test-method declaration, and the
#' multiplicity note when there are enough subgroup tests to need one.
#' Callers should use this rather than hand-writing footnote text, so the
#' exact conventional wording stays consistent across every skill that draws
#' a forest plot.
build_forest_footnote <- function(adjustment_vars = NULL,
                                   stratifying_note = TRUE,
                                   svy_design = FALSE,
                                   p_interaction_method = c("wald_f_design_df", "lrt_naive", "custom"),
                                   custom_method_text = NULL,
                                   n_subgroups = NULL,
                                   extra = NULL,
                                   extra_note = NULL) {
  p_interaction_method <- match.arg(p_interaction_method)
  # Both the stratifying-variable-not-adjusted-for-itself sentence and the P-
  # for-interaction method sentence only make sense on a genuine subgroup
  # figure -- one that actually has subgroup categories and a P-interaction
  # column to explain. Previously both were appended unconditionally
  # (stratifying_note defaults TRUE, and p_interaction_method defaults to
  # "wald_f_design_df" rather than "custom", so nzchar(method_text) was
  # normally true regardless of n_subgroups). A caller building a
  # multi-method/multi-model forest (no subgroups, no P-interaction column
  # at all) got two nonsensical subgroup sentences baked into its figure
  # whenever it left n_subgroups at its NULL default -- reproduced by the
  # propensity-score module's multi-method forest (see propensity-score's
  # references/troubleshooting.md #9 and P1-competing-risks.md open issue
  # #2, which flagged the same gap independently; latent-class hit it too
  # and both currently hand-write their footnote to route around this
  # function entirely). Gate both sentences on the caller actually declaring
  # subgroups: n_subgroups supplied, finite, and > 0. assoc-workflow -- the
  # only in-suite subgroup-preset caller -- always passes
  # n_subgroups = length(subgroups) on this code path (only reached when
  # length(subgroups) >= 1), so this gate does not change its output.
  has_subgroups <- !is.null(n_subgroups) && is.finite(n_subgroups) && n_subgroups > 0
  lines <- character(0)
  if (!is.null(adjustment_vars) && length(adjustment_vars)) {
    adj <- sprintf("Adjusted for %s.", paste(adjustment_vars, collapse = ", "))
    if (isTRUE(stratifying_note) && has_subgroups) {
      adj <- paste(adj, "Except for the variable used in each specific subgroup analysis, which",
                   "was not adjusted for in its own analysis.")
    }
    lines <- c(lines, adj)
  }
  if (isTRUE(svy_design)) {
    lines <- c(lines, paste("Estimates are weighted to account for the complex, multistage",
                            "probability sampling design of NHANES."))
  }
  if (has_subgroups) {
    method_text <- switch(p_interaction_method,
      wald_f_design_df = paste("P for interaction was derived from a design-based Wald test",
                               "(F reference, design degrees of freedom) comparing models with and",
                               "without the exposure x subgroup interaction term."),
      lrt_naive = paste("P for interaction was derived from a likelihood ratio test comparing",
                        "models with and without the exposure x subgroup interaction term."),
      custom = custom_method_text %||% "")
    if (nzchar(method_text)) lines <- c(lines, method_text)
    if (n_subgroups > 5) {
      lines <- c(lines, sprintf(paste("With %d subgroup interaction tests performed in this figure,",
                                      "interpret nominally significant interactions with caution and",
                                      "consider a multiplicity correction (e.g. FDR)."), n_subgroups))
    }
  }
  if (!is.null(extra) && length(extra)) lines <- c(lines, extra)
  # extra_note (2026-08-14 addition): a single free-text line appended as the
  # TRUE final line, after `extra` -- generalizes the meta-analysis/
  # competing-risks/dose-response-meta domain-specific footnote requests
  # (e.g. an I^2/heterogeneity note, a competing-risks sdHR-vs-csHR caveat, a
  # dose-response reference-dose note) into one parameter instead of adding a
  # per-domain branch to this function. Distinct from `extra` (already
  # existed before this addition, a character VECTOR inserted at the same
  # position, used by assoc-workflow for its survey_design_note()) -- kept
  # separate rather than folded into `extra` so existing `extra=` callers are
  # untouched and a caller can use either or both.
  if (nzchar(extra_note %||% "")) lines <- c(lines, extra_note)
  paste(lines, collapse = "\n")
}

# ------------------------------------------------------------ preset: subgroup ----

.forest_subgroup <- function(d, ratio, overall_label, effect_label, digits, base_size,
                             ci_width_chars, xlim, ticks_at, ref_line, arrow_lab, title,
                             footnote, indent, legend_position, first_col_header, xlab) {
  if (!"group" %in% names(d)) {
    d$group <- NA_character_
    message("MS_NOTE: effect_table has no 'group' column; rendering a flat list with no ",
            "category header rows.")
  }
  if (!"p_interaction" %in% names(d)) d$p_interaction <- NA_real_
  if (!"label" %in% names(d)) d$label <- NA_character_
  if (!"row_type" %in% names(d)) d$row_type <- NA_character_
  if (!"n_unweighted" %in% names(d)) d$n_unweighted <- NA_integer_
  if (!"n_events" %in% names(d)) d$n_events <- NA_integer_

  n <- nrow(d)
  row_type <- as.character(d$row_type)
  bad <- is.na(row_type) | !row_type %in% c("overall", "header", "reference", "level")
  if (any(bad)) {
    row_type[bad] <- .infer_row_type(d$term, d$group, d$p_interaction, d$estimate, overall_label)[bad]
  }

  # left column label: overall/header get fixed text, level/reference get the
  # term indented; caller-supplied `label` always wins when non-missing.
  label <- as.character(d$label)
  need_label <- is.na(label) | !nzchar(label)
  auto_label <- character(n)
  auto_label[row_type == "overall"] <- overall_label
  auto_label[row_type == "header"] <- as.character(d$group)[row_type == "header"]
  lvl_idx <- row_type %in% c("level", "reference")
  auto_label[lvl_idx] <- paste0(indent, as.character(d$term)[lvl_idx])
  label[need_label] <- auto_label[need_label]

  n_text <- rep("", n)
  has_n <- !is.na(d$n_unweighted)
  has_e <- !is.na(d$n_events)
  n_text[has_n & has_e] <- sprintf("%s/%s", format(as.integer(d$n_unweighted[has_n & has_e]), big.mark = ","),
                                   format(as.integer(d$n_events[has_n & has_e]), big.mark = ","))
  n_text[has_n & !has_e] <- format(as.integer(d$n_unweighted[has_n & !has_e]), big.mark = ",")
  n_text[row_type == "header"] <- ""

  fmt <- sprintf("%%.%df (%%.%df-%%.%df)", digits, digits, digits)
  eff_text <- rep("", n)
  show_idx <- row_type %in% c("overall", "level") & !is.na(d$estimate) & !is.na(d$ci_low) & !is.na(d$ci_high)
  eff_text[show_idx] <- sprintf(fmt, d$estimate[show_idx], d$ci_low[show_idx], d$ci_high[show_idx])
  eff_text[row_type == "reference"] <- "Reference"

  pint_text <- rep("", n)
  hdr_idx <- row_type == "header"
  pint_text[hdr_idx] <- .p_cell(d$p_interaction[hdr_idx])

  # first_col_header (2026-08-14 addition): the left column's header text was
  # hard-coded "Subgroup"; build the column under a placeholder name (data.frame()
  # requires a syntactic name as a bare argument, and first_col_header may not
  # be one, e.g. it could contain spaces) then rename it -- names(<-) accepts
  # any string. Default "Subgroup" keeps every existing caller's output
  # (including $Subgroup column-name lookups in this suite's own tests)
  # byte-identical.
  disp <- data.frame(x__first_col = label, N = n_text, stringsAsFactors = FALSE)
  names(disp)[1] <- first_col_header
  disp[[" "]] <- paste(rep(" ", ci_width_chars), collapse = " ")
  disp[[effect_label]] <- eff_text
  disp[["P for interaction"]] <- pint_text

  est <- d$estimate; est[row_type == "header"] <- NA_real_
  lower <- d$ci_low; lower[row_type == "header"] <- NA_real_
  upper <- d$ci_high; upper[row_type == "header"] <- NA_real_
  if (ratio) {
    rv <- .ratio_drawable(est, lower, upper, label)
    est <- rv$est; lower <- rv$lower; upper <- rv$upper
  }
  sizes <- .ci_size(lower, upper, ratio)
  is_summary <- row_type == "overall"

  xlim <- xlim %||% .auto_xlim(lower, upper, ratio)
  ticks_at <- ticks_at %||% .auto_ticks(xlim, ratio)
  x_trans <- if (ratio) "log" else "none"

  tm <- forest_theme(base_size = base_size, ci_pch = 15, ci_col = "black", ci_fill = "black",
                     ci_lwd = 1, summary_col = "black", summary_fill = "black",
                     refline_gp = gpar(col = "grey40", lty = "dashed"),
                     footnote_gp = gpar(fontsize = max(6, base_size - 2), col = "grey20"),
                     legend_position = legend_position)

  p <- forest(disp, est = est, lower = lower, upper = upper, sizes = sizes, ci_column = 3,
             ref_line = ref_line, xlim = xlim, ticks_at = ticks_at, x_trans = x_trans,
             arrow_lab = arrow_lab, is_summary = is_summary, theme = tm, xlab = xlab)

  hdr_rows <- which(row_type == "header")
  if (length(hdr_rows)) p <- edit_plot(p, row = hdr_rows, col = 1, which = "text", gp = gpar(fontface = "bold"))

  fin <- .finalize_forest(p, title = title, footnote = footnote, base_size = base_size)
  structure(list(plot = fin$plot, data = disp, row_type = row_type, n_rows = n, preset = "subgroup",
                width_in = fin$width_in, height_in = fin$height_in), class = "ms_forest")
}

# ------------------------------------------------------- preset: multi-model/method ----

.forest_panels <- function(d, preset, ratio, overall_label, effect_label, digits, base_size,
                           ci_width_chars, xlim, ticks_at, ref_line, arrow_lab,
                           panel_colors, panel_pch, legend_name, legend_position, title,
                           footnote, indent, first_col_header, xlab) {
  if (!"n_unweighted" %in% names(d)) d$n_unweighted <- NA_integer_
  if (!"group" %in% names(d)) d$group <- NA_character_
  if (!"p_interaction" %in% names(d)) d$p_interaction <- NA_real_
  if (!"label" %in% names(d)) d$label <- NA_character_
  if (!"row_type" %in% names(d)) d$row_type <- NA_character_

  panel_levels <- if (is.factor(d$panel)) levels(droplevels(d$panel)) else unique(as.character(d$panel))
  np <- length(panel_levels)
  legend_name <- legend_name %||% switch(preset, "multi-model" = "Model", "multi-method" = "Method", "Series")

  terms_order <- unique(as.character(d$term))
  nr <- length(terms_order)
  idx <- match(terms_order, as.character(d$term))
  group_r <- as.character(d$group)[idx]
  any_est <- vapply(terms_order, function(tm) any(!is.na(d$estimate[as.character(d$term) == tm])), logical(1))
  pint_r <- vapply(terms_order, function(tm) {
    v <- d$p_interaction[as.character(d$term) == tm]; v <- v[!is.na(v)]
    if (length(v)) v[1] else NA_real_
  }, numeric(1))
  # A term can appear on several rows here (one per panel); take the first
  # non-missing row_type/label given for that term across its panel rows.
  # This mirrors .forest_subgroup()'s "caller-supplied value always wins"
  # rule -- previously this function ignored both columns entirely and
  # always ran .infer_row_type()'s guess, which silently overwrote a
  # caller-supplied `label` (e.g. "BMI, per 1-unit") with "Overall" whenever
  # the guess's first-row fallback fired.
  row_type_r <- vapply(terms_order, function(tm) {
    v <- as.character(d$row_type)[as.character(d$term) == tm]
    v <- v[!is.na(v) & nzchar(v) & v %in% c("overall", "header", "reference", "level")]
    if (length(v)) v[1] else NA_character_
  }, character(1))
  label_r <- vapply(terms_order, function(tm) {
    v <- as.character(d$label)[as.character(d$term) == tm]
    v <- v[!is.na(v) & nzchar(v)]
    if (length(v)) v[1] else NA_character_
  }, character(1))

  row_type <- row_type_r
  need_row_type <- is.na(row_type)
  if (any(need_row_type)) {
    row_type[need_row_type] <- .infer_row_type(terms_order, group_r, pint_r,
                                               ifelse(any_est, 1, NA_real_), overall_label)[need_row_type]
  }

  label <- character(nr)
  need_label <- is.na(label_r)
  auto_label <- character(nr)
  auto_label[row_type == "overall"] <- overall_label
  auto_label[row_type == "header"] <- group_r[row_type == "header"]
  lvl_idx <- row_type %in% c("level", "reference")
  auto_label[lvl_idx] <- paste0(indent, terms_order[lvl_idx])
  label[need_label] <- auto_label[need_label]
  label[!need_label] <- label_r[!need_label]

  # N: one column shared across panels, per the P0 spec MUST-rule that
  # Model 1/2/3 (or the k comparison methods) fit on the identical
  # complete-case analytic sample, so N should not vary by panel. If it does
  # vary in the supplied table, take the first panel's N and say so, rather
  # than silently picking one.
  n_text <- rep("", nr)
  n_by_term <- lapply(terms_order, function(tm) unique(d$n_unweighted[as.character(d$term) == tm & !is.na(d$n_unweighted)]))
  inconsistent <- vapply(n_by_term, function(v) length(v) > 1, logical(1))
  if (any(inconsistent)) {
    message("MS_NOTE: n_unweighted differs across panels for term(s): ",
            paste(terms_order[inconsistent], collapse = ", "),
            ". Using the first panel's N; per the MUST-rule in P0-assoc-workflow.md section 1.2, ",
            "compared models/methods should share one complete-case analytic sample.")
  }
  has_n <- vapply(n_by_term, length, integer(1)) > 0
  n_text[has_n] <- vapply(n_by_term[has_n], function(v) format(as.integer(v[1]), big.mark = ","), character(1))
  n_text[row_type == "header"] <- ""

  fmt <- sprintf("%%.%df (%%.%df-%%.%df)", digits, digits, digits)
  est_l <- vector("list", np); lo_l <- vector("list", np); hi_l <- vector("list", np); sz_l <- vector("list", np)
  panel_cols <- vector("list", np)
  for (k in seq_len(np)) {
    e <- rep(NA_real_, nr); lo <- rep(NA_real_, nr); hi <- rep(NA_real_, nr)
    for (i in seq_len(nr)) {
      if (!row_type[i] %in% c("overall", "level")) next
      sel <- as.character(d$term) == terms_order[i] & as.character(d$panel) == panel_levels[k]
      if (any(sel)) {
        e[i] <- d$estimate[sel][1]; lo[i] <- d$ci_low[sel][1]; hi[i] <- d$ci_high[sel][1]
      }
    }
    txt <- rep("", nr)
    show_idx <- row_type %in% c("overall", "level") & !is.na(e) & !is.na(lo) & !is.na(hi)
    txt[show_idx] <- sprintf(fmt, e[show_idx], lo[show_idx], hi[show_idx])
    txt[row_type == "reference"] <- "Reference"
    panel_cols[[k]] <- txt
    if (ratio) {
      rv <- .ratio_drawable(e, lo, hi, paste0(panel_levels[k], ": ", label))
      e <- rv$est; lo <- rv$lower; hi <- rv$upper
    }
    est_l[[k]] <- e; lo_l[[k]] <- lo; hi_l[[k]] <- hi
    sz_l[[k]] <- .ci_size(lo, hi, ratio)
  }

  # first_col_header (2026-08-14 addition): see .forest_subgroup()'s own
  # comment on the same pattern -- default "Subgroup" keeps existing output
  # byte-identical.
  disp <- data.frame(x__first_col = label, N = n_text, stringsAsFactors = FALSE)
  names(disp)[1] <- first_col_header
  disp[[" "]] <- paste(rep(" ", ci_width_chars), collapse = " ")
  for (k in seq_len(np)) disp[[panel_levels[k]]] <- panel_cols[[k]]

  xlim <- xlim %||% .auto_xlim(lo_l, hi_l, ratio)
  ticks_at <- ticks_at %||% .auto_ticks(xlim, ratio)
  x_trans <- if (ratio) "log" else "none"
  cols <- panel_colors %||% rep(MS_FOREST_PALETTE, length.out = np)
  pchs <- panel_pch %||% rep(MS_FOREST_PCH, length.out = np)

  tm <- forest_theme(base_size = base_size, ci_pch = pchs, ci_col = cols, ci_fill = cols,
                     ci_lwd = 1, legend_name = legend_name, legend_value = panel_levels,
                     legend_position = legend_position,
                     refline_gp = gpar(col = "grey40", lty = "dashed"),
                     footnote_gp = gpar(fontsize = max(6, base_size - 2), col = "grey20"))

  # forestploter::forest() has a length(sizes)==1 heuristic meant for a
  # scalar "use this one size for every row" call, e.g. forest(..., sizes =
  # 0.4): `if (inherits(est, "list") & length(sizes) == 1) sizes <-
  # rapply(est, function(x) ifelse(is.na(x), NA, sizes), how = "replace")`.
  # It keys off list-LENGTH, not element type, so a genuine one-panel series
  # (est_l/sz_l each a length-1 list holding this panel's real per-row
  # vectors, np == 1) also satisfies length(sizes) == 1 and gets routed
  # through that scalar-broadcast branch. ifelse() there assigns the list
  # `sizes` into a logical vector, which coerces the result into a
  # list-of-lists instead of numeric point sizes -- forestploter never
  # evaluates this until the grob is actually drawn (makeContent.makeci ->
  # makeci_static -> pointsGrob(size = unit(<list>, "char"))), so
  # forest_plot() builds without error and only save_forest()/ggsave()
  # (or grid.draw()) hits "'list' object cannot be coerced to type
  # 'double'". Confirmed by dumping forestploter 1.1.4's own forest.R via
  # deparse(get("forest", asNamespace("forestploter"))): the bug is internal
  # to forestploter, not fixable on our side except by not handing it a
  # length-1 list in the first place. Multi-panel (np >= 2) never triggers
  # this, which is why _shared's tests (all >=3 panels) never caught it.
  #
  # Workaround: when there is exactly one panel, unwrap est/lower/upper/
  # sizes back to plain atomic vectors instead of length-1 lists. That
  # routes through forest()'s OTHER, correctly-implemented branch
  # (`is.atomic(est)`), which wraps them in list(...) itself further down --
  # same net shape forestploter ends up with, same group_num == 1 result,
  # just without passing through the buggy rapply/ifelse line. See
  # tests/test_forest.R's rendered one-panel multi-method case.
  if (np == 1) {
    est_arg <- est_l[[1]]; lower_arg <- lo_l[[1]]; upper_arg <- hi_l[[1]]; sizes_arg <- sz_l[[1]]
  } else {
    est_arg <- est_l; lower_arg <- lo_l; upper_arg <- hi_l; sizes_arg <- sz_l
  }

  # is_summary is unsupported for multi-group forests in forestploter, so the
  # "overall" row (if present) is drawn as a plain dodged point like any
  # other row rather than a diamond -- documented in forest.md.
  p <- forest(disp, est = est_arg, lower = lower_arg, upper = upper_arg, sizes = sizes_arg,
             ci_column = 3, ref_line = ref_line, xlim = xlim, ticks_at = ticks_at,
             x_trans = x_trans, arrow_lab = arrow_lab, theme = tm, xlab = xlab)

  hdr_rows <- which(row_type == "header")
  if (length(hdr_rows)) p <- edit_plot(p, row = hdr_rows, col = 1, which = "text", gp = gpar(fontface = "bold"))

  fin <- .finalize_forest(p, title = title, footnote = footnote, base_size = base_size)
  structure(list(plot = fin$plot, data = disp, row_type = row_type, n_rows = nr, preset = preset,
                width_in = fin$width_in, height_in = fin$height_in), class = "ms_forest")
}

# ---------------------------------------------------------------- entry point ----

#' Render a forest plot from a tidy effect_table.
#'
#' @param effect_table  tidy data.frame, see the schema note at the top of this file.
#' @param preset        "subgroup" (aggregate + hierarchical subgroups + P-interaction,
#'                       one series), "multi-model" (Model 1/2/3 side by side, one
#'                       dodged series per model), or "multi-method" (e.g. PSM/IPTW/
#'                       overlap weighting side by side; structurally identical to
#'                       multi-model, only the default legend title differs).
#' @param ratio         TRUE for ratio-scale effects (HR/OR/RR: log x-axis, ref
#'                       line at 1); FALSE for difference-scale effects (risk
#'                       difference/mean difference: linear x-axis, ref line at 0).
#' @param overall_label text used to identify / label the pooled "Overall" row
#'                       (default "Overall"); matched against `term` (case-insensitive).
#' @param effect_label  header for the point-estimate text column (default
#'                       "Estimate (95% CI)" / "Difference (95% CI)").
#' @param digits         decimal places for the estimate/CI text column.
#' @param base_size      base font size in points (spec: 9-10pt body, forwarded
#'                       to forest_theme()).
#' @param ci_width_chars width, in spaces, reserved for the CI graphic column
#'                       (forestploter's own convention for sizing that column;
#'                       widen this if the CI dots look cramped).
#' @param xlim, ticks_at, arrow_lab  forwarded to forestploter::forest(); leave
#'                       NULL for automatic ranges, set explicitly to truncate a
#'                       wide subgroup CI on purpose (spec section 3.3 requires
#'                       any such truncation to be disclosed in the caption).
#' @param ref_line       vertical reference line position; default 1 if
#'                       ratio=TRUE, 0 otherwise.
#' @param panel_colors, panel_pch  colour/point-shape per panel for
#'                       multi-model/multi-method presets; default is the
#'                       shared MS_FOREST_PALETTE / MS_FOREST_PCH.
#' @param legend_name    legend title for multi-model/multi-method presets
#'                       (default "Model" / "Method").
#' @param legend_position "right" (forestploter default) or "bottom".
#' @param title, footnote  appended as extra rows on the returned plot (not
#'                       forwarded to forestploter::forest()'s own title=/
#'                       footnote=, which float at a fixed position independent
#'                       of the save size and will overlap the axis -- see
#'                       .finalize_forest() below); long footnotes are wrapped
#'                       to the table's own width automatically. Use
#'                       build_forest_footnote() to assemble a spec-compliant
#'                       footnote.
#' @param indent         left-column indent string for subgroup levels
#'                       (default two spaces, per spec section 3.3).
#' @param first_col_header  header text for the left-most column (default
#'                       "Subgroup", matching every existing caller's output).
#'                       2026-08-14 addition -- this text was previously
#'                       hard-coded; useful e.g. when the left column is not
#'                       actually a subgroup (multi-model/multi-method
#'                       presets often just have a single term row).
#' @param xlab           optional x-axis title, forwarded directly to
#'                       forestploter::forest()'s own `xlab=` (a native,
#'                       already-gtable-budgeted argument -- unlike title=/
#'                       footnote=, it does not need the row-injection
#'                       workaround .finalize_forest() uses for those).
#'                       2026-08-14 addition; NULL (forestploter's own
#'                       default, no axis title) leaves existing callers
#'                       unaffected.
#'
#' @return an object of class "ms_forest": list(plot, data, row_type, n_rows,
#'         preset, width_in, height_in). Pass to save_forest() to write a file,
#'         or grid::grid.draw(x$plot) to render interactively.
forest_plot <- function(effect_table,
                        preset = c("subgroup", "multi-model", "multi-method"),
                        ratio = TRUE,
                        overall_label = "Overall",
                        effect_label = NULL,
                        digits = 2,
                        base_size = 10,
                        ci_width_chars = 20,
                        xlim = NULL,
                        ticks_at = NULL,
                        ref_line = NULL,
                        arrow_lab = NULL,
                        panel_colors = NULL,
                        panel_pch = NULL,
                        legend_name = NULL,
                        legend_position = "right",
                        title = NULL,
                        footnote = NULL,
                        indent = "  ",
                        first_col_header = "Subgroup",
                        xlab = NULL) {
  .content <- exists("ms_content_p1_active",mode="function") && ms_content_p1_active()
  .content_source <- effect_table
  if (.content) {
    title <- NULL;footnote <- NULL
    for (.column in intersect(c("label","term","group","panel"),names(effect_table))) {
      if(is.character(effect_table[[.column]])) effect_table[[.column]] <- ms_content_text(effect_table[[.column]])
    }
    xlab <- ms_content_text(xlab);effect_label <- ms_content_text(effect_label)
    if(.ms_content_state$module=="dose-response-meta" && "dose" %in% names(.ms_content_state$meta))
      xlab <- paste(c(xlab,ms_content_label("dose")),collapse=": ")
    if(.ms_content_state$module=="self-controlled" && !is.null(.ms_content_state$options$event))
      xlab <- paste(c(xlab,ms_content_label(.ms_content_state$options$event)),collapse=": ")
  }
  preset <- match.arg(preset)
  # forestploter measures grobs on the CURRENT graphics device while building
  # the table. If no device is open, R silently opens the default one, which in
  # Rscript means an Rplots.pdf dropped into the process working directory -
  # every module that builds a forest plot was leaking this file. A pdf(NULL)
  # device gives grid something to measure against without touching disk.
  if (grDevices::dev.cur() == 1L) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
  }
  .validate_effect_table(effect_table, preset)
  ref_line <- ref_line %||% (if (ratio) 1 else 0)
  effect_label <- effect_label %||% (if (ratio) "Estimate (95% CI)" else "Difference (95% CI)")

  result <- if (preset == "subgroup") {
    .forest_subgroup(effect_table, ratio = ratio, overall_label = overall_label,
                     effect_label = effect_label, digits = digits, base_size = base_size,
                     ci_width_chars = ci_width_chars, xlim = xlim, ticks_at = ticks_at,
                     ref_line = ref_line, arrow_lab = arrow_lab, title = title,
                     footnote = footnote, indent = indent, legend_position = legend_position,
                     first_col_header = first_col_header, xlab = xlab)
  } else {
    .forest_panels(effect_table, preset = preset, ratio = ratio, overall_label = overall_label,
                   effect_label = effect_label, digits = digits, base_size = base_size,
                   ci_width_chars = ci_width_chars, xlim = xlim, ticks_at = ticks_at,
                   ref_line = ref_line, arrow_lab = arrow_lab, panel_colors = panel_colors,
                   panel_pch = panel_pch, legend_name = legend_name,
                   legend_position = legend_position, title = title, footnote = footnote,
                   indent = indent, first_col_header = first_col_header, xlab = xlab)
  }
  if (.content) {
    attr(result,"content_effects") <- .content_source
    text <- paste(c(unlist(result$data),xlab),collapse=" ")
    attr(result,"content_variables") <- names(.ms_content_state$meta)[vapply(.ms_content_state$meta,function(m)grepl(m$label,text,fixed=TRUE),logical(1))]
    attr(result,"content_reference") <- paste0("The reference line at ",format(ref_line,trim=TRUE)," denotes no effect on the displayed scale.")
  }
  result
}

#' Write an ms_forest object to a PNG or PDF file, at the plot's own natural
#' physical size by default (see .finalize_forest(); override with width=/
#' height= in inches if a fixed figure size is needed for a specific journal).
save_forest <- function(x, path, width = NULL, height = NULL, dpi = 300, bg = "white") {
  if (!inherits(x, "ms_forest")) {
    stop("MS_INVALID_INPUT: save_forest() expects the list returned by forest_plot().", call. = FALSE)
  }
  width <- width %||% x$width_in
  height <- height %||% x$height_in
  ## bg = "white" (2026-08-22 figure audit): a transparent PNG background
  ## renders black in dark-mode viewers and in image-based reviewers.
  ggplot2::ggsave(path, plot = x$plot, width = width, height = height, dpi = dpi, limitsize = FALSE, bg = bg)
  if (!is.null(attr(x,"content_effects")) && exists("ms_content_record_forest",mode="function")) {
    .restore_rng <- ms_content_rng_checkpoint();on.exit(.restore_rng(),add=TRUE)
    if(grepl("\\.png$",path,ignore.case=TRUE))
      ggplot2::ggsave(sub("\\.png$",".pdf",path,ignore.case=TRUE),plot=x$plot,width=width,height=height,
        dpi=dpi,limitsize=FALSE,bg=bg,device=grDevices::cairo_pdf)
    ms_content_record_forest(x,path,attr(x,"content_effects"),attr(x,"content_variables"),attr(x,"content_reference"))
  }
  invisible(path)
}

print.ms_forest <- function(x, ...) {
  # In a headless Rscript an auto-print (e.g. an unassigned forest_plot() call)
  # would open the default device and leak Rplots.pdf; draw into a null device
  # instead. Interactive sessions keep their normal behaviour.
  if (!interactive() && grDevices::dev.cur() == 1L) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
  }
  grid::grid.newpage()
  grid::grid.draw(x$plot)
  invisible(x)
}

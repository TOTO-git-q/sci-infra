# mr_plots.R -- the four fixed Mendelian-randomization figures: scatter,
# forest, funnel, leave-one-out. ASCII only on purpose (see mr_core.R).
#
# All four figures are drawn directly with ggplot2 in this file. The
# per-SNP forest figure was originally drawn with the shared
# skills/_shared/scripts/forest.R "subgroup" preset (built for a
# subgroup-effect-modification forest with a "P for interaction" column);
# that renderer hard-codes its left-column header to "Subgroup" and its
# P-value column to "P for interaction" with no caller-facing way to relabel
# either, so a per-instrument MR forest rendered through it showed a
# "Subgroup" header over 42 rsID rows and an always-empty "P for
# interaction" column for a test that does not exist in two-sample MR (see
# mr_forest_plot() below). Since forest.R is shared read-only code and
# fixing it is out of this module's scope, the per-SNP forest is drawn here
# instead, with the other three plots, and matches their visual language
# (opaque background via ggsave, not forest.R's grid-graphics transparent
# default).
#
# Colour family reused from rcs_plot.R / forest.R's MS_FOREST_PALETTE, so a
# reader who has already seen an rcs-analysis or assoc-workflow figure from
# this suite recognises the same visual language here.

suppressPackageStartupMessages({
  library(ggplot2)
})

MR_METHOD_COLORS <- c(
  "IVW"             = "#00798c",
  "MR-Egger"        = "#d1495b",
  "Weighted median" = "#edae49",
  "Weighted mode"   = "#66a182"
)

.mr_theme <- function(base_size = 11) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_line(linewidth = .25, colour = "grey92"),
                   legend.title = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(size = 12, face = "bold",
                                                      hjust = 0,
                                                      margin = ggplot2::margin(b = 6)),
                   # ggplot2's default caption is right-aligned (hjust = 1);
                   # a long single-line caption then grows LEFTWARD from the
                   # right margin and the earliest words are what falls off
                   # the plot area when saved narrow -- exactly the "the one
                   # sentence telling the reader the figure is NOT on the OR
                   # scale is the one that gets truncated" defect (round-2
                   # acceptance finding). Left-aligning plus .mr_wrap_caption()
                   # below (which line-wraps instead of relying on one long
                   # line) fixes both the alignment and the truncation.
                   plot.caption = ggplot2::element_text(hjust = 0, colour = "grey20"))
}

# Keep long, data-derived titles inside the saved page. ggplot2 does not wrap
# title strings automatically, so a title that fits an interactive window can
# still be clipped at the right edge of a journal-sized PNG.
.mr_wrap_title <- function(title, width = 62) {
  if (is.null(title) || !nzchar(title)) return(title)
  paste(strwrap(title, width = width), collapse = "\n")
}

# The two line-based MR figures share the same compact in-panel legend. This
# keeps method labels next to the data rather than consuming a wide external
# column, while retaining reader-facing method names rather than a variable
# name such as "method".
.mr_method_legend <- function() {
  list(
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = 2, byrow = TRUE,
                                                    override.aes = list(linewidth = .6))),
    ggplot2::theme(legend.position = c(.02, .98),
                   legend.justification = c(0, 1),
                   legend.direction = "horizontal",
                   legend.text = ggplot2::element_text(size = 7),
                   legend.key.width = grid::unit(.8, "cm"),
                   legend.key.height = grid::unit(.35, "cm"),
                   legend.background = ggplot2::element_rect(fill = "white", colour = "grey80"))
  )
}

# .mr_wrap_caption(): hard-wrap a caption to a fixed character width so a
# long scale-disclosure sentence renders as several short lines instead of
# one long line ggplot2 does not wrap on its own and a narrow save can clip.
.mr_wrap_caption <- function(caption, width = 95) {
  if (is.null(caption) || !nzchar(caption)) return(caption)
  paste(strwrap(caption, width = width), collapse = "\n")
}

# --------------------------------------------------------------- scatter ----

# mr_scatter_plot(): the standard MR scatter -- one point per SNP
# (beta_exposure, beta_outcome) with both arms' 95% CI error bars, overlaid
# with the fitted line from every pooled method actually computed (a method
# with beta = NA, e.g. MR-Egger with <3 instruments, is silently omitted
# from the legend rather than drawing a line through nowhere).
mr_scatter_plot <- function(inst, fits, exposure_label = "Exposure", outcome_label = "Outcome",
                            title = NULL, caption = NULL) {
  d <- data.frame(bx = inst$beta_exposure, by = inst$beta_outcome,
                  sx = inst$se_exposure, sy = inst$se_outcome, snp = inst$snp)
  z <- stats::qnorm(0.975)

  lines <- list()
  for (nm in names(fits)) {
    f <- fits[[nm]]
    if (is.null(f) || is.null(f$beta) || is.na(f$beta)) next
    intercept <- if (identical(nm, "MR-Egger")) f$intercept else 0
    lines[[nm]] <- data.frame(method = nm, intercept = intercept, slope = f$beta)
  }
  lines_df <- if (length(lines)) do.call(rbind, lines) else
    data.frame(method = character(0), intercept = numeric(0), slope = numeric(0))

  g <- ggplot2::ggplot(d, ggplot2::aes(x = bx, y = by)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = .3) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey60", linewidth = .3) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = by - z * sy, ymax = by + z * sy),
                           colour = "grey55", width = 0, linewidth = .35) +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = bx - z * sx, xmax = bx + z * sx),
                            colour = "grey55", height = 0, linewidth = .35) +
    ggplot2::geom_point(colour = "grey20", size = 1.6)

  # Existing z*SE limits are confidence intervals, not raw SE bars.
  attr(g$layers[[3]],"medstat_confidence_interval") <- "bounds"
  attr(g$layers[[4]],"medstat_confidence_interval") <- "bounds"
  if (nrow(lines_df)) {
    g <- g + ggplot2::geom_abline(data = lines_df,
                                  ggplot2::aes(intercept = intercept, slope = slope, colour = method),
                                  linewidth = .8) +
      ggplot2::scale_colour_manual(values = MR_METHOD_COLORS[lines_df$method], breaks = lines_df$method)
  }

  g <- g +
    ggplot2::labs(x = sprintf("SNP effect on %s", exposure_label),
                 y = sprintf("SNP effect on %s", outcome_label),
                 title = .mr_wrap_title(title), caption = .mr_wrap_caption(caption)) +
    .mr_method_legend() +
    .mr_theme()
  invisible(g)
}

# ---------------------------------------------------------------- funnel ----

# mr_funnel_plot(): per-SNP Wald ratio (x) against its precision 1/se (y),
# the standard MR funnel-plot layout used to eyeball directional pleiotropy
# (asymmetric scatter around the pooled estimate). Vertical reference lines
# mark every pooled method actually computed.
mr_funnel_plot <- function(inst, fits, title = NULL, caption = NULL) {
  ratio <- inst$beta_outcome / inst$beta_exposure
  se_ratio <- abs(inst$se_outcome / inst$beta_exposure)
  d <- data.frame(ratio = ratio, precision = 1 / se_ratio, snp = inst$snp)

  refs <- list()
  for (nm in names(fits)) {
    f <- fits[[nm]]
    if (is.null(f) || is.null(f$beta) || is.na(f$beta)) next
    refs[[nm]] <- data.frame(method = nm, x = f$beta)
  }
  refs_df <- if (length(refs)) do.call(rbind, refs) else data.frame(method = character(0), x = numeric(0))

  g <- ggplot2::ggplot(d, ggplot2::aes(x = ratio, y = precision)) +
    ggplot2::geom_vline(xintercept = 0, linetype = 2, colour = "grey55", linewidth = .35) +
    ggplot2::annotate("text", x = 0, y = Inf, label = "Null effect: beta = 0",
                      vjust = 1.4, hjust = -.05, size = 2.7, colour = "grey35") +
    ggplot2::geom_point(colour = "grey20", size = 1.8, alpha = .8)
  if (nrow(refs_df)) {
    g <- g + ggplot2::geom_vline(data = refs_df, ggplot2::aes(xintercept = x, colour = method),
                                 linewidth = .8) +
      ggplot2::scale_colour_manual(values = MR_METHOD_COLORS[refs_df$method], breaks = refs_df$method)
  }
  # Use conventional mathematical IV notation rather than internal-style
  # underscore field names, while retaining an explanatory reader-facing
  # definition of the plotted quantity.
  g <- g + ggplot2::labs(x = expression(beta[IV] * " (per-SNP Wald ratio)"),
                        y = expression("1/" * SE[IV] * " (precision of the Wald ratio)"),
                        title = .mr_wrap_title(title), caption = .mr_wrap_caption(caption)) +
    .mr_method_legend() +
    .mr_theme()
  invisible(g)
}

# --------------------------------------------------------- leave-one-out ----

# mr_loo_plot(): the standard MR leave-one-out figure -- one row per SNP
# showing the IVW estimate with that SNP excluded, plus a bottom row for the
# IVW estimate using every instrument ("All SNPs"), so a single influential
# instrument shows up as a visible outlier row. `exponentiate = TRUE`
# transforms estimate + CI with exp() and moves the null line to 1 (use when
# the pooled results table is reported on the OR scale) -- both the values
# AND the reference line are derived from the same `exponentiate` flag here,
# so they cannot end up on mismatched scales.
mr_loo_plot <- function(loo_df, ivw_all, exponentiate = FALSE, effect_label = "Beta (95% CI)", title = NULL,
                        alpha = 0.05) {
  # alpha threads the same significance level Table 1 uses (round-2
  # acceptance major finding: this was hard-coded at qnorm(0.975) regardless
  # of --alpha, so a non-default --alpha run showed two different CI widths
  # for the same IVW estimate across Table 1 and this figure with no note
  # explaining why).
  z <- stats::qnorm(1 - alpha / 2)
  xf <- if (exponentiate) exp else identity
  d <- data.frame(snp = loo_df$excluded_snp, estimate = xf(loo_df$estimate),
                  ci_low = xf(loo_df$estimate - z * loo_df$se), ci_high = xf(loo_df$estimate + z * loo_df$se),
                  is_all = FALSE, stringsAsFactors = FALSE)
  d <- rbind(d, data.frame(snp = "All SNPs", estimate = xf(ivw_all$beta),
                           ci_low = xf(ivw_all$beta - z * ivw_all$se), ci_high = xf(ivw_all$beta + z * ivw_all$se),
                           is_all = TRUE, stringsAsFactors = FALSE))
  # keep "All SNPs" at the bottom, everything else in the given order above it
  d$snp <- factor(d$snp, levels = rev(d$snp))

  g <- ggplot2::ggplot(d, ggplot2::aes(x = estimate, y = snp)) +
    ggplot2::geom_vline(xintercept = if (exponentiate) 1 else 0, linetype = 2, colour = "grey40") +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = ci_low, xmax = ci_high), height = 0,
                            colour = ifelse(d$is_all, "#d1495b", "grey35")) +
    ggplot2::geom_point(ggplot2::aes(colour = is_all, shape = is_all), size = 2.2) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "grey20", `TRUE` = "#d1495b"), guide = "none") +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 18), guide = "none") +
    ggplot2::labs(x = sprintf("IVW leave-one-out %s", effect_label), y = NULL,
                 title = .mr_wrap_title(title)) +
    .mr_theme()
  invisible(g)
}

# ---------------------------------------------------------------- forest ----

# mr_forest_effect_table(): builds the tidy effect_table.R-schema table this
# module's forest figure needs -- one row per SNP's Wald ratio (delta-method
# SE = |se_outcome / beta_exposure|, the standard first-order approximation
# used for the individual-instrument row in a published MR forest plot) plus
# one "Overall" row carrying the IVW pooled estimate (drawn as forest.R's
# summary diamond). Requires effect_table.R and forest.R to already be
# source()'d by the caller (run_mr.R does this once, up front).
#
# effect_type = "OR": forest.R's ratio=TRUE mode expects the ESTIMATE
# already on the natural (exponentiated) scale, not log-odds -- so this
# function exponentiates the point estimate and CI itself when effect_type
# is "OR", the same rule mr_pooled_effect_table() follows for the main
# results table (kept consistent so the two tables never disagree on scale).
mr_forest_effect_table <- function(inst, ivw, exposure_label = "exposure", effect_type = "beta",
                                    alpha = 0.05) {
  ratio <- inst$beta_outcome / inst$beta_exposure
  se_ratio <- abs(inst$se_outcome / inst$beta_exposure)
  # alpha threads Table 1's significance level into the forest figure's CIs
  # (round-2 acceptance major finding: this was hard-coded at qnorm(0.975)).
  z <- stats::qnorm(1 - alpha / 2)
  exponentiate <- identical(effect_type, "OR")
  xf <- if (exponentiate) exp else identity

  et <- new_effect_table()
  et <- add_effect_rows(et, term = inst$snp, analysis_id = "wald_ratio", effect_type = effect_type,
                        estimate = xf(ratio), ci_low = xf(ratio - z * se_ratio), ci_high = xf(ratio + z * se_ratio),
                        n_unweighted = NA_integer_, weighted = FALSE,
                        notes = "n_unweighted not applicable: this row is a single-SNP Wald ratio (beta_outcome/beta_exposure), not a participant count.",
                        validate = FALSE)
  et <- add_effect_rows(et, term = "Overall", analysis_id = "IVW", effect_type = effect_type,
                        estimate = xf(ivw$beta), ci_low = xf(ivw$beta - z * ivw$se), ci_high = xf(ivw$beta + z * ivw$se),
                        n_unweighted = ivw$n_snp, weighted = FALSE,
                        notes = sprintf("IVW pooled estimate, %d instruments", ivw$n_snp),
                        validate = FALSE)
  et
}

# mr_forest_plot(): draws the per-SNP forest DIRECTLY with ggplot2 (does not
# call _shared/scripts/forest.R at all), same as the other three figures in
# this file. forest.R's "subgroup" preset is built for a subgroup-
# effect-modification forest and hard-codes a "Subgroup" left-column header
# plus a "P for interaction" P-value column with no caller-facing way to
# relabel either; the "multi-model"/"multi-method" presets require a `panel`
# column grouping rows into named series (models/methods), which a per-SNP
# Wald-ratio forest does not have -- neither preset fits this figure's
# actual shape, which is why this file draws it locally instead (see the
# file header comment; round-2 acceptance finding: this function was
# referenced by that comment but did not exist, and the module still called
# forest.R's "subgroup" preset with 45 rsIDs under a "Subgroup"/"P for
# interaction" header from a test that does not exist in two-sample MR).
#
# et: the table from mr_forest_effect_table() (one row per SNP + one
# "Overall" row). ratio = TRUE draws the null line at 1 (OR scale);
# FALSE draws it at 0 (beta scale) -- same convention mr_loo_plot() uses.
mr_forest_plot <- function(et, ratio = FALSE, effect_label = "beta (95% CI)", title = NULL, footnote = NULL) {
  d <- data.frame(term = et$term, estimate = et$estimate, ci_low = et$ci_low, ci_high = et$ci_high,
                  is_overall = et$analysis_id == "IVW", stringsAsFactors = FALSE)
  d$term[d$is_overall] <- "Overall IVW"
  # SNP rows keep their given (harmonised-instrument) order top-to-bottom;
  # "Overall" stays pinned at the bottom, matching mr_loo_plot()'s "All
  # SNPs" convention so a reader who has seen that figure recognises the
  # same layout here.
  d$term <- factor(d$term, levels = rev(d$term))
  digits <- if (isTRUE(ratio)) 2 else 3
  d$lbl <- sprintf(sprintf("%%.%df (%%.%df, %%.%df)", digits, digits, digits), d$estimate, d$ci_low, d$ci_high)

  rng <- range(c(d$ci_low, d$ci_high), na.rm = TRUE)
  label_x <- rng[2] + 0.04 * diff(rng)

  g <- ggplot2::ggplot(d, ggplot2::aes(x = estimate, y = term)) +
    ggplot2::geom_vline(xintercept = if (isTRUE(ratio)) 1 else 0, linetype = 2, colour = "grey40") +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = ci_low, xmax = ci_high, colour = is_overall), height = 0) +
    ggplot2::geom_point(ggplot2::aes(colour = is_overall, shape = is_overall, size = is_overall)) +
    ggplot2::scale_colour_manual(values = c(`FALSE` = "grey20", `TRUE` = unname(MR_METHOD_COLORS["IVW"])), guide = "none") +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 18), guide = "none") +
    ggplot2::scale_size_manual(values = c(`FALSE` = 1.6, `TRUE` = 2.6), guide = "none") +
    ggplot2::geom_text(ggplot2::aes(label = lbl), x = label_x, hjust = 0, size = 3, colour = "grey20") +
    # extra room on the right so the per-row "estimate (CI)" text (geom_text
    # above) never overlaps or gets clipped by the panel edge.
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.06, 0.55))) +
    ggplot2::labs(x = effect_label, y = NULL, title = .mr_wrap_title(title), caption = .mr_wrap_caption(footnote)) +
    .mr_theme()
  invisible(g)
}

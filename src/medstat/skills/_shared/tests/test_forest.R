# test_forest.R -- smoke test for forest.R, all three presets.
# ASCII only. Uses survival::nafld1 only (base package data, no network).
# Run with: Rscript test_forest.R
# Exits non-zero and prints FAIL lines on any problem; prints PASS lines and
# exits 0 when every check succeeds.

suppressPackageStartupMessages({
  library(survival)
})

here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}, error = function(e) getwd())
source(file.path(here, "..", "scripts", "forest.R"))

outdir <- file.path(here, "_out")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

failures <- character(0)
check <- function(cond, msg) {
  if (isTRUE(cond)) cat(sprintf("PASS: %s\n", msg))
  else { cat(sprintf("FAIL: %s\n", msg)); failures <<- c(failures, msg) }
}

# --------------------------------------------------------------- fixtures ----
# nafld1 is LazyData in the survival package, already visible after
# library(survival) above; a bare data(nafld1) call here only searches
# data() search path and (harmlessly, but noisily) warns "data set 'nafld1'
# not found" before falling through to the lazy-loaded object anyway.
d <- nafld1
d <- d[stats::complete.cases(d[, c("bmi", "age", "male", "futime", "status")]), ]
d$agegrp <- factor(ifelse(d$age < 60, "<60", ">=60"), levels = c("<60", ">=60"))
d$sexlab <- factor(ifelse(d$male == 1, "Male", "Female"), levels = c("Female", "Male"))

fit_hr <- function(data, covars = character(0)) {
  f <- stats::as.formula(paste("Surv(futime, status) ~ scale(bmi)",
                               if (length(covars)) paste(c("", covars), collapse = " + ") else ""))
  m <- survival::coxph(f, data = data)
  s <- summary(m)
  ci <- s$conf.int["scale(bmi)", c("lower .95", "upper .95")]
  list(est = unname(s$conf.int["scale(bmi)", "exp(coef)"]),
       lo = unname(ci[1]), hi = unname(ci[2]),
       n = s$n, events = s$nevent)
}

lrt_interaction <- function(data, byvar) {
  f0 <- stats::as.formula(sprintf("Surv(futime, status) ~ scale(bmi) + %s", byvar))
  f1 <- stats::as.formula(sprintf("Surv(futime, status) ~ scale(bmi) * %s", byvar))
  m0 <- survival::coxph(f0, data = data)
  m1 <- survival::coxph(f1, data = data)
  a <- stats::anova(m0, m1)
  a[["Pr(>|Chi|)"]][2]
}

# ----------------------------------------------------- 1) subgroup preset ----
overall <- fit_hr(d)
age_lt <- fit_hr(d[d$agegrp == "<60", ])
age_ge <- fit_hr(d[d$agegrp == ">=60", ])
sex_f  <- fit_hr(d[d$sexlab == "Female", ])
sex_m  <- fit_hr(d[d$sexlab == "Male", ])
p_age  <- lrt_interaction(d, "agegrp")
p_sex  <- lrt_interaction(d, "sexlab")

et_subgroup <- data.frame(
  analysis_id = "subgroup_bmi",
  term = c("Overall", "Age, y", "<60", ">=60", "Sex", "Female", "Male"),
  group = c(NA, "Age, y", "Age, y", "Age, y", "Sex", "Sex", "Sex"),
  estimate = c(overall$est, NA, age_lt$est, age_ge$est, NA, sex_f$est, sex_m$est),
  ci_low = c(overall$lo, NA, age_lt$lo, age_ge$lo, NA, sex_f$lo, sex_m$lo),
  ci_high = c(overall$hi, NA, age_lt$hi, age_ge$hi, NA, sex_f$hi, sex_m$hi),
  p_value = NA_real_,
  p_interaction = c(NA, p_age, NA, NA, p_sex, NA, NA),
  n_unweighted = c(overall$n, NA, age_lt$n, age_ge$n, NA, sex_f$n, sex_m$n),
  n_events = c(overall$events, NA, age_lt$events, age_ge$events, NA, sex_f$events, sex_m$events),
  stringsAsFactors = FALSE
)

fp1 <- tryCatch(
  forest_plot(et_subgroup, preset = "subgroup", ratio = TRUE,
             footnote = build_forest_footnote(
               adjustment_vars = "per-1-SD BMI (unadjusted crude model)",
               svy_design = FALSE, n_subgroups = 2),
             title = "Subgroup forest (nafld1, HR per 1-SD BMI)"),
  error = function(e) { cat("ERROR building subgroup forest: ", conditionMessage(e), "\n"); NULL })
check(!is.null(fp1) && inherits(fp1, "ms_forest"), "subgroup preset builds an ms_forest object")
check(!is.null(fp1) && all(c("overall", "header", "level") %in% fp1$row_type),
     "subgroup preset infers overall/header/level rows correctly")
# Mutation-coverage regression (audit:code M5): assert the FULL formatted
# effect-text cell, not a substring, so a CI-bound swap (ci_low<->ci_high)
# in the sprintf() call cannot pass silently.
eff_col1 <- names(fp1$data)[4]
overall_row1 <- which(fp1$row_type == "overall")[1]
check(!is.null(fp1) && identical(fp1$data[[eff_col1]][overall_row1],
                                 sprintf("%.2f (%.2f-%.2f)", overall$est, overall$lo, overall$hi)),
     "subgroup preset's Overall row effect-text cell is exactly 'estimate (ci_low-ci_high)', bounds in the documented order")

png1 <- file.path(outdir, "test_subgroup_forest.png")
if (!is.null(fp1)) {
  unlink(png1)
  save_forest(fp1, png1)
}
check(file.exists(png1) && file.info(png1)$size > 1000, "subgroup preset PNG written and non-trivial size")

# ------------------------------------------------------ 2) multi-model preset ----
m1 <- fit_hr(d)
m2 <- fit_hr(d, covars = "age")
m3 <- fit_hr(d, covars = c("age", "sexlab"))

et_model <- data.frame(
  analysis_id = "model_progression_bmi",
  term = "Per 1-SD BMI",
  panel = c("Model 1", "Model 2", "Model 3"),
  estimate = c(m1$est, m2$est, m3$est),
  ci_low = c(m1$lo, m2$lo, m3$lo),
  ci_high = c(m1$hi, m2$hi, m3$hi),
  n_unweighted = c(m1$n, m2$n, m3$n),
  n_events = c(m1$events, m2$events, m3$events),
  stringsAsFactors = FALSE
)

fp2 <- tryCatch(
  forest_plot(et_model, preset = "multi-model", ratio = TRUE,
             footnote = build_forest_footnote(
               adjustment_vars = "age, sex (added progressively across models)"),
             title = "Model 1/2/3 comparison (nafld1, HR per 1-SD BMI)"),
  error = function(e) { cat("ERROR building multi-model forest: ", conditionMessage(e), "\n"); NULL })
check(!is.null(fp2) && inherits(fp2, "ms_forest"), "multi-model preset builds an ms_forest object")
check(!is.null(fp2) && all(c("Model 1", "Model 2", "Model 3") %in% names(fp2$data)),
     "multi-model preset produces one text column per model")

png2 <- file.path(outdir, "test_multimodel_forest.png")
if (!is.null(fp2)) {
  unlink(png2)
  save_forest(fp2, png2)
}
check(file.exists(png2) && file.info(png2)$size > 1000, "multi-model preset PNG written and non-trivial size")

# ----------------------------------------------------- 3) multi-method preset ----
# Not a real PS analysis (out of scope for a smoke test); reuses the three
# fitted models above and relabels them as if they were three confounding-
# adjustment methods, purely to exercise the multi-method code path, which is
# structurally identical to multi-model (only the default legend title differs).
et_method <- et_model
et_method$panel <- c("Naive", "IPTW-like", "Fully adjusted")
et_method$analysis_id <- "ps_three_methods_bmi"

fp3 <- tryCatch(
  forest_plot(et_method, preset = "multi-method", ratio = TRUE, legend_position = "bottom",
             title = "Three-method comparison (nafld1, HR per 1-SD BMI)"),
  error = function(e) { cat("ERROR building multi-method forest: ", conditionMessage(e), "\n"); NULL })
check(!is.null(fp3) && inherits(fp3, "ms_forest"), "multi-method preset builds an ms_forest object")

png3 <- file.path(outdir, "test_multimethod_forest.png")
if (!is.null(fp3)) {
  unlink(png3)
  save_forest(fp3, png3)
}
check(file.exists(png3) && file.info(png3)$size > 1000, "multi-method preset PNG written and non-trivial size")

# ------------------------------------------------------------- 4) edge cases ----
et_bad <- data.frame(term = "x", estimate = 1)
res_bad <- tryCatch({ forest_plot(et_bad, preset = "subgroup"); "no_error" },
                    error = function(e) conditionMessage(e))
check(grepl("^MS_SCHEMA_MISMATCH", res_bad), "missing required columns raises MS_SCHEMA_MISMATCH")

res_empty <- tryCatch({ forest_plot(et_subgroup[0, ], preset = "subgroup"); "no_error" },
                      error = function(e) conditionMessage(e))
check(grepl("^MS_EMPTY_DATA", res_empty), "zero-row effect_table raises MS_EMPTY_DATA")

res_nopanel <- tryCatch({ forest_plot(et_subgroup, preset = "multi-model"); "no_error" },
                        error = function(e) conditionMessage(e))
check(grepl("^MS_SCHEMA_MISMATCH", res_nopanel), "multi-model without 'panel' column raises MS_SCHEMA_MISMATCH")

# --------------------------------------------------- 5) audit regressions ----
# .forest_panels() previously ignored the documented `label`/`row_type`
# columns entirely and always ran .infer_row_type()'s guess, which silently
# relabeled the first (and only) term as "Overall" -- test_integration.R
# itself sets fe$label <- "BMI, per 1-unit" expecting it to be honored.
et_panel_label <- data.frame(
  analysis_id = "model_progression_bmi", term = "Per 1-SD BMI",
  label = "BMI, per 1-SD", row_type = "level",
  panel = c("Model 1", "Model 2", "Model 3"),
  estimate = c(1.1, 1.2, 1.3), ci_low = c(1.0, 1.1, 1.2), ci_high = c(1.2, 1.3, 1.4),
  n_unweighted = c(1000, 1000, 1000), n_events = c(100, 100, 100),
  stringsAsFactors = FALSE)
fp_label <- tryCatch(forest_plot(et_panel_label, preset = "multi-model", ratio = TRUE),
                     error = function(e) { cat("ERROR: ", conditionMessage(e), "\n"); NULL })
check(!is.null(fp_label) && identical(fp_label$data$Subgroup[1], "BMI, per 1-SD"),
     ".forest_panels() honors a caller-supplied label instead of overwriting it with 'Overall'")

# .infer_row_type()'s "first row with no group is Overall" fallback used to
# fire even when the table has NO group column at all (a genuinely flat
# list), overwriting the first row's own term text and drawing it as a
# summary diamond.
et_flat_nogroup <- data.frame(
  term = c("BMI", "Waist circumference", "Grip strength"),
  estimate = c(1.1, 1.2, 0.9), ci_low = c(1.0, 1.1, 0.8), ci_high = c(1.2, 1.3, 1.0),
  n_unweighted = c(500L, 500L, 500L), stringsAsFactors = FALSE)
fp_flat <- tryCatch(forest_plot(et_flat_nogroup, preset = "subgroup", ratio = TRUE),
                    error = function(e) { cat("ERROR: ", conditionMessage(e), "\n"); NULL })
check(!is.null(fp_flat) && grepl("BMI", fp_flat$data$Subgroup[1], fixed = TRUE),
     "a flat effect_table with no 'group' column keeps its own term text on row 1 (not overwritten with 'Overall')")
check(!is.null(fp_flat) && !any(fp_flat$row_type == "overall"),
     "a flat effect_table with no 'group' column has no row silently promoted to row_type='overall'")

# %||% must be this file's own definition unconditionally (R >=4.4 ships a
# narrower base::%||% with the same name -- NULL-coalescing only -- and an
# exists()-guard used to skip defining this file's wider version whenever
# base's was already visible, making build_forest_footnote() behave
# differently depending on what else had been source()'d/library()'d first).
check(identical(NULL %||% "fallback", "fallback"), "%||% still coalesces NULL (base-compatible case)")
check(identical(character(0) %||% "fallback", "fallback"),
     "%||% also coalesces a zero-length argument -- base R's narrower %||% would NOT (it only checks is.null()), so this fails if the exists()-guard ever comes back and base's version wins")

# --------------------------------------- 6) regression: one-panel multi-method/model ----
# forestploter's forest() has a `length(sizes) == 1` heuristic meant for a
# scalar "use this size for every row" call. .forest_panels() always handed
# it est/lower/upper/sizes as LISTS (one element per panel) -- correct for
# np >= 2, but when there is only ONE panel level that list itself has
# length 1, so it satisfies the same length-1 check and gets silently
# corrupted into a list-of-lists via forestploter's internal
# rapply(...ifelse(is.na(x), NA, sizes)...) line. forest_plot() still BUILDS
# without error (that gtable holds lazy "makeci" grobs), and the corruption
# only surfaces when those grobs are actually drawn -- i.e. inside
# save_forest()/ggsave() (or grid.draw()) -- with
# "Error in unit(size, "char") : 'list' object cannot be coerced to type
# 'double'". Every other test in this file uses >= 2 panels for multi-model/
# multi-method, which is exactly why this escaped: this case must RENDER
# (save_forest to a real file), not just build, to catch it.
et_one_panel <- et_model[et_model$panel == "Model 1", ]
et_one_panel$panel <- "PSM"
et_one_panel$analysis_id <- "ps_one_method_bmi"

fp_one_method <- tryCatch(
  forest_plot(et_one_panel, preset = "multi-method", ratio = TRUE,
             legend_name = "Method",
             title = "Single-method forest (nafld1, HR per 1-SD BMI)"),
  error = function(e) { cat("ERROR building one-panel multi-method forest: ", conditionMessage(e), "\n"); NULL })
check(!is.null(fp_one_method) && inherits(fp_one_method, "ms_forest"),
     "one-panel multi-method preset builds an ms_forest object")

png_one_method <- file.path(outdir, "test_onepanel_multimethod_forest.png")
save_one_method_ok <- FALSE
if (!is.null(fp_one_method)) {
  unlink(png_one_method)
  save_one_method_ok <- tryCatch({ save_forest(fp_one_method, png_one_method); TRUE },
                                 error = function(e) { cat("ERROR saving one-panel multi-method forest: ", conditionMessage(e), "\n"); FALSE })
}
check(save_one_method_ok, "one-panel multi-method preset RENDERS via save_forest() without the forestploter list-coercion crash")
check(file.exists(png_one_method) && file.info(png_one_method)$size > 1000,
     "one-panel multi-method preset PNG written and non-trivial size")

# Same bug, "multi-model" preset (structurally identical code path).
et_one_panel_model <- et_one_panel
et_one_panel_model$panel <- "Model 1"
fp_one_model <- tryCatch(
  forest_plot(et_one_panel_model, preset = "multi-model", ratio = TRUE,
             title = "Single-model forest (nafld1, HR per 1-SD BMI)"),
  error = function(e) { cat("ERROR building one-panel multi-model forest: ", conditionMessage(e), "\n"); NULL })
png_one_model <- file.path(outdir, "test_onepanel_multimodel_forest.png")
save_one_model_ok <- FALSE
if (!is.null(fp_one_model)) {
  unlink(png_one_model)
  save_one_model_ok <- tryCatch({ save_forest(fp_one_model, png_one_model); TRUE },
                                error = function(e) { cat("ERROR saving one-panel multi-model forest: ", conditionMessage(e), "\n"); FALSE })
}
check(save_one_model_ok && file.exists(png_one_model) && file.info(png_one_model)$size > 1000,
     "one-panel multi-model preset also RENDERS via save_forest() (same .forest_panels() code path)")

# ------------------------------------------------- 7. forest.R change 3(a)-(e) --
cat("7. forest.R commissioned changes 3(a)-(e) (2026-08-14)\n")

# 3(a): first_col_header parameter -- default unchanged, override renames the
# left column on BOTH code paths (.forest_subgroup and .forest_panels).
fp_default_header <- tryCatch(forest_plot(et_subgroup, preset = "subgroup", ratio = TRUE),
                              error = function(e) { cat("ERROR: ", conditionMessage(e), "\n"); NULL })
check(!is.null(fp_default_header) && "Subgroup" %in% names(fp_default_header$data),
     "default first_col_header is still 'Subgroup' (byte-identical column name for existing callers)")

fp_custom_header <- tryCatch(forest_plot(et_subgroup, preset = "subgroup", ratio = TRUE,
                                         first_col_header = "Exposure category"),
                             error = function(e) { cat("ERROR: ", conditionMessage(e), "\n"); NULL })
check(!is.null(fp_custom_header) && "Exposure category" %in% names(fp_custom_header$data),
     "first_col_header= renames the left column (subgroup preset)")
check(!is.null(fp_custom_header) && !("Subgroup" %in% names(fp_custom_header$data)),
     "first_col_header= replaces, not adds to, the default 'Subgroup' name")
check(!is.null(fp_custom_header) &&
      identical(fp_custom_header$data[["Exposure category"]], fp_default_header$data[["Subgroup"]]),
     "renaming the header does not change the column's actual content")

png_custom_header <- file.path(outdir, "test_subgroup_custom_header.png")
if (!is.null(fp_custom_header)) { unlink(png_custom_header); save_forest(fp_custom_header, png_custom_header) }
check(file.exists(png_custom_header) && file.info(png_custom_header)$size > 1000,
     "first_col_header= renders successfully end to end (not just builds)")

fp_model_header <- tryCatch(forest_plot(et_model, preset = "multi-model", ratio = TRUE,
                                        first_col_header = "Exposure"),
                            error = function(e) { cat("ERROR: ", conditionMessage(e), "\n"); NULL })
check(!is.null(fp_model_header) && "Exposure" %in% names(fp_model_header$data),
     "first_col_header= also works on the multi-model/.forest_panels() code path")

# 3(b): xlab -- forwarded to forestploter, renders without error; NULL default
# (unset) leaves existing callers unaffected.
fp_xlab <- tryCatch(forest_plot(et_subgroup, preset = "subgroup", ratio = TRUE,
                                xlab = "Hazard ratio (95% CI)"),
                    error = function(e) { cat("ERROR: ", conditionMessage(e), "\n"); NULL })
check(!is.null(fp_xlab) && inherits(fp_xlab, "ms_forest"), "xlab= builds an ms_forest object without error")
png_xlab <- file.path(outdir, "test_subgroup_xlab.png")
if (!is.null(fp_xlab)) { unlink(png_xlab); save_forest(fp_xlab, png_xlab) }
check(file.exists(png_xlab) && file.info(png_xlab)$size > 1000, "xlab= renders successfully end to end")

# 3(c) FIX: .auto_xlim() must include the null value (1 ratio / 0 difference)
# even when every CI lies on one side of it -- gate-flagged wrong on real
# propensity-score HR forests (every HR > 1: x-axis never reached 1, the
# dashed ref_line=1 was unreadable/clipped at the edge).
et_all_above_null <- data.frame(
  analysis_id = "ps_all_positive", term = c("Overall", "Group A", "Group B"),
  estimate = c(1.8, 2.1, 1.5), ci_low = c(1.4, 1.6, 1.1), ci_high = c(2.3, 2.8, 2.0),
  n_unweighted = c(500L, 250L, 250L), stringsAsFactors = FALSE)
xlim_above <- .auto_xlim(et_all_above_null$ci_low, et_all_above_null$ci_high, ratio = TRUE)
check(!is.null(xlim_above) && xlim_above[1] <= 1 && xlim_above[2] >= 1,
     sprintf(".auto_xlim() includes the null value (1) when every CI lies entirely above it -- xlim = [%.4f, %.4f]",
            xlim_above[1], xlim_above[2]))

et_all_below_null <- et_all_above_null
et_all_below_null[c("estimate", "ci_low", "ci_high")] <- lapply(
  et_all_below_null[c("estimate", "ci_low", "ci_high")], function(x) 1 / x)
xlim_below <- .auto_xlim(et_all_below_null$ci_low, et_all_below_null$ci_high, ratio = TRUE)
check(!is.null(xlim_below) && xlim_below[1] <= 1 && xlim_below[2] >= 1,
     sprintf(".auto_xlim() includes the null value (1) when every CI lies entirely below it -- xlim = [%.4f, %.4f]",
            xlim_below[1], xlim_below[2]))

et_diff_all_positive <- data.frame(ci_low = c(0.5, 1.2), ci_high = c(0.9, 1.6))
xlim_diff <- .auto_xlim(et_diff_all_positive$ci_low, et_diff_all_positive$ci_high, ratio = FALSE)
check(!is.null(xlim_diff) && xlim_diff[1] <= 0 && xlim_diff[2] >= 0,
     sprintf(".auto_xlim() includes the null value (0) on the difference scale when every CI is positive -- xlim = [%.4f, %.4f]",
            xlim_diff[1], xlim_diff[2]))

et_straddles <- data.frame(ci_low = c(0.8, 0.9), ci_high = c(1.3, 1.2))
xlim_straddle <- .auto_xlim(et_straddles$ci_low, et_straddles$ci_high, ratio = TRUE)
check(!is.null(xlim_straddle) && xlim_straddle[1] <= 1 && xlim_straddle[2] >= 1,
     ".auto_xlim() still includes the null value when the data already straddles it (fix does not break the normal case)")

fp_all_above <- tryCatch(
  forest_plot(et_all_above_null, preset = "subgroup", ratio = TRUE,
             title = "All-CIs-above-null forest (auto_xlim null-inclusion fix, end to end)"),
  error = function(e) { cat("ERROR: ", conditionMessage(e), "\n"); NULL })
check(!is.null(fp_all_above) && inherits(fp_all_above, "ms_forest"),
     "forest_plot() on a table where every CI is above the null builds without error")
png_all_above <- file.path(outdir, "test_all_above_null_forest.png")
if (!is.null(fp_all_above)) { unlink(png_all_above); save_forest(fp_all_above, png_all_above) }
check(file.exists(png_all_above) && file.info(png_all_above)$size > 1000,
     "forest_plot() on a table where every CI is above the null renders successfully end to end")

# 3(d) FIX: title top padding scales with base_size (title row is the
# topmost row of the whole gtable -- its own padding is the ONLY margin to
# the physical canvas edge). Pin the actual row height forest_plot()
# allocates against the documented formula max(4, (base_size+3)*0.35)mm +
# grobHeight -- grobHeight is deterministic given the same device/fontsize/
# fontface, so this checks real behaviour, not just a restatement of the
# source.
check(max(4, (1 + 3) * 0.35) == 4,
     "title padding formula floor: a tiny base_size still gets at least the old fixed 4mm")
check(max(4, (10 + 3) * 0.35) > 4,
     "title padding formula at base_size=10 (this suite's own default) is MORE generous than the old fixed 4mm -- the actual clipping fix")

dev_opened_here <- grDevices::dev.cur() == 1L
if (dev_opened_here) grDevices::pdf(NULL)
title_txt <- "Figure 1. Regression check title"
for (bs in c(10, 16)) {
  title_grob <- grid::textGrob(title_txt, gp = grid::gpar(fontsize = bs + 3, fontface = "bold"))
  expected_margin_mm <- max(4, (bs + 3) * 0.35)
  # descender allowance (title row = top_margin + grobHeight + bottom_allowance; see .finalize_forest())
  desc_mm <- grid::convertHeight(grid::grobDescent(title_grob), "mm", valueOnly = TRUE)
  expected_bottom_mm <- max(1.5, desc_mm, (bs + 3) * 0.2)
  expected_h_mm <- grid::convertHeight(grid::grobHeight(title_grob), "mm", valueOnly = TRUE) + expected_margin_mm + expected_bottom_mm
  fp_title_bs <- forest_plot(et_subgroup, preset = "subgroup", ratio = TRUE, base_size = bs, title = title_txt)
  actual_h_mm <- grid::convertHeight(fp_title_bs$plot$heights[1], "mm", valueOnly = TRUE)  # title row = row 1 (pos=0 insertion)
  check(isTRUE(all.equal(actual_h_mm, expected_h_mm, tolerance = 1e-4)),
       sprintf("title row height at base_size=%d matches the scaled-padding formula (expected %.4fmm, got %.4fmm)",
              bs, expected_h_mm, actual_h_mm))
}
if (dev_opened_here) invisible(grDevices::dev.off())

# 3(e): build_forest_footnote(extra_note=) appends one free-text line as the
# true final line -- generalizes the meta/competing-risks/dose-response
# per-domain footnote requests into one parameter instead of a per-domain
# branch. Independent of the pre-existing extra= (a character VECTOR,
# assoc-workflow's survey_design_note() call site).
fn_extra_note <- build_forest_footnote(adjustment_vars = "age, sex", extra_note = "I^2 = 42% (moderate heterogeneity).")
fn_extra_note_lines <- strsplit(fn_extra_note, "\n", fixed = TRUE)[[1]]
check(identical(fn_extra_note_lines[length(fn_extra_note_lines)], "I^2 = 42% (moderate heterogeneity)."),
     "build_forest_footnote(extra_note=) appends its text as the final line")

fn_both <- build_forest_footnote(adjustment_vars = "age, sex", extra = c("Extra line 1", "Extra line 2"),
                                 extra_note = "Final note.")
fn_both_lines <- strsplit(fn_both, "\n", fixed = TRUE)[[1]]
check(identical(fn_both_lines[length(fn_both_lines)], "Final note."),
     "extra_note comes after extra= when both are supplied (extra_note is always the true last line)")
check(any(fn_both_lines == "Extra line 1") && any(fn_both_lines == "Extra line 2"),
     "the pre-existing extra= parameter is unaffected by adding extra_note=")

# Regression (topic cd6f0a8d, 2026-10-15): a sparse subgroup whose OR lower
# bound is 0 aborted the whole figure ("should be larger than 0" on the log
# axis). The row's CI is now left undrawn, its numbers stay in the text column.
et_zero <- et_subgroup
et_zero$ci_low[et_zero$term == "Male"] <- 0
fp_zero <- tryCatch(forest_plot(et_zero, preset = "subgroup", ratio = TRUE),
                    error = function(e) { cat("ERROR zero-lower forest: ", conditionMessage(e), "\n"); NULL })
check(!is.null(fp_zero) && inherits(fp_zero, "ms_forest"),
      "subgroup forest builds when one row's ratio CI lower bound is 0")
male_txt <- if (is.null(fp_zero)) "" else fp_zero$data[[4]][et_zero$term == "Male"]
check(grepl("(0.00-", male_txt, fixed = TRUE),
      "the undrawn row keeps its numbers (lower bound 0.00) in the effect column")
png_zero <- file.path(outdir, "forest_zero_lower.png")
ok_zero <- tryCatch({ save_forest(fp_zero, png_zero); TRUE }, error = function(e) FALSE)
check(ok_zero && file.exists(png_zero), "zero-lower subgroup forest saves to PNG")

fn_no_extra_note <- build_forest_footnote(adjustment_vars = "age, sex")
check(!grepl("NA\\s*$", fn_no_extra_note),
     "extra_note=NULL (default) adds nothing -- no literal 'NA' text leaks into the footnote")
fn_na_extra_note <- build_forest_footnote(adjustment_vars = "age, sex", extra_note = NA_character_)
check(identical(fn_na_extra_note, fn_no_extra_note),
     "extra_note=NA behaves identically to extra_note=NULL (both coalesce via %||%, matching custom_method_text's own pattern)")

# ------------------------------------------------------------------ summary ----
cat("\n")
if (length(failures)) {
  cat(sprintf("%d check(s) FAILED:\n", length(failures)))
  for (m in failures) cat(" - ", m, "\n")
  quit(status = 1)
} else {
  
# Regression: building a forest plot must not open the default device and leave
# an Rplots.pdf in the process working directory (forestploter measures grobs
# on the current device; forest_plot() now supplies pdf(NULL) when headless).
if (file.exists("Rplots.pdf")) file.remove("Rplots.pdf")
while (grDevices::dev.cur() != 1L) grDevices::dev.off()
invisible(forest_plot(et_subgroup, preset = "subgroup"))
stopifnot(`forest_plot leaked Rplots.pdf` = !file.exists("Rplots.pdf"))
cat("[ok] forest_plot leaves no stray Rplots.pdf
")

cat("All checks passed.\n")
  quit(status = 0)
}

#!/usr/bin/env Rscript
# run_smoke_test.R -- end-to-end smoke test for cpm-pipeline. ASCII only
# (CONVENTIONS.md sec 2). Must be runnable from ANY working directory (locates
# itself via commandArgs, never relies on getwd() to find run_cpm.R) and must
# not leak Rplots.pdf into the caller's cwd (CONVENTIONS.md's graphics-device-
# hygiene rules).
#
# Scenario A (prognostic/Cox): survival::rotterdam as the development cohort,
# survival::gbsg as an external validation cohort -- the standard
# development/external-validation pair in this literature (P2 sec 0.3), both
# shipped inside the `survival` package (no download needed).
# Scenario B (diagnostic/logistic): the same rotterdam data, collapsed to a
# 5-year binary outcome, exercising the code path Scenario A does not touch
# (rms::lrm instead of rms::cph, no time/horizon, no units() land mine).
#
# Run from anywhere:
#   Rscript path/to/cpm-pipeline/tests/run_smoke_test.R

cwd0 <- getwd()  # captured before anything else runs, for the Rplots.pdf check at the very end

here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}, error = function(e) getwd())
module_dir <- normalizePath(file.path(here, ".."))
run_cpm <- normalizePath(file.path(module_dir, "scripts", "run_cpm.R"), mustWork = TRUE)

ok <- TRUE
n_pass <- 0L; n_fail <- 0L
fail <- function(msg) { cat("FAIL:", msg, "\n"); ok <<- FALSE; n_fail <<- n_fail + 1L }
pass <- function(msg) { cat("pass:", msg, "\n"); n_pass <<- n_pass + 1L }
must_exist <- function(path, label) {
  if (file.exists(path)) pass(sprintf("%s exists (%s)", label, path)) else fail(sprintf("%s MISSING (%s)", label, path))
}
assert_png_is_opaque <- function(path, label) {
  if (!file.exists(path)) {
    fail(sprintf("%s MISSING (%s)", label, path))
  } else if (requireNamespace("png", quietly = TRUE)) {
    img <- tryCatch(png::readPNG(path), error = function(e) NULL)
    if (is.null(img)) {
      fail(sprintf("%s could not be read with png::readPNG()", label))
    } else if (length(dim(img)) == 3L && dim(img)[3] >= 4L && any(img[, , 4] < 1 - 1e-8)) {
      fail(sprintf("%s has transparent or semi-transparent pixels", label))
    } else {
      pass(sprintf("%s is fully opaque", label))
    }
  } else if (requireNamespace("magick", quietly = TRUE)) {
    rgba <- tryCatch(magick::image_data(magick::image_read(path), channels = "rgba"), error = function(e) NULL)
    if (is.null(rgba) || length(dim(rgba)) != 3L || any(as.integer(rgba[4, , ]) != 255L)) {
      fail(sprintf("%s is not fully opaque according to magick", label))
    } else {
      pass(sprintf("%s is fully opaque", label))
    }
  } else {
    cat("note:", label, "opacity check skipped (png and magick are unavailable)\n")
  }
}

work <- tempfile("cpm-smoke-")
dir.create(work)
cat("work dir:", work, "\n")

suppressPackageStartupMessages(library(survival))

# --------------------------------------------------------- build test data --
rot <- survival::rotterdam
rot$rfs <- pmax(rot$recur, rot$death)
rot$rfstime <- with(rot, ifelse(recur == 1, rtime, dtime)) / 365.25
# "G"-prefixed, not a bare 2/3 factor level: cpm_read_data() round-trips
# every input through utils::write.csv()/read.csv() exactly as a real CLI
# invocation would (this smoke test writes dev_csv to disk and lets
# run_cpm.R read it back, rather than passing the in-memory data.frame
# directly). A factor whose levels are the plain digit strings "2"/"3"
# writes to CSV as unquoted 2/3 and read.csv() (stringsAsFactors=FALSE, per
# cpm_read_data()'s own na.strings handling) then infers an INTEGER column
# on read-back, silently losing the categorical/factor-ness -- caught by
# hand: grade_c came back as class "integer" after the round trip, so
# rms::cph() fit it as a continuous predictor (coefficient name "grade_c",
# no "=<level>" suffix) and the factor-dummy --labels regression check
# below (grade_c="Tumour grade") could never actually exercise the
# "<var>=<level>" code path it exists to test. A non-numeric level string
# survives the same round trip as class "character", which rms::cph()
# still auto-factors when fitting (verified by hand), giving the intended
# "grade_c=G3"-style dummy coefficient name.
rot$grade_c <- factor(paste0("G", rot$grade))
dev_csv <- file.path(work, "rotterdam.csv")
utils::write.csv(rot, dev_csv, row.names = FALSE)

gb <- survival::gbsg
gb$rfs <- gb$status
gb$rfstime <- gb$rfstime / 365.25
# survival::rotterdam's own `grade` column only ever takes the values 2/3
# (verified by hand: table(rotterdam$grade) has zero grade-1 rows), but
# survival::gbsg's `grade` column takes 1/2/3 -- fitting grade_c=factor(grade)
# on the DEVELOPMENT (rotterdam) data therefore captures only levels "2"/"3",
# and handing the fitted model gbsg rows with grade==1 for external validation
# makes rms::predictrms() hard-stop with "Values in grade_c not in 2 3" (a
# genuine out-of-training-level predictor value, not one of the findings this
# fixer pass addresses -- this module correctly refuses to extrapolate a
# factor predictor to a level it never saw). Restricting the external cohort
# to the SAME two grade levels the model was trained on keeps this smoke test
# exercising the external-validation code path without hitting that separate,
# genuine data-compatibility problem; a real analyst mixing these two cohorts
# would need to recode/exclude the mismatched level by hand, the same way.
gb <- gb[gb$grade %in% c(2, 3), , drop = FALSE]
gb$grade_c <- factor(paste0("G", gb$grade))
ext_csv <- file.path(work, "gbsg.csv")
utils::write.csv(gb, ext_csv, row.names = FALSE)

predictors <- "age,meno,grade_c,nodes,pgr,er"

# =============================================================================
# Direct unit checks (no subprocess) -- cpm_core.R can be sourced standalone
# (it defines its own %||% and does not depend on _shared having been
# sourced first), so these are fast, in-process regression checks for two
# fixes that are otherwise hard to pin down from end-to-end CLI output alone.
# =============================================================================
cat("\n=== Direct unit checks: cpm_core.R ===\n")
core_r <- normalizePath(file.path(module_dir, "scripts", "cpm_core.R"), mustWork = TRUE)
suppressPackageStartupMessages(source(core_r))
# cpm_report.R is also sourced directly (not just exercised end-to-end via
# run_cpm.R below): the .cpm_lbl() unit check further down calls it in-
# process, and this file defines no top-level side effects on its own (only
# function definitions -- cpm_register_templates() is a function, not run at
# source time), so it is safe to source standalone without _shared/
# report_engine.R also being loaded first for the .cpm_lbl() check below --
# but the cpm.results.dca template-formatting check further down DOES call
# fill(), which lives in _shared/scripts/report_engine.R (fmt_num()/oxford()
# in render_md.R), so both are sourced here too, followed by
# cpm_register_templates() (declares "cpm.results.dca" et al.) exactly as
# run_cpm.R itself does at startup.
report_r <- normalizePath(file.path(module_dir, "scripts", "cpm_report.R"), mustWork = TRUE)
shared_scripts <- normalizePath(file.path(module_dir, "..", "_shared", "scripts"), mustWork = TRUE)
suppressPackageStartupMessages({
  source(file.path(shared_scripts, "report_engine.R"))
  source(file.path(shared_scripts, "render_md.R"))
  source(report_r)
})
cpm_register_templates()

# cpm_dca_ylim(): must CLIP to a small negative floor, never expand to a
# Treat-All tail that has gone strongly negative -- the exact failure mode
# reported on this module's own acceptance run (the y-axis expanding to
# about -95, flattening the Model curve onto zero).
dca_bug_df <- data.frame(
  row_kind = c("Model", "Model", "Model", "Treat All", "Treat All", "Treat All", "Treat None", "Treat None"),
  net_benefit = c(0.045, 0.02, -0.001, 0.043, -0.5, -95.3, 0, 0))
ylim_fixed <- cpm_dca_ylim(dca_bug_df)
if (identical(length(ylim_fixed), 2L) && ylim_fixed[1] > -1 && ylim_fixed[1] <= -0.05) {
  pass(sprintf("cpm_dca_ylim(): lower bound (%.3f) is a small fixed floor, not expanded to the Treat-All tail (-95.3)", ylim_fixed[1]))
} else fail(sprintf("cpm_dca_ylim(): lower bound %s incorrectly expanded toward a large negative Treat-All value", paste(ylim_fixed, collapse = ",")))
if (ylim_fixed[2] > 0 && ylim_fixed[2] < 1) {
  pass(sprintf("cpm_dca_ylim(): upper bound (%.3f) is a sane margin above the Model curve's own max, not the Treat-All tail", ylim_fixed[2]))
} else fail(sprintf("cpm_dca_ylim(): upper bound %s is not sane", ylim_fixed[2]))

# cpm_suppression_scan()'s magnitude/precision floor (CPM-03): a sign flip
# between two coefficients that are BOTH indistinguishable from zero (this
# module's own acceptance finding: marginal=5.8e-05, conditional=-6.7e-06,
# a "sign flip" between two numerically-zero estimates) must NOT flag, while
# a genuine, well-estimated suppression signature still must.
set.seed(20250813)
n_supp <- 500
noise_only <- rnorm(n_supp, sd = 1)          # pure noise, no relationship to y at all
x2 <- rnorm(n_supp)
x1 <- 0.85 * x2 + rnorm(n_supp, sd = 0.3)    # x1, x2 correlated
y_lp <- 1.2 * x1 - 1.5 * x2                  # TRUE effect of x1 is positive and real,
supp_dat <- data.frame(                      # but x2 suppresses/reverses it marginally
  y = rbinom(n_supp, 1, stats::plogis(y_lp)),
  noise_only = noise_only, x1 = x1, x2 = x2)
scan <- cpm_suppression_scan(supp_dat, c("noise_only", "x1", "x2"), "diagnostic", NULL, "y")
if (!is.null(scan$above_precision_floor)) {
  pass("cpm_suppression_scan(): result carries an above_precision_floor column (magnitude/precision floor is implemented)")
} else fail("cpm_suppression_scan(): no above_precision_floor column -- magnitude/precision floor missing")
if (isTRUE(!scan$flagged[scan$predictor == "noise_only"])) {
  pass("cpm_suppression_scan(): a pure-noise predictor (both betas near zero) is not flagged")
} else fail("cpm_suppression_scan(): a pure-noise predictor was flagged -- magnitude/precision floor not effective")
if (isTRUE(scan$flagged[scan$predictor == "x1"])) {
  pass("cpm_suppression_scan(): a genuine, well-estimated suppression signature (x1) is still flagged")
} else fail(sprintf("cpm_suppression_scan(): the genuine suppression signature (x1) was NOT flagged (marginal=%.4f, conditional=%.4f)",
                    scan$marginal_beta[scan$predictor == "x1"], scan$conditional_beta[scan$predictor == "x1"]))

# cpm_univariable_screen() (task=diagnostic, glm path): must return the
# PREDICTOR's own Wald P, not the (Intercept) row's -- the acceptance
# blocker (which.max(abs(cf[,1])) picking the intercept row on 5 of 6
# predictors in the original probe). Built with a real suppressor (x1/x2
# correlated, TRUE x1 effect real but weak-ish marginally) plus two pure
# noise columns, mirroring probe_uni.R's own data shape.
set.seed(20250813)
n_uni <- 400
ux1 <- rnorm(n_uni); ux2 <- rnorm(n_uni)
unoise1 <- rnorm(n_uni); unoise2 <- rnorm(n_uni)
uni_dat <- data.frame(
  y = rbinom(n_uni, 1, stats::plogis(0.3 * ux1 - 0.1 * ux2)),
  x1 = ux1, x2 = ux2, noise1 = unoise1, noise2 = unoise2)
uni_true_p <- vapply(c("x1", "x2", "noise1", "noise2"), function(p) {
  f <- stats::as.formula(sprintf("y ~ %s", p))
  s <- summary(stats::glm(f, data = uni_dat, family = stats::binomial()))
  unname(s$coefficients[p, 4])
}, numeric(1))
uni_out <- cpm_univariable_screen(uni_dat, c("x1", "x2", "noise1", "noise2"), "diagnostic", NULL, "y", alpha = 0.20)
uni_match <- all(abs(uni_out$p_value[match(names(uni_true_p), uni_out$predictor)] - uni_true_p) < 1e-9)
if (uni_match) {
  pass("cpm_univariable_screen(): task=diagnostic returns each predictor's OWN Wald P, not the (Intercept) row's")
} else fail(sprintf("cpm_univariable_screen(): P values do not match summary(glm())'s own predictor row -- engine=%s ; true=%s",
                    paste(round(uni_out$p_value, 6), collapse = ","), paste(round(uni_true_p, 6), collapse = ",")))

# cpm_moderate_calibration_km(): the plotted confidence band must be built
# from KM's own std.err (survival scale, then flipped to risk), not from
# rms::calibrate()'s Lower/Upper (CI on the bootstrap-corrected CALIBRATION
# ERROR, a different quantity) -- the acceptance blocker where 19/19 rows
# failed to contain their own plotted point and 17/19 upper bounds exceeded
# probability 1.0.
cal_test_dat <- rot
cal_test_dat$grade_c <- factor(cal_test_dat$grade)
cal_test_dat <- cpm_apply_time_unit(cal_test_dat, "rfstime", "Year")
suppressWarnings(cpm_set_datadist(cal_test_dat))
cal_fit <- rms::cph(survival::Surv(rfstime, rfs) ~ age + meno + grade_c + nodes + pgr + er,
                    data = cal_test_dat, x = TRUE, y = TRUE, surv = TRUE, time.inc = 5)
cal_km <- cpm_moderate_calibration_km(cal_fit, "rfstime", "rfs", 5, m = 150, B = 40, alpha = 0.05)
if (!is.null(cal_km) && nrow(cal_km) > 0) {
  contains <- cal_km$observed >= cal_km$lower - 1e-9 & cal_km$observed <= cal_km$upper + 1e-9
  if (all(contains)) {
    pass(sprintf("cpm_moderate_calibration_km(): the plotted point falls inside its own band in all %d groups", nrow(cal_km)))
  } else fail(sprintf("cpm_moderate_calibration_km(): plotted point falls OUTSIDE its own band in %d/%d groups", sum(!contains), nrow(cal_km)))
  if (all(cal_km$upper <= 1 + 1e-9) && all(cal_km$lower >= -1e-9)) {
    pass("cpm_moderate_calibration_km(): band stays within [0,1] on the risk scale (never runs past probability 1.0)")
  } else fail(sprintf("cpm_moderate_calibration_km(): band exceeds [0,1] -- max upper=%.4f, min lower=%.4f", max(cal_km$upper), min(cal_km$lower)))
} else fail("cpm_moderate_calibration_km(): returned NULL/empty on a well-behaved fit -- cannot check the band")

# WP-F3.6: the diagnostic (loess) calibration band follows --alpha instead of a literal 1.96.
set.seed(36)
f36_p <- stats::runif(600, 0.05, 0.9); f36_y <- stats::rbinom(600, 1, f36_p)
f36_95 <- cpm_moderate_calibration(f36_p, f36_y)
f36_90 <- cpm_moderate_calibration(f36_p, f36_y, alpha = 0.10)
f36_99 <- cpm_moderate_calibration(f36_p, f36_y, alpha = 0.01)
f36_hw <- function(d, z) {   # half-width / se - z on the rows the [0,1] clipping did not touch
  keep <- d$observed - z * d$se > 0 & d$observed + z * d$se < 1
  c(0, (d$upper - d$lower)[keep] / (2 * d$se[keep]) - z)
}
if (all(abs(f36_hw(f36_95, stats::qnorm(0.975))) < 1e-9)) pass("WP-F3.6: loess band half-width = qnorm(0.975) * se at the default alpha") else fail("WP-F3.6: loess band at alpha 0.05 is not qnorm(0.975) * se")
if (all(abs(f36_hw(f36_90, stats::qnorm(0.95))) < 1e-9) && all(abs(f36_hw(f36_99, stats::qnorm(0.995))) < 1e-9)) pass("WP-F3.6: loess band half-width follows alpha (0.10 -> 1.645, 0.01 -> 2.576), not a literal 1.96") else fail("WP-F3.6: loess band half-width does not follow alpha")

# cpm_nomogram_fidelity(): must be sensitive to --nomogram-nint for a model
# with a genuinely non-linear (spline) term -- the acceptance blocker where
# max error was IDENTICAL (0.09995) at nint=10/50/200/1000 because fidelity
# read off through the small, deliberately nint-INDEPENDENT outcome-axis
# label grid instead of the nint-dependent predictor/lp axes.
fid_fit <- rms::cph(survival::Surv(rfstime, rfs) ~ rms::rcs(age, 4) + meno + grade_c + nodes + pgr + er,
                    data = cal_test_dat, x = TRUE, y = TRUE, surv = TRUE, time.inc = 5)
fid_preds <- c("age", "meno", "grade_c", "nodes", "pgr", "er")
fid_err_by_nint <- vapply(c(10, 200), function(ni) {
  nom_i <- cpm_nomogram(fid_fit, cal_test_dat, "prognostic", horizon = 5, nint = ni, time_unit = "Year")
  f_i <- cpm_nomogram_fidelity(nom_i, fid_fit, cal_test_dat, "prognostic", fid_preds, horizon = 5, primary_horizon = 5)
  f_i$max_error
}, numeric(1))
if (fid_err_by_nint[1] > fid_err_by_nint[2] + 1e-6) {
  pass(sprintf("cpm_nomogram_fidelity(): max error DECREASES as --nomogram-nint rises on a spline term (nint=10: %.5f > nint=200: %.5f)", fid_err_by_nint[1], fid_err_by_nint[2]))
} else fail(sprintf("cpm_nomogram_fidelity(): max error did not decrease with nint on a spline model (nint=10: %.5f ; nint=200: %.5f) -- still insensitive to --nomogram-nint", fid_err_by_nint[1], fid_err_by_nint[2]))

# .cpm_fun_at_grid(): the outcome-axis label grid must BRACKET the model's
# own full predicted range, not just pretty()'s "nice" breaks -- the
# acceptance major where predicted range [0.2194, 0.9742] printed as labels
# 0.2..0.9, leaving 78.2% of analytic-sample subjects outside the printed
# axis range (silently clamped by approx(rule=2)).
fun_at_grid <- .cpm_fun_at_grid(c(0.2194, 0.35, 0.5, 0.65, 0.8, 0.9742))
if (!is.null(fun_at_grid) && min(fun_at_grid) <= 0.2194 + 1e-9 && max(fun_at_grid) >= 0.9742 - 1e-9) {
  pass(sprintf(".cpm_fun_at_grid(): brackets the full predicted range [0.2194, 0.9742] (grid: [%.4f, %.4f])", min(fun_at_grid), max(fun_at_grid)))
} else fail(sprintf(".cpm_fun_at_grid(): does not bracket the predicted range -- grid is [%s]", paste(fun_at_grid, collapse = ", ")))

# cpm_nomogram_fidelity(primary_horizon=): the read-off fidelity audit must
# be keyed to --primary-horizon, not silently pinned to horizon[1] -- the
# acceptance major where a run with --primary-horizon 5 had its fidelity
# audited on the 1-year axis instead. On a Cox model, the risk surface (and
# so the read-off error) genuinely differs by evaluation horizon, so
# auditing at horizon 1 vs horizon 5 on the SAME nomogram object must give
# a different max_error whenever primary_horizon actually drives the choice.
# nint deliberately LOW (10, not the module's own default of 50) for this
# specific comparison: at nint=50 this fit's own discretization error is
# already near the floating-point floor at BOTH horizons (verified by hand:
# ~1e-16 either way, i.e. no real signal to compare), so a coarser grid is
# needed to get a measurable, horizon-dependent max_error to compare against.
nom_multi <- cpm_nomogram(fid_fit, cal_test_dat, "prognostic", horizon = c(1, 5), nint = 10, time_unit = "Year")
fid_h1 <- cpm_nomogram_fidelity(nom_multi, fid_fit, cal_test_dat, "prognostic", fid_preds, horizon = c(1, 5), primary_horizon = 1)
fid_h5 <- cpm_nomogram_fidelity(nom_multi, fid_fit, cal_test_dat, "prognostic", fid_preds, horizon = c(1, 5), primary_horizon = 5)
if (abs(fid_h1$max_error - fid_h5$max_error) > 1e-9 || abs(fid_h1$mean_error - fid_h5$mean_error) > 1e-9) {
  pass(sprintf("cpm_nomogram_fidelity(primary_horizon=): auditing at horizon 1 (max=%.5f) vs horizon 5 (max=%.5f) gives DIFFERENT numbers -- keyed to --primary-horizon, not hard-pinned to horizon[1]", fid_h1$max_error, fid_h5$max_error))
} else fail("cpm_nomogram_fidelity(primary_horizon=): identical results at horizon 1 vs horizon 5 -- may still be ignoring --primary-horizon")
# Default (primary_horizon omitted) must fall back to horizon[1], matching
# the documented %||% default, not error or silently pick a different one.
fid_default <- cpm_nomogram_fidelity(nom_multi, fid_fit, cal_test_dat, "prognostic", fid_preds, horizon = c(1, 5))
if (identical(fid_default$max_error, fid_h1$max_error)) {
  pass("cpm_nomogram_fidelity(): primary_horizon omitted falls back to horizon[1] (documented default)")
} else fail("cpm_nomogram_fidelity(): primary_horizon omitted did not fall back to horizon[1]")

# cpm.results.dca template: a floating-point-zero net benefit must render in
# fixed notation, never scientific -- the acceptance major
# ("-3.469e-18 at the upper bound" in a drafted Results sentence).
dca_zero_sentence <- fill("cpm.results.dca", list(
  lo = 0.05, hi = 0.50, nb_lo = 0.09844, nb_hi = -3.469e-18,
  nb_lo_all = 0.02, nb_hi_all = -0.5, nb_mid = 0.05, mid = 0.275, tp100 = 5))
# Scientific-notation pattern requires a DIGIT immediately before "e" (not
# just any "e-" substring -- ordinary English text is full of "e-" inside
# hyphenated words like "false-positive", which a naive grepl("e-", ...)
# incorrectly flags).
if (!grepl("[0-9]e[+-][0-9]", dca_zero_sentence) && grepl("-0.0000", dca_zero_sentence, fixed = TRUE)) {
  pass("cpm.results.dca template: a floating-point-zero net benefit (-3.469e-18) renders as fixed '-0.0000', not scientific notation")
} else fail(sprintf("cpm.results.dca template: scientific notation leaked into the drafted sentence -- %s", dca_zero_sentence))

# .cpm_predictor_grid()/cpm_nomogram(label_predictor_axes=TRUE): the PLOTTED
# continuous predictor axis must be a small legible grid, decoupled from
# nint -- the acceptance major where a continuous axis at nint=50 rendered
# as a solid, unlabelled tick smear (e.g. 67 points on the "age" axis).
nom_dense <- cpm_nomogram(cal_fit, cal_test_dat, "prognostic", horizon = 5, nint = 50, time_unit = "Year")
nom_sparse <- cpm_nomogram(cal_fit, cal_test_dat, "prognostic", horizon = 5, nint = 50, time_unit = "Year", label_predictor_axes = TRUE)
n_dense_age <- length(nom_dense[["age"]]$age)
n_sparse_age <- length(nom_sparse[["age"]]$age)
if (n_sparse_age < n_dense_age && n_sparse_age <= 10) {
  pass(sprintf("cpm_nomogram(label_predictor_axes=TRUE): 'age' axis is a small legible grid (%d points) vs the dense default (%d points)", n_sparse_age, n_dense_age))
} else fail(sprintf("cpm_nomogram(label_predictor_axes=TRUE): 'age' axis has %d points (dense default has %d) -- predictor-axis label grid not applied", n_sparse_age, n_dense_age))

# .cpm_lbl(): a factor-dummy coefficient name from rms ("<var>=<level>",
# e.g. "grade_c=3") must pick up a --labels entry for the VARIABLE part,
# keeping the "=<level>" suffix -- previously only an exact whole-term match
# worked, so a labelled factor's dummy rows kept the raw column name.
lbl_map <- c(grade_c = "Tumour grade", age = "Age at diagnosis, years")
lbl_out <- .cpm_lbl(c("age", "grade_c=3", "grade_c=2", "nodes"), lbl_map)
if (identical(lbl_out, c("Age at diagnosis, years", "Tumour grade=3", "Tumour grade=2", "nodes"))) {
  pass("cpm_lbl(): factor-dummy term 'grade_c=3' picks up the --labels entry for 'grade_c', keeping '=3'")
} else fail(sprintf("cpm_lbl(): factor-dummy label substitution wrong -- got %s", paste(lbl_out, collapse = " | ")))

# cpm_cal_slope(): must return list(slope, se) so a caller can build a real
# CI, not a bare numeric with the SE silently discarded (acceptance major:
# external calibration_slope had ci_low/ci_high = NA in performance.csv).
slope_test_dat <- gb
slope_test_dat$grade_c <- factor(slope_test_dat$grade)
slope_test_dat <- cpm_apply_time_unit(slope_test_dat, "rfstime", "Year")
slope_lp <- cpm_lp(cal_fit, newdata = slope_test_dat)
slope_res <- cpm_cal_slope("prognostic", slope_lp, slope_test_dat, time_var = "rfstime", event_var = "rfs")
if (is.list(slope_res) && is.numeric(slope_res$slope) && is.numeric(slope_res$se) && is.finite(slope_res$se) && slope_res$se > 0) {
  pass(sprintf("cpm_cal_slope(): returns list(slope=%.3f, se=%.4f), not a bare numeric with SE discarded", slope_res$slope, slope_res$se))
} else fail("cpm_cal_slope(): does not return a usable list(slope, se)")

# -----------------------------------------------------------------------------
# E4 regression: predictor -> coefficient matching must be EXACT. With
# predictors x1..x12 where ONLY x10 carries signal, the old startsWith() match
# made x1 inherit x10 (and x11/x12) coefficients: LASSO selected "x1" as well,
# and the suppression scan reported x10 conditional beta under x1.
# -----------------------------------------------------------------------------
set.seed(4410)
e4_n <- 800
e4 <- as.data.frame(matrix(rnorm(e4_n * 12), ncol = 12, dimnames = list(NULL, paste0("x", 1:12))))
e4$y <- stats::rbinom(e4_n, 1, stats::plogis(-0.3 + 1.2 * e4$x10))
e4_preds <- paste0("x", 1:12)
e4_lasso <- cpm_lasso_select(e4, e4_preds, "diagnostic", NULL, "y", seed = 1)
if (identical(e4_lasso$selected, "x10")) {
  pass("E4: LASSO with x1..x12 (only x10 informative) selects exactly x10 -- x1 is not matched to x10/x11/x12 by name prefix")
} else fail(sprintf("E4: LASSO selected {%s}, expected exactly x10 (prefix-match defect)", paste(e4_lasso$selected, collapse = ",")))
e4_scan <- cpm_suppression_scan(e4, e4_preds, "diagnostic", NULL, "y")
e4_full <- stats::glm(y ~ ., data = e4, family = stats::binomial())
if (!isTRUE(e4_scan$flagged[e4_scan$predictor == "x1"]) &&
    abs(e4_scan$conditional_beta[e4_scan$predictor == "x1"] - unname(stats::coef(e4_full)["x1"])) < 1e-9 &&
    abs(e4_scan$conditional_beta[e4_scan$predictor == "x10"] - unname(stats::coef(e4_full)["x10"])) < 1e-9) {
  pass(sprintf("E4: suppression scan reports x1 OWN conditional beta (%.3f, not x10's %.3f) and does not flag x1",
               e4_scan$conditional_beta[e4_scan$predictor == "x1"], e4_scan$conditional_beta[e4_scan$predictor == "x10"]))
} else fail("E4: suppression scan still attributes x10's coefficient to x1 (or flags x1)")
# Factor predictor sharing a prefix with a numeric one (age vs age_group), coxph path.
set.seed(4411)
e4b <- data.frame(age = rnorm(500, 60, 10))
e4b$age_group <- factor(sample(c("a", "b", "c"), 500, replace = TRUE))
e4b$tt <- stats::rexp(500, 0.1 * exp(0.04 * (e4b$age - 60) + 1.5 * (e4b$age_group == "c")))
e4b$ev <- 1L
e4b_fit <- survival::coxph(survival::Surv(tt, ev) ~ age + age_group, data = e4b)
e4b_b <- .cpm_beta_se_for(stats::coef(e4b_fit), stats::vcov(e4b_fit), "age", fit = e4b_fit)
e4b_g <- .cpm_beta_se_for(stats::coef(e4b_fit), stats::vcov(e4b_fit), "age_group", fit = e4b_fit)
if (abs(e4b_b$beta - unname(stats::coef(e4b_fit)["age"])) < 1e-12 &&
    unname(e4b_g$beta) %in% unname(stats::coef(e4b_fit)[c("age_groupb", "age_groupc")])) {
  pass("E4: 'age' maps to the numeric coefficient only; 'age_group' maps to its own factor dummies (coxph, assign-based)")
} else fail("E4: age / age_group coefficient matching is still by name prefix")

# -----------------------------------------------------------------------------
# E5 regression: the KM calibration band must be built on log S (rms std.err is
# the SE of log S), so the half-width is ~ KM*z*se, not z*se on the S scale.
# -----------------------------------------------------------------------------
e5_curve <- cpm_moderate_calibration_km(cal_fit, "rfstime", "rfs", 5, m = 150, B = 20, alpha = 0.05)
if (!is.null(e5_curve) && nrow(e5_curve)) {
  e5_km <- 1 - e5_curve$observed
  e5_half <- (e5_curve$upper - e5_curve$lower) / 2
  if (all(e5_half < 0.5 * e5_km) && all(e5_curve$lower <= e5_curve$observed + 1e-12 & e5_curve$observed <= e5_curve$upper + 1e-12)) {
    pass(sprintf("E5: KM calibration band half-width < 0.5*KM in all %d groups (max half-width/KM = %.3f) and brackets the observed value", nrow(e5_curve), max(e5_half / e5_km)))
  } else fail(sprintf("E5: KM calibration band too wide / not bracketing (max half-width/KM = %.3f)", max(e5_half / e5_km)))
} else fail("E5: cpm_moderate_calibration_km() returned no curve")

# -----------------------------------------------------------------------------
# E9 regression: prognostic Brier must be censoring-aware (IPCW, Graf 1999).
# Independent hand implementation of the IPCW Brier vs the module value, and a
# check that it differs from the naive (censored-as-non-event) Brier.
# -----------------------------------------------------------------------------
e9_dat <- cal_test_dat
e9_risk <- 1 - rms::Survival(cal_fit)(5, cpm_lp(cal_fit))
e9_mod <- cpm_ipcw_brier(e9_risk, e9_dat$rfstime, e9_dat$rfs, 5)
if (is.null(e9_mod)) {
  fail("E9: cpm_ipcw_brier() returned NULL although riskRegression is expected in the test container")
} else {
  e9_G <- survival::survfit(survival::Surv(rfstime, 1 - rfs) ~ 1, data = e9_dat)
  e9_Gstep <- stats::stepfun(e9_G$time, c(1, e9_G$surv))
  e9_w <- ifelse(e9_dat$rfstime <= 5 & e9_dat$rfs == 1, 1 / e9_Gstep(e9_dat$rfstime - 1e-9),
                 ifelse(e9_dat$rfstime > 5, 1 / e9_Gstep(5), 0))
  e9_hand <- mean(e9_w * ((e9_dat$rfstime <= 5) - e9_risk)^2)
  e9_naive <- mean((as.integer(e9_dat$rfstime <= 5 & e9_dat$rfs == 1) - e9_risk)^2)
  if (abs(e9_mod$value - e9_hand) < 1e-4) {
    pass(sprintf("E9: IPCW Brier %.5f equals the independent hand Graf-1999 value (%.5f); naive censoring-blind value was %.5f", e9_mod$value, e9_hand, e9_naive))
  } else fail(sprintf("E9: IPCW Brier %.5f vs hand %.5f (naive %.5f)", e9_mod$value, e9_hand, e9_naive))
}
# Heavy censoring before the horizon: the naive indicator (censored = non-event) is clearly biased,
# the IPCW Brier is not (true risk model => IPCW Brier ~ true Brier).
set.seed(4413)
e9s_n <- 4000
e9s_x <- stats::rnorm(e9s_n)
e9s_T <- stats::rexp(e9s_n, 0.25 * exp(e9s_x)); e9s_C <- stats::runif(e9s_n, 0, 3.5)
e9s <- data.frame(tt = pmin(e9s_T, e9s_C), ev = as.integer(e9s_T <= e9s_C))
e9s_risk <- 1 - exp(-0.25 * exp(e9s_x) * 3)   # exact risk at horizon 3
e9s_ipcw <- cpm_ipcw_brier(e9s_risk, e9s$tt, e9s$ev, 3)
e9s_naive <- mean((as.integer(e9s$tt <= 3 & e9s$ev == 1) - e9s_risk)^2)
e9s_true <- mean((as.integer(e9s_T <= 3) - e9s_risk)^2)
if (!is.null(e9s_ipcw) && abs(e9s_ipcw$value - e9s_true) < 0.015 && abs(e9s_naive - e9s_true) > 0.02 &&
    abs(e9s_ipcw$value - e9s_true) < 0.5 * abs(e9s_naive - e9s_true)) {
  pass(sprintf("E9: under heavy censoring IPCW Brier %.4f tracks the uncensored truth %.4f while the naive Brier (%.4f) is biased", e9s_ipcw$value, e9s_true, e9s_naive))
} else fail(sprintf("E9: heavy-censoring check failed (ipcw=%s, truth=%.4f, naive=%.4f)", if (is.null(e9s_ipcw)) "NULL" else sprintf("%.4f", e9s_ipcw$value), e9s_true, e9s_naive))

run_rscript <- function(args, label) {
  out_log <- file.path(work, paste0(label, "_stdout.txt"))
  native_rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  status <- system2(native_rscript, c(shQuote(run_cpm), args), stdout = out_log, stderr = out_log)
  list(status = status, log = readLines(out_log, warn = FALSE))
}

# =============================================================================
# Scenario A: prognostic (Cox), with external validation, selection=univariable
# (to exercise the custom bootstrap-with-selection-in-loop path), HL test on,
# split-sample sensitivity on, nomogram+equation presentation.
# =============================================================================
outA <- file.path(work, "outA")
argsA <- c(
  "--data", shQuote(dev_csv), "--task", "prognostic",
  "--time", "rfstime", "--time-unit", "Year", "--outcome", "rfs", "--outcome-label", shQuote("Recurrence-free survival"), "--horizon", "5",
  "--predictors", predictors,
  "--labels", shQuote("age=Age at diagnosis, years;grade_c=Tumour grade"),
  "--sample-size-source", shQuote("smoke test placeholder, not a real literature source"),
  "--dca-thresholds", "0.05,0.50",
  "--selection", "univariable", "--alpha-select", "0.20", "--force-selection",
  "--boot-B", "200",
  "--split-sample",
  "--hl-test", "true",
  "--presentation", "nomogram,equation", "--nomogram-nint", "50",
  "--external-data", shQuote(ext_csv),
  "--outdir", shQuote(outA), "--prefix", "cpm", "--seed", "20250813")

cat("\n=== Scenario A: prognostic/Cox, univariable selection, external validation ===\n")
rA <- run_rscript(argsA, "scenarioA")
cat(paste(rA$log, collapse = "\n"), "\n")
if (rA$status != 0) fail("Scenario A: run_cpm.R exited non-zero") else pass("Scenario A: run_cpm.R exited 0")

for (f in c("tables/cpm_sample_size.md", "tables/cpm_sample_size.csv",
           "tables/cpm_model_coefficients.md", "tables/cpm_model_coefficients.csv",
           "tables/cpm_performance.md", "tables/cpm_performance.csv",
           "tables/cpm_dca_summary.md", "tables/cpm_dca_summary.csv",
           "qc/cpm_selection_detail.csv", "qc/cpm_selection_detail.md",
           "figures/cpm_nomogram.png", "figures/cpm_calibration.png", "figures/cpm_dca.png",
           "qc/cpm_qc.md", "qc/cpm_qc.csv", "qc/cpm_tripod_checklist.md",
           "qc/cpm_predictor_diagnostics.md", "qc/cpm_nomogram_fidelity.md",
           "draft/cpm_draft.md", "provenance/cpm_spec_used.yaml", "provenance/session_info.txt",
           "cpm_results.json")) {
  must_exist(file.path(outA, f), sprintf("Scenario A: %s", f))
}
for (f in c("cpm_nomogram.png", "cpm_calibration.png", "cpm_dca.png")) {
  assert_png_is_opaque(file.path(outA, "figures", f), sprintf("Scenario A: figures/%s", f))
}

if (requireNamespace("jsonlite", quietly = TRUE) && file.exists(file.path(outA, "cpm_results.json"))) {
  js <- jsonlite::fromJSON(file.path(outA, "cpm_results.json"))
  # (apparent C need not exceed corrected C in every possible run; the
  # load-bearing self-consistency checks are the ones below)
  if (is.numeric(js$c_apparent) && js$c_apparent >= 0 && js$c_apparent <= 1) pass("Scenario A: apparent C in [0,1]") else fail("Scenario A: apparent C out of [0,1]")
  if (is.numeric(js$c_corrected) && js$c_corrected >= 0 && js$c_corrected <= 1) pass("Scenario A: corrected C in [0,1]") else fail("Scenario A: corrected C out of [0,1]")
  if (is.numeric(js$c_ci_low) && is.numeric(js$c_ci_high) && js$c_ci_low <= js$c_corrected + 1e-6 && js$c_corrected <= js$c_ci_high + 1e-6) {
    pass("Scenario A: corrected C falls within its own bootstrap CI")
  } else fail(sprintf("Scenario A: corrected C (%s) NOT within its own CI [%s, %s]", js$c_corrected, js$c_ci_low, js$c_ci_high))
  if (!is.null(js$n_cc) && js$n_cc > 0 && js$n_cc <= js$n_total) pass("Scenario A: n_cc <= n_total") else fail("Scenario A: n_cc/n_total inconsistent")
  if (length(js$predictors_selected) >= 1) pass("Scenario A: at least one predictor survived univariable selection") else fail("Scenario A: zero predictors selected")
} else fail("Scenario A: could not read cpm_results.json")

perf <- tryCatch(utils::read.csv(file.path(outA, "tables", "cpm_performance.csv"), stringsAsFactors = FALSE), error = function(e) NULL)
if (!is.null(perf) && nrow(perf) > 0) {
  bad_ci <- perf[!is.na(perf$ci_low) & !is.na(perf$ci_high) & !is.na(perf$estimate) &
                (perf$estimate < perf$ci_low - 1e-6 | perf$estimate > perf$ci_high + 1e-6), ]
  if (nrow(bad_ci) == 0) pass("Scenario A: every performance-table estimate falls within its own CI") else fail(sprintf("Scenario A: %d performance row(s) have estimate outside [ci_low, ci_high]", nrow(bad_ci)))
  if (any(perf$analysis_id == "external")) pass("Scenario A: external-validation rows present in performance table") else fail("Scenario A: no external-validation rows in performance table")
  # MUST rule 14 (P2 sec 13.3): Harrell's C and Uno's C must be
  # distinguishable in the rendered table, not two identical "discrimination"
  # rows -- fixed by folding the statistic name into Term itself, since
  # render_effect_table_md() (read-only _shared) never renders test_name.
  harrell_rows <- perf[grepl("Harrell", perf$term, fixed = TRUE), ]
  uno_rows <- perf[grepl("Uno", perf$term, fixed = TRUE), ]
  if (nrow(harrell_rows) > 0 && nrow(uno_rows) > 0 && !any(harrell_rows$term %in% uno_rows$term)) {
    pass("Scenario A: Harrell's C and Uno's C rows have distinguishable Term text")
  } else fail("Scenario A: Harrell's C and Uno's C rows are not distinguishable in the performance table")
  if (any(perf$term == "Brier score")) pass("Scenario A: Brier score row present in performance table") else fail("Scenario A: Brier score row MISSING from performance table")
  # E9: the prognostic Brier rows must be the IPCW Brier (or be withheld), never the naive one.
  brier_notes_A <- perf$notes[perf$term == "Brier score" & perf$analysis_id == "apparent"]
  if (length(brier_notes_A) == 1 && grepl("IPCW", brier_notes_A, fixed = TRUE)) pass("Scenario A: apparent Brier row is labelled IPCW (censoring-aware)") else fail("Scenario A: apparent prognostic Brier row is not IPCW-labelled")
  if (any(perf$term == "Brier score" & perf$analysis_id == "external" & is.finite(perf$estimate))) pass("Scenario A: external Brier row present (IPCW)") else fail("Scenario A: external IPCW Brier row missing")
  if (any(perf$term == "Observed/expected event ratio" & perf$analysis_id == "apparent")) {
    pass("Scenario A: prognostic O/E ratio row is labelled 'Observed/expected event ratio', not 'calibration_in_the_large'")
  } else fail("Scenario A: prognostic O/E ratio row still labelled ambiguously")
  if (any(perf$term == "Observed/expected event ratio" & perf$analysis_id == "external")) {
    pass("Scenario A: external-cohort O/E ratio row present")
  } else fail("Scenario A: external-cohort O/E ratio row MISSING")
  disc_apparent <- perf[grepl("Harrell", perf$term, fixed = TRUE) & perf$analysis_id == "apparent", ]
  if (nrow(disc_apparent) == 1 && !is.na(disc_apparent$ci_low) && !is.na(disc_apparent$ci_high)) {
    pass("Scenario A: apparent discrimination row carries a CI (--alpha threaded through, not hard-coded)")
  } else fail("Scenario A: apparent discrimination row has no CI")

  # Calibration-slope CI (boot_corrected AND external) -- previously NA in
  # both rows even though build spec sec 12 Table 3 requires a CI on every
  # performance metric (the rms::validate()/custom-bootstrap Slope row's own
  # Lower/Upper, and the external coxph refit's own SE, were both computed
  # and then discarded).
  slope_boot <- perf[perf$term == "calibration_slope" & perf$analysis_id == "boot_corrected", ]
  if (nrow(slope_boot) == 1 && !is.na(slope_boot$ci_low) && !is.na(slope_boot$ci_high)) {
    pass("Scenario A: boot_corrected calibration_slope row carries a CI")
  } else fail("Scenario A: boot_corrected calibration_slope row has NO CI")
  slope_ext <- perf[perf$term == "calibration_slope" & perf$analysis_id == "external", ]
  if (nrow(slope_ext) == 1 && !is.na(slope_ext$ci_low) && !is.na(slope_ext$ci_high)) {
    pass("Scenario A: external calibration_slope row carries a CI")
  } else fail("Scenario A: external calibration_slope row has NO CI")

  # citl vs oe_ratio effect_type: a prognostic run's O/E-ratio rows must be
  # machine-labelled "oe_ratio", not "cal_intercept" (the exact
  # citl/O-E-ratio conflation this module's headline safety claim is about).
  oe_apparent <- perf[perf$term == "Observed/expected event ratio" & perf$analysis_id == "apparent", ]
  oe_external <- perf[perf$term == "Observed/expected event ratio" & perf$analysis_id == "external", ]
  if (nrow(oe_apparent) == 1 && identical(oe_apparent$effect_type[1], "oe_ratio") &&
      nrow(oe_external) == 1 && identical(oe_external$effect_type[1], "oe_ratio")) {
    pass("Scenario A: prognostic O/E-ratio rows use effect_type='oe_ratio', not 'cal_intercept'")
  } else fail("Scenario A: prognostic O/E-ratio rows do not use effect_type='oe_ratio'")

  # Split-sample sensitivity row: previously computed but reported ONLY via
  # stdout msg() -- absent from every table (Scenario A passes --split-sample).
  split_row <- perf[perf$analysis_id == "split_sample_sensitivity", ]
  if (nrow(split_row) == 1 && is.finite(split_row$estimate[1]) && split_row$estimate[1] >= 0 && split_row$estimate[1] <= 1) {
    pass(sprintf("Scenario A: split-sample sensitivity row present in performance table (C=%.3f)", split_row$estimate[1]))
  } else fail("Scenario A: split-sample sensitivity row MISSING from performance table despite --split-sample")

} else fail("Scenario A: could not read tables/cpm_performance.csv")

coef <- tryCatch(utils::read.csv(file.path(outA, "tables", "cpm_model_coefficients.csv"), stringsAsFactors = FALSE), error = function(e) NULL)
if (!is.null(coef) && nrow(coef) > 0) {
  bad <- coef[coef$estimate < coef$ci_low - 1e-6 | coef$estimate > coef$ci_high + 1e-6, ]
  if (nrow(bad) == 0) pass("Scenario A: every HR estimate falls within its own CI") else fail("Scenario A: an HR estimate falls outside its own CI")
  if (all(coef$effect_type == "HR")) pass("Scenario A: coefficients table uses HR for the Cox task") else fail("Scenario A: coefficients table effect_type is not HR throughout")
  # --labels on a FACTOR predictor (grade_c, labelled "Tumour grade") must
  # reach its dummy rows too ("grade_c=G3" -> "Tumour grade=G3"), not just
  # continuous predictor rows -- the raw column name previously survived in
  # Table 2 for exactly these rows even when every continuous row and the
  # nomogram figure picked the label up. Checked against the RENDERED
  # cpm_model_coefficients.md, not the raw .csv: run_cpm.R writes
  # coef_table (raw predictor/factor-dummy names, by design -- machine-
  # readable provenance) straight to the .csv, and only routes it through
  # .cpm_lbl() when building et_coef for the reader-facing .md render, so
  # checking the .csv's term column can never show a label substitution
  # regardless of whether .cpm_lbl() itself works (verified by hand: raw
  # coef_table$term is "grade_c" even on a passing run).
  raw_factor_dummy_present <- any(grepl("^grade_c=", coef$term))
  coef_md_check <- tryCatch(paste(readLines(file.path(outA, "tables", "cpm_model_coefficients.md"), warn = FALSE), collapse = "\n"), error = function(e) "")
  if (raw_factor_dummy_present && grepl("Tumour grade=", coef_md_check, fixed = TRUE)) {
    pass("Scenario A: --labels reach factor-dummy coefficient rows ('Tumour grade=<level>' in the rendered table, not raw 'grade_c=<level>')")
  } else fail(sprintf("Scenario A: no factor-dummy coefficient row picked up the 'grade_c' label -- raw csv terms: %s ; 'Tumour grade=' in rendered .md: %s",
                      paste(coef$term, collapse = ", "), grepl("Tumour grade=", coef_md_check, fixed = TRUE)))
} else fail("Scenario A: could not read tables/cpm_model_coefficients.csv")

qc <- tryCatch(utils::read.csv(file.path(outA, "qc", "cpm_qc.csv"), stringsAsFactors = FALSE), error = function(e) NULL)
if (!is.null(qc) && nrow(qc) == 12) pass("Scenario A: QC report has all 12 implemented CPM rules (CPM-01..CPM-13, CPM-02 unused)") else fail(sprintf("Scenario A: QC report row count is %s, not 12", if (is.null(qc)) "NA" else nrow(qc)))
if (!is.null(qc) && "CPM-13" %in% qc$id) {
  cpm13_row <- qc[qc$id == "CPM-13", ]
  # meno and er both have near-zero conditional effects in this predictor
  # set (verified by hand against qc/cpm_predictor_diagnostics.md), so their
  # nomogram points-axis span should be negligible and CPM-13 should fire.
  if (isTRUE(cpm13_row$triggered[1])) pass("Scenario A: CPM-13 (negligible nomogram axis span) triggers on this predictor set") else fail("Scenario A: CPM-13 did not trigger (expected meno/er to have a negligible points-axis span)")
} else fail("Scenario A: CPM-13 row missing from qc.csv")

fid <- tryCatch(readLines(file.path(outA, "qc", "cpm_nomogram_fidelity.md"), warn = FALSE), error = function(e) NULL)
if (!is.null(fid) && any(grepl("negligible_span", fid, fixed = TRUE))) {
  pass("Scenario A: nomogram fidelity table has a negligible_span column")
} else fail("Scenario A: nomogram fidelity table is missing the negligible_span column")

# --labels must reach the nomogram figure's underlying data path (verified
# indirectly: the SAME --labels also reach Methods/Results/coefficients
# table, so if the labelled text is present everywhere else, the dedicated
# vnames="labels" nomogram-plotting object was built without erroring --
# checked directly by re-building it below rather than trusting that).
draft_txt <- tryCatch(paste(readLines(file.path(outA, "draft", "cpm_draft.md"), warn = FALSE), collapse = "\n"), error = function(e) "")
if (grepl("Age at diagnosis, years", draft_txt, fixed = TRUE) && grepl("Tumour grade", draft_txt, fixed = TRUE)) {
  pass("Scenario A: --labels reach the drafted Methods/Results prose")
} else fail("Scenario A: --labels did NOT reach the drafted prose")
if (grepl("The outcome was Recurrence-free survival", draft_txt, fixed = TRUE) && grepl("Nomogram for predicting Recurrence-free survival", draft_txt, fixed = TRUE) && !grepl("The outcome was rfs", draft_txt, fixed = TRUE) && !grepl("Nomogram for predicting rfs", draft_txt, fixed = TRUE)) pass("Scenario A: reader-facing outcome text uses --outcome-label, never the raw rfs column name") else fail("Scenario A: raw outcome column name leaked into drafted Methods or nomogram legend")
perf_md_a <- tryCatch(paste(readLines(file.path(outA, "tables", "cpm_performance.md"), warn = FALSE), collapse = "\n"), error = function(e) "")
if (grepl("Bootstrap-corrected discrimination", perf_md_a, fixed = TRUE) && !grepl("boot_corrected", perf_md_a, fixed = TRUE) && !grepl("engine=", perf_md_a, fixed = TRUE) && !grepl("oe_ratio", perf_md_a, fixed = TRUE)) pass("Scenario A: reader-facing performance table uses clinical display text, not machine identifiers") else fail("Scenario A: reader-facing performance table still exposes a machine identifier")
coef_md <- tryCatch(paste(readLines(file.path(outA, "tables", "cpm_model_coefficients.md"), warn = FALSE), collapse = "\n"), error = function(e) "")
if (grepl("Age at diagnosis, years", coef_md, fixed = TRUE)) pass("Scenario A: --labels reach tables/model_coefficients.md") else fail("Scenario A: --labels did NOT reach tables/model_coefficients.md")

# Figure legend / scale-mismatch disclosure (survival vs risk scale) and the
# calibration figure's task-specific title (with the primary horizon).
if (grepl("SURVIVAL probability", draft_txt, fixed = TRUE)) pass("Scenario A: Figure 1 legend discloses the survival-vs-risk scale mismatch") else fail("Scenario A: Figure 1 legend is missing the survival-vs-risk scale note")
if (grepl("observed/expected event ratio", draft_txt, fixed = TRUE) && !grepl("intercept-equivalent", draft_txt, fixed = TRUE)) {
  pass("Scenario A: Figure 2 legend/Results use 'observed/expected event ratio', not the ambiguous 'intercept-equivalent' wording, for a prognostic run")
} else fail("Scenario A: Figure 2 legend/Results still use ambiguous calibration-in-the-large wording for a prognostic run")

# DCA sign-guard (a net benefit <= 0 must never be reported as "N additional
# true positives ... at no additional false-positive cost").
if (!grepl("-0 additional", draft_txt, fixed = TRUE)) pass("Scenario A: DCA Results text does not contain the '-0 additional true positives' bug") else fail("Scenario A: DCA Results text still contains '-0 additional true positives'")

# Censoring-aware Hosmer-Lemeshow (cpm_hl_km): with --hl-test true and a
# healthy analytic sample, the reported chi-square must be a real (finite)
# number, not silently NA.
if (grepl("Hosmer-Lemeshow test \\(g=[0-9]+ groups\\) gave chi-square=[0-9]", draft_txt)) {
  pass("Scenario A: censoring-aware Hosmer-Lemeshow test reports a finite chi-square")
} else fail("Scenario A: Hosmer-Lemeshow chi-square missing/not finite where it should be estimable")

# DCA figure/legend must disclose the prediction horizon it was computed at
# (acceptance minor: the DCA figure title and legend never stated the
# horizon, even though the model's risk score -- and so its net benefit
# curve -- is horizon-specific). Scenario A uses --horizon 5.
if (grepl("Decision curve analysis.*5 year", draft_txt, ignore.case = TRUE)) {
  pass("Scenario A: Figure legend states the DCA prediction horizon (5 year)")
} else fail("Scenario A: Figure legend does not state the DCA prediction horizon")

# TRIPOD+AI checklist: all 27 main items, correctly numbered (was mis-
# numbered 17-21 and stopped at 21 before this fix).
tripod_csv <- tryCatch(utils::read.csv(file.path(outA, "qc", "cpm_tripod_checklist.csv"), stringsAsFactors = FALSE), error = function(e) NULL)
if (!is.null(tripod_csv) && nrow(tripod_csv) == 27) pass("Scenario A: TRIPOD+AI checklist has all 27 main items") else fail(sprintf("Scenario A: TRIPOD+AI checklist has %s rows, not 27", if (is.null(tripod_csv)) "NA" else nrow(tripod_csv)))
if (!is.null(tripod_csv) && all(c("25", "26", "27") %in% as.character(tripod_csv$item))) {
  pass("Scenario A: TRIPOD+AI checklist includes items 25-27 (Discussion)")
} else fail("Scenario A: TRIPOD+AI checklist is missing items 25-27")
if (!is.null(tripod_csv)) {
  bad_pointers <- tripod_csv[grepl("draft/methods\\.md|draft/results\\.md|qc/warnings\\.md|tables/performance\\.md$", tripod_csv$note), ]
  if (nrow(bad_pointers) == 0) pass("Scenario A: TRIPOD+AI checklist file pointers use real (prefix-based) filenames") else fail("Scenario A: TRIPOD+AI checklist still points at filenames this engine never writes")
}
# Item 24 (model updating/recalibration in an external cohort): Scenario A
# passes --external-data, but this engine only EVALUATES the original fit on
# the external cohort -- it performs no updating/recalibration -- so item 24
# must resolve to "manual", never "produced" (the acceptance major: a
# --external-data run marked item 24 "produced" despite the same run's own
# Results paragraph saying the coefficients are not re-estimated).
if (!is.null(tripod_csv)) {
  item24 <- tripod_csv[as.character(tripod_csv$item) == "24", ]
  if (nrow(item24) == 1 && identical(item24$status[1], "manual")) {
    pass("Scenario A: TRIPOD+AI item 24 (external updating/recalibration) resolves to 'manual', not 'produced', despite --external-data")
  } else fail(sprintf("Scenario A: TRIPOD+AI item 24 status is '%s', expected 'manual'", if (nrow(item24)) item24$status[1] else "MISSING"))
}

# Sample size table: reader-facing column names, no stray asterisk row label.
ss_md <- tryCatch(paste(readLines(file.path(outA, "tables", "cpm_sample_size.md"), warn = FALSE), collapse = "\n"), error = function(e) "")
if (!grepl("Samp_size", ss_md, fixed = TRUE) && !grepl("Criteria 3 \\*", ss_md)) {
  pass("Scenario A: sample-size table uses reader-facing column names, no stray 'Criteria 3 *' label")
} else fail("Scenario A: sample-size table still shows raw pmsampsize column names or a stray asterisk row label")

# Sample-size circularity disclosure (acceptance blocker): Scenario A omits
# --sample-size-csrsquared, so the assumed Cox-Snell R-squared is
# auto-estimated from a full-candidate-model fit on THIS dataset -- that
# circularity must be disclosed in WRITTEN artefacts (the sample_size.md
# footnote and the drafted Methods sentence's assumed_source slot), not only
# on stdout (a recursive grep for "circular"/"auto-estimated" across every
# file this engine writes previously returned zero hits).
if (grepl("circular", ss_md, ignore.case = TRUE)) {
  pass("Scenario A: tables/sample_size.md footnote discloses the auto-derived assumed metric as circular")
} else fail("Scenario A: tables/sample_size.md footnote does NOT disclose the auto-derived assumed metric as circular")
if (grepl("circular", draft_txt, ignore.case = TRUE)) {
  pass("Scenario A: drafted Methods sentence discloses the auto-derived assumed metric as circular")
} else fail("Scenario A: drafted Methods sentence does NOT disclose the auto-derived assumed metric as circular")

# Table 5 (selection detail): build spec sec 12 requires candidate variable,
# univariable P, conditional coefficient, AND bootstrap inclusion frequency
# -- the acceptance major where two of these four columns were altogether
# absent and the schema differed per --selection method. Scenario A uses
# --selection univariable, which populates ALL four via the custom
# bootstrap's own selection-in-loop tally.
if (!file.exists(file.path(outA, "tables", "cpm_selection_detail.md")) && file.exists(file.path(outA, "qc", "cpm_selection_detail.md"))) pass("Scenario A: selection-detail diagnostic is retained under qc/, not published as a main reader table") else fail("Scenario A: selection-detail diagnostic is still in tables/ or missing from qc/")
sel_detail <- tryCatch(utils::read.csv(file.path(outA, "qc", "cpm_selection_detail.csv"), stringsAsFactors = FALSE), error = function(e) NULL)
if (!is.null(sel_detail)) {
  has_cols <- all(c("candidate_predictor", "univariable_p", "conditional_coefficient", "bootstrap_inclusion_pct") %in% names(sel_detail))
  if (has_cols) pass("Scenario A: tables/selection_detail.csv has all four build-spec Table 5 columns") else
    fail(sprintf("Scenario A: tables/selection_detail.csv is missing Table 5 column(s) -- present: %s", paste(names(sel_detail), collapse = ", ")))
  if (has_cols && any(!is.na(sel_detail$conditional_coefficient))) {
    pass("Scenario A: selection_detail's conditional_coefficient column has real (non-all-NA) values")
  } else fail("Scenario A: selection_detail's conditional_coefficient column is entirely NA")
  if (has_cols && any(!is.na(sel_detail$bootstrap_inclusion_pct))) {
    pass("Scenario A: selection_detail's bootstrap_inclusion_pct column has real (non-all-NA) values")
  } else fail("Scenario A: selection_detail's bootstrap_inclusion_pct column is entirely NA")
} else fail("Scenario A: could not read tables/cpm_selection_detail.csv")

# Table 5's rendered .md must format P values through fmt_p() (bare style)
# and other numeric columns to a fixed 4dp, never raw R scientific notation
# -- the acceptance major ("2.622999e-03" printed verbatim in a reader-facing
# table).
sel_detail_md <- tryCatch(paste(readLines(file.path(outA, "qc", "cpm_selection_detail.md"), warn = FALSE), collapse = "\n"), error = function(e) "")
if (!grepl("[0-9]e[+-][0-9]", sel_detail_md)) {
  pass("Scenario A: tables/selection_detail.md contains no raw scientific-notation numbers")
} else fail("Scenario A: tables/selection_detail.md still contains raw scientific-notation numbers (e.g. '...e-03')")

# =============================================================================
# Scenario B: diagnostic (logistic), prespecified selection, no nomogram
# (equation-only presentation), default calibration/DCA settings.
# =============================================================================
rot5 <- rot[rot$rfstime >= 5 | rot$rfs == 1, ]
rot5$y5 <- as.integer(rot5$rfs == 1 & rot5$rfstime < 5)
diag_csv <- file.path(work, "rotterdam5yr.csv")
utils::write.csv(rot5, diag_csv, row.names = FALSE)

outB <- file.path(work, "outB")
argsB <- c(
  "--data", shQuote(diag_csv), "--task", "diagnostic", "--outcome", "y5",
  "--predictors", predictors,
  "--sample-size-source", shQuote("smoke test placeholder, not a real literature source"),
  "--dca-thresholds", "0.10,0.40",
  "--selection", "prespecified", "--boot-B", "200", "--alpha", "0.10",
  "--presentation", "equation",
  "--outdir", shQuote(outB), "--prefix", "cpm", "--seed", "20250813")

cat("\n=== Scenario B: diagnostic/logistic, prespecified selection, equation-only ===\n")
rB <- run_rscript(argsB, "scenarioB")
cat(paste(rB$log, collapse = "\n"), "\n")
if (rB$status != 0) fail("Scenario B: run_cpm.R exited non-zero") else pass("Scenario B: run_cpm.R exited 0")

for (f in c("tables/cpm_sample_size.md", "tables/cpm_model_coefficients.md", "tables/cpm_performance.md",
           "tables/cpm_dca_summary.md", "qc/cpm_qc.md", "qc/cpm_tripod_checklist.md",
           "draft/cpm_draft.md", "cpm_results.json")) {
  must_exist(file.path(outB, f), sprintf("Scenario B: %s", f))
}
if (file.exists(file.path(outB, "figures", "cpm_nomogram.png"))) fail("Scenario B: nomogram figure produced despite --presentation equation") else pass("Scenario B: no nomogram figure (equation-only presentation honoured)")

perfB <- tryCatch(utils::read.csv(file.path(outB, "tables", "cpm_performance.csv"), stringsAsFactors = FALSE), error = function(e) NULL)
if (!is.null(perfB)) {
  if (all(is.na(perfB$notes) | !grepl("Uno", perfB$test_name, fixed = TRUE))) pass("Scenario B: no Uno's C row for a diagnostic (non-Cox) task") else fail("Scenario B: unexpected Uno's C row for a diagnostic task")
  if (all(abs(perfB$ci_level[!is.na(perfB$ci_level)] - 0.90) < 1e-6)) pass("Scenario B: --alpha 0.10 -> every performance row carries ci_level=0.90") else fail("Scenario B: performance table ci_level does not reflect --alpha 0.10")
} else fail("Scenario B: could not read tables/cpm_performance.csv")

# --alpha threading (was hard-coded to 1.96/95% everywhere): the rendered
# table HEADER must also say 90%, not just the underlying ci_level column --
# format_effect_table_for_display()'s own auto-inferred header falls back to
# a hard-coded "Estimate (95% CI)" whenever a table mixes effect_types
# (which tables/performance.md always does), so this specifically checks
# that run_cpm.R overrides it with an explicit effect_label.
perf_md_b <- tryCatch(paste(readLines(file.path(outB, "tables", "cpm_performance.md"), warn = FALSE), collapse = "\n"), error = function(e) "")
if (grepl("90% CI", perf_md_b, fixed = TRUE) && !grepl("95% CI\\)", perf_md_b)) {
  pass("Scenario B: performance table HEADER reflects --alpha 0.10 (90% CI), not a hard-coded 95%")
} else fail("Scenario B: performance table header still says 95% CI despite --alpha 0.10")
coef_md_b <- tryCatch(paste(readLines(file.path(outB, "tables", "cpm_model_coefficients.md"), warn = FALSE), collapse = "\n"), error = function(e) "")
if (grepl("90% CI", coef_md_b, fixed = TRUE)) pass("Scenario B: coefficients table header reflects --alpha 0.10") else fail("Scenario B: coefficients table header does not reflect --alpha 0.10")

# CPM-05's Steyerberg split-sample sentence must not appear when only the
# B<1000 condition fired and no --split-sample was requested.
qcB <- tryCatch(utils::read.csv(file.path(outB, "qc", "cpm_qc.csv"), stringsAsFactors = FALSE), error = function(e) NULL)
if (!is.null(qcB) && "CPM-05" %in% qcB$id) {
  cpm05_msg <- qcB$message[qcB$id == "CPM-05"][1]
  if (isTRUE(qcB$triggered[qcB$id == "CPM-05"][1]) && !grepl("Steyerberg", cpm05_msg, fixed = TRUE)) {
    pass("Scenario B: CPM-05 (B<1000, no split-sample) omits the Steyerberg split-sample sentence")
  } else fail("Scenario B: CPM-05 message inappropriately mentions Steyerberg split-sample validation when none was requested")
} else fail("Scenario B: CPM-05 row missing from qc.csv")

# Tautological apparent CITL annotation (diagnostic task): the apparent
# offset-logit intercept is ~0 by construction on development data and must
# not be reported as a bare finding.
draft_txt_b <- tryCatch(paste(readLines(file.path(outB, "draft", "cpm_draft.md"), warn = FALSE), collapse = "\n"), error = function(e) "")
if (grepl("by construction", draft_txt_b, fixed = TRUE)) pass("Scenario B: apparent calibration-in-the-large is annotated as tautological (by construction)") else fail("Scenario B: apparent calibration-in-the-large is reported with no tautology caveat")

# TRIPOD+AI checklist: 27 rows for the diagnostic task too.
tripod_csv_b <- tryCatch(utils::read.csv(file.path(outB, "qc", "cpm_tripod_checklist.csv"), stringsAsFactors = FALSE), error = function(e) NULL)
if (!is.null(tripod_csv_b) && nrow(tripod_csv_b) == 27) pass("Scenario B: TRIPOD+AI checklist has all 27 main items") else fail("Scenario B: TRIPOD+AI checklist row count is not 27")

# Diagnostic-task Figure 1 legend has no nomogram (equation-only), so the
# empty-slot "at   (nint=..." bug cannot be observed here directly; instead
# confirm no bare "at   (" empty-slot pattern survives anywhere in the draft.
if (!grepl("at\\s{2,}\\(nint", draft_txt_b)) pass("Scenario B: no sprintf-empty-slot artifact in the draft text") else fail("Scenario B: sprintf-empty-slot artifact found in the draft text")

# =============================================================================
# Scenario C: fast-failing error-path checks (--task omitted; --selection
# univariable without --force-selection) -- both fail before any model
# fitting, so these are cheap.
# =============================================================================
cat("\n=== Scenario C: error-path checks ===\n")
rC1 <- run_rscript(c("--data", shQuote(dev_csv), "--outcome", "rfs", "--predictors", predictors,
                     "--sample-size-source", shQuote("x"), "--dca-thresholds", "0.05,0.5"), "scenarioC1_missing_task")
if (rC1$status != 0 && any(grepl("MS_MISSING_TASK", rC1$log, fixed = TRUE))) {
  pass("Scenario C: omitting --task fails with MS_MISSING_TASK (not the generic MS_INVALID_PARAMETER)")
} else fail("Scenario C: omitting --task did not produce MS_MISSING_TASK")

rC2 <- run_rscript(c("--data", shQuote(dev_csv), "--task", "prognostic",
                     "--time", "rfstime", "--time-unit", "Year", "--outcome", "rfs", "--horizon", "5",
                     "--predictors", predictors,
                     "--sample-size-source", shQuote("x"), "--dca-thresholds", "0.05,0.5",
                     "--selection", "univariable", "--boot-B", "200",
                     "--outdir", shQuote(file.path(work, "outC2"))), "scenarioC2_no_force")
if (rC2$status != 0 && any(grepl("MS_SUPPRESSION_DETECTED", rC2$log, fixed = TRUE)) &&
    any(grepl("--force-selection", rC2$log, fixed = TRUE)) && !any(grepl("pass --force to", rC2$log, fixed = TRUE))) {
  pass("Scenario C: --selection univariable without --force-selection stops, and names the CORRECT flag (--force-selection, not --force)")
} else fail("Scenario C: the suppression-block error message does not correctly name --force-selection")

# BC06: a diagnostic model with one observed outcome class is not estimable.
# It must fail before rms/model fitting and cannot leave a publishable draft or
# effect table behind.
bc06_csv <- file.path(work, "bc06_constant_outcome.csv")
utils::write.csv(data.frame(y = rep(0L, 12), x1 = seq_len(12), x2 = seq_len(12) %% 3),
                 bc06_csv, row.names = FALSE)
outC3 <- file.path(work, "outC3_bc06")
rC3 <- run_rscript(c("--data", shQuote(bc06_csv), "--task", "diagnostic", "--outcome", "y",
                     "--predictors", "x1,x2", "--sample-size-source", shQuote("Synthetic planning assumption"),
                     "--sample-size-cstatistic", "0.70", "--sample-size-prevalence", "0.20",
                     "--dca-thresholds", "0.1,0.4", "--boot-B", "200", "--outdir", shQuote(outC3),
                     "--prefix", "bc06"), "scenarioC3_constant_outcome")
if (rC3$status != 0 && any(grepl("MS_INVALID_OUTCOME_CODING", rC3$log, fixed = TRUE)) &&
    !file.exists(file.path(outC3, "draft", "bc06_draft.md")) &&
    !file.exists(file.path(outC3, "tables", "bc06_effect_table.csv"))) {
  pass("BC06 constant diagnostic outcome fails early with MS_INVALID_OUTCOME_CODING and writes no draft/effect table")
} else fail("BC06 did not fail early with typed outcome support evidence and no publishable artifacts")

# =============================================================================
# Scenario D: --spec round-trip -- feeding a run's own spec_used.yaml back
# through --spec must reproduce the SAME analysis (same outdir/prefix/seed/
# alpha from the output: block, same --labels/--hl-test/--split-sample/
# --strict/--design/--dca-harm/--dca-prevalence/--primary-horizon), not a
# silently different one written to ./cpm_output. The spec's own outdir is
# rewritten to an ABSOLUTE path under `work` first, so this check is not
# sensitive to which directory the test happens to be invoked from.
# =============================================================================
cat("\n=== Scenario D: --spec round-trip ===\n")
spec_orig_path <- file.path(outB, "provenance", "cpm_spec_used.yaml")
# Forward-slash form: `work` (from tempfile()) may contain OS-native
# backslashes on Windows, and sub()'s REPLACEMENT argument treats a raw
# backslash as the start of a backreference escape sequence -- passing one
# through unescaped silently mangles the path (every "\" and "/" stripped
# out in one observed run). Windows R accepts "/" paths everywhere, so
# side-step the escaping question entirely rather than double-escaping.
replay_outdir <- gsub("\\\\", "/", file.path(work, "outB_spec_replay"))
spec_lines <- readLines(spec_orig_path, warn = FALSE)
spec_lines <- sub("outdir: '[^']*'", sprintf("outdir: '%s'", replay_outdir), spec_lines, fixed = FALSE)
specD <- file.path(work, "cpm_spec_for_replay.yaml")
writeLines(spec_lines, specD)

rD <- run_rscript(c("--spec", shQuote(specD)), "scenarioD_spec_replay")
if (rD$status == 0) pass("Scenario D: --spec replay exits 0") else fail("Scenario D: --spec replay exited non-zero")
must_exist(file.path(replay_outdir, "tables", "cpm_performance.md"), "Scenario D: replay wrote to the outdir recorded in the spec's own output: block")

perf_orig <- tryCatch(readLines(file.path(outB, "tables", "cpm_performance.md"), warn = FALSE), error = function(e) NULL)
perf_replay <- tryCatch(readLines(file.path(replay_outdir, "tables", "cpm_performance.md"), warn = FALSE), error = function(e) NULL)
if (!is.null(perf_orig) && !is.null(perf_replay) && identical(perf_orig, perf_replay)) {
  pass("Scenario D: --spec replay reproduces an IDENTICAL tables/performance.md (outdir/prefix/seed/alpha all honoured from the output: block)")
} else fail("Scenario D: --spec replay produced a DIFFERENT tables/performance.md than the original run")
draft_replay <- tryCatch(readLines(file.path(replay_outdir, "draft", "cpm_draft.md"), warn = FALSE), error = function(e) NULL)
draft_orig <- tryCatch(readLines(file.path(outB, "draft", "cpm_draft.md"), warn = FALSE), error = function(e) NULL)
if (!is.null(draft_orig) && !is.null(draft_replay) && identical(draft_orig, draft_replay)) {
  pass("Scenario D: --spec replay reproduces an IDENTICAL draft.md")
} else fail("Scenario D: --spec replay produced a DIFFERENT draft.md than the original run")

# =============================================================================
# Scenario N: --compare-nested (nested-model incremental discrimination).
# Hand checks use an INDEPENDENT DeLong implementation (placement values,
# DeLong 1988 structure) and base-R glm/anova, never pROC.
# =============================================================================
cat("\n=== Scenario N: --compare-nested ===\n")
suppressPackageStartupMessages({
  source(normalizePath(file.path(module_dir, "scripts", "cpm_qc.R"), mustWork = TRUE))
  source(normalizePath(file.path(module_dir, "scripts", "cpm_nested.R"), mustWork = TRUE))
})
cn_have_proc <- requireNamespace("pROC", quietly = TRUE)

cn_sim <- function(n, bx, bz, seed) {
  set.seed(seed)
  d <- data.frame(age = stats::rnorm(n), sex = stats::rbinom(n, 1, 0.5), era = sample(1:3, n, TRUE),
                  grp = sample(c("a", "b", "c"), n, TRUE), flag = stats::rbinom(n, 1, 0.6),
                  x = stats::rnorm(n), z = stats::rnorm(n), stringsAsFactors = FALSE)
  lp <- -1.5 + 0.8 * d$age + 0.3 * d$sex + 0.2 * (d$grp == "b") + bx * d$x + bz * d$z
  d$y <- stats::rbinom(n, 1, stats::plogis(lp))
  d
}
cn_delong_hand <- function(y, p0, p1) {
  pos <- y == 1; m <- sum(pos); n <- sum(!pos)
  plc <- function(p) {
    psi <- function(a, b) (a > b) + 0.5 * (a == b)
    list(v10 = vapply(p[pos], function(a) mean(psi(a, p[!pos])), 0), v01 = vapply(p[!pos], function(b) mean(psi(p[pos], b)), 0))
  }
  a <- plc(p0); b <- plc(p1)
  S10 <- stats::cov(cbind(a$v10, b$v10)); S01 <- stats::cov(cbind(a$v01, b$v01))
  S <- S10 / m + S01 / n
  list(auc0 = mean(a$v10), auc1 = mean(b$v10), se_diff = sqrt(S[1, 1] + S[2, 2] - 2 * S[1, 2]))
}
cn_read <- function(od, prefix, what) utils::read.csv(file.path(od, "tables", sprintf("%s_%s.csv", prefix, what)), stringsAsFactors = FALSE)
cn_qc <- function(od) utils::read.csv(file.path(od, "qc", "nst_qc.csv"), stringsAsFactors = FALSE)
cn_no_tables <- function(od) !length(Sys.glob(file.path(od, "tables", "*.csv"))) && !length(Sys.glob(file.path(od, "draft", "*.md")))

dN <- cn_sim(4000, bx = 0.9, bz = 0, seed = 2026)
dN$x[sample(nrow(dN), 80)] <- NA
dN$age_copy <- dN$age
csvN <- file.path(work, "nested_main.csv")
utils::write.csv(dN, csvN, row.names = FALSE)

# ---- N1: two base sets + subset, hand-verified numbers ----------------------
outN1 <- file.path(work, "outN1")
rN1 <- run_rscript(c("--compare-nested", "--data", shQuote(csvN), "--outcome", "y",
                     "--base-sets", shQuote("a=age,sex;b=age,sex,grp"), "--added-covars", "x",
                     "--subset-var", "flag", "--subset-levels", "1",
                     "--labels", shQuote("x=Biomarker X;age=Age"), "--outcome-label", shQuote("The event"),
                     "--outdir", shQuote(outN1), "--prefix", "nst"), "scenarioN1")
if (rN1$status == 0) pass("N1: --compare-nested exits 0") else fail("N1: --compare-nested exited non-zero")
for (f in c("tables/nst_discrimination.csv", "tables/nst_discrimination.md", "tables/nst_effect_table.csv", "tables/nst_roc_coords.csv",
            "figures/nst_roc.png", "figures/nst_roc.pdf", "qc/nst_qc.md", "qc/nst_qc.csv", "draft/nst_draft.md",
            "provenance/nst_spec_used.yaml", "provenance/session_info.txt", "nst_results.json")) {
  must_exist(file.path(outN1, f), paste("N1", f))
}
if (!file.exists(file.path(outN1, "tables", "nst_sample_size.csv")) && !file.exists(file.path(outN1, "tables", "nst_model_coefficients.csv"))) {
  pass("N1: the 10-step pipeline artefacts (sample size, coefficients, nomogram, DCA) were not produced by the nested route")
} else fail("N1: pipeline artefacts leaked into the nested route")
assert_png_is_opaque(file.path(outN1, "figures", "nst_roc.png"), "N1 ROC figure")

tN1 <- cn_read(outN1, "nst", "discrimination")
if (nrow(tN1) == 4L && setequal(tN1$subset, c("full", "flag=1")) && all(c("auc0", "auc1", "dauc", "dauc_lo", "dauc_hi", "p_delong", "lrt_chisq", "lrt_df", "lrt_p") %in% names(tN1))) {
  pass("N1: 2 base sets x (full + 1 subset) = 4 comparison rows with the discrimination.csv column set")
} else fail("N1: unexpected comparison table shape")
hand_cmp <- function(base, add, keep = rep(TRUE, nrow(dN))) {
  vars <- c("y", base, add)
  dd <- dN[keep & stats::complete.cases(dN[, vars]), vars]
  if ("grp" %in% names(dd)) dd$grp <- factor(dd$grp)
  f0 <- stats::as.formula(paste("y ~", paste(base, collapse = "+"))); f1 <- stats::as.formula(paste("y ~", paste(c(base, add), collapse = "+")))
  m0 <- stats::glm(f0, binomial, dd); m1 <- stats::glm(f1, binomial, dd)
  dl <- cn_delong_hand(dd$y, stats::fitted(m0), stats::fitted(m1))
  lr <- stats::anova(m0, m1, test = "Chisq")
  z <- stats::qnorm(0.975); d <- dl$auc1 - dl$auc0
  list(n = nrow(dd), ev = sum(dd$y), auc0 = dl$auc0, auc1 = dl$auc1, dauc = d, lo = d - z * dl$se_diff, hi = d + z * dl$se_diff,
       p = 2 * stats::pnorm(-abs(d / dl$se_diff)), chisq = lr$Deviance[2], df = lr$Df[2], lrt_p = lr$`Pr(>Chi)`[2])
}
near <- function(a, b, tol = 1e-6) isTRUE(all(is.finite(a)) && all(abs(a - b) <= tol))
chk_row <- function(row, h, label) {
  if (nrow(row) == 1L && near(row$n, h$n, 0) && near(row$events, h$ev, 0) && near(row$auc0, h$auc0) && near(row$auc1, h$auc1) &&
      near(row$dauc, h$dauc) && near(row$dauc_lo, h$lo) && near(row$dauc_hi, h$hi) && near(row$p_delong, h$p, 1e-5) &&
      near(row$lrt_chisq, h$chisq, 1e-5) && near(row$lrt_df, h$df, 0) && near(row$lrt_p, h$lrt_p, 1e-8)) {
    pass(sprintf("N1: %s equals the independent hand computation (n, events, both AUCs, delta AUC + CI, DeLong P, LRT chi2/df/P)", label))
  } else fail(sprintf("N1: %s differs from the independent hand computation", label))
}
rowA <- tN1[tN1$subset == "full" & grepl("^a:", tN1$comparison), ]
chk_row(rowA, hand_cmp(c("age", "sex"), "x"), "base set a, full cohort")
rowB <- tN1[tN1$subset == "flag=1" & grepl("^b:", tN1$comparison), ]
chk_row(rowB, hand_cmp(c("age", "sex", "grp"), "x", dN$flag == 1), "base set b (character covariate), subset flag=1")
cc_n <- sum(stats::complete.cases(dN[, c("y", "age", "sex", "x")]))
if (rowA$n == cc_n && cc_n < nrow(dN)) {
  pass(sprintf("N1: complete-case n = %d of %d (the missing added-term rows are excluded from BOTH models)", cc_n, nrow(dN)))
} else fail("N1: complete-case n wrong")
if (cn_have_proc) {
  rr <- tryCatch({
    dd <- dN[stats::complete.cases(dN[, c("y", "age", "sex", "x")]), ]
    m0 <- stats::glm(y ~ age + sex, binomial, dd); m1 <- stats::glm(y ~ age + sex + x, binomial, dd)
    pa <- pROC::roc(dd$y, stats::fitted(m0), levels = c(0, 1), direction = "<", quiet = TRUE)
    pb <- pROC::roc(dd$y, stats::fitted(m1), levels = c(0, 1), direction = "<", quiet = TRUE)
    pROC::roc.test(pb, pa, method = "delong", paired = TRUE)$p.value
  }, error = function(e) NA_real_)
  if (is.finite(rr) && abs(rr - rowA$p_delong) <= 1e-6 * max(rr, 1e-300) + 1e-12) pass("N1: paired DeLong P equals pROC::roc.test(paired = TRUE)")
  else fail("N1: paired DeLong P differs from pROC::roc.test")
}
if (all(tN1$wording == "improved")) pass("N1: strong added biomarker is classed 'improved' (delta AUC >= 0.02, CI excludes 0)") else fail("N1: wording class unexpected")

et1 <- cn_read(outN1, "nst", "effect_table")
if (nrow(et1) == 16L && all(c("term", "analysis_id", "effect_type", "estimate", "ci_low", "ci_high", "n_unweighted", "n_events", "stratum_var", "stratum") %in% names(et1)) &&
    sum(et1$effect_type == "c_index") == 8L && length(unique(et1$analysis_id)) == 4L) {
  pass("N1: effect table has 4 rows per comparison (base AUC, extended AUC, delta AUC, LRT) on the canonical columns")
} else fail("N1: effect table shape unexpected")
if (any(grepl("Biomarker X", et1$term, fixed = TRUE))) pass("N1: --labels reach the effect table terms") else fail("N1: label missing in effect table")

draftN1 <- paste(readLines(file.path(outN1, "draft", "nst_draft.md"), warn = FALSE), collapse = "\n")
if (grepl("Biomarker X", draftN1, fixed = TRUE) && grepl("The event", draftN1, fixed = TRUE)) pass("N1: draft uses the --labels / --outcome-label text") else fail("N1: draft ignores labels")
if (grepl("apparent", draftN1, ignore.case = TRUE) && grepl("no optimism correction", draftN1, fixed = TRUE)) pass("N1: draft states that all performance is apparent") else fail("N1: draft does not say apparent / no optimism correction")
if (grepl("same participants", draftN1, fixed = TRUE)) pass("N1: Methods states the same-rows rule") else fail("N1: Methods lacks the same-rows statement")
if (grepl("improved discrimination", draftN1, fixed = TRUE)) pass("N1: 'improved discrimination' appears for qualifying comparisons") else fail("N1: qualifying wording missing")
qcN1 <- cn_qc(outN1)
if (all(c("CPM-14", "CPM-15", "CPM-16", "CPM-17", "CPM-18", "CPM-19", "CPM-20") %in% qcN1$id) &&
    !any(qcN1$triggered[qcN1$id %in% c("CPM-14", "CPM-16", "CPM-18")])) pass("N1: QC rows CPM-14..CPM-20 present; CPM-14/16/18 not triggered") else fail("N1: QC rows wrong")
rj <- if (requireNamespace("jsonlite", quietly = TRUE)) jsonlite::fromJSON(file.path(outN1, "nst_results.json")) else NULL
if (is.null(rj) || (identical(rj$route, "compare-nested") && rj$n_comparisons == 4L)) pass("N1: results.json records the route and 4 comparisons") else fail("N1: results.json wrong")

# ---- N1b: --spec round trip reproduces the table -----------------------------
specN <- file.path(work, "nst_spec_replay.yaml")
sl <- readLines(file.path(outN1, "provenance", "nst_spec_used.yaml"), warn = FALSE)
replay_outN <- gsub("\\\\", "/", file.path(work, "outN1_replay"))
sl <- sub("outdir: '[^']*'", sprintf("outdir: '%s'", replay_outN), sl)
writeLines(sl, specN)
rN1b <- run_rscript(c("--spec", shQuote(specN)), "scenarioN1b")
tN1b <- tryCatch(cn_read(replay_outN, "nst", "discrimination"), error = function(e) NULL)
if (rN1b$status == 0 && !is.null(tN1b) && isTRUE(all.equal(tN1, tN1b))) pass("N1b: --spec replay of the nested route reproduces an identical discrimination table") else fail("N1b: --spec replay differs or failed")

# ---- N2: --factor-vars changes the df the way it should ----------------------
outN2a <- file.path(work, "outN2a"); outN2b <- file.path(work, "outN2b")
rN2a <- run_rscript(c("--compare-nested", "--data", shQuote(csvN), "--outcome", "y", "--base-covars", "age,sex", "--added-covars", "z,era",
                      "--outdir", shQuote(outN2a), "--prefix", "nst"), "scenarioN2a")
rN2b <- run_rscript(c("--compare-nested", "--data", shQuote(csvN), "--outcome", "y", "--base-covars", "age,sex", "--added-covars", "z,era",
                      "--factor-vars", "era", "--outdir", shQuote(outN2b), "--prefix", "nst"), "scenarioN2b")
dfa <- tryCatch(cn_read(outN2a, "nst", "discrimination")$lrt_df, error = function(e) NA)
dfb <- tryCatch(cn_read(outN2b, "nst", "discrimination")$lrt_df, error = function(e) NA)
if (isTRUE(dfa == 2) && isTRUE(dfb == 3)) pass("N2: integer-coded era is linear (df 2) without --factor-vars and categorical (df 3) with it") else fail(sprintf("N2: factor-vars df check failed (got %s and %s)", format(dfa), format(dfb)))

# ---- N3: statistically detectable but clinically negligible ------------------
dNeg <- cn_sim(40000, bx = 0, bz = 0.15, seed = 11)
csvNeg <- file.path(work, "nested_negl.csv"); utils::write.csv(dNeg, csvNeg, row.names = FALSE)
outN3 <- file.path(work, "outN3")
rN3 <- run_rscript(c("--compare-nested", "--data", shQuote(csvNeg), "--outcome", "y", "--base-covars", "age,sex", "--added-covars", "z",
                     "--outdir", shQuote(outN3), "--prefix", "nst"), "scenarioN3")
tN3 <- tryCatch(cn_read(outN3, "nst", "discrimination"), error = function(e) NULL)
if (rN3$status == 0 && !is.null(tN3) && tN3$dauc_lo > 0 && tN3$dauc < 0.01 && tN3$wording == "negligible") {
  pass(sprintf("N3: delta AUC %.4f with CI excluding 0 and below 0.01 is classed 'negligible'", tN3$dauc))
} else fail("N3: negligible-class fixture did not behave as constructed")
qcN3 <- tryCatch(cn_qc(outN3), error = function(e) NULL)
if (!is.null(qcN3) && qcN3$triggered[qcN3$id == "CPM-15"] && !qcN3$blocking[qcN3$id == "CPM-15"]) pass("N3: CPM-15 (detectable but negligible) triggers as a non-blocking warning") else fail("N3: CPM-15 did not trigger as expected")
draftN3 <- tryCatch(paste(readLines(file.path(outN3, "draft", "nst_draft.md"), warn = FALSE), collapse = "\n"), error = function(e) "")
if (nzchar(draftN3) && !grepl("DRAFT WITHHELD", draftN3, fixed = TRUE)) pass("N3: draft is produced (the wording safety net does not withhold a correctly worded draft)") else fail("N3: draft withheld or missing")
if (grepl("clinically negligible", draftN3, fixed = TRUE) && !grepl(.CPM_NESTED_BANNED_RE, draftN3, ignore.case = TRUE, perl = TRUE)) {
  pass("N3: draft says 'clinically negligible' and never uses improved-prediction wording")
} else fail("N3: draft wording wrong for a negligible increment")

# ---- N4: CI includes zero ---------------------------------------------------
dNull <- cn_sim(3000, bx = 0, bz = 0, seed = 6)
csvNull <- file.path(work, "nested_null.csv"); utils::write.csv(dNull, csvNull, row.names = FALSE)
outN4 <- file.path(work, "outN4")
rN4 <- run_rscript(c("--compare-nested", "--data", shQuote(csvNull), "--outcome", "y", "--base-covars", "age,sex", "--added-covars", "z",
                     "--outdir", shQuote(outN4), "--prefix", "nst"), "scenarioN4")
tN4 <- tryCatch(cn_read(outN4, "nst", "discrimination"), error = function(e) NULL)
draftN4 <- tryCatch(paste(readLines(file.path(outN4, "draft", "nst_draft.md"), warn = FALSE), collapse = "\n"), error = function(e) "")
if (!is.null(tN4) && tN4$wording == "none" && grepl("no AUC increment was demonstrated", draftN4, fixed = TRUE) &&
    !grepl(.CPM_NESTED_BANNED_RE, draftN4, ignore.case = TRUE, perl = TRUE)) pass("N4: a null added term is classed 'none' with no improved-prediction wording") else fail("N4: null added term wording wrong")

# ---- unit checks: wording classes, wording gate, QC rules, same-rows --------
w <- cpm_nested_wording
if (identical(w(0.0015, 0.0006, 0.0023), "negligible") && identical(w(0.025, 0.01, 0.04), "improved") &&
    identical(w(0.025, -0.01, 0.06), "none") && identical(w(0.015, 0.005, 0.025), "small") &&
    identical(w(-0.01, -0.02, -0.001), "lower") && identical(w(0.02, 0.0001, 0.04), "improved") && identical(w(0.0199, 0.001, 0.04), "small") &&
    identical(w(NA_real_, NA_real_, NA_real_), "undetermined")) {
  pass("unit: wording classes (improved needs delta >= 0.02 AND CI excluding 0; the D5 full-cohort row is negligible)")
} else fail("unit: wording class boundaries wrong")
mkrow <- function(wd, dauc) data.frame(outcome = "y", comparison = "a: x vs + z", subset = "full", n = 1000L, events = 200L,
  base_model = "x", added = "z", auc0 = 0.7, auc0_lo = 0.67, auc0_hi = 0.73, auc1 = 0.7 + dauc, auc1_lo = 0.67, auc1_hi = 0.73,
  dauc = dauc, dauc_lo = dauc - 0.005, dauc_hi = dauc + 0.005, p_delong = 0.01, lrt_chisq = 10, lrt_df = 1, lrt_p = 0.002,
  base_name = "a", same_rows = TRUE, converged = TRUE, separation = FALSE, epv = 40, comparison_id = "a | full", wording = wd, stringsAsFactors = FALSE)
para_by_class <- vapply(c("improved", "small", "negligible", "lower", "none"), function(wd) {
  dd <- switch(wd, improved = 0.03, small = 0.015, negligible = 0.004, lower = -0.02, none = 0.0)
  r <- mkrow(wd, dd)
  if (wd == "none") { r$dauc_lo <- -0.01; r$dauc_hi <- 0.01 }
  if (wd == "lower") { r$dauc_lo <- -0.03; r$dauc_hi <- -0.01 }
  cpm_nested_paragraph(r)
}, character(1))
hits <- grepl(.CPM_NESTED_BANNED_RE, para_by_class, ignore.case = TRUE, perl = TRUE)
if (identical(unname(hits), c(TRUE, FALSE, FALSE, FALSE, FALSE))) pass("unit: only the 'improved' paragraph contains improved-prediction wording; small/negligible/lower/none never do") else fail(sprintf("unit: banned-phrase hits = %s", paste(hits, collapse = ",")))

tabq <- rbind(mkrow("small", 0.015), mkrow("improved", 0.03)); tabq$comparison_id <- c("a | full", "b | full")
qq <- cpm_nested_qc(list(tab = tabq, paragraphs = c("Adding it gave improved prediction of the outcome.", "improved discrimination"), other_text = ""))
if (qq$triggered[qq$id == "CPM-16"] && qq$blocking[qq$id == "CPM-16"]) pass("unit: CPM-16 blocks a draft that says 'improved prediction' for a comparison below 0.02") else fail("unit: CPM-16 did not fire on a banned phrase attached to a non-qualifying comparison")
qq2 <- cpm_nested_qc(list(tab = tabq, paragraphs = c("small gain", "improved discrimination"), other_text = ""))
if (!qq2$triggered[qq2$id == "CPM-16"]) pass("unit: CPM-16 stays quiet when the phrase is attached only to a qualifying comparison") else fail("unit: CPM-16 false positive")
tb <- mkrow("improved", 0.03); tb$same_rows <- FALSE; tb$converged <- FALSE; tb$separation <- TRUE; tb$epv <- 4
qq3 <- cpm_nested_qc(list(tab = tb, paragraphs = "improved discrimination", other_text = ""))
ids_t <- qq3$id[qq3$triggered]
if (all(c("CPM-14", "CPM-17", "CPM-18", "CPM-19", "CPM-20") %in% ids_t) && all(qq3$blocking[qq3$id %in% c("CPM-14", "CPM-18")])) {
  pass("unit: CPM-14 (same rows) and CPM-18 (non-convergence) block; CPM-17/19/20 trigger as warnings")
} else fail("unit: QC rules CPM-14/17/18/19/20 wrong")

dU <- cn_sim(500, 0.5, 0, 3)
mU0 <- stats::glm(y ~ age, binomial, dU); mU1 <- stats::glm(y ~ age + x, binomial, dU[-1, ])
r_mm <- tryCatch({ cpm_nested_assert_same_rows(mU0, mU1, "unit"); "no error" }, error = function(e) conditionMessage(e))
if (grepl("MS_NESTED_ROW_MISMATCH", r_mm, fixed = TRUE)) pass("unit: models fitted on different rows are refused with MS_NESTED_ROW_MISMATCH") else fail("unit: row-mismatch assertion did not fire")
mU2 <- stats::glm(y ~ age + x, binomial, dU)
if (isTRUE(cpm_nested_assert_same_rows(mU0, mU2, "unit"))) pass("unit: identical rows pass the assertion") else fail("unit: same-rows assertion failed on identical rows")
bs <- cpm_nested_parse_base_sets(NULL, "a=age,sex;b=age,grp")
if (identical(names(bs), c("a", "b")) && identical(bs$b, c("age", "grp")) && identical(cpm_nested_parse_base_sets("age,sex", NULL), list(base = c("age", "sex")))) pass("unit: --base-sets / --base-covars parsing") else fail("unit: base set parsing wrong")
perr <- function(expr) tryCatch({ force(expr); "no error" }, error = function(e) conditionMessage(e))
if (grepl("MS_INVALID_PARAMETER", perr(cpm_nested_parse_base_sets("a", "x=a")), fixed = TRUE) && grepl("MS_INVALID_PARAMETER", perr(cpm_nested_parse_base_sets(NULL, NULL)), fixed = TRUE) &&
    grepl("MS_INVALID_PARAMETER", perr(cpm_nested_parse_base_sets(NULL, "a=x;a=y")), fixed = TRUE)) {
  pass("unit: both / neither / duplicate-name base set specifications are refused")
} else fail("unit: base-set refusals wrong")

# ---- typed refusals through the CLI (no scientific artefact written) ---------
refuse <- function(label, args, code, od) {
  r <- run_rscript(c("--compare-nested", args, "--outdir", shQuote(od), "--prefix", "nst"), paste0("scenarioN_", label))
  if (r$status != 0 && any(grepl(code, r$log, fixed = TRUE)) && cn_no_tables(od)) pass(sprintf("refusal %s: exits non-zero with %s and writes no table/draft", label, code))
  else fail(sprintf("refusal %s: expected %s with no artefacts (status %s)", label, code, format(r$status)))
}
refuse("no_base", c("--data", shQuote(csvN), "--outcome", "y", "--added-covars", "x"), "MS_INVALID_PARAMETER", file.path(work, "outNr1"))
refuse("both_base", c("--data", shQuote(csvN), "--outcome", "y", "--added-covars", "x", "--base-covars", "age", "--base-sets", shQuote("a=age")), "MS_INVALID_PARAMETER", file.path(work, "outNr2"))
refuse("overlap", c("--data", shQuote(csvN), "--outcome", "y", "--added-covars", "age", "--base-covars", "age,sex"), "MS_INVALID_PARAMETER", file.path(work, "outNr3"))
refuse("missing_col", c("--data", shQuote(csvN), "--outcome", "y", "--added-covars", "no_such_col", "--base-covars", "age"), "MS_MISSING_COLUMNS", file.path(work, "outNr4"))
refuse("outcome_not_01", c("--data", shQuote(csvN), "--outcome", "age", "--added-covars", "x", "--base-covars", "sex"), "MS_INVALID_PARAMETER", file.path(work, "outNr5"))
refuse("aliased_added", c("--data", shQuote(csvN), "--outcome", "y", "--added-covars", "age_copy", "--base-covars", "age,sex"), "MS_INVALID_PARAMETER", file.path(work, "outNr6"))
refuse("subset_no_levels", c("--data", shQuote(csvN), "--outcome", "y", "--added-covars", "x", "--base-covars", "age", "--subset-var", "flag"), "MS_INVALID_PARAMETER", file.path(work, "outNr7"))
refuse("subset_bad_level", c("--data", shQuote(csvN), "--outcome", "y", "--added-covars", "x", "--base-covars", "age", "--subset-var", "flag", "--subset-levels", "9"), "MS_INVALID_PARAMETER", file.path(work, "outNr8"))

rH <- run_rscript("--help", "scenarioN_help")
if (any(grepl("--compare-nested", rH$log, fixed = TRUE)) && any(grepl("--base-sets", rH$log, fixed = TRUE)) && any(grepl("--factor-vars", rH$log, fixed = TRUE))) pass("--help documents --compare-nested, --base-sets and --factor-vars") else fail("--help does not document the nested route")

# ------------------------------------------------------ graphics hygiene ----
if (!file.exists(file.path(cwd0, "Rplots.pdf"))) pass("no Rplots.pdf leaked into the caller's cwd") else fail("Rplots.pdf WAS leaked into the caller's cwd")

cat("\n", if (ok) "ALL SMOKE CHECKS PASSED" else "SOME SMOKE CHECKS FAILED", "\n", sep = "")
cat(sprintf("PASS %d / FAIL %d\n", n_pass, n_fail))
quit(status = if (ok) 0 else 1)

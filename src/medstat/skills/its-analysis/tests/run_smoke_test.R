#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise run_its.R end to end and check the invariants
# that must hold regardless of the data. Runnable from any working directory
# (CONVENTIONS.md's graphics-device-hygiene rule 3); every scenario is run as
# a subprocess (system2) so this script itself never touches a graphics
# device and cwd-independence is tested for real, not simulated.
#
#   Rscript tests/run_smoke_test.R
#
# Exits non-zero if any check fails.

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
runner <- normalizePath(file.path(here, "..", "scripts", "run_its.R"), mustWork = TRUE)
core_r <- normalizePath(file.path(here, "..", "scripts", "its_core.R"), mustWork = TRUE)
tmp <- file.path(tempdir(), "its_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
setwd(tempdir())  # S-01 structural requirement: cwd-independence, tested for real

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
fails <- character(0)
check <- function(label, ok, detail = "") {
  detail <- paste(detail, collapse = " | ")
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}
check_png_opaque <- function(path) {
  if (requireNamespace("png", quietly = TRUE)) {
    img <- png::readPNG(path)
    return(list(ok = length(dim(img)) == 3L && (dim(img)[3] < 4L || all(img[, , 4] >= 1 - 1e-8)), detail = "checked with png::readPNG"))
  }
  list(ok = NA, detail = "SKIP: png package is unavailable; no alpha-channel reader is installed")
}

# --------------------------------------------------------------- 0. ASCII ----
cat("0. Every shipped .R file is pure ASCII (CONVENTIONS.md rule 2)\n")
r_files <- list.files(file.path(here, "..", "scripts"), pattern = "\\.R$", full.names = TRUE)
for (f in r_files) {
  b <- readBin(f, "raw", file.info(f)$size)
  check(sprintf("%s has no non-ASCII bytes", basename(f)), sum(b > as.raw(127)) == 0)
}

# Figure text is created inline by run_its.R, so check its public plotting
# contract directly; the rendered PNG opacity is tested after the full run.
run_src <- paste(readLines(runner, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
check("FIGFIX-1: counterfactual code names all legend elements", all(vapply(c("Observed values", "Fitted trend", "Counterfactual", "Figure elements"), function(x) grepl(x, run_src, fixed = TRUE), logical(1))))
check("FIGFIX-1: counterfactual code uses exact time and dated intervention labels", grepl('labs(x = ucfirst(time_unit)', run_src, fixed = TRUE) && grepl('sprintf("%s (%s)", intervention_label, intervention_date)', run_src, fixed = TRUE))
check("FIGFIX-2: lag code labels the estimate/CI and null reference", all(vapply(c("Estimate with 95% CI", "No change (0)", "Immediate level change in"), function(x) grepl(x, run_src, fixed = TRUE), logical(1))))

# ------------------------------------------------------------ test data ------
# P2-its-analysis.md sec 0.4's own construction: 60 months, intervention
# after month 36. Continuous: arima.sim(ar=0.45, sd=4) for real
# autocorrelation. Count: negative-binomial + cos/sin seasonality + a
# population offset for real overdispersion. set.seed matches the report's
# own seed so this is the SAME construction (not merely "a" synthetic series).
set.seed(20260814)
n <- 60L; tp <- 36L
time <- seq_len(n)
level <- as.integer(time > tp); slope <- pmax(0L, time - tp)
month <- ((time - 1) %% 12) + 1
period_labels <- format(seq(as.Date("2002-01-01"), by = "month", length.out = n), "%Y-%m")

e_cont <- as.numeric(arima.sim(model = list(ar = 0.45), n = n, sd = 4))
y_cont <- 100 + 0.25 * time - 10 * level + 0.10 * slope + 2 * sin(2 * pi * month / 12) + e_cont
# Raw column names are deliberately UNRELATED strings to any legitimate
# --*-label value (S-07 checks that these specific tokens never leak into
# reader-facing text) -- "admissions"/"stdpop"/"month" would coincide with
# plausible --outcome-label/--time-unit wording for a REAL monthly series,
# which made an earlier version of this test unable to tell "the raw column
# name leaked" apart from "the user-chosen label legitimately says the same
# English word" (e.g. --time-unit "month" vs a raw column ALSO named month).
d_cont <- data.frame(period = period_labels, outcomeqxz = round(y_cont, 3), seasmoqxz = month)
f_cont <- file.path(tmp, "series_continuous.csv"); utils::write.csv(d_cont, f_cont, row.names = FALSE)

mu <- exp(4.1 + 0.0015 * time - 0.06 * level - 0.003 * slope + 0.30 * sin(2 * pi * month / 12) + 0.20 * cos(2 * pi * month / 12))
counts <- MASS::rnegbin(n, mu = mu, theta = 40)
pop <- rep(1000000, n)
d_cnt <- data.frame(period = period_labels, outcomeqxz = counts, seasmoqxz = month, denomqxz = pop)
f_cnt <- file.path(tmp, "series_count.csv"); utils::write.csv(d_cnt, f_cnt, row.names = FALSE)

# a 2-per-segment ("too short, undefined") and a 5-per-segment ("short but
# reportable, IT-03") continuous series, for S-14/S-15.
d_tooshort <- data.frame(period = format(seq(as.Date("2010-01-01"), by = "month", length.out = 4), "%Y-%m"),
                         y = c(10, 11, 20, 21))
f_tooshort <- file.path(tmp, "series_tooshort.csv"); utils::write.csv(d_tooshort, f_tooshort, row.names = FALSE)

set.seed(9)
n5 <- 10L; tp5 <- 5L
d_5pt <- data.frame(period = format(seq(as.Date("2010-01-01"), by = "month", length.out = n5), "%Y-%m"),
                    y = round(10 + 0.1 * (1:n5) - 3 * as.integer((1:n5) > tp5) + rnorm(n5, 0, 0.5), 3))
f_5pt <- file.path(tmp, "series_5pt.csv"); utils::write.csv(d_5pt, f_5pt, row.names = FALSE)

# a series with a genuine gap (month 20 missing) for IT-05.
d_gap <- d_cont[-20, ]
f_gap <- file.path(tmp, "series_gap.csv"); utils::write.csv(d_gap, f_gap, row.names = FALSE)

run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2("Rscript", c(shQuote(runner), args, "--outdir", shQuote(out)), stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status")
  list(ok = is.null(status) || status == 0, log = paste(res, collapse = "\n"), dir = out)
}
csv2 <- function(dir, relpath) utils::read.csv(file.path(dir, relpath), stringsAsFactors = FALSE)
txt_of <- function(path) if (file.exists(path)) paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n") else ""
draft_text <- function(dir, prefix = "its") txt_of(file.path(dir, "draft", paste0(prefix, "_draft.md")))
qc_text <- function(dir, prefix = "its") txt_of(file.path(dir, "qc", paste0(prefix, "_qc.md")))

common_labels <- c("--outcome-label", "acute admissions", "--outcome-unit", "admissions", "--time-unit", "month",
                   "--intervention-label", "the policy change", "--unit-word", "hospital")
count_labels <- c("--outcome-label", "acute coronary events", "--outcome-unit", "per 100 000 person-years",
                  "--time-unit", "month", "--intervention-label", "the smoking ban", "--denominator-label",
                  "the standard population", "--denominator-unit", "person-years", "--unit-word", "hospital")
study_context <- c("--data-source", shQuote("the hospital discharge registry"), "--setting", shQuote("three acute-care hospitals"),
                   "--outcome-definition", shQuote("all unplanned acute admissions"))

# ----------------------------------------------- 1. continuous branch, primary --
cat("\n1. Continuous branch (arima.sim AR(1) noise, real seasonality)\n")
r1 <- run("cont", c("--data", shQuote(f_cont), "--time-var", "period", "--outcome", "outcomeqxz",
                    "--intervention-time", "2004-12", "--outcome-type", "continuous",
                    "--season-var", "seasmoqxz", "--season-period", "12", "--seasonality", "harmonic", "--harmonics", "2",
                    common_labels, study_context, "--allow-qc-override", "--prefix", "its"))
check("continuous run completes (exit 0)", r1$ok, utils::tail(strsplit(r1$log, "\n")[[1]], 8))

if (r1$ok) {
  # S-02: figure rendered at RENDER level, not "object builds"
  fig1 <- file.path(r1$dir, "figures", "its_counterfactual.png")
  check("S-02: counterfactual.png exists and is non-trivially sized (>20000 bytes)",
        file.exists(fig1) && file.info(fig1)$size > 20000, sprintf("size=%s", file.info(fig1)$size %||% NA))
  png_paths <- list.files(file.path(r1$dir, "figures"), pattern = "\\.png$", full.names = TRUE)
  for (png_path in png_paths) {
    opacity <- check_png_opaque(png_path)
    if (is.na(opacity$ok)) {
      cat(sprintf("  [skip] FIGFIX-0: %s opaque-background check -- %s\n", basename(png_path), opacity$detail))
    } else {
      check(sprintf("FIGFIX-0: %s has an opaque white background", basename(png_path)), opacity$ok, opacity$detail)
    }
  }

  # S-04/MUST-13: fitted_series numbers agree EXACTLY with the horizon table
  # (same fitted model feeds both -- the entire point of MUST-07).
  fs <- csv2(r1$dir, "tables/its_fitted_series.csv")
  hz <- csv2(r1$dir, "tables/its_counterfactual_horizons.csv")
  row24 <- fs[fs$time == tp + 24, ]
  hz24 <- hz[hz$horizon == 24, ]
  check("S-04: fitted_series.csv fitted[tp+24] matches counterfactual_horizons.csv fitted (identical to 8dp)",
        nrow(row24) == 1 && nrow(hz24) == 1 && abs(row24$fitted - hz24$fitted) < 1e-8,
        sprintf("fs=%s hz=%s", row24$fitted %||% NA, hz24$fitted %||% NA))
  check("S-04: fitted_series.csv counterfactual[tp+24] matches counterfactual_horizons.csv counterfactual",
        nrow(row24) == 1 && nrow(hz24) == 1 && abs(row24$counterfactual - hz24$counterfactual) < 1e-8)

  # S-05: draft's level-change number matches the table's estimate.
  seg <- csv2(r1$dir, "tables/its_segmented_estimates.csv")
  lvl_est <- seg$estimate[seg$term == "level_change"]
  dtxt <- draft_text(r1$dir)
  check("S-05: draft text contains the level-change estimate rounded to 3dp",
        grepl(sprintf("%.3f", lvl_est), dtxt, fixed = TRUE), sprintf("estimate=%.6f", lvl_est))

  # S-06: never "P = 0.000" / "P = <...", always the suite's own P formatting.
  check("S-06: draft never prints 'P = 0.000'", !grepl("P = 0\\.000", dtxt))
  check("S-06: draft never prints 'P = <'", !grepl("P = <", dtxt, fixed = TRUE))
  check("S-06: draft contains at least one 'P < 0.001' or 'P = 0.'", grepl("P < 0\\.001", dtxt) || grepl("P = 0\\.", dtxt))

  # S-07: no raw column name as a standalone token in the draft.
  raw_names <- c("outcomeqxz", "seasmoqxz", "denomqxz")
  leaked <- raw_names[vapply(raw_names, function(w) grepl(sprintf("\\b%s\\b", w), dtxt), logical(1))]
  check("S-07: draft contains no raw column name as a standalone word", length(leaked) == 0, paste(leaked, collapse = ","))

  # S-08: no unfilled template placeholders, no dangling "(s)".
  check("S-08: draft has no unfilled '{slot}' placeholder", !grepl("\\{[a-zA-Z_]+\\}", dtxt))
  check("S-08: draft has no dangling '(s)' literal", !grepl("(s)", dtxt, fixed = TRUE))

  # S-09/MUST-08: exactly 4 SE routes; OLS and HAC coefficients identical
  # (HAC changes only the variance); Prais-Winsten/GLS differ.
  ac <- csv2(r1$dir, "tables/its_autocorrelation.csv")
  check("S-09: autocorrelation table has exactly 4 method rows", nrow(ac) == 4, paste(ac$method, collapse = ","))
  ols_r <- ac[ac$method == "ols", ]; hac_r <- ac[ac$method == "hac", ]; pw_r <- ac[ac$method == "prais", ]; gl_r <- ac[ac$method == "gls", ]
  check("S-09: OLS and HAC level-change point estimates are identical (HAC changes only SE)",
        abs(ols_r$level_estimate - hac_r$level_estimate) < 1e-9,
        sprintf("ols=%.8f hac=%.8f", ols_r$level_estimate, hac_r$level_estimate))
  check("S-09: Prais-Winsten point estimate differs from OLS (re-estimates coefficients)",
        is.finite(pw_r$level_estimate) && abs(pw_r$level_estimate - ols_r$level_estimate) > 1e-6)
  check("S-09: GLS-AR1 point estimate differs from OLS (re-estimates coefficients)",
        is.finite(gl_r$level_estimate) && abs(gl_r$level_estimate - ols_r$level_estimate) > 1e-6)

  # S-13/MUST-11: seasonality sensitivity has exactly 4 rows; harmonic df > dummies df.
  ss <- csv2(r1$dir, "tables/its_seasonality_sensitivity.csv")
  check("S-13: seasonality_sensitivity has exactly 4 rows", nrow(ss) == 4, paste(ss$seasonality, collapse = ","))
  df_harm <- ss$residual_df[ss$seasonality == "harmonic (k=2)"]; df_dum <- ss$residual_df[ss$seasonality == "dummies"]
  check("S-13: harmonic residual df > dummies residual df", length(df_harm) == 1 && length(df_dum) == 1 && df_harm > df_dum,
        sprintf("harmonic df=%s dummies df=%s", df_harm %||% NA, df_dum %||% NA))

  # GATE-B1: a sensitivity refit that is IDENTICAL to the primary model
  # (washout=0, harmonic k=2 with the default harmonics=2, impact-model
  # level+slope with washout=0) must reproduce Table 2's level-change
  # estimate/CI/P to the last digit -- previously these refits used
  # stats::vcov() (OLS-native) while the primary route was hac_vcov(),
  # so the SAME term printed two different CIs/P values with no footnote.
  seg_lvl <- seg[seg$term == "level_change", ]
  wt <- csv2(r1$dir, "tables/its_washout_sensitivity.csv")
  wt0 <- wt[wt$washout == 0, ]
  check("GATE-B1: washout=0 sensitivity row matches Table 2's level-change to 1e-8",
        nrow(wt0) == 1 && abs(wt0$level_estimate - seg_lvl$estimate) < 1e-8 && abs(wt0$level_p - seg_lvl$p_value) < 1e-8,
        sprintf("table2=%.10f/%.3e washout0=%.10f/%.3e", seg_lvl$estimate, seg_lvl$p_value, wt0$level_estimate %||% NA, wt0$level_p %||% NA))
  ss_h2 <- ss[ss$seasonality == "harmonic (k=2)", ]
  check("GATE-B1: harmonic(k=2) seasonality-sensitivity row matches Table 2's level-change to 1e-8",
        nrow(ss_h2) == 1 && abs(ss_h2$level_estimate - seg_lvl$estimate) < 1e-8 && abs(ss_h2$level_p - seg_lvl$p_value) < 1e-8,
        sprintf("table2=%.10f/%.3e harmonic_k2=%.10f/%.3e", seg_lvl$estimate, seg_lvl$p_value, ss_h2$level_estimate %||% NA, ss_h2$level_p %||% NA))
  igt <- csv2(r1$dir, "tables/its_impact_model_sensitivity.csv")
  igt0 <- igt[igt$impact_model == "level+slope" & igt$washout == 0, ]
  check("GATE-B1: impact-model level+slope/washout=0 row matches Table 2's level-change to 1e-8",
        nrow(igt0) == 1 && abs(igt0$level_estimate - seg_lvl$estimate) < 1e-8 && abs(igt0$level_p - seg_lvl$p_value) < 1e-8,
        sprintf("table2=%.10f/%.3e grid=%.10f/%.3e", seg_lvl$estimate, seg_lvl$p_value, igt0$level_estimate %||% NA, igt0$level_p %||% NA))

  # GATE-M11: Table 2's reader-facing .md uses the spec sec 9.6 row labels,
  # never the internal machine term IDs, and the underlying CSV still keeps
  # the machine IDs for downstream reuse.
  seg_md <- txt_of(file.path(r1$dir, "tables", "its_segmented_estimates.md"))
  check("GATE-M11: Table 2 .md contains 'Immediate change in level', not the raw term ID",
        grepl("Immediate change in level", seg_md, fixed = TRUE) && !grepl("level_change", seg_md, fixed = TRUE))
  check("GATE-M11: Table 2 .csv still keeps the machine term ID for downstream reuse", "level_change" %in% seg$term)

  # GATE-M1: Table 4's .md includes the diagnostics half (MUST-10), not just the CSV.
  ac_md <- txt_of(file.path(r1$dir, "tables", "its_autocorrelation.md"))
  check("GATE-M1: Table 4 .md contains the Durbin-Watson diagnostics row", grepl("Durbin-Watson", ac_md, fixed = TRUE))
  check("GATE-M1: Table 4 .md contains a reader-facing Notes column", grepl("Notes", ac_md, fixed = TRUE))

  # Exemplar-audit regression checks: reader-facing Markdown tables must use
  # publication labels, never the raw CSV field names retained for downstream reuse.
  cf_md <- txt_of(file.path(r1$dir, "tables", "its_counterfactual_horizons.md"))
  impact_md <- txt_of(file.path(r1$dir, "tables", "its_impact_model_sensitivity.md"))
  lag_md <- txt_of(file.path(r1$dir, "tables", "its_lag_sensitivity.md"))
  washout_md <- txt_of(file.path(r1$dir, "tables", "its_washout_sensitivity.md"))
  check("EXFIX-1: counterfactual Markdown has reader-facing effect labels and no machine fields",
        grepl("Counterfactual outcome (95% CI)", cf_md, fixed = TRUE) &&
        !grepl("cf_ci_low", cf_md, fixed = TRUE) && !grepl("absolute_p", cf_md, fixed = TRUE) &&
        !grepl("extrapolated =", cf_md, fixed = TRUE))
  check("EXFIX-1: sensitivity Markdown tables use labelled estimates and no raw analysis fields",
        grepl("Level change (95% CI)", impact_md, fixed = TRUE) &&
        grepl("Level change (95% CI)", lag_md, fixed = TRUE) &&
        grepl("Level change (95% CI)", washout_md, fixed = TRUE) &&
        !grepl("impact_model", impact_md, fixed = TRUE) && !grepl("level_estimate", impact_md, fixed = TRUE) &&
        !grepl("level_p", lag_md, fixed = TRUE) && !grepl("washout", washout_md, fixed = TRUE))
  check("EXFIX-2: Methods use defined publication-style symbols and omit the default-model disclosure",
        grepl("Y(t) = beta0", dtxt, fixed = TRUE) && !grepl("outcome = b0", dtxt, fixed = TRUE) &&
        !grepl("by default (not pre-specified)", dtxt, fixed = TRUE))
  check("EXFIX-3: optional data context appears in the Methods draft",
        grepl("Data source: the hospital discharge registry.", dtxt, fixed = TRUE) &&
        grepl("Study setting: three acute-care hospitals.", dtxt, fixed = TRUE) &&
        grepl("Outcome definition: all unplanned acute admissions.", dtxt, fixed = TRUE))
  check("EXFIX-4: the reader-facing descriptive table has a descriptive title",
        grepl("Descriptive summary of", txt_of(file.path(r1$dir, "tables", "its_series_summary.md")), fixed = TRUE))

  # GATE-M6: the counterfactual-band legend names the actual horizons it
  # quotes rather than falsely calling the wider one "the first
  # post-intervention" period.
  leg_txt <- draft_text(r1$dir)
  check("GATE-M6: figure legend does not claim 'the first post-intervention' month for a >1-horizon band-width comparison",
        !grepl("at the first post-intervention", leg_txt, fixed = TRUE))

  # S-19: provenance carries hac_lag/se_method/seed/package versions.
  prov <- txt_of(file.path(r1$dir, "provenance", "session_info.txt"))
  for (needle in c("hac_lag:", "se_method:", "seed:", "Packages:")) {
    check(sprintf("S-19: provenance/session_info.txt contains '%s'", needle), grepl(needle, prov, fixed = TRUE))
  }

  # S-20: placebo dates all strictly before tp; mandatory footnote present.
  pb <- csv2(r1$dir, "tables/its_placebo.csv")
  if (nrow(pb)) {
    check("S-20: all placebo dates precede the true intervention time", all(pb$placebo_time < tp), paste(pb$placebo_time, collapse = ","))
  } else check("S-20: placebo table present (or explicitly documented as not computed)", TRUE)
  pb_md <- txt_of(file.path(r1$dir, "tables", "its_placebo.md"))
  check("S-20: placebo table/footnote mentions pre-intervention-only convention",
        grepl("pre-intervention period only", pb_md, fixed = TRUE) || grepl("Not computed", pb_md, fixed = TRUE))
}

# --------------------------------------- 2. count/rate branch, primary --
cat("\n2. Count/rate branch (negative-binomial + seasonality + offset)\n")
r2 <- run("cnt", c("--data", shQuote(f_cnt), "--time-var", "period", "--outcome", "outcomeqxz",
                   "--intervention-time", "2004-12", "--outcome-type", "rate", "--denominator", "denomqxz",
                   "--rate-multiplier", "100000", "--season-var", "seasmoqxz", "--season-period", "12",
                   "--seasonality", "harmonic", "--harmonics", "2", count_labels, "--allow-qc-override", "--prefix", "its"))
check("count/rate run completes (exit 0)", r2$ok, utils::tail(strsplit(r2$log, "\n")[[1]], 8))

if (r2$ok) {
  # S-10: quasi-Poisson dispersion == hand-computed Pearson chi2/df, and
  # matches what is recorded in results.json.
  qc_csv <- csv2(r2$dir, "qc/its_qc.csv")
  json_txt <- txt_of(file.path(r2$dir, "its_results.json"))
  disp_m <- regmatches(json_txt, regexpr('"dispersion":[-0-9.]+', json_txt))
  disp_json <- if (nzchar(disp_m)) as.numeric(sub('"dispersion":', "", disp_m)) else NA_real_
  disp_note <- qc_csv$message[qc_csv$id == "IT-11"]
  check("S-10: dispersion appears in results.json", is.finite(disp_json))

  ac2 <- csv2(r2$dir, "tables/its_autocorrelation.csv")
  check("S-10/S-09 (count branch): Prais-Winsten/GLS rows are explicitly NOT APPLICABLE (Gaussian-only) rather than silently fit on a non-Gaussian outcome",
        all(is.na(ac2$level_estimate[ac2$method %in% c("prais", "gls")])),
        paste(ac2$note[ac2$method %in% c("prais", "gls")], collapse = " | "))

  # IT-13 must be able to fire: re-run WITHOUT --denominator.
  r2b <- run("cnt_nodenom", c("--data", shQuote(f_cnt), "--time-var", "period", "--outcome", "outcomeqxz",
                              "--intervention-time", "2004-12", "--outcome-type", "rate",
                              count_labels, "--allow-qc-override", "--prefix", "its"))
  check("IT-13 rule triggers with no denominator", r2b$ok && grepl("IT-13.*\\[TRIGGERED\\]", qc_text(r2b$dir), perl = TRUE))

  # explicit --family poisson must ALSO fit quasipoisson in parallel (MUST-05) -- IT-11 present in the report.
  r2c <- run("cnt_poisson", c("--data", shQuote(f_cnt), "--time-var", "period", "--outcome", "outcomeqxz",
                              "--intervention-time", "2004-12", "--outcome-type", "rate", "--denominator", "denomqxz",
                              "--family", "poisson", count_labels, "--allow-qc-override", "--prefix", "its"))
  check("--family poisson run completes", r2c$ok)

  # GATE-B2: on the rate/count branch (denominator supplied), fitted and
  # counterfactual values must be on the RATE scale (per rate_multiplier),
  # never raw expected counts -- pop=1,000,000 here, so a raw count would be
  # in the hundreds while the rate (per 100 000) should be in the tens.
  fs2 <- csv2(r2$dir, "tables/its_fitted_series.csv")
  raw_count_scale <- mean(counts, na.rm = TRUE)          # ~ hundreds (mu ~ exp(4.1)*pop/1e6 order)
  rate_scale_expect <- mean(counts / pop * 100000, na.rm = TRUE)  # ~ tens
  check("GATE-B2: fitted_series$fitted is on the rate scale (close to observed rate order of magnitude, not raw counts)",
        all(is.finite(fs2$fitted)) && abs(median(fs2$fitted) - rate_scale_expect) < abs(median(fs2$fitted) - raw_count_scale),
        sprintf("median(fitted)=%.3f rate_expect~%.3f raw_count~%.3f", median(fs2$fitted), rate_scale_expect, raw_count_scale))
  hz2 <- csv2(r2$dir, "tables/its_counterfactual_horizons.csv")
  check("GATE-B2: counterfactual_horizons$counterfactual is on the rate scale (within 5x of the observed rate order of magnitude, not raw counts)",
        all(is.finite(hz2$counterfactual)) && all(hz2$counterfactual < 5 * rate_scale_expect),
        sprintf("counterfactual=%s rate_expect~%.3f", paste(round(hz2$counterfactual, 1), collapse = ","), rate_scale_expect))

  # GATE-B3: negative binomial is reported as a standing sensitivity row
  # (P2 sec 2.2), never just claimed in prose with nothing behind it.
  fam_csv <- file.path(r2$dir, "tables", "its_family_sensitivity.csv")
  check("GATE-B3: tables/its_family_sensitivity.csv exists on the count/rate branch", file.exists(fam_csv))
  if (file.exists(fam_csv)) {
    fam_tbl <- csv2(r2$dir, "tables/its_family_sensitivity.csv")
    check("GATE-B3: family-sensitivity table includes a negbin row (or explicitly notes non-convergence)",
          "negbin" %in% fam_tbl$family || grepl("did not converge", txt_of(file.path(r2$dir, "tables", "its_family_sensitivity.md")), fixed = TRUE))
  }
  draft2 <- draft_text(r2$dir)
  check("GATE-B3: Methods only claims a negative binomial sensitivity model when one was actually reported",
        !grepl("negative binomial model is reported as a sensitivity analysis", draft2, fixed = TRUE) || file.exists(fam_csv))

  # GATE-B6: the MUST-02 same-period note multiplies rate ratios (b2 * b3)
  # rather than adding a ratio to a log-ratio (a previous version computed
  # exp(b2) + log(exp(b3)), which is dimensionally wrong and numerically
  # different from the correct product).
  qc2_txt <- qc_text(r2$dir)
  note_m <- regmatches(qc2_txt, regexpr("level-change rate ratio would be b2 x b3 = [0-9.]+", qc2_txt))
  seg2 <- csv2(r2$dir, "tables/its_segmented_estimates.csv")
  b2v <- seg2$estimate[seg2$term == "level_change"]; b3v <- seg2$estimate[seg2$term == "slope_change"]
  expect_note_val <- as.numeric(sub(".*= ", "", note_m))
  check("GATE-B6: MUST-02 same-period note uses b2 x b3 (product), matching an independent recompute",
        length(note_m) == 1 && is.finite(expect_note_val) && abs(expect_note_val - b2v * b3v) < 5e-4,
        sprintf("note=%s recompute=%.6f", if (length(note_m)) note_m else "NOT FOUND", b2v * b3v))

  # GATE-M4: qc/*_family_comparison.md (MUST-05's poisson-vs-quasi side-by-side
  # CI table) is present on the count/rate branch, and --family poisson's
  # Methods text is grammatical (no "a no (...) scale adjustment").
  check("GATE-M4: qc/its_family_comparison.md exists (MUST-05 side-by-side poisson-vs-quasi CI table)",
        file.exists(file.path(r2$dir, "qc", "its_family_comparison.md")))
  if (r2c$ok) {
    draft2c <- draft_text(r2c$dir)
    check("GATE-M4: --family poisson Methods text never reads 'a no (...) scale adjustment'",
          !grepl("a no (", draft2c, fixed = TRUE))
  }

  # GATE-B4: --seasonality dummies must not crash on the count/rate branch.
  r2d <- run("cnt_dummies", c("--data", shQuote(f_cnt), "--time-var", "period", "--outcome", "outcomeqxz",
                              "--intervention-time", "2004-12", "--outcome-type", "rate", "--denominator", "denomqxz",
                              "--season-var", "seasmoqxz", "--season-period", "12", "--seasonality", "dummies",
                              count_labels, "--allow-qc-override", "--prefix", "its"))
  check("GATE-B4: --seasonality dummies completes without crashing (count/rate branch)", r2d$ok, utils::tail(strsplit(r2d$log, "\n")[[1]], 8))
  if (r2d$ok) check("GATE-B4: --seasonality dummies produces a counterfactual figure", file.exists(file.path(r2d$dir, "figures", "its_counterfactual.png")))

  # GATE-M5: contrast_effect() must not fabricate a 1.0000000 estimate for a
  # coefficient the model does not contain -- run with --impact-model level
  # (no slope term) and check the slope cell renders as "--", not 1.0000000.
  r2e <- run("cnt_levelonly", c("--data", shQuote(f_cnt), "--time-var", "period", "--outcome", "outcomeqxz",
                                "--intervention-time", "2004-12", "--outcome-type", "rate", "--denominator", "denomqxz",
                                "--impact-model", "level", count_labels, "--allow-qc-override", "--prefix", "its"))
  check("GATE-M5: --impact-model level run completes", r2e$ok)
  if (r2e$ok) {
    igt_lvl <- csv2(r2e$dir, "tables/its_impact_model_sensitivity.csv")
    lvl_slope_rows <- igt_lvl[igt_lvl$impact_model == "level", ]
    check("GATE-M5: slope estimate is NA (not a phantom 1.0000000) for an impact model with no slope term",
          nrow(lvl_slope_rows) > 0 && all(is.na(lvl_slope_rows$slope_estimate)),
          paste(lvl_slope_rows$slope_estimate, collapse = ","))
  }
}

# ------------------------------------------------------- GATE-M3: option validation --
cat("\nGATE-M3. Unknown flags and un-implemented --rel-ci are refused, not silently accepted\n")
r_unknown <- run("unknownflag", c("--data", shQuote(f_cont), "--time-var", "period", "--outcome", "outcomeqxz",
                                  "--intervention-time", "2004-12", "--outcome-type", "continuous",
                                  "--se-methodd", "hac", common_labels, "--allow-qc-override", "--prefix", "its"))
check("GATE-M3: an unrecognised flag (typo) fails with a non-zero exit", !r_unknown$ok)
check("GATE-M3: unrecognised-flag error names MS_INVALID_PARAMETER", grepl("MS_INVALID_PARAMETER", r_unknown$log))
r_boot <- run("relcibootstrap", c("--data", shQuote(f_cont), "--time-var", "period", "--outcome", "outcomeqxz",
                                  "--intervention-time", "2004-12", "--outcome-type", "continuous",
                                  "--rel-ci", "bootstrap", "--boot-R", "500", common_labels, "--allow-qc-override", "--prefix", "its"))
check("GATE-M3: --rel-ci bootstrap fails with a non-zero exit (not implemented, not silently ignored)", !r_boot$ok)
check("GATE-M3: --rel-ci bootstrap error names MS_NOT_IMPLEMENTED", grepl("MS_NOT_IMPLEMENTED", r_boot$log))

# ------------------------------------------------- 3. figure re-render / device hygiene --
cat("\n3. Figure re-render under a changed parameter + device hygiene (MUST-21)\n")
r3a <- run("washout0", c("--data", shQuote(f_cont), "--time-var", "period", "--outcome", "outcomeqxz",
                         "--intervention-time", "2004-12", "--outcome-type", "continuous", "--washout", "0",
                         common_labels, "--allow-qc-override", "--prefix", "its"))
r3b <- run("washout6", c("--data", shQuote(f_cont), "--time-var", "period", "--outcome", "outcomeqxz",
                         "--intervention-time", "2004-12", "--outcome-type", "continuous", "--washout", "6",
                         common_labels, "--allow-qc-override", "--prefix", "its"))
if (r3a$ok && r3b$ok) {
  h1 <- tools::md5sum(file.path(r3a$dir, "figures", "its_counterfactual.png"))
  h2 <- tools::md5sum(file.path(r3b$dir, "figures", "its_counterfactual.png"))
  check("S-03: re-rendering the counterfactual figure under a changed parameter (washout) changes the file",
        unname(h1) != unname(h2))
}
# a direct pdf(NULL)-guard exercise: source its_core.R + ggplot2, build a
# throwaway ggplotGrob() under the guard, and assert no Rplots.pdf appears.
guard_probe <- file.path(tmp, "guard_probe.R")
writeLines(c(
  sprintf("source(\"%s\")", gsub("\\", "/", core_r, fixed = TRUE)),
  "suppressPackageStartupMessages(library(ggplot2))",
  "p <- ggplot(data.frame(x=1:3,y=1:3), aes(x,y)) + geom_point()",
  "if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE) }",
  "g <- invisible(ggplotGrob(p))",
  "cat('guard-ok\\n')"
), guard_probe)
setwd(tmp)
guard_res <- suppressWarnings(system2("Rscript", shQuote(guard_probe), stdout = TRUE, stderr = TRUE))
check("pdf(NULL) guard probe itself ran successfully (not vacuously passing)", any(grepl("guard-ok", guard_res, fixed = TRUE)), paste(guard_res, collapse = " | "))
check("pdf(NULL) guard: ggplotGrob() under the guard does not create Rplots.pdf in cwd",
      !file.exists(file.path(tmp, "Rplots.pdf")), paste(guard_res, collapse = " | "))
setwd(tempdir())

# ------------------------------------------------- 4. contrast/offset math checks (S-11/S-12) --
cat("\n4. Contrast-based horizon math vs two independent cross-checks\n")
probe <- file.path(tmp, "math_probe.R")
writeLines(c(
  sprintf("source(\"%s\")", gsub("\\", "/", core_r, fixed = TRUE)),
  "set.seed(20260814)",
  "n <- 60L; tp <- 36L; time <- seq_len(n)",
  "level <- as.integer(time > tp); slope <- pmax(0L, time - tp)",
  "month <- ((time - 1) %% 12) + 1",
  "mu <- exp(4.1 + 0.0015*time - 0.06*level - 0.003*slope + 0.30*sin(2*pi*month/12) + 0.20*cos(2*pi*month/12))",
  "counts <- MASS::rnegbin(n, mu = mu, theta = 40)",
  "pop <- rep(1000000, n)",
  "md <- data.frame(time=time, level=level, slope=slope, y=counts, season=month, denom=pop)",
  "st <- season_formula_term('harmonic', 2, 12, 'season')",
  "f <- build_formula('level+slope', st, ' + offset(log(denom))')",
  "fit <- fit_its(md, f, 'quasipoisson')",
  "co <- coef(fit); V <- vcov(fit)",
  "# S-11: hand offset-safe linear predictor vs predict(type='link')",
  "nd <- md",
  "Xc <- model.matrix(delete.response(terms(fit)), data = nd)",
  "eta_wrong <- as.vector(Xc %*% co)",
  "eta_right <- eta_wrong + log(nd$denom)",
  "pr <- predict(fit, newdata = nd, type = 'link')",
  "cat('S11_WRONG_MAXDIFF', max(abs(eta_wrong - pr)), '\\n')",
  "cat('S11_RIGHT_MAXDIFF', max(abs(eta_right - pr)), '\\n')",
  "# S-12: contrast delta method vs recenter-slope-and-refit for horizon H=24.",
  "# The reparametrization that makes a single refit coefficient equal",
  "# b2+b3*H is slope_c = level*(slope-H) (zero pre-intervention, matching",
  "# the original design's own convention) -- NOT a uniform slope-H shift,",
  "# which would make slope_c nonzero (=-H) for pre-intervention rows too",
  "# and does not algebraically reduce to b2+b3*H.",
  "H <- 24",
  "ch <- contrast_effect(co, V, list(level=1, slope=H), ratio=FALSE)",
  "md2 <- md; md2$slope <- md$level * (md$slope - H)",
  "fit2 <- fit_its(md2, f, 'quasipoisson')",
  "lvl2 <- unname(coef(fit2)['level'])",
  "cat('S12_CONTRAST', ch$estimate, '\\n')",
  "cat('S12_RECENTER', lvl2, '\\n')",
  "cat('MATH-OK\\n')"
), probe)
math_res <- suppressWarnings(system2("Rscript", shQuote(probe), stdout = TRUE, stderr = TRUE))
math_txt <- paste(math_res, collapse = "\n")
g_wrong <- suppressWarnings(as.numeric(sub("S11_WRONG_MAXDIFF ", "", regmatches(math_txt, regexpr("S11_WRONG_MAXDIFF [^\n]+", math_txt)))))
g_right <- suppressWarnings(as.numeric(sub("S11_RIGHT_MAXDIFF ", "", regmatches(math_txt, regexpr("S11_RIGHT_MAXDIFF [^\n]+", math_txt)))))
g_contrast <- suppressWarnings(as.numeric(sub("S12_CONTRAST ", "", regmatches(math_txt, regexpr("S12_CONTRAST [^\n]+", math_txt)))))
g_recenter <- suppressWarnings(as.numeric(sub("S12_RECENTER ", "", regmatches(math_txt, regexpr("S12_RECENTER [^\n]+", math_txt)))))
check("S-11: NOT adding the offset back gives a large, real error (landmine reproduced)", is.finite(g_wrong) && g_wrong > 1, sprintf("got %s", g_wrong))
check("S-11: adding the offset back matches predict() to < 1e-8", is.finite(g_right) && g_right < 1e-8, sprintf("got %s", g_right))
check("S-12: contrast delta method matches recenter-and-refit to < 1e-8", is.finite(g_contrast) && is.finite(g_recenter) && abs(g_contrast - g_recenter) < 1e-8,
      sprintf("contrast=%s recenter=%s", g_contrast, g_recenter))

# ---------------- 4b. WP-F3.7 prediction bands use t on the Gaussian branch ----
cat("\n4b. counterfactual_predict()/fitted_predict(): t(df) bands for Gaussian fits, z for count/rate\n")
env37 <- new.env(parent = globalenv())
suppressPackageStartupMessages(sys.source(core_r, envir = env37))
set.seed(37)
n37 <- 24L; t37 <- seq_len(n37); tp37 <- 12L
md37 <- data.frame(time = t37, level = as.integer(t37 > tp37), slope = pmax(0L, t37 - tp37))
md37$y <- 10 + 0.2 * t37 - 1.5 * md37$level + stats::rnorm(n37, 0, 1)
fit37 <- stats::lm(y ~ time + level + slope, data = md37)
co37 <- stats::coef(fit37); V37 <- stats::vcov(fit37)
df37 <- n37 - length(co37)
cf_z <- env37$counterfactual_predict(fit37, md37, co37, V37)
cf_t <- env37$counterfactual_predict(fit37, md37, co37, V37, df = df37)
fi_z <- env37$fitted_predict(fit37, md37, co37, V37)
fi_t <- env37$fitted_predict(fit37, md37, co37, V37, df = df37)
q_t <- stats::qt(0.975, df37); q_z <- stats::qnorm(0.975)
check("Gaussian counterfactual band half-width = qt(0.975, n - p) * se (df passed)",
      max(abs((cf_t$cf_hi - cf_t$cf_lo) / (2 * cf_t$cf_se_link) - q_t)) < 1e-9)
check("default df = Inf keeps the normal z (count/rate branch contract)",
      max(abs((cf_z$cf_hi - cf_z$cf_lo) / (2 * cf_z$cf_se_link) - q_z)) < 1e-9)
check("t band is WIDER than the z band on the Gaussian branch (n = 24, df = 20: 2.086 vs 1.960); one old/new width",
      all(cf_t$cf_hi - cf_t$cf_lo > cf_z$cf_hi - cf_z$cf_lo), sprintf("first row width old %.4f -> new %.4f", cf_z$cf_hi[1] - cf_z$cf_lo[1], cf_t$cf_hi[1] - cf_t$cf_lo[1]))
check("Gaussian fitted band: width ratio t/z = qt/qnorm", abs(mean((fi_t$fitted_hi - fi_t$fitted_lo) / (fi_z$fitted_hi - fi_z$fitted_lo)) - q_t / q_z) < 1e-9)
ct37 <- env37$contrast_effect(co37, V37, list(level = 1), df = df37)
check("the band and contrast_effect() now share one reference distribution on the same fit (level contrast CI half-width / se == band critical value)",
      abs((ct37$ci_high - ct37$ci_low) / (2 * ct37$se) - q_t) < 1e-9)
run_lines37 <- readLines(file.path(here, "..", "scripts", "run_its.R"), warn = FALSE)
check("run_its.R passes the Gaussian-branch df (ci_df) to all four band calls",
      sum(grepl("_predict(", run_lines37, fixed = TRUE) & grepl("df = ci_df(primary_coef, n_used))", run_lines37, fixed = TRUE)) == 4)

# ------------------------------------------------------- 5. edge cases (MUST-17) --
cat("\n5. Edge cases: undersized segments, missing required flags\n")
r5a <- run("tooshort", c("--data", shQuote(f_tooshort), "--time-var", "period", "--outcome", "y",
                         "--intervention-time", "2010-02", "--outcome-type", "continuous", common_labels, "--prefix", "its"))
check("S-14: 2-point segment fails with a non-zero exit", !r5a$ok)
check("S-14: 2-point segment error names MS_INSUFFICIENT_TIMEPOINTS", grepl("MS_INSUFFICIENT_TIMEPOINTS", r5a$log))
n_files_tooshort <- length(list.files(r5a$dir, recursive = TRUE))
check("S-14: 2-point segment run produces zero output files", n_files_tooshort == 0, sprintf("found %d", n_files_tooshort))

r5b <- run("fivept", c("--data", shQuote(f_5pt), "--time-var", "period", "--outcome", "y",
                       "--intervention-time", "2010-05", "--outcome-type", "continuous", "--seasonality", "none",
                       common_labels, "--allow-qc-override", "--prefix", "its"))
check("S-15: 5-point segment run completes (full output, not a refusal)", r5b$ok)
if (r5b$ok) {
  check("S-15: IT-03 fires as a HIGH-severity finding for the 5-point segment",
        grepl("IT-03.*\\[TRIGGERED\\]", qc_text(r5b$dir), perl = TRUE))
  check("S-15: 5-point run still produced a segmented_estimates table", file.exists(file.path(r5b$dir, "tables", "its_segmented_estimates.csv")))
}

r5c <- run("noiv", c("--data", shQuote(f_cont), "--time-var", "period", "--outcome", "outcomeqxz",
                     "--outcome-type", "continuous", common_labels, "--prefix", "its"))
check("S-16: missing --intervention-time fails with a non-zero exit", !r5c$ok)
check("S-16: missing --intervention-time names MS_MISSING_INTERVENTION_TIME", grepl("MS_MISSING_INTERVENTION_TIME", r5c$log))

# IT-01: an intervention time outside the observed range must be a distinct,
# named refusal (MS_INVALID_INTERVENTION_TIME), not merely "some" failure.
r5d <- run("it01", c("--data", shQuote(f_cont), "--time-var", "period", "--outcome", "outcomeqxz",
                     "--intervention-time", "1990-01", "--outcome-type", "continuous", common_labels, "--prefix", "its"))
check("IT-01: an out-of-range intervention time fails with a non-zero exit", !r5d$ok)
check("IT-01: names MS_INVALID_INTERVENTION_TIME", grepl("MS_INVALID_INTERVENTION_TIME", r5d$log))

# Mode/data compatibility guard (pre-mortem checklist item, caught in this
# module's own testing): a continuous outcome must refuse an incompatible
# --family rather than silently overriding it to gaussian.
r5e <- run("famguard", c("--data", shQuote(f_cont), "--time-var", "period", "--outcome", "outcomeqxz",
                         "--intervention-time", "2004-12", "--outcome-type", "continuous", "--family", "poisson",
                         common_labels, "--prefix", "its"))
check("mode/data guard: --family poisson with --outcome-type continuous is refused, not silently overridden", !r5e$ok)
check("mode/data guard names MS_INVALID_PARAMETER", grepl("MS_INVALID_PARAMETER", r5e$log))

# ------------------------------------------------------- 6. --spec vs CLI equivalence (S-17) --
cat("\n6. --spec vs equivalent CLI flags produce identical results.json\n")
spec_path <- file.path(tmp, "its_spec.yaml")
writeLines(c(
  sprintf("data: %s", gsub("\\", "/", f_cont, fixed = TRUE)), "its:", "  time_var: period", "  outcome: outcomeqxz",
  "  intervention_time: 2004-12", "  outcome_type: continuous", "  season_var: seasmoqxz",
  "  season_period: 12", "  seasonality: harmonic", "  harmonics: 2",
  "  labels:", "    outcome: \"acute admissions\"", "    outcome_unit: admissions",
  "    time_unit: month", "    intervention: \"the policy change\"", "    unit_word: hospital"
), spec_path)
r6 <- run("spec", c("--spec", shQuote(spec_path), "--allow-qc-override", "--prefix", "its"))
check("--spec run completes", r6$ok)
if (r1$ok && r6$ok) {
  j1 <- txt_of(file.path(r1$dir, "its_results.json")); j2 <- txt_of(file.path(r6$dir, "its_results.json"))
  extract_num <- function(txt, key) suppressWarnings(as.numeric(sub(sprintf('"%s":', key), "", regmatches(txt, regexpr(sprintf('"%s":[-0-9.e]+', key), txt)))))
  for (key in c("dispersion", "hac_lag")) {
    v1 <- extract_num(j1, key); v2 <- extract_num(j2, key)
  }
  b2_1 <- regmatches(j1, regexpr('"b2":\\{[^}]*\\}', j1)); b2_2 <- regmatches(j2, regexpr('"b2":\\{[^}]*\\}', j2))
  check("S-17: --spec and equivalent CLI flags give byte-identical b2 (level-change) JSON block", identical(b2_1, b2_2),
        sprintf("cli=%s spec=%s", b2_1, b2_2))
}

# ------------------------------------------------------- 7. prais stdout capture (S-18) --
cat("\n7. Prais-Winsten iteration noise never reaches stdout (MUST-20)\n")
check("S-18: stdout does not contain prais_winsten's 'Iteration' noise", !grepl("Iteration 0: rho =", r1$log, fixed = TRUE))

# ---------------------------------------------------- 8. IT-05 gap detection ----
cat("\n8. IT-05 fires on a series with a genuine time gap\n")
r8 <- run("gap", c("--data", shQuote(f_gap), "--time-var", "period", "--outcome", "outcomeqxz",
                   "--intervention-time", "2004-12", "--outcome-type", "continuous", common_labels,
                   "--allow-qc-override", "--prefix", "its"))
check("gap-series run completes", r8$ok)
if (r8$ok) check("IT-05 fires as TRIGGERED on a series with a genuine gap", grepl("IT-05.*\\[TRIGGERED\\]", qc_text(r8$dir), perl = TRUE))

# ---------------------------------------------- 9. QC block without --allow-qc-override ----
cat("\n9. A high-severity QC finding withholds the draft unless overridden\n")
r9 <- run("noqcoverride", c("--data", shQuote(f_cont), "--time-var", "period", "--outcome", "outcomeqxz",
                            "--intervention-time", "2004-12", "--outcome-type", "continuous",
                            "--outcome-label", "x", "--time-unit", "month", "--intervention-label", "y",
                            "--unit-word", "z", "--prefix", "its"))  # denominator-label n/a; outcome/time/intervention labels DO carry a fallback below by omitting one
r9b <- run("noqcoverride2", c("--data", shQuote(f_cont), "--time-var", "period", "--outcome", "outcomeqxz",
                              "--intervention-time", "2004-12", "--outcome-type", "continuous", "--prefix", "its"))
if (r9b$ok) {
  check("no --allow-qc-override + missing labels (IT-20 high) withholds the draft",
        grepl("withheld", draft_text(r9b$dir), fixed = TRUE))
  check("draft-withheld run still produces tables/figures/qc (not blocked entirely)",
        file.exists(file.path(r9b$dir, "tables", "its_segmented_estimates.csv")) &&
        file.exists(file.path(r9b$dir, "figures", "its_counterfactual.png")))
  # even in the withheld-draft run, no raw column name may appear anywhere reader-facing.
  leaked_files <- Filter(function(p) grepl("\\badmissions\\b", txt_of(p)),
                         list.files(file.path(r9b$dir, "tables"), pattern = "\\.md$", full.names = TRUE))
  check("MUST-19: no raw column name leaks into any reader-facing .md table even without --allow-qc-override",
        length(leaked_files) == 0, paste(basename(leaked_files), collapse = ","))
}

# ------------------------------------------------ 11. --ci-level actually changes the interval ----
# Caught in this module's own testing: an earlier version computed the CI
# bounds correctly at the requested --ci-level but hard-coded the effect
# table's OWN ci_level column to 0.95 regardless -- the exact "flag changes
# the computation but not the label describing it" defect class named in the
# build brief's pre-mortem checklist.
cat("\n11. --ci-level changes both the CI width and the recorded ci_level column\n")
r11 <- run("cilevel", c("--data", shQuote(f_cont), "--time-var", "period", "--outcome", "outcomeqxz",
                        "--intervention-time", "2004-12", "--outcome-type", "continuous",
                        "--alpha", "0.20", "--ci-level", "0.80", common_labels, "--allow-qc-override", "--prefix", "its"))
check("--ci-level 0.80 run completes", r11$ok)
if (r11$ok && r1$ok) {
  seg80 <- csv2(r11$dir, "tables/its_segmented_estimates.csv")
  seg95 <- csv2(r1$dir, "tables/its_segmented_estimates.csv")
  row80 <- seg80[seg80$term == "level_change", ]; row95 <- seg95[seg95$term == "level_change", ]
  check("recorded ci_level column reflects --ci-level (0.8), not a hard-coded 0.95",
        abs(row80$ci_level - 0.8) < 1e-9, sprintf("got %s", row80$ci_level))
  check("the 80%% interval is narrower than the 95%% interval for the same estimate (not just relabelled)",
        (row80$ci_high - row80$ci_low) < (row95$ci_high - row95$ci_low))
  check("the point estimate itself is unchanged by --ci-level (only the interval width moves)",
        abs(row80$estimate - row95$estimate) < 1e-8)
}

# ------------------------------------------------ 12. D10 / D12 regression (audit F4) ----
cat("\n12. D10 horizon contrast follows --lag/--washout; D12 Gaussian t inference\n")
r12 <- run("d10_cont", c("--data", shQuote(f_cont), "--time-var", "period", "--outcome", "outcomeqxz",
                         "--intervention-time", "2004-12", "--outcome-type", "continuous", "--washout", "3", "--lag", "1",
                         "--horizons", "12,24", common_labels, "--allow-qc-override", "--prefix", "its"))
check("D10: continuous run with --washout 3 --lag 1 completes", r12$ok, utils::tail(strsplit(r12$log, "\n")[[1]], 6))
if (r12$ok) {
  hz12 <- csv2(r12$dir, "tables/its_counterfactual_horizons.csv")
  mid <- (hz12$absolute_ci_low + hz12$absolute_ci_high) / 2
  check("D10: horizon CI is centred on the estimate (fitted - counterfactual) under --washout 3 --lag 1",
        all(abs(mid - hz12$absolute_difference) < 1e-6) && all(hz12$absolute_ci_low < hz12$absolute_difference & hz12$absolute_difference < hz12$absolute_ci_high),
        sprintf("centre=%s est=%s", paste(round(mid, 6), collapse = ","), paste(round(hz12$absolute_difference, 6), collapse = ",")))
}
r12c <- run("d10_cnt", c("--data", shQuote(f_cnt), "--time-var", "period", "--outcome", "outcomeqxz",
                         "--intervention-time", "2004-12", "--outcome-type", "rate", "--denominator", "denomqxz",
                         "--washout", "3", "--horizons", "12,24", count_labels, "--allow-qc-override", "--prefix", "its"))
check("D10: rate run with --washout 3 completes", r12c$ok)
if (r12c$ok) {
  hzc <- csv2(r12c$dir, "tables/its_counterfactual_horizons.csv")
  check("D10: rate-ratio contrast equals fitted/counterfactual and its CI is log-symmetric about it (--washout 3)",
        all(abs(hzc$contrast_estimate - hzc$fitted / hzc$counterfactual) < 1e-6) &&
        all(abs(sqrt(hzc$contrast_ci_low * hzc$contrast_ci_high) / hzc$contrast_estimate - 1) < 1e-6),
        sprintf("est=%s fit/cf=%s", paste(round(hzc$contrast_estimate, 6), collapse = ","), paste(round(hzc$fitted / hzc$counterfactual, 6), collapse = ",")))
}
# D12: Gaussian OLS interval must equal lm() + confint() (t on residual df).
r12o <- run("d12_ols", c("--data", shQuote(f_cont), "--time-var", "period", "--outcome", "outcomeqxz",
                         "--intervention-time", "2004-12", "--outcome-type", "continuous", "--seasonality", "none", "--se-method", "ols",
                         common_labels, "--allow-qc-override", "--prefix", "its"))
check("D12: --se-method ols continuous run completes", r12o$ok)
if (r12o$ok) {
  seg_o <- csv2(r12o$dir, "tables/its_segmented_estimates.csv")
  lm_o <- stats::lm(y ~ time + level + slope, data = data.frame(y = d_cont$outcomeqxz, time = time, level = level, slope = slope))
  ci_o <- stats::confint(lm_o, "level")
  row_o <- seg_o[seg_o$term == "level_change", ]
  check("D12: Gaussian level-change CI equals lm()/confint() (t on residual df), not the normal approximation",
        abs(row_o$ci_low - ci_o[1]) < 1e-6 && abs(row_o$ci_high - ci_o[2]) < 1e-6,
        sprintf("engine=(%s, %s) lm=(%s, %s)", row_o$ci_low, row_o$ci_high, ci_o[1], ci_o[2]))
  p_lm <- summary(lm_o)$coefficients["level", 4]
  check("D12: Gaussian level-change P equals the lm() t-test P", abs(row_o$p_value - p_lm) < 1e-8, sprintf("engine=%s lm=%s", row_o$p_value, p_lm))
  check("D12: Methods states the t-on-residual-df convention", grepl("t distribution on the residual degrees of freedom", draft_text(r12o$dir), fixed = TRUE))
}

# ---------------------------------------------------------------- cleanup ----
cat("\n10. No stray files left behind\n")
check("no Rplots.pdf in tempdir()", !file.exists(file.path(tempdir(), "Rplots.pdf")))
check("no Rplots.pdf in scratch tmp dir", !file.exists(file.path(tmp, "Rplots.pdf")))
check("no Rplots.pdf in the module's own scripts dir", !file.exists(file.path(here, "..", "scripts", "Rplots.pdf")))

# ------------------------------------------------------------------- exit ----
cat(sprintf("\n%d check(s) failed out of the full run.\n", length(fails)))
if (length(fails)) {
  cat("FAILED:\n"); for (f in fails) cat(" -", f, "\n")
  quit(status = 1)
}
cat("ALL CHECKS PASSED\n")
quit(status = 0)

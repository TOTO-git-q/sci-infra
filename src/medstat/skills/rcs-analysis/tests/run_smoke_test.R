#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise every model family end to end and check the
# invariants that must hold regardless of the data.
#
#   Rscript tests/run_smoke_test.R
#
# Uses survival::nafld1, which ships with R, so the test needs no network and no
# bundled data file. Exits non-zero if any check fails.

suppressPackageStartupMessages({ library(survival) })

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
runner <- normalizePath(file.path(here, "..", "scripts", "run_rcs.R"), mustWork = TRUE)
RSCRIPT <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
source(normalizePath(file.path(here, "..", "..", "_shared", "scripts", "effect_table.R"),
                     mustWork = TRUE))
tmp <- file.path(tempdir(), "rcs_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
# Undefined quantities serialise to JSON null, so is.finite() on them returns
# logical(0), which is neither TRUE nor FALSE and silently fails a check().
isnull <- function(v) is.null(v) || length(v) == 0 || (length(v) == 1 && is.na(v))
isnum  <- function(v) !isnull(v) && is.finite(suppressWarnings(as.numeric(v)))
fails <- character(0)
n_checks <- 0L
check <- function(label, ok, detail = "") {
  n_checks <<- n_checks + 1L
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}

# ------------------------------------------------------------------- data ----
d <- nafld1
d <- d[!is.na(d$bmi) & d$bmi > 12 & d$bmi < 65 & !is.na(d$futime) & d$futime > 0, ]
d <- data.frame(bmi = d$bmi, age = d$age, male = d$male,
                futime = d$futime / 365.25, status = d$status,
                weight_kg = d$weight)
d$dead5 <- as.integer(d$status == 1 & d$futime <= 5)
# A survey-like design so the weighted path gets exercised too.
set.seed(1)
d$w <- stats::runif(nrow(d), 0.5, 3)
d$strat <- sample(1:8, nrow(d), replace = TRUE)
d$psu <- sample(1:2, nrow(d), replace = TRUE)
# A third, otherwise-unused covariate purely so a 3-item covariate list can
# exercise the Oxford-comma fix ("a, b, and c", not "a, b and c" or a bare
# "a, b, c") -- 2 covariates alone ("a and b") cannot distinguish the fix
# from the pre-retrofit bug, since neither form needs a comma.
d$marker <- stats::rnorm(nrow(d))
csv <- file.path(tmp, "smoke.csv")
utils::write.csv(d, csv, row.names = FALSE)
cat(sprintf("Test data: n = %d, deaths = %d\n\n", nrow(d), sum(d$status)))

run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2(RSCRIPT, c(shQuote(runner), args, "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status")
  list(ok = is.null(status) || status == 0, log = paste(res, collapse = "\n"), dir = out)
}
files_in <- function(dir) list.files(dir)
jread <- function(dir, prefix = "rcs") {
  f <- file.path(dir, paste0(prefix, "_results.json"))
  if (!file.exists(f) || !requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  jsonlite::fromJSON(f)
}
read_effect_table <- function(dir, prefix = "rcs") {
  classes <- vapply(EFFECT_TABLE_SCHEMA$type[EFFECT_TABLE_SCHEMA$core], function(type) {
    switch(type, character = "character", logical = "logical", "numeric")
  }, character(1))
  utils::read.csv(file.path(dir, paste0(prefix, "_effect_table.csv")),
                  stringsAsFactors = FALSE, colClasses = unname(classes),
                  na.strings = c("NA", ""), check.names = FALSE)
}

# --------------------------------------------------------------- 1. Cox ------
cat("1. Cox, 4 knots, adjusted, with absolute risk\n")
r1 <- run("cox", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status",
                   "--time", "futime", "--model", "cox", "--covars", "age,male",
                   "--risk-times", "5,10"))
check("runs without error", r1$ok, if (!r1$ok) utils::tail(strsplit(r1$log, "\n")[[1]], 3) else "")
if (r1$ok) {
  f <- files_in(r1$dir)
  for (want in c("rcs_curve.png", "rcs_curve.pdf", "rcs_draft.md", "rcs_curve_data.csv",
                 "rcs_point_contrasts.csv", "rcs_effect_table.csv", "rcs_threshold_table.csv",
                 "rcs_knot_sensitivity.csv", "rcs_absolute.png", "session_info.txt")) {
    check(sprintf("produced %s", want), want %in% f)
  }
  j <- jread(r1$dir)
  if (!is.null(j)) {
    check("k knots gives k-1 df for the overall test", j$p_overall_df == j$n_knots - 1,
          sprintf("df = %s, knots = %s", j$p_overall_df, j$n_knots))
    check("knot count matches the percentile list", length(j$knot_percentiles) == j$n_knots)
    check("knot values are strictly increasing", !is.unsorted(j$knot_values, strictly = TRUE))
    check("plot range sits inside the data range",
          j$plot_range[1] >= min(d$bmi) && j$plot_range[2] <= max(d$bmi))
    check("LRT was used for non-linearity in an unweighted model", isnum(j$p_nonlinear_lrt))
  }
  cd <- utils::read.csv(file.path(r1$dir, "rcs_curve_data.csv"))
  check("confidence band never inverted", all(cd$lower <= cd$upper))
  i <- which.min(abs(cd$x - j$reference_value))
  check("estimate is 1.00 at the referent", abs(cd$estimate[i] - 1) < 0.02,
        sprintf("%.4f", cd$estimate[i]))
  check("CI width is ~0 at the referent", (cd$upper[i] - cd$lower[i]) < 0.05,
        sprintf("%.4f", cd$upper[i] - cd$lower[i]))
  ad <- utils::read.csv(file.path(r1$dir, "rcs_absolute_data.csv"))
  check("absolute risk stays in [0,1]", all(ad$estimate >= 0 & ad$estimate <= 1))
  check("absolute-risk band never inverted", all(ad$lower <= ad$upper))
  et <- read_effect_table(r1$dir)
  ev <- validate_effect_table(et)
  check("canonical RCS effect table passes the shared schema", ev$ok,
        paste(ev$errors, collapse = "; "))
  check("canonical table contains contrast, overall, and nonlinearity rows",
        all(c("rcs_point_contrast", "rcs_overall", "rcs_nonlinearity") %in% et$analysis_id))
  check("Cox canonical contrast rows are HRs",
        all(et$effect_type[et$analysis_id == "rcs_point_contrast"] == "HR"))
  check("canonical rows carry fitted N/events and one model hash",
        all(et$n_unweighted == j$n) && all(et$n_events == j$n_events) &&
          length(unique(et$model_spec_hash)) == 1L && nzchar(et$model_spec_hash[1]))
  drafttxt <- paste(readLines(file.path(r1$dir, "rcs_draft.md"), warn = FALSE, encoding = "UTF-8"),
                    collapse = " ")
  check("draft never prints 'P = 0.000'", !grepl("P = 0\\.000", drafttxt))
  check("draft never prints 'P = <'", !grepl("P = <", drafttxt))
  check("draft contains both P values", grepl("P-overall", drafttxt) && grepl("non-linearity", drafttxt))
}

# ---------------------------------------------- 2. reference invariance ------
cat("\n2. Changing the referent shifts the curve without changing its shape\n")
r2 <- run("cox_ref", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status",
                       "--time", "futime", "--model", "cox", "--covars", "age,male",
                       "--ref", "22", "--no-sensitivity", "--threshold", "no"))
check("runs with an explicit referent", r2$ok)
if (r1$ok && r2$ok) {
  a <- utils::read.csv(file.path(r1$dir, "rcs_curve_data.csv"))
  b <- utils::read.csv(file.path(r2$dir, "rcs_curve_data.csv"))
  # log-ratio curves may differ only by a constant vertical shift.
  dif <- (a$log_est - b$log_est)
  check("log-curve differs by a constant only", stats::sd(dif) < 1e-8, sprintf("sd = %.2e", stats::sd(dif)))
  check("nadir location unchanged", abs(a$x[which.min(a$log_est)] - b$x[which.min(b$log_est)]) < 1e-8)
}

# --------------------------------------------------------- 3. logistic -------
cat("\n3. Logistic\n")
r3 <- run("logit", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                     "--model", "logistic", "--covars", "age,male", "--no-sensitivity"))
check("runs without error", r3$ok, if (!r3$ok) utils::tail(strsplit(r3$log, "\n")[[1]], 3) else "")
if (r3$ok) {
  ad <- utils::read.csv(file.path(r3$dir, "rcs_absolute_data.csv"))
  check("predicted probabilities stay in [0,1]", all(ad$estimate >= 0 & ad$estimate <= 1))
  check("probability band never inverted", all(ad$lower <= ad$upper))
  check("draft mentions odds ratio",
        grepl("odds ratio", paste(readLines(file.path(r3$dir, "rcs_draft.md"), warn = FALSE,
                                            encoding = "UTF-8"), collapse = " ")))
}

# ------------------------------------------------------------ 4. linear ------
cat("\n4. Linear (effects must NOT be exponentiated)\n")
r4 <- run("linear", c("--data", shQuote(csv), "--exposure", "age", "--outcome", "weight_kg",
                      "--model", "linear", "--covars", "male", "--no-sensitivity"))
check("runs without error", r4$ok, if (!r4$ok) utils::tail(strsplit(r4$log, "\n")[[1]], 3) else "")
if (r4$ok) {
  cd <- utils::read.csv(file.path(r4$dir, "rcs_curve_data.csv"))
  check("estimate equals the log-scale column (no exponentiation)",
        max(abs(cd$estimate - cd$log_est)) < 1e-12)
  j4 <- jread(r4$dir)
  # The referent almost never lands exactly on the 300-point grid, so compare at
  # the nearest grid point and scale the tolerance to the size of the effect.
  i <- which.min(abs(cd$x - j4$reference_value))
  spread <- diff(range(cd$estimate))
  check("mean difference is ~0 at the referent", abs(cd$estimate[i]) < 0.01 * spread,
        sprintf("%.4g vs spread %.4g", cd$estimate[i], spread))
  check("CI width is minimised at the referent",
        which.min(cd$upper - cd$lower) == i ||
          abs(which.min(cd$upper - cd$lower) - i) <= 1)
  check("draft says mean difference, not hazard/odds ratio",
        grepl("mean difference", paste(readLines(file.path(r4$dir, "rcs_draft.md"), warn = FALSE,
                                                 encoding = "UTF-8"), collapse = " ")))
  et4 <- read_effect_table(r4$dir)
  check("linear canonical contrast rows use beta without event counts",
        all(et4$effect_type[et4$analysis_id == "rcs_point_contrast"] == "beta") &&
          all(is.na(et4$n_events)))
}

# ----------------------------------------------------- 5. survey-weighted ----
cat("\n5. Complex survey design\n")
r5 <- run("survey", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                      "--model", "logistic", "--covars", "age,male",
                      "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu",
                      "--no-sensitivity"))
check("runs without error", r5$ok, if (!r5$ok) utils::tail(strsplit(r5$log, "\n")[[1]], 3) else "")
if (r5$ok) {
  j <- jread(r5$dir)
  if (!is.null(j)) {
    check("flagged as survey-weighted", isTRUE(j$survey_weighted))
    check("LRT correctly unavailable under weighting", isnull(j$p_nonlinear_lrt))
    check("Wald used instead", isnum(j$p_nonlinear_wald))
  }
  et5 <- read_effect_table(r5$dir)
  check("survey canonical rows retain weighted flag and design df",
        all(et5$weighted) && all(is.finite(et5$design_df)))
  # R6 regression: under a survey design the curve CI must use t(design df),
  # the same reference as P-overall/P-nonlinear (F(df, design df)), not 1.96.
  cd5 <- utils::read.csv(file.path(r5$dir, "rcs_curve_data.csv"))
  ddf5 <- unique(et5$design_df)
  pos5 <- cd5$se > 1e-8
  crit5 <- (cd5$log_upper[pos5] - cd5$log_est[pos5]) / cd5$se[pos5]
  check("survey curve CI half-width / se equals qt(.975, design df), not 1.96",
        length(ddf5) == 1L && length(crit5) > 0 &&
          max(abs(crit5 - stats::qt(0.975, ddf5))) < 1e-8 &&
          abs(stats::qt(0.975, ddf5) - stats::qnorm(0.975)) > 1e-3,
        sprintf("design df = %s, crit = %.6f, qt = %.6f",
                paste(ddf5, collapse = ","), if (length(crit5)) crit5[1] else NA,
                if (length(ddf5) == 1L) stats::qt(0.975, ddf5) else NA))
  pc5 <- utils::read.csv(file.path(r5$dir, "rcs_point_contrasts.csv"))
  pc5r <- pc5[pc5$label == "P90", , drop = FALSE]
  if (nrow(pc5r) == 1L && length(ddf5) == 1L) {
    se_r <- (log(pc5r$upper) - log(pc5r$lower)) / (2 * stats::qt(0.975, ddf5))
    check("survey point-contrast P uses t(design df) consistently with its CI",
          abs(pc5r$p_value - 2 * stats::pt(-abs(log(pc5r$estimate) / se_r), ddf5)) < 1e-4,
          sprintf("p = %.6g", pc5r$p_value))
  }
  drafttxt <- paste(readLines(file.path(r5$dir, "rcs_draft.md"), warn = FALSE, encoding = "UTF-8"),
                    collapse = " ")
  check("Methods does not claim an LRT was done", !grepl("likelihood ratio test comparing the spline model", drafttxt))
  check("Methods discloses the survey design", grepl("complex survey design", drafttxt))
  check("draft has no Inf estimates", !grepl("\\bInf\\b", drafttxt))
  if (!is.null(j)) {
    check("AIC suppressed under a survey design", isnull(j$aic))
    check("AIC is null, not the string \"NA\"", !identical(j$aic, "NA"))
    if (!is.null(j$threshold)) {
      check("LRT reported as undefined under a design", isnull(j$threshold$lrt_p))
      check("Davies not silently faked under a design", isnull(j$threshold$davies_p))
    }
  }
}

# A column literally called "wt" used to be picked up as a weight vector by
# glm/coxph name lookup, silently turning an unweighted analysis into a weighted
# one with standard errors an order of magnitude too small.
cat("\n5b. A column named 'wt' must not be treated as weights unless asked\n")
r5b <- run("wt_shadow", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                          "--model", "logistic", "--covars", "age,male", "--no-sensitivity",
                          "--threshold", "no"))
d2 <- d; names(d2)[names(d2) == "w"] <- "wt"; names(d2)[names(d2) == "weight_kg"] <- "kg"
csv2 <- file.path(tmp, "smoke_wt.csv"); utils::write.csv(d2, csv2, row.names = FALSE)
r5c <- run("wt_named", c("--data", shQuote(csv2), "--exposure", "bmi", "--outcome", "dead5",
                         "--model", "logistic", "--covars", "age,male", "--no-sensitivity",
                         "--threshold", "no"))
check("both runs succeed", r5b$ok && r5c$ok)
if (r5b$ok && r5c$ok) {
  a <- utils::read.csv(file.path(r5b$dir, "rcs_curve_data.csv"))
  b <- utils::read.csv(file.path(r5c$dir, "rcs_curve_data.csv"))
  check("renaming a column to 'wt' does not change the estimates",
        max(abs(a$log_est - b$log_est)) < 1e-10,
        sprintf("max diff %.2e", max(abs(a$log_est - b$log_est))))
  check("renaming a column to 'wt' does not change the standard errors",
        max(abs(a$se - b$se)) < 1e-10, sprintf("max diff %.2e", max(abs(a$se - b$se))))
}

# The sensitivity refit must use a freshly built basis, not the primary fit's.
cat("\n5c. Knot sensitivity refits from a clean basis\n")
if (r1$ok) {
  st <- utils::read.csv(file.path(r1$dir, "rcs_knot_sensitivity.csv"))
  j1 <- jread(r1$dir)
  row4 <- st$AIC[st$n_knots == j1$n_knots]
  check("sensitivity row for the primary knot count matches the primary AIC",
        length(row4) == 1 && abs(row4 - round(j1$aic, 1)) < 0.15,
        sprintf("%s vs %.1f", paste(row4, collapse = ","), j1$aic))
  check("AIC differs across knot counts (not all the same stale fit)",
        length(unique(round(st$AIC, 1))) > 1)
}

# Missingness that tracks the sample design (an instrument down in one PSU)
# must not corrupt the variance: fit_rcs builds the design from the FULL data
# and reaches the complete cases via subset(), so the emptied PSU keeps its
# place in the stratum bookkeeping. The reference below is that construction
# done by hand; the old filter-then-svydesign code drifts off it and its
# threshold scan died outright on this data.
cat("\n5d. Survey path with missingness concentrated in whole PSUs\n")
if (requireNamespace("survey", quietly = TRUE)) {
  d5 <- d
  d5$bmi[d5$strat %in% 1:4 & d5$psu == 2] <- NA
  csv5 <- file.path(tmp, "smoke_psu_miss.csv"); utils::write.csv(d5, csv5, row.names = FALSE)
  sv <- file.path(tmp, "svy_domain_probe.R")
  writeLines(c(
    sprintf('src <- "%s"', gsub("\\\\", "/", file.path(here, "..", "scripts"))),
    'suppressMessages({source(file.path(src, "rcs_core.R")); library(survey)})',
    sprintf('d <- utils::read.csv("%s")', gsub("\\\\", "/", csv5)),
    'o <- fit_rcs(d, "bmi", "dead5", model = "logistic", covars = c("age", "male"),',
    '             weights = "w", svy_strata = "strat", svy_psu = "psu")',
    'cc <- stats::complete.cases(d[, c("bmi", "dead5", "age", "male", "w", "strat", "psu")])',
    'B <- rcs_basis(as.numeric(d$bmi[cc]), o$knots)',
    'df <- d; df[colnames(B)] <- NA_real_; df[cc, colnames(B)] <- B; df$.cc <- cc',
    'old <- getOption("survey.lonely.psu"); options(survey.lonely.psu = "adjust")',
    'des <- subset(svydesign(ids = ~psu, strata = ~strat, weights = ~w, nest = TRUE, data = df), .cc)',
    'f <- svyglm(dead5 ~ rcs_1 + rcs_2 + rcs_3 + age + male, design = des, family = quasibinomial())',
    'options(survey.lonely.psu = old)',
    'db  <- max(abs(o$b - coef(f)))',
    'dse <- max(abs(sqrt(diag(o$V)) - sqrt(diag(vcov(f)))))',
    'ok_df <- isTRUE(o$design_df == degf(des))',
    '# threshold_analysis runs AFTER fit_rcs restored the lonely-psu option,',
    '# exactly as run_rcs.R reaches it.',
    'thr <- tryCatch(threshold_analysis(o), error = function(e) conditionMessage(e))',
    'ok_thr <- is.list(thr) && is.finite(thr$cut) && all(is.finite(thr$slope2))',
    'if (db < 1e-10 && dse < 1e-10 && ok_df && ok_thr) cat("SVYOK\\n") else',
    '  cat(sprintf("SVYBAD db=%.2e dse=%.2e df_ok=%s thr=%s\\n", db, dse, ok_df,',
    '              if (is.list(thr)) "ok" else thr))'
  ), sv)
  svres <- suppressWarnings(system2(RSCRIPT, shQuote(sv), stdout = TRUE, stderr = TRUE))
  check("SE/df match a subset-of-full-design reference and the threshold scan runs",
        any(grepl("^SVYOK$", svres)),
        paste(utils::tail(grep("SVYBAD|Error", svres, value = TRUE), 2), collapse = " | "))
  r5d <- run("svy_miss", c("--data", shQuote(csv5), "--exposure", "bmi", "--outcome", "dead5",
                           "--model", "logistic", "--covars", "age,male",
                           "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu",
                           "--no-sensitivity"))
  check("CLI run completes with PSU-clustered missingness", r5d$ok,
        if (!r5d$ok) utils::tail(strsplit(r5d$log, "\n")[[1]], 3) else "")
  if (r5d$ok) check("threshold table produced (scan survives the domain design)",
                    "rcs_threshold_table.csv" %in% files_in(r5d$dir))
} else {
  cat("  [skip] survey package not installed\n")
}

# R7 regression: the Davies fallback (always the route for Cox) must be the
# two-sided bound segmented::davies.test uses -- 2*(pnorm(-M) + V*exp(-M^2/2)/
# sqrt(8*pi)) with V over the SIGNED process. On a glm, where segmented itself
# runs, the engine's fallback applied to segmented's own scanned statistics must
# reproduce segmented's P. (The old formula gave 0.743 here against 0.479.)
cat("\n5e. Davies fallback reproduces segmented::davies.test on a glm\n")
if (requireNamespace("segmented", quietly = TRUE)) {
  dv <- file.path(tmp, "davies_probe.R")
  writeLines(c(
    sprintf('src <- "%s"', gsub("\\\\", "/", file.path(here, "..", "scripts"))),
    'suppressMessages(source(file.path(src, "rcs_core.R")))',
    'set.seed(3)',
    'x <- stats::runif(400, 0, 10); y <- stats::rbinom(400, 1, stats::plogis(-1 + 0.1 * x))',
    'g <- stats::glm(y ~ x, data = data.frame(x, y), family = stats::binomial())',
    'dt <- segmented::davies.test(g, seg.Z = ~x, k = 10, alternative = "two.sided")',
    'st <- dt$process[, "stat.values"]',
    'cat(sprintf("DAVIES %.12f %.12f %d\\n", dt$p.value, .davies_p_two_sided(st),',
    '            as.integer(any(diff(sign(st)) != 0))))'
  ), dv)
  dvres <- suppressWarnings(system2(RSCRIPT, shQuote(dv), stdout = TRUE, stderr = TRUE))
  dl <- grep("^DAVIES ", dvres, value = TRUE)
  dn <- if (length(dl)) as.numeric(strsplit(dl[1], " ")[[1]][-1]) else c(NA, NA, NA)
  check("engine Davies fallback equals segmented's two-sided P within 1e-6",
        all(is.finite(dn)) && dn[1] < 0.99 && abs(dn[1] - dn[2]) < 1e-6,
        sprintf("segmented = %.8f, engine = %.8f", dn[1], dn[2]))
  check("the scanned process changes sign (so signed vs |t| variation matters)",
        isTRUE(dn[3] == 1))
} else {
  cat("  [skip] segmented not installed\n")
}

# --------------------------------------------------- 6. guardrail checks -----
cat("\n6. Guardrails\n")
r6 <- run("bad_model", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status",
                         "--model", "cox"))
check("Cox without --time is rejected", !r6$ok && grepl("RCS_MISSING_TIME", r6$log))
r7 <- run("bad_col", c("--data", shQuote(csv), "--exposure", "not_a_column", "--outcome", "dead5",
                       "--model", "logistic"))
check("unknown column is rejected with a named error", !r7$ok && grepl("RCS_MISSING_COLUMNS", r7$log))

# ------------------------------------------- 6b. counts come from the fit ----
# With the survival convention 1 = censored / 2 = event, counting `outcome == 1`
# reports the censored rows and Surv() silently drops the rest.
cat("\n6b. n and event counts are taken from the fitted model\n")
pb <- survival::pbc
pb <- pb[stats::complete.cases(pb[, c("time", "status", "age", "bili")]), c("time", "status", "age", "bili")]
csv3 <- file.path(tmp, "pbc.csv"); utils::write.csv(pb, csv3, row.names = FALSE)
r6b <- run("pbc", c("--data", shQuote(csv3), "--exposure", "bili", "--outcome", "status",
                    "--time", "time", "--model", "cox", "--covars", "age",
                    "--no-sensitivity", "--threshold", "no"))
check("runs on a 1/2-coded status column", r6b$ok)
if (r6b$ok) {
  j6 <- jread(r6b$dir)
  ref_fit <- survival::coxph(survival::Surv(time, status) ~ bili + age, data = pb)
  check("n matches the rows the model used", j6$n == ref_fit$n, sprintf("%s vs %s", j6$n, ref_fit$n))
  check("event count matches the model's", j6$n_events == ref_fit$nevent,
        sprintf("%s vs %s", j6$n_events, ref_fit$nevent))
}

# ------------------------------------------- 6c. option name partial match ---
# `$` partial-matches list names, so opt$ref used to return the --ref-basis
# prose string and the referent silently became NA.
cat("\n6c. --ref-basis alone does not hijack --ref\n")
r6c <- run("refbasis", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5",
                         "--model", "logistic", "--covars", "age",
                         "--ref-basis", "the 30th percentile",
                         "--no-sensitivity", "--threshold", "no"))
check("runs with --ref-basis and no --ref", r6c$ok)
if (r6c$ok) {
  j6c <- jread(r6c$dir)
  check("referent fell back to the median, not NA",
        isnum(j6c$reference_value) &&
          abs(j6c$reference_value - stats::median(d$bmi)) < 1e-6,
        sprintf("%s", j6c$reference_value))
}
check("a non-numeric --ref is rejected",
      local({ rr <- run("badref", c("--data", shQuote(csv), "--exposure", "bmi",
                                    "--outcome", "dead5", "--model", "logistic",
                                    "--ref", "abc", "--no-sensitivity"))
              !rr$ok && grepl("RCS_INVALID_PARAMETER", rr$log) }))

# --------------------------------------------------- 7. shape round-trip -----
# Every label classify_shape() can emit must survive both prose generators.
# A missing entry in the Chinese lookup used to throw "subscript out of bounds"
# and abort the run before any output was written.
cat("\n7. Every shape label survives both prose generators\n")
sh <- file.path(tmp, "shape_probe.R")
writeLines(c(
  sprintf('src <- "%s"', gsub("\\\\", "/", file.path(here, "..", "scripts"))),
  'suppressMessages({source(file.path(src,"rcs_core.R")); source(file.path(src,"rcs_report.R"))})',
  'suppressMessages(library(survival))',
  'd <- nafld1[!is.na(nafld1$bmi) & nafld1$bmi>12 & nafld1$bmi<65 & nafld1$futime>0, ]',
  'd <- data.frame(bmi=d$bmi, age=d$age, male=d$male, futime=d$futime/365.25, status=d$status)',
  'o <- fit_rcs(d,"bmi","status",time="futime",model="cox",covars=c("age","male"),nk=4)',
  'cv <- rcs_curve(o)',
  'labels <- c("linear","linear (positive)","linear (inverse)","U-shaped","U-shaped (shallow)",',
  '            "inverted U-shaped","J-shaped","inverse J-shaped","L-shaped (saturation)",',
  '            "inverse L-shaped (saturation)","monotonic increasing (non-linear)",',
  '            "monotonic decreasing (non-linear)","some unmapped label")',
  'bad <- character(0)',
  'for (lb in labels) {',
  '  sp <- list(shape=lb, label=lb, evidence="probe", nadir=25, peak=35,',
  '             nadir_value=0.9, peak_value=1.4)',
  '  r1 <- tryCatch({ results_en(o, cv, sp, NULL, NULL); "" }, error=function(e) paste("EN:",conditionMessage(e)))',
  '  r2 <- tryCatch({ results_cn(o, cv, sp, NULL); "" }, error=function(e) paste("CN:",conditionMessage(e)))',
  '  if (nzchar(r1) || nzchar(r2)) bad <- c(bad, paste(lb, r1, r2))',
  '}',
  'if (length(bad)) { cat("BAD\\n"); cat(bad, sep="\\n") } else cat("ALLOK\\n")'
), sh)
sres <- suppressWarnings(system2(RSCRIPT, shQuote(sh), stdout = TRUE, stderr = TRUE))
check("all shape labels render in EN and CN without error",
      any(grepl("^ALLOK$", sres)),
      paste(utils::tail(sres[!grepl("built under R version", sres)], 3), collapse = " | "))

# ================================================== retrofit regressions =====
# Sections 8-15 below regression-test the 2026-08-14 consensus-gap retrofit
# (acceptance/reports/rcs-analysis-consensus-gap-v2.md, items #1/#2/#3/#4b/
# #5/#6/#7/#8/#9/#10, plus the _shared/docs/CONVENTIONS.md device-hygiene
# rule). #4a was explicitly ruled out of scope by that report (see its
# section 1, "#4a -- excluded") and has no check here.

# ------------------------------------- 8. display labels reach the draft -----
# #1: reader-facing text must never contain a raw column name. A supplied
# --exposure-label/--outcome-label/--covar-labels must appear verbatim in
# Methods/Results/legend/tables, and the raw column names must NOT.
cat("\n8. Display labels (--exposure-label/--outcome-label/--covar-labels)\n")
r8 <- run("labels", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status",
                      "--time", "futime", "--model", "cox", "--covars", "age,male,marker",
                      "--exposure-label", "BMI", "--outcome-label", shQuote("all-cause mortality"),
                      "--covar-labels", shQuote("age (years),sex (male),biomarker level"),
                      "--contrast-at", "20,25,30", "--no-sensitivity", "--threshold", "yes"))
check("runs with all three label options", r8$ok,
      if (!r8$ok) utils::tail(strsplit(r8$log, "\n")[[1]], 3) else "")
if (r8$ok) {
  d8 <- paste(readLines(file.path(r8$dir, "rcs_draft.md"), warn = FALSE, encoding = "UTF-8"),
             collapse = "\n")
  check("draft uses the supplied exposure label", grepl("BMI", d8))
  check("draft uses the supplied outcome label", grepl("all-cause mortality", d8))
  check("draft uses the supplied covariate labels", grepl("biomarker level", d8))
  check("draft does NOT leak the raw exposure column name",
        !grepl("\\bbmi\\b", d8, ignore.case = FALSE))
  check("draft does NOT leak the raw covariate column name 'marker'",
        !grepl("\\bmarker\\b", d8))
  # #2: an un-oxford'd paste(collapse=", ") never inserts "and" before the
  # last item. Three covariates is the minimum count that can tell "a, b, c"
  # or "a, b and c" (both wrong) apart from "a, b, and c" (right).
  check("covariate list uses an Oxford comma ('..., and ...')",
        grepl("age \\(years\\), sex \\(male\\), and biomarker level", d8))
  j8 <- jread(r8$dir)
  if (!is.null(j8)) {
    check("results.json records the display labels alongside the raw names",
          identical(j8$exposure, "bmi") && identical(j8$exposure_label, "BMI") &&
            identical(j8$outcome_label, "all-cause mortality"))
  }
}

cat("\n8b. Omitting a label falls back to the raw column name, loudly\n")
r8b <- run("nolabels", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status",
                         "--time", "futime", "--model", "cox", "--covars", "age,male",
                         "--no-sensitivity", "--threshold", "no"))
check("runs without any label option", r8b$ok)
if (r8b$ok) {
  check("console warns about the missing exposure label", grepl("WARNING.*exposure-label", r8b$log))
  check("console warns about the missing outcome label", grepl("WARNING.*outcome-label", r8b$log))
  check("console warns about the missing covariate labels", grepl("WARNING.*covar-labels", r8b$log))
  d8b <- paste(readLines(file.path(r8b$dir, "rcs_draft.md"), warn = FALSE, encoding = "UTF-8"),
              collapse = "\n")
  check("draft falls back to the raw exposure name when no label is given", grepl("\\bbmi\\b", d8b))
}

check("--covar-labels count must match --covars count",
      local({ rr <- run("badcovarlabels", c("--data", shQuote(csv), "--exposure", "bmi",
                                            "--outcome", "dead5", "--model", "logistic",
                                            "--covars", "age,male", "--covar-labels", "age",
                                            "--no-sensitivity", "--threshold", "no"))
              !rr$ok && grepl("RCS_INVALID_PARAMETER", rr$log) }))

# ------------------------------------------- 9. no more "20 (20)" (gap #6) ---
cat("\n9. --contrast-at does not print the same number twice ('20 (20)')\n")
if (r8$ok) {
  pc8 <- utils::read.csv(file.path(r8$dir, "rcs_point_contrasts.csv"))
  check("comparison text has no duplicated-number pattern like '20 (20)'",
        !any(grepl("\\b([0-9.]+) \\(\\1\\)", pc8$comparison, perl = TRUE)))
  check("comparison text leads with the exposure label for a --contrast-at row",
        any(grepl("^BMI 20 vs referent", pc8$comparison)))
  d8 <- paste(readLines(file.path(r8$dir, "rcs_draft.md"), warn = FALSE, encoding = "UTF-8"),
             collapse = "\n")
  check("draft prose never prints a bare duplicated-number contrast",
        !grepl("[0-9]+ \\([0-9]+\\) corresponded to", d8))
}

# --------------------------- 10. threshold table uses the value, not 'K' -----
cat("\n10. Threshold table row labels embed the cut-point value, not a bare 'K' (gap #9)\n")
if (r8$ok) {
  th8 <- utils::read.csv(file.path(r8$dir, "rcs_threshold_table.csv"))
  check("row label has the exposure label and cut value, not a bare 'K'",
        any(grepl("^  BMI < [0-9]", th8$Term)) && !any(grepl("< K,", th8$Term)))
  check("no row label contains a bare 'K' placeholder",
        !any(grepl("\\bK\\b", th8$Term)))
}

# ------------------- 10b. the threshold row is single-source and coherent ----
# Regression sentinel for the 2026-08-28 RC-08 defect: with --boot 0 the engine
# used to report the log-likelihood scan's argmax as the point estimate while
# taking the interval from segmented(), which fits its own break-point. The two
# are different estimands, and in 3 of 23 production runs the printed point
# estimate fell OUTSIDE its own printed CI. The row must now come from one
# estimator, name that estimator, and say whether the scan hit its window edge.
cat("\n10b. Threshold row: point estimate inside its own CI, provenance recorded\n")
if (r8$ok) {
  j8t <- jread(r8$dir)
  t8 <- if (is.null(j8t)) NULL else j8t$threshold
  check("a threshold block was produced by --threshold yes", !is.null(t8))
  if (!is.null(t8)) {
    check("threshold block records ci_source",
          !isnull(t8$ci_source) && t8$ci_source %in% c("bootstrap", "segmented", "none"),
          sprintf("ci_source = %s", t8$ci_source %||% "<absent>"))
    check("threshold block records cut_at_search_edge", !isnull(t8$cut_at_search_edge))
    ci_ok <- !isnull(t8$cut_ci) && length(t8$cut_ci) == 2 && all(is.finite(t8$cut_ci))
    if (ci_ok) {
      inside <- t8$cut >= min(t8$cut_ci) && t8$cut <= max(t8$cut_ci)
      check("the inflection point lies INSIDE its own 95% CI (RC-08 regression sentinel)",
            isTRUE(inside),
            sprintf("cut = %.6g, CI = [%.6g, %.6g], ci_source = %s",
                    t8$cut, min(t8$cut_ci), max(t8$cut_ci), t8$ci_source %||% "?"))
      check("cut_ci_contains_cut agrees with the numbers it summarises",
            isTRUE(t8$cut_ci_contains_cut) == isTRUE(inside))
      check("a finite CI is never labelled ci_source 'none'", t8$ci_source != "none")
    } else {
      check("cut_ci_contains_cut is null when there is no finite CI", isnull(t8$cut_ci_contains_cut))
    }
    check("RC-08 did not fire on the engine's own threshold output",
          !("RC-08" %in% (j8t$qc$triggered_ids %||% character(0))))
  }
}

# The segmented CI is only reproducible if a seed is set immediately before the
# call: segmented()'s default control does 10 bootstrap restarts off the R RNG.
# Two identical invocations must therefore agree to the last digit.
cat("\n10c. The threshold estimate is reproducible across identical runs (seeded segmented)\n")
r10c <- run("thrseed", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status",
                         "--time", "futime", "--model", "cox", "--covars", "age,male",
                         "--no-sensitivity", "--threshold", "yes"))
r10c2 <- run("thrseed2", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status",
                           "--time", "futime", "--model", "cox", "--covars", "age,male",
                           "--no-sensitivity", "--threshold", "yes"))
check("both reproducibility runs completed", r10c$ok && r10c2$ok)
if (r10c$ok && r10c2$ok) {
  ja <- jread(r10c$dir)$threshold; jb <- jread(r10c2$dir)$threshold
  if (!is.null(ja) && !is.null(jb)) {
    check("the same command twice gives the same inflection point",
          isTRUE(all.equal(ja$cut, jb$cut)), sprintf("%.10g vs %.10g", ja$cut, jb$cut))
    check("the same command twice gives the same inflection-point CI",
          isTRUE(all.equal(ja$cut_ci, jb$cut_ci)))
  }
}

# ------------------------ 11. draft tables are markdown, not console dumps ---
# #7/#8: capture.output(print(df)) produces fixed-width text a Markdown
# renderer collapses into one paragraph, and wide tables wrap across two
# blocks of lines. md_table() must produce real pipe-table syntax, and the
# point-contrast numbers must be formatted (not raw machine precision).
cat("\n11. Draft tables render as markdown pipe tables (gap #7/#8)\n")
if (r8$ok) {
  d8lines <- readLines(file.path(r8$dir, "rcs_draft.md"), warn = FALSE, encoding = "UTF-8")
  d8 <- paste(d8lines, collapse = "\n")
  check("point-contrasts block has a markdown table header", grepl("\\| Comparison \\| Estimate \\|", d8))
  check("point-contrasts block has a markdown separator row", grepl("\\| --- \\| --- \\|", d8))
  check("threshold block has a markdown table header", grepl("\\| Term \\| Estimate \\|", d8))
  check("draft has no raw R print() row-name gap artefact ('[1]')", !grepl("\\[1\\]", d8))
  # The CSV must still carry full machine precision (only the DRAFT gets the
  # presentation-only rounding pass) -- this is the "#8 must not touch the
  # CSV" requirement from the gap report. The draft rounds estimates to 2 or
  # 3 decimals; the CSV must retain more precision than that for at least one
  # row, or the "presentation-only" formatting pass silently mutated the
  # source data instead of producing a separate display copy.
  pc8 <- utils::read.csv(file.path(r8$dir, "rcs_point_contrasts.csv"))
  check("point_contrasts.csv keeps full machine precision (not pre-rounded)",
        any(abs(pc8$estimate - round(pc8$estimate, 2)) > 1e-6))
  check("draft point-contrast P values are formatted like the threshold table (no raw scientific notation)",
        !grepl("[0-9]e-[0-9]", d8))
}

# ------------------------------- 12. knot-sensitivity verdict (gap #4b) ------
cat("\n12. Knot sensitivity gets an auditable verdict, not a bare AIC column\n")
r12 <- run("sensverdict", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status",
                            "--time", "futime", "--model", "cox", "--covars", "age,male"))
check("runs with sensitivity enabled (default)", r12$ok)
if (r12$ok) {
  j12 <- jread(r12$dir)
  if (!is.null(j12)) {
    check("results.json has a knot_sensitivity_verdict field",
          !is.null(j12$knot_sensitivity_verdict) && !is.na(j12$knot_sensitivity_verdict))
    check("verdict is one of the two pre-specified values",
          isTRUE(j12$knot_sensitivity_verdict %in% c("robust", "sensitive")))
    check("results.json has an aic_range_pct field", isnum(j12$aic_range_pct))
  }
  d12 <- paste(readLines(file.path(r12$dir, "rcs_draft.md"), warn = FALSE, encoding = "UTF-8"),
              collapse = "\n")
  check("Methods draws a conclusion from the sensitivity analysis, not just a bare AIC column",
        grepl("robust to the choice of knot number", d12) ||
          grepl("interpreted with caution", d12))
}

# --------------- 13. prose-verbosity terse (default) vs full (gap #3+#5) -----
cat("\n13. --prose-verbosity terse (default) vs full\n")
r13t <- run("verbose_terse", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status",
                               "--time", "futime", "--model", "cox", "--covars", "age,male",
                               "--no-sensitivity"))
r13f <- run("verbose_full", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status",
                              "--time", "futime", "--model", "cox", "--covars", "age,male",
                              "--no-sensitivity", "--prose-verbosity", "full"))
check("terse (default) run succeeds", r13t$ok)
check("full run succeeds", r13f$ok)
if (r13t$ok && r13f$ok) {
  dt <- paste(readLines(file.path(r13t$dir, "rcs_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  df <- paste(readLines(file.path(r13f$dir, "rcs_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  check("terse Results does not repeat the inflection-point CI inline",
        !grepl("inflection point at bmi = [0-9.]+ \\(95% CI", dt, ignore.case = TRUE))
  check("full Results does repeat the inflection-point CI inline",
        grepl("inflection point at bmi = [0-9.]+ \\(95% CI", df, ignore.case = TRUE))
  check("terse Methods states the reference ratio without the zero-width-CI clause",
        !grepl("zero width by construction", strsplit(dt, "## Figure legend")[[1]][1]))
  check("full Methods repeats the zero-width-CI clause",
        grepl("zero width by construction", strsplit(df, "## Figure legend")[[1]][1]))
  check("the figure legend states the zero-width-CI clause regardless of verbosity (it belongs there once)",
        grepl("zero width by construction",
              strsplit(dt, "## Figure legend")[[1]][2] %||% ""))
  # The numbers themselves must be identical in both modes -- verbosity only
  # changes prose, never a computed value.
  jt <- jread(r13t$dir); jf <- jread(r13f$dir)
  if (!is.null(jt) && !is.null(jf)) {
    check("the inflection point itself is unchanged by --prose-verbosity",
          isTRUE(all.equal(jt$threshold$cut, jf$threshold$cut)))
  }
  tt <- utils::read.csv(file.path(r13t$dir, "rcs_threshold_table.csv"))
  tf <- utils::read.csv(file.path(r13f$dir, "rcs_threshold_table.csv"))
  check("the threshold CSV table is identical regardless of --prose-verbosity (nothing hidden, only reworded)",
        isTRUE(all.equal(tt, tf)))
}

# --------------------- 14. turning-point gate uses the truncated range -------
# #10: the explanatory sentence that distinguishes the spline nadir from the
# two-piecewise inflection point used to gate on diff(range(obj$x)) -- the
# FULL, untruncated exposure range, which an extreme outlier can inflate well
# past the truncated (1st-99th percentile) range everything else in the
# output is drawn on. Probe the fix directly against synthetic shape/thr
# objects (real data would need an outlier that survives complete-case
# filtering and still fits, which is harder to construct reliably), the same
# way section 7 probes classify_shape() labels.
cat("\n14. The nadir-vs-inflection-point explanation gates on the truncated range (gap #10)\n")
g10 <- file.path(tmp, "gap10_probe.R")
writeLines(c(
  sprintf('src <- "%s"', gsub("\\\\", "/", file.path(here, "..", "scripts"))),
  'suppressMessages({source(file.path(src,"rcs_core.R")); source(file.path(src,"rcs_report.R"))})',
  'suppressMessages(library(survival))',
  'd <- nafld1[!is.na(nafld1$bmi) & nafld1$bmi>12 & nafld1$bmi<65 & nafld1$futime>0, ]',
  'd <- data.frame(bmi=d$bmi, age=d$age, male=d$male, futime=d$futime/365.25, status=d$status)',
  'o <- fit_rcs(d,"bmi","status",time="futime",model="cox",covars=c("age","male"),nk=4)',
  'cv <- rcs_curve(o)',
  '# A single absurd outlier folded into the FULL x range (as if a data-entry',
  '# error had not been screened out) without touching the 1st-99th percentile',
  '# truncated range the plot and Methods actually use.',
  'trunc_gap5pct <- 0.05 * diff(attr(cv, "trunc_range"))',
  'full_gap5pct_with_outlier <- 0.05 * diff(range(c(o$x, 500)))',
  '# A nadir/cut divergence that is real (exceeds the truncated-range',
  '# threshold) but would have been swallowed by the outlier-inflated',
  '# full-range threshold the pre-retrofit code used.',
  'gap <- (trunc_gap5pct + full_gap5pct_with_outlier) / 2',
  'shape <- list(shape="U-shaped", label="U-shaped", evidence="probe", nadir=25.3+gap, peak=NA)',
  'thr <- list(cut=25.3, cut_ci=c(NA_real_,NA_real_), ci_source="none", n_boot=0,',
  '            single=c(1.02,1.01,1.03), single_p=0.001,',
  '            slope1=c(0.85,0.82,0.88), slope1_p=0.001,',
  '            slope2=c(1.05,1.04,1.06), slope2_p=0.001,',
  '            diff=c(1.24,1.18,1.29), diff_p=0.001,',
  '            lrt_chisq=50, lrt_p=0.001, davies_p=0.001, ratio=TRUE)',
  'txt <- results_en(o, cv, shape, thr, points=NULL, alpha=0.05)',
  'stopifnot(gap > trunc_gap5pct, gap < full_gap5pct_with_outlier)  # probe is well-formed',
  'if (grepl("different quantities", txt)) cat("GATE_FIRED\\n") else cat("GATE_SILENT\\n")'
), g10)
g10res <- suppressWarnings(system2("Rscript", shQuote(g10), stdout = TRUE, stderr = TRUE))
check("the divergence-explanation sentence fires on a gap that clears the truncated-range threshold but would have been hidden by the old full-range one",
      any(grepl("^GATE_FIRED$", g10res)),
      paste(utils::tail(g10res[!grepl("built under R version", g10res)], 3), collapse = " | "))

# ------------------------------- 15. QC guardrail rules (RC-01 .. RC-20) -----
# Every RC rule is derived from a recorded finding in this module's audit and
# validation corpus (see references/qc-rules.md for the per-rule provenance).
# Two things have to hold for each of them: a clean, well-specified run must
# trigger NOTHING, and each rule must actually fire on the input its source
# describes. The predicate tests below drive run_rcs_qc() directly with a
# crafted ctx, because several of the sources (an LRT that is significant while
# Davies is not; a flat log-likelihood profile) describe states that cannot be
# conjured deterministically from a fixed dataset. The end-to-end checks that
# follow then confirm the wiring: the report is written, the CSV keeps its
# schema, and a blocking rule really does withhold the prose.
cat("\n15. QC guardrail rules (RC-01 .. RC-20)\n")
source(normalizePath(file.path(here, "..", "scripts", "rcs_qc.R")))

qx  <- d$bmi
qkn <- unname(stats::quantile(qx, c(.05, .35, .65, .95)))
clean_ctx <- list(
  exposure = "bmi", outcome = "status", model = "cox", prefix = "rcs",
  x = qx, knots = qkn, knot_pct = c(5, 35, 65, 95), knots_auto = TRUE,
  ref = stats::median(qx), trunc_range = unname(stats::quantile(qx, c(.01, .99))),
  outcome_values = c(0, 1),
  diag = list(events_per_parameter = 40, n_parameters = 5,
              dispersion = NA_real_, ph_global_p = 0.4),
  alpha = 0.05, p_nl = 0.001, p_overall = 0.001, p_nonlinear_lrt = 0.001,
  thr = list(cut = 25.3, cut_ci = c(24.1, 26.5), ci_source = "bootstrap",
             lrt_p = 0.001, davies_p = 0.002,
             slope1 = c(0.85, 0.82, 0.88), slope1_p = 0.001,
             slope2 = c(1.05, 1.04, 1.06), slope2_p = 0.001,
             diff = c(1.24, 1.18, 1.29), diff_p = 0.001, ratio = TRUE,
             ll_profile = data.frame(cut = seq(20, 35, length.out = 50),
                                     loglik = -20 * seq(-1, 1, length.out = 50)^2)),
  thr_mode = "auto",
  shape = list(shape = "U-shaped", nadir = 25.3, peak = 52,
               evidence = "P-nonlinear = <0.001; extremum of the fitted curve at x = 25.3 (interior); half-slopes -0.1 vs 0.05 on the log scale."),
  sens = list(verdict = "robust", aic_range = 1.2, aic_range_pct = 0.00008),
  weights_col = NULL, svy_strata = NULL, svy_psu = NULL,
  survey = FALSE, robust = FALSE, quasi = FALSE,
  labels_missing = character(0), stale_files = character(0),
  covars = c("age", "male"), absolute_produced = FALSE,
  draft_text = "In the fully adjusted model there was a significant overall association between BMI and all-cause mortality (P-overall < 0.001).")

clean_res <- run_rcs_qc(clean_ctx)
check("the rule family has 20 rules, RC-01 .. RC-20",
      nrow(clean_res) == 20 && identical(clean_res$id, sprintf("RC-%02d", 1:20)),
      sprintf("%d rows", nrow(clean_res)))
check("a clean, well-specified run triggers ZERO rules",
      sum(clean_res$triggered) == 0,
      paste(clean_res$id[clean_res$triggered], collapse = ", "))
check("every rule carries a severity in {high, medium, low}",
      all(clean_res$severity %in% c("high", "medium", "low")))
check("no rule is marked blocking while un-triggered",
      !any(clean_res$blocking & !clean_res$triggered))

mut <- function(...) utils::modifyList(clean_ctx, list(...))
mdiag <- function(...) utils::modifyList(clean_ctx$diag, list(...))
mthr  <- function(...) utils::modifyList(clean_ctx$thr, list(...))
mshape <- function(...) utils::modifyList(clean_ctx$shape, list(...))
fires <- function(ctx, id) {
  r <- run_rcs_qc(ctx)
  isTRUE(r$triggered[match(id, r$id)])
}
# One triggering input per rule, each mirroring the finding it came from.
trig <- list(
  "RC-01" = list("knots drift off the nominal Harrell percentiles (audit-statistics B07)",
                 mut(knots = unname(stats::quantile(qx, c(.30, .50, .65, .95))))),
  # B-04's literal input: --knot-values -100,-50,500,900 on an exposure that
  # ranges 0.3-28. knots_auto is FALSE because they were user-supplied, which is
  # also what makes RC-01 correctly stand down (nothing nominal to contradict).
  "RC-02" = list("a knot outside the observed exposure range (audit-robustness B-04)",
                 mut(knots = c(-100, -50, 500, 900), knots_auto = FALSE)),
  "RC-03" = list("a reference value outside the plotted range (audit-robustness B-06)",
                 mut(ref = max(qx) + 5)),
  "RC-04" = list("a Cox outcome coded 1/2 rather than 0/1 (audit-statistics B02)",
                 mut(outcome_values = c(1, 2))),
  "RC-05" = list("fewer than 15 events per parameter (audit-robustness B-16)",
                 mut(diag = mdiag(events_per_parameter = 1.6))),
  "RC-06" = list("--threshold yes forced against a null non-linearity test (audit-robustness B-07)",
                 mut(thr_mode = "yes", p_nl = 0.231)),
  "RC-07" = list("a significant post-search LRT with a null Davies test (audit-statistics B05)",
                 mut(thr = mthr(davies_p = 0.40))),
  "RC-08" = list("an inflection-point CI that excludes its own point estimate (audit-robustness B-11)",
                 mut(thr = mthr(cut_ci = c(26.0, 28.0)))),
  "RC-09" = list("a flat log-likelihood profile (SKILL.md loglik_profile note)",
                 mut(thr = mthr(ll_profile = data.frame(cut = seq(20, 35, length.out = 50),
                                                        loglik = seq(-100, -99.5, length.out = 50))))),
  "RC-10" = list("a U-shaped label with two same-sign piecewise slopes (SKILL.md Step 3)",
                 mut(thr = mthr(slope1 = c(1.05, 1.02, 1.08), slope2 = c(1.06, 1.03, 1.09)))),
  "RC-11" = list("an extremum on the plotting boundary (audit-statistics section 6)",
                 mut(shape = mshape(evidence = "P-nonlinear = <0.001; extremum of the fitted curve at x = 0.4 (boundary); half-slopes -0.9 vs -0.1 on the log scale."))),
  "RC-12" = list("a 'sensitive' knot-sensitivity verdict (SKILL.md Step 5)",
                 mut(sens = list(verdict = "sensitive", aic_range = 18.4, aic_range_pct = 0.0012))),
  "RC-13" = list("--weights without --svy-strata/--svy-psu (validate-survey BUG-09 pattern)",
                 mut(weights_col = "w")),
  "RC-14" = list("Poisson overdispersion above 1.5 (validate-linear-poisson M4)",
                 mut(model = "poisson", diag = mdiag(dispersion = 7.06))),
  "RC-15" = list("a violated proportional-hazards assumption (validate-survey BUG-08)",
                 mut(diag = mdiag(ph_global_p = 0.001))),
  # Robust variance rather than a survey design: both disable the LRT, but a
  # survey design would legitimately also trip RC-15 (PH is not assessable
  # there), which would make this an ambiguous single-rule probe.
  "RC-16" = list("P-non-linearity falling back to the Wald test (SKILL.md survey section)",
                 mut(p_nonlinear_lrt = NA_real_, robust = TRUE)),
  "RC-17" = list("missing display labels (SKILL.md Step 2)",
                 mut(labels_missing = c("exposure", "outcome"))),
  "RC-18" = list("artefacts left in the output directory by an earlier run (audit-robustness B-09)",
                 mut(stale_files = c("rcs_threshold_table.csv", "rcs_draft.md"))),
  "RC-19" = list("drafted text asserting significance its own P value contradicts (validate-linear-poisson C3)",
                 mut(p_overall = 0.651,
                     draft_text = "In the fully adjusted model there was a significant overall association between age and weight (P-overall = 0.651).")),
  "RC-20" = list("an absolute-risk curve conditional on a covariate profile (validate-logistic section 4)",
                 mut(absolute_produced = TRUE)))
for (id in names(trig)) {
  check(sprintf("%s fires on %s", id, trig[[id]][[1]]), fires(trig[[id]][[2]], id))
}
# A triggering input for one rule must not spray findings across the others.
for (id in names(trig)) {
  r <- run_rcs_qc(trig[[id]][[2]])
  extra <- setdiff(r$id[r$triggered], id)
  check(sprintf("%s's trigger case does not also trip unrelated rules", id),
        length(extra) == 0, paste(extra, collapse = ", "))
}
# RC-19's other two limbs are separate SKILL.md Hard rules.
check("RC-19 also catches a P value written as 0.000 (Hard rule 4)",
      fires(mut(draft_text = "The association was strong (P = 0.000)."), "RC-19"))
check("RC-19 also catches 'the association was linear' drawn from a null test (Hard rule 5)",
      fires(mut(p_nl = 0.42, draft_text = "The association was linear across the observed range."), "RC-19"))
check("RC-19 does NOT fire when the same linearity wording is backed by a significant test",
      !fires(mut(p_nl = 0.001, draft_text = "The association was linear across the observed range."), "RC-19"))

# Blocking-set contract.
blk_ids <- clean_res$id[vapply(clean_res$id, function(i) {
  r <- run_rcs_qc(trig[[i]][[2]]); isTRUE(r$blocking[match(i, r$id)]) }, logical(1))]
check("the blocking set is exactly {RC-02, RC-08, RC-10, RC-13, RC-14, RC-19}",
      identical(sort(blk_ids), c("RC-02", "RC-08", "RC-10", "RC-13", "RC-14", "RC-19")),
      paste(blk_ids, collapse = ", "))
check("rcs_qc_blocks_draft() is TRUE for a blocking trigger and FALSE under --force",
      rcs_qc_blocks_draft(run_rcs_qc(trig[["RC-02"]][[2]]), force = FALSE) &&
      !rcs_qc_blocks_draft(run_rcs_qc(trig[["RC-02"]][[2]]), force = TRUE))
check("rcs_qc_blocks_draft() is FALSE for a non-blocking trigger",
      !rcs_qc_blocks_draft(run_rcs_qc(trig[["RC-05"]][[2]]), force = FALSE))
check("the rendered markdown marks a triggered blocking rule as blocking",
      any(grepl("(blocking)", render_rcs_qc_md(run_rcs_qc(trig[["RC-02"]][[2]])), fixed = TRUE)))

# -- end-to-end: the report is really produced and really gates the prose ------
check("a normal run produces the QC report", file.exists(file.path(r1$dir, "rcs_qc.md")))
check("a normal run produces the machine-readable QC table", file.exists(file.path(r1$dir, "rcs_qc.csv")))
if (file.exists(file.path(r1$dir, "rcs_qc.csv"))) {
  qcsv <- utils::read.csv(file.path(r1$dir, "rcs_qc.csv"), stringsAsFactors = FALSE)
  check("the QC table keeps its eight-column schema",
        identical(names(qcsv), c("id", "severity", "triggered", "blocking", "metric",
                                 "threshold", "message", "suggested_action")),
        paste(names(qcsv), collapse = ","))
  check("the QC table has one row per rule", nrow(qcsv) == 20, sprintf("%d rows", nrow(qcsv)))
  check("every QC row carries a message", all(nzchar(qcsv$message)))
}
j1 <- jread(r1$dir)
if (!is.null(j1)) {
  check("results.json carries the QC summary so a pipeline can gate on it",
        !is.null(j1$qc) && isnum(j1$qc$n_rules) && j1$qc$n_rules == 20)
}
# RC-13 is reachable from the CLI and is blocking: --weights with no design.
rq1 <- run("qc_block", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status",
                         "--time", "futime", "--model", "cox", "--covars", "age,male",
                         "--weights", "w", "--no-sensitivity", "--threshold", "no",
                         "--exposure-label", "BMI", "--outcome-label", "death",
                         "--covar-labels", "age,sex"))
check("a run with a blocking QC finding still completes", rq1$ok,
      if (!rq1$ok) paste(utils::tail(strsplit(rq1$log, "\n")[[1]], 3), collapse = " | ") else "")
if (rq1$ok) {
  qtxt <- paste(readLines(file.path(rq1$dir, "rcs_qc.csv"), warn = FALSE), collapse = "\n")
  check("RC-13 triggers end to end on --weights without --svy-strata/--svy-psu",
        grepl('"RC-13","high",TRUE,TRUE', qtxt, fixed = TRUE))
  # Pins the behaviour RC-13 was re-derived against (references/qc-rules.md,
  # "RC-13 was re-derived"). validate-survey BUG-02's bare-glm divergence is
  # FIXED: a weights-only run is now design-based via svydesign(ids = ~1).
  # RC-13 exists for what that change left behind -- a Methods sentence that
  # claims strata and PSUs the run does not have. If a future engine makes
  # weights-only non-survey again, or conditions that sentence properly, this
  # check is where it will surface.
  jq <- jread(rq1$dir)
  if (!is.null(jq)) {
    check("a weights-only run is design-based (BUG-02's bare-glm path is gone)",
          isTRUE(jq$survey_weighted))
  }
  pc <- utils::read.csv(file.path(rq1$dir, "rcs_point_contrasts.csv"), stringsAsFactors = FALSE)
  check("a weights-only run no longer diverges into Inf estimates",
        !any(is.infinite(suppressWarnings(as.numeric(unlist(pc[sapply(pc, is.numeric)]))))))
  dtxt <- paste(readLines(file.path(rq1$dir, "rcs_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  check("the blocking finding withholds the Methods/Results prose",
        grepl("METHODS/RESULTS WITHHELD", dtxt, fixed = TRUE) && !grepl("\n## Methods", dtxt, fixed = TRUE))
  check("every figure and table is still produced when the prose is withheld",
        all(c("rcs_curve.png", "rcs_curve_data.csv", "rcs_point_contrasts.csv",
              "rcs_results.json", "rcs_qc.md") %in% files_in(rq1$dir)))
}
rq2 <- run("qc_force", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status",
                         "--time", "futime", "--model", "cox", "--covars", "age,male",
                         "--weights", "w", "--no-sensitivity", "--threshold", "no",
                         "--force", "--exposure-label", "BMI", "--outcome-label", "death",
                         "--covar-labels", "age,sex"))
if (rq2$ok) {
  dtxt2 <- paste(readLines(file.path(rq2$dir, "rcs_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  check("--force restores the prose while the finding stays in the report",
        grepl("\n## Methods", dtxt2, fixed = TRUE) &&
        !grepl("METHODS/RESULTS WITHHELD", dtxt2, fixed = TRUE) &&
        grepl("RC-13", paste(readLines(file.path(rq2$dir, "rcs_qc.md"), warn = FALSE), collapse = "\n"), fixed = TRUE))
}
# RC-18: a second run into a directory that already holds the first run's files.
rq3 <- run("qc_stale", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status",
                         "--time", "futime", "--model", "cox", "--no-sensitivity",
                         "--threshold", "no", "--exposure-label", "BMI",
                         "--outcome-label", "death"))
if (rq3$ok) {
  q3a <- utils::read.csv(file.path(rq3$dir, "rcs_qc.csv"), stringsAsFactors = FALSE)
  check("RC-18 does not fire on a fresh output directory",
        !q3a$triggered[match("RC-18", q3a$id)])
  # Re-run into the SAME directory (run() unlinks, so drive the CLI directly).
  rq3b <- suppressWarnings(system2(RSCRIPT,
    c(shQuote(runner), "--data", shQuote(csv), "--exposure", "bmi", "--outcome", "status",
      "--time", "futime", "--model", "cox", "--no-sensitivity", "--threshold", "no",
      "--exposure-label", "BMI", "--outcome-label", "death", "--outdir", shQuote(rq3$dir)),
    stdout = TRUE, stderr = TRUE))
  q3b <- utils::read.csv(file.path(rq3$dir, "rcs_qc.csv"), stringsAsFactors = FALSE)
  check("RC-18 fires when an earlier run's artefacts are already in the output directory",
        isTRUE(q3b$triggered[match("RC-18", q3b$id)]),
        paste(utils::tail(rq3b, 2), collapse = " | "))
}

# ------------------------------- 15c. --engine gam (penalised thin-plate spline) -
# WP-N8. The default engine is byte-frozen; every assertion here concerns the new
# path. Fixtures are simulated below (no data file). Statistical rulings under test
# are written up in references/method-notes.md ("Penalised engine").
cat("\n15c. --engine gam: penalised thin-plate spline as a second engine\n")

gam_env <- new.env()
for (f in c("rcs_core.R", "rcs_report.R", "rcs_qc.R", "gam_core.R", "gam_report.R")) {
  sys.source(normalizePath(file.path(here, "..", "scripts", f)), envir = gam_env, keep.source = FALSE)
}
have_mgcv <- requireNamespace("mgcv", quietly = TRUE)
grun <- function(name, args) run(name, c("--engine", "gam", args))
refused <- function(r, code) {
  !r$ok && grepl(code, r$log, fixed = TRUE) && !dir.exists(r$dir)
}

# --- fixtures -------------------------------------------------------------------
gmk <- function(seed, shape = c("U", "linear"), n = 3000) {
  shape <- match.arg(shape)
  set.seed(seed)
  x <- stats::rnorm(n, 25, 5); age <- stats::rnorm(n, 50, 10); male <- stats::rbinom(n, 1, .5)
  f <- if (shape == "U") 0.012 * (x - 25)^2 - 0.1 * (x - 25) else 0.08 * (x - 25)
  data.frame(dose = x, age = age, male = male,
             case = stats::rbinom(n, 1, stats::plogis(-1.5 + f + 0.02 * (age - 50))))
}
gU <- gmk(7, "U")
gL <- gmk(13, "linear")   # seed chosen so the UNGUARDED anova.gam test rejects a straight line (see below)
gU_csv <- file.path(tmp, "gam_U.csv"); gL_csv <- file.path(tmp, "gam_L.csv")
utils::write.csv(gU, gU_csv, row.names = FALSE); utils::write.csv(gL, gL_csv, row.names = FALSE)
glab <- c("--exposure-label", "Dose", "--outcome-label", shQuote("case status"), "--covar-labels", "Age,Sex")

# --- refusals (before any file is written) ----------------------------------------
cat("  refusals\n")
rf1 <- grun("gam_ref_survey", c("--data", shQuote(gU_csv), "--exposure", "dose", "--outcome", "case", "--model", "logistic",
                                "--weights", "age", "--svy-strata", "male", "--svy-psu", "male"))
check("survey flags with --engine gam: non-zero exit and MS_NOT_IMPLEMENTED", !rf1$ok && grepl("MS_NOT_IMPLEMENTED", rf1$log, fixed = TRUE))
check("the refusal points at the rcs engine's design-based route", grepl("--engine rcs", rf1$log, fixed = TRUE))
check("a survey refusal writes no output directory at all", !dir.exists(rf1$dir))
rf1b <- grun("gam_ref_weights", c("--data", shQuote(gU_csv), "--exposure", "dose", "--outcome", "case", "--model", "logistic",
                                  "--weights", "age"))
check("--weights alone is refused too (a weighted gam is not design-based)", refused(rf1b, "MS_NOT_IMPLEMENTED"))
rf2 <- grun("gam_ref_robust", c("--data", shQuote(gU_csv), "--exposure", "dose", "--outcome", "case", "--model", "logistic", "--robust"))
check("--robust with --engine gam is refused (MS_NOT_IMPLEMENTED)", refused(rf2, "MS_NOT_IMPLEMENTED"))
rf3 <- grun("gam_ref_family", c("--data", shQuote(gU_csv), "--exposure", "dose", "--outcome", "case", "--model", "logistic",
                                "--family", "quasibinomial"))
check("--family with --engine gam is refused (MS_NOT_IMPLEMENTED)", refused(rf3, "MS_NOT_IMPLEMENTED"))
rf4 <- grun("gam_ref_lang", c("--data", shQuote(gU_csv), "--exposure", "dose", "--outcome", "case", "--model", "logistic",
                              "--lang", "cn"))
check("--lang cn with --engine gam is refused (English-only drafts)", refused(rf4, "MS_NOT_IMPLEMENTED"))
rf5 <- run("gam_ref_engine", c("--engine", "spline", "--data", shQuote(gU_csv), "--exposure", "dose", "--outcome", "case", "--model", "logistic"))
check("an unknown --engine value is MS_INVALID_PARAMETER", refused(rf5, "MS_INVALID_PARAMETER"))
rf6 <- grun("gam_ref_k", c("--data", shQuote(gU_csv), "--exposure", "dose", "--outcome", "case", "--model", "logistic", "--gam-k", "3"))
check("--gam-k below 4 is MS_INVALID_PARAMETER", refused(rf6, "MS_INVALID_PARAMETER"))
rf7 <- grun("gam_ref_offset", c("--data", shQuote(gU_csv), "--exposure", "dose", "--outcome", "case", "--model", "logistic", "--offset", "age"))
check("--offset on a non-Poisson gam model is MS_INVALID_PARAMETER", refused(rf7, "MS_INVALID_PARAMETER"))
rf8 <- run("gam_ref_rcsflag", c("--data", shQuote(gU_csv), "--exposure", "dose", "--outcome", "case", "--model", "logistic", "--gam-k", "10"))
check("--gam-k with the default engine is MS_INVALID_PARAMETER and writes nothing", refused(rf8, "MS_INVALID_PARAMETER"))
gbad <- gU; gbad$case <- gbad$case + 1L; gbad$tm <- stats::rexp(nrow(gbad))
gbad_csv <- file.path(tmp, "gam_bad.csv"); utils::write.csv(gbad, gbad_csv, row.names = FALSE)
rf9 <- grun("gam_ref_coding", c("--data", shQuote(gbad_csv), "--exposure", "dose", "--outcome", "case", "--model", "cox", "--time", "tm"))
check("a 1/2-coded Cox event column is refused with a 0/1 message (mgcv takes the event as weights)",
      !rf9$ok && grepl("MS_INVALID_PARAMETER", rf9$log, fixed = TRUE) && grepl("0/1", rf9$log, fixed = TRUE))
# Missing-package path: mock requireNamespace() inside the sourced environment.
mock_env <- new.env()
mock_env$requireNamespace <- function(package, ..., quietly = FALSE) {
  if (identical(package, "mgcv")) FALSE else base::requireNamespace(package, ..., quietly = quietly)
}
sys.source(normalizePath(file.path(here, "..", "scripts", "rcs_core.R")), envir = mock_env, keep.source = FALSE)
sys.source(normalizePath(file.path(here, "..", "scripts", "gam_core.R")), envir = mock_env, keep.source = FALSE)
mock_out <- file.path(tmp, "gam_nopkg_out")
miss_msg <- tryCatch({
  mock_env$gam_preflight(list(data = gU_csv, exposure = "dose", outcome = "case", model = "logistic", outdir = mock_out)); ""
}, error = function(e) conditionMessage(e))
check("missing mgcv gives a typed MS_MISSING_PACKAGE refusal and writes nothing",
      grepl("^MS_MISSING_PACKAGE", miss_msg) && !dir.exists(mock_out), substr(miss_msg, 1, 80))
hl <- suppressWarnings(system2(RSCRIPT, c(shQuote(runner), "--help"), stdout = TRUE, stderr = TRUE))
check("--help documents --engine, --gam-k and --offset",
      any(grepl("--engine rcs|gam", hl, fixed = TRUE)) && any(grepl("--gam-k", hl, fixed = TRUE)) && any(grepl("--offset", hl, fixed = TRUE)))

if (have_mgcv) {
# --- U-shaped logistic through both engines -----------------------------------------
cat("  U-shaped logistic fixture, gam engine vs rcs engine\n")
g1 <- grun("gam_U", c("--data", shQuote(gU_csv), "--exposure", "dose", "--outcome", "case", "--model", "logistic",
                      "--covars", "age,male", glab))
check("gam engine runs on the U-shaped logistic fixture", g1$ok, if (!g1$ok) utils::tail(strsplit(g1$log, "\n")[[1]], 3) else "")
r1u <- run("gam_U_rcs", c("--data", shQuote(gU_csv), "--exposure", "dose", "--outcome", "case", "--model", "logistic",
                          "--covars", "age,male", glab, "--no-sensitivity"))
check("the rcs engine runs on the same fixture", r1u$ok)
if (g1$ok) {
  f1 <- files_in(g1$dir)
  for (want in c("rcs_curve.png", "rcs_curve.pdf", "rcs_curve_data.csv", "rcs_point_contrasts.csv", "rcs_effect_table.csv",
                 "rcs_results.json", "rcs_draft.md", "rcs_qc.md", "rcs_qc.csv", "rcs_basis_sensitivity.csv",
                 "rcs_basis_sensitivity.png", "rcs_cross_engine.csv", "rcs_smooth_table.csv", "rcs_turning_point.csv",
                 "session_info.txt")) check(sprintf("gam run produced %s", want), want %in% f1)
  check("the gam run writes no knot-sensitivity artefact (replaced by basis-dimension sensitivity)",
        !("rcs_knot_sensitivity.csv" %in% f1))
  j1 <- jread(g1$dir)
  check("results.json records engine = gam, k = 10 and a REML/tp fit",
        identical(j1$engine, "gam") && j1$gam_k == 10 && identical(j1$smoothing, "REML") && identical(j1$basis, "tp"))
  check("EDF is reported and lies between 1 and k - 1", isnum(j1$edf) && j1$edf > 1 && j1$edf < 9, sprintf("EDF = %s", j1$edf))
  check("P-overall and P-non-linearity are both < 0.05 on the U-shaped fixture",
        isnum(j1$p_overall) && j1$p_overall < 0.05 && isnum(j1$p_nonlinear_reported) && j1$p_nonlinear_reported < 0.05)
  check("the non-linearity test is the nested chi-square test for a binomial family", identical(j1$p_nonlinear_test, "chi-square test"))
  check("shape classification (classify_shape) calls the gam curve U-shaped", identical(j1$shape, "U-shaped"), j1$shape)
  if (r1u$ok) {
    jr <- jread(r1u$dir)
    check("the gam engine and the rcs engine assign the same shape class", identical(j1$shape, jr$shape),
          sprintf("gam = %s, rcs = %s", j1$shape, jr$shape))
    check("both engines pick the same reference value", abs(j1$reference_value - jr$reference_value) < 1e-9)
  }
  cd1 <- utils::read.csv(file.path(g1$dir, "rcs_curve_data.csv"))
  i1 <- which.min(abs(cd1$x - j1$reference_value))
  check("gam curve: estimate is 1 and the band has ~zero width at the reference",
        abs(cd1$estimate[i1] - 1) < 0.02 && (cd1$upper[i1] - cd1$lower[i1]) < 0.05)
  check("gam curve: band never inverted and every estimate positive", all(cd1$lower <= cd1$upper) && all(cd1$estimate > 0))
  tp1 <- j1$turning_point
  check("turning point: interior, interval ordered and contains the estimate",
        !is.null(tp1) && tp1$ci[1] < tp1$ci[2] && tp1$location >= tp1$ci[1] && tp1$location <= tp1$ci[2] &&
          tp1$location > j1$plot_range[1] && tp1$location < j1$plot_range[2])
  check("turning point of a U-shaped fixture sits near the generating minimum (dose ~ 29)", abs(tp1$location - 29) < 4,
        sprintf("%.2f", tp1$location))
  bs <- utils::read.csv(file.path(g1$dir, "rcs_basis_sensitivity.csv"))
  check("basis sensitivity covers k = 5, 10 and 20", setequal(bs$k, c(5, 10, 20)))
  check("every basis-dimension row carries a finite k-index from mgcv's check", all(is.finite(bs$k_index)))
  check("basis-sensitivity verdict is recorded (robust or sensitive)", j1$basis_sensitivity$verdict %in% c("robust", "sensitive"))
  ce <- j1$cross_engine
  check("cross-engine check always runs: 5 evaluation points", isTRUE(ce$available) && ce$n_points == 5)
  check("the two smoothers agree at >= 4 of 5 points on a smooth U", ce$n_agree >= 4, sprintf("%s of 5", ce$n_agree))
  q1 <- utils::read.csv(file.path(g1$dir, "rcs_qc.csv"), stringsAsFactors = FALSE)
  check("QC report carries the gam rule set including RC-21",
        setequal(q1$id, c("RC-03", "RC-04", "RC-05", "RC-14", "RC-15", "RC-17", "RC-18", "RC-19", "RC-21")), paste(q1$id, collapse = ","))
  check("RC-21 does not fire when the smoothers agree", !q1$triggered[match("RC-21", q1$id)])
  et1 <- read_effect_table(g1$dir)
  check("canonical gam effect table passes the shared schema", validate_effect_table(et1)$ok,
        paste(validate_effect_table(et1)$errors, collapse = "; "))
  check("effect table has contrast, overall, non-linearity, EDF and turning-point rows",
        all(c("gam_point_contrast", "gam_overall", "gam_nonlinearity", "gam_edf", "gam_turning_point") %in% et1$analysis_id))
  check("logistic gam contrast rows are ORs", all(et1$effect_type[et1$analysis_id == "gam_point_contrast"] == "OR"))
  dt1 <- paste(readLines(file.path(g1$dir, "rcs_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("drafted Methods name the penalised thin-plate regression spline", grepl("penalised thin-plate regression spline", dt1, fixed = TRUE))
  check("drafted Methods state REML smoothing-parameter estimation", grepl("restricted maximum likelihood (REML)", dt1, fixed = TRUE))
  check("drafted Methods define the effective degrees of freedom", grepl("effective degrees of freedom (EDF)", dt1, fixed = TRUE))
  check("draft reports the EDF in Results and in the smooth-term table", grepl("EDF = ", dt1, fixed = TRUE) && grepl("## Smooth term", dt1, fixed = TRUE))
  check("draft never prints 'P = 0.000'", !grepl("P = 0\\.000", dt1))
  check("display labels used; the raw column name 'dose' never appears in the prose",
        !grepl("between dose and", dt1, fixed = TRUE) && grepl("between Dose and case status", dt1, fixed = TRUE))
  check("drafted Results report the cross-engine agreement", grepl("agreed with the penalised fit at", dt1, fixed = TRUE))
  check("the draft carries the basis-dimension and cross-engine tables",
        grepl("## Basis-dimension sensitivity", dt1, fixed = TRUE) && grepl("## Cross-engine check", dt1, fixed = TRUE))
}

# --- a straight line: the smooth collapses to EDF ~ 1 ---------------------------------
cat("  linear fixture: EDF near 1, no evidence of non-linearity\n")
g2 <- grun("gam_L", c("--data", shQuote(gL_csv), "--exposure", "dose", "--outcome", "case", "--model", "logistic",
                      "--covars", "age,male", glab, "--no-sensitivity"))
check("gam engine runs on the linear fixture", g2$ok, if (!g2$ok) utils::tail(strsplit(g2$log, "\n")[[1]], 3) else "")
if (g2$ok) {
  j2 <- jread(g2$dir)
  check("the smooth collapses to a straight line (EDF < 1.5)", isnum(j2$edf) && j2$edf < 1.5, sprintf("EDF = %.3f", j2$edf))
  check("P for non-linearity > 0.05 on the straight-line fixture", isnum(j2$p_nonlinear_reported) && j2$p_nonlinear_reported > 0.05,
        sprintf("P = %.3f", j2$p_nonlinear_reported))
  check("linear fixture: shape is classified linear and no turning point is reported",
        grepl("^linear", j2$shape) && is.null(j2$turning_point) && !file.exists(file.path(g2$dir, "rcs_turning_point.csv")))
  dt2 <- paste(readLines(file.path(g2$dir, "rcs_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("draft says 'no statistical evidence of departure from linearity' and never 'the association was linear'",
        grepl("no statistical evidence of departure from linearity", dt2, fixed = TRUE) &&
          !grepl("association was linear", dt2, fixed = TRUE))
  check("--no-sensitivity skips the basis-dimension artefacts", !file.exists(file.path(g2$dir, "rcs_basis_sensitivity.csv")))
}

# --- other model families -------------------------------------------------------------
cat("  Cox, Poisson with offset, linear\n")
set.seed(41)
nc <- 1500
cx <- stats::rnorm(nc, 25, 5); cage <- stats::rnorm(nc, 50, 10)
ctt <- stats::rexp(nc, exp(-3 + 0.006 * (cx - 25)^2 + 0.01 * (cage - 50))); ccc <- stats::rexp(nc, 0.04)
gC <- data.frame(dose = cx, age = cage, ev = as.integer(ctt <= ccc), tm = pmin(ctt, ccc))
gC_csv <- file.path(tmp, "gam_cox.csv"); utils::write.csv(gC, gC_csv, row.names = FALSE)
g3 <- grun("gam_cox", c("--data", shQuote(gC_csv), "--exposure", "dose", "--outcome", "ev", "--time", "tm", "--model", "cox",
                        "--covars", "age", "--exposure-label", "Dose", "--outcome-label", "event", "--covar-labels", "Age", "--no-sensitivity"))
check("gam engine runs a Cox model (mgcv::cox.ph)", g3$ok, if (!g3$ok) utils::tail(strsplit(g3$log, "\n")[[1]], 3) else "")
if (g3$ok) {
  j3 <- jread(g3$dir)
  et3 <- read_effect_table(g3$dir)
  check("Cox gam contrast rows are HRs and the event count equals the data",
        all(et3$effect_type[et3$analysis_id == "gam_point_contrast"] == "HR") && j3$n_events == sum(gC$ev))
  check("Cox gam reports the proportional-hazards check from the comparator fit", isnum(j3$diagnostics$ph_global_p))
  dt3 <- paste(readLines(file.path(g3$dir, "rcs_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("Cox Methods name mgcv::cox.ph, penalised partial likelihood and the event-as-weights convention",
        grepl("mgcv::cox.ph", dt3, fixed = TRUE) && grepl("penalised partial likelihood", dt3, fixed = TRUE) && grepl("weights", dt3, fixed = TRUE))
}
set.seed(42)
np <- 800
px <- stats::rnorm(np, 25, 5); ppt <- stats::runif(np, 1, 5)
gP <- data.frame(dose = px, age = stats::rnorm(np, 50, 10), pt = ppt, logpt = log(ppt))
gP$cnt <- stats::rpois(np, ppt * exp(-1 + 0.01 * (px - 25)^2 / 5 + 0.005 * (gP$age - 50)))
gP_csv <- file.path(tmp, "gam_pois.csv"); utils::write.csv(gP, gP_csv, row.names = FALSE)
g4 <- grun("gam_pois", c("--data", shQuote(gP_csv), "--exposure", "dose", "--outcome", "cnt", "--model", "poisson", "--offset", "logpt",
                         "--covars", "age", "--exposure-label", "Dose", "--outcome-label", "events", "--covar-labels", "Age", "--no-sensitivity"))
check("gam engine runs a Poisson model with an offset", g4$ok, if (!g4$ok) utils::tail(strsplit(g4$log, "\n")[[1]], 3) else "")
if (g4$ok) {
  et4 <- read_effect_table(g4$dir)
  dt4 <- paste(readLines(file.path(g4$dir, "rcs_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("Poisson gam contrast rows are rate ratios", all(et4$effect_type[et4$analysis_id == "gam_point_contrast"] == "RR"))
  check("Poisson Methods state the offset", grepl("logpt was entered as an offset", dt4, fixed = TRUE))
  check("Poisson dispersion is carried in the diagnostics", isnum(jread(g4$dir)$diagnostics$dispersion))
}
set.seed(43)
nl <- 700; lx <- stats::rnorm(nl)
gG <- data.frame(dose = lx, a = stats::rnorm(nl)); gG$y <- 0.4 * lx^2 + 0.2 * gG$a + stats::rnorm(nl)
gG_csv <- file.path(tmp, "gam_gauss.csv"); utils::write.csv(gG, gG_csv, row.names = FALSE)
g5 <- grun("gam_gauss", c("--data", shQuote(gG_csv), "--exposure", "dose", "--outcome", "y", "--model", "linear", "--covars", "a",
                          "--exposure-label", "Dose", "--outcome-label", "score", "--covar-labels", shQuote("Covariate A"), "--no-sensitivity"))
check("gam engine runs a linear (Gaussian) model", g5$ok, if (!g5$ok) utils::tail(strsplit(g5$log, "\n")[[1]], 3) else "")
if (g5$ok) {
  j5 <- jread(g5$dir); et5 <- read_effect_table(g5$dir)
  check("Gaussian gam uses the F form of the nested test", identical(j5$p_nonlinear_test, "F test"))
  check("Gaussian gam contrasts are mean differences (not exponentiated)", all(et5$effect_type[et5$analysis_id == "gam_point_contrast"] == "beta"))
  check("a quadratic truth is called U-shaped with an interior turning point near 0",
        identical(j5$shape, "U-shaped") && !is.null(j5$turning_point) && abs(j5$turning_point$location) < 0.7)
}

# --- RC-21: a real disagreement between the two smoothers ------------------------------
cat("  RC-21 on a sinusoidal truth that a 5-knot spline cannot follow\n")
set.seed(11)
ns <- 6000; sx <- stats::runif(ns, 10, 40); sage <- stats::rnorm(ns, 50, 10)
gS <- data.frame(dose = sx, age = sage,
                 case = stats::rbinom(ns, 1, stats::plogis(-1 + 0.9 * sin((sx - 10) / 30 * 4 * pi) + 0.02 * (sage - 50))))
gS_csv <- file.path(tmp, "gam_sine.csv"); utils::write.csv(gS, gS_csv, row.names = FALSE)
g6 <- grun("gam_sine", c("--data", shQuote(gS_csv), "--exposure", "dose", "--outcome", "case", "--model", "logistic", "--covars", "age",
                         "--exposure-label", "Dose", "--outcome-label", shQuote("case status"), "--covar-labels", "Age",
                         "--no-sensitivity", "--knots", "5"))
check("gam engine runs on the sinusoidal fixture", g6$ok, if (!g6$ok) utils::tail(strsplit(g6$log, "\n")[[1]], 3) else "")
if (g6$ok) {
  q6 <- utils::read.csv(file.path(g6$dir, "rcs_qc.csv"), stringsAsFactors = FALSE)
  j6 <- jread(g6$dir)
  check("RC-21 fires when the smoothers disagree (< 4 of 5 points)",
        isTRUE(q6$triggered[match("RC-21", q6$id)]) && j6$cross_engine$n_agree < 4, sprintf("%s of 5 agree", j6$cross_engine$n_agree))
  check("RC-21 is a warning: the prose is NOT withheld and the rule is not blocking",
        !isTRUE(j6$qc$blocked) && !isTRUE(q6$blocking[match("RC-21", q6$id)]))
  dt6 <- paste(readLines(file.path(g6$dir, "rcs_draft.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("the drafted Results say the conclusion about shape depends on the smoother", grepl("depends on the smoother", dt6, fixed = TRUE))
}

# --- in-process unit checks ------------------------------------------------------------
cat("  in-process: nonlinearity test, curve layout, RC-21, prose\n")
gfit <- gam_env$fit_gam(gU, "dose", "case", "logistic", covars = c("age", "male"), k = 10)
an_u <- suppressWarnings(stats::anova(gfit$fit_linear, gfit$fit, test = "Chisq"))
check("non-linearity P equals anova.gam's own P when the EDF difference is >= 1",
      !gfit$p_nonlinear$floored && abs(gfit$p_nonlinear$p - an_u[2, ncol(an_u)]) <= 1e-12 * an_u[2, ncol(an_u)] + 1e-300)
gl <- gam_env$fit_gam(gL, "dose", "case", "logistic", covars = c("age", "male"), k = 10)
an_l <- suppressWarnings(stats::anova(gl$fit_linear, gl$fit, test = "Chisq"))
p_raw <- an_l[2, ncol(an_l)]
check("REGRESSION: on the straight-line fixture the UNGUARDED anova.gam test rejects linearity (raw P < 0.05)",
      is.finite(p_raw) && p_raw < 0.05, sprintf("raw P = %.4f, EDF difference = %.3f", p_raw, an_l$Df[2]))
check("the df floor repairs it: guarded P > 0.05, flagged floored, and equals pchisq(deviance, 1)",
      gl$p_nonlinear$p > 0.05 && isTRUE(gl$p_nonlinear$floored) &&
        abs(gl$p_nonlinear$p - stats::pchisq(an_l$Deviance[2], 1, lower.tail = FALSE)) < 1e-12)
gcv <- gam_env$gam_curve(gfit, ref = stats::median(gfit$x))
ocv <- gam_env$rcs_curve(gam_env$fit_rcs(gU, "dose", "case", "logistic", covars = c("age", "male")), ref = stats::median(gfit$x))
check("gam_curve has every column and attribute of rcs_curve (no special case downstream)",
      all(names(ocv) %in% names(gcv)) && all(c("ref", "ratio", "trunc_range", "effect_label") %in% names(attributes(gcv))))
check("classify_shape on the gam curve and on the rcs curve agree for the U fixture",
      identical(gam_env$classify_shape(gcv, gfit$p_nonlinear$p)$shape, gam_env$classify_shape(ocv, 1e-6)$shape))
check("gam_turning_point returns NULL when the shape has no interior extremum",
      is.null(gam_env$gam_turning_point(gfit, gcv, list(shape = "linear", nadir = NA_real_, peak = NA_real_))))
ro <- gam_env$gam_fit_rcs_comparator(gU, gfit)
cr <- gam_env$gam_cross_engine(gfit, ro, stats::median(gfit$x))
check("gam_cross_engine evaluates 5 quantile probes and marks the reference probe",
      cr$n_points == 5 && sum(cr$table$at_reference) == 1 && cr$table$percentile[cr$table$at_reference] == "P50")
check("the cross-engine agreement rule is the wider of the two half-widths",
      all(cr$table$agree == (cr$table$abs_diff_link <= cr$table$wider_halfwidth_link + 1e-9)))
mkc <- function(n_agree) list(available = TRUE, n_agree = n_agree, n_points = 5L, min_agree = 4L, n_knots = 4L, reason = "", table = NULL)
check("RC-21 triggers at 3 of 5, not at 4 of 5, and is never blocking",
      gam_env$rc21_row(mkc(3L))$triggered && !gam_env$rc21_row(mkc(4L))$triggered && !gam_env$rc21_row(mkc(3L))$blocking &&
        !("RC-21" %in% gam_env$.RC_BLOCKING_IDS))
check("RC-21 is not triggered when the comparator could not be fitted",
      !gam_env$rc21_row(list(available = FALSE, reason = "x"))$triggered)
glb <- list(exposure = "Dose", outcome = "case", covars = "Age")
shp_u <- gam_env$classify_shape(gcv, gfit$p_nonlinear$p)
txt3 <- gam_env$gam_results(gfit, gcv, shp_u, cross = mkc(3L), labels = glb)
txt5 <- gam_env$gam_results(gfit, gcv, shp_u, cross = mkc(5L), labels = glb)
check("prose branches on the cross-engine result (disagree: 'depends on the smoother'; agree: it does not)",
      grepl("depends on the smoother", txt3, fixed = TRUE) && !grepl("depends on the smoother", txt5, fixed = TRUE))
} else {
  check("mgcv not installed on this platform: the refusal assertions above are the whole contract", TRUE, "fitting assertions skipped")
}

# ------------------------- 15b. WP-I2: persisted diagnostics, RC-22, RC-12 severity -
cat("\n15b. WP-I2: qc/model_diagnostics.*, RC-22, and the RC-12 severity/documentation agreement\n")
jdiag <- function(dir) {
  f <- file.path(dir, "qc", "model_diagnostics.json")
  if (!file.exists(f) || !requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  jsonlite::fromJSON(f, simplifyVector = FALSE)
}
if (r1$ok) {
  check("15b.1 a normal run writes qc/model_diagnostics.json and .csv",
        all(c("model_diagnostics.json", "model_diagnostics.csv") %in% list.files(file.path(r1$dir, "qc"))))
  ji <- jdiag(r1$dir)
  ri <- if (is.null(ji)) list() else ji$records
  check("15b.1 one record for the spline model and one for its linear-only comparator",
        length(ri) == 2 && identical(vapply(ri, function(r) r$analysis_id, ""), c("rcs_spline", "rcs_linear")))
  if (length(ri) == 2) {
    check("15b.2 Cox spline record: converged, full rank, finite coefficients and standard errors",
          grepl("cox", ri[[1]]$outcome_model_family, fixed = TRUE) && isTRUE(ri[[1]]$converged) &&
            isTRUE(ri[[1]]$full_rank) && isTRUE(ri[[1]]$finite_coefficients) && isTRUE(ri[[1]]$finite_standard_errors))
    check("15b.2 the linear comparator has fewer parameters than the spline model",
          ri[[2]]$parameters < ri[[1]]$parameters)
    check("15b.2 separation is null with a stated reason for a Cox model",
          is.null(ri[[1]]$complete_or_quasi_separation) && nzchar(ri[[1]]$separation_reason %||% ""))
  }
  qc1 <- utils::read.csv(file.path(r1$dir, "rcs_qc.csv"), stringsAsFactors = FALSE)
  check("15b.3 a clean fit adds no RC-22 row (the QC table keeps its 20 rows)",
        !"RC-22" %in% qc1$id && nrow(qc1) == 20)
}
r15l <- run("i2_logit", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5", "--model", "logistic",
                          "--covars", "age,male"))
check("15b.4 a logistic run completes", r15l$ok, if (!r15l$ok) utils::tail(strsplit(r15l$log, "\n")[[1]], 4) else "")
if (r15l$ok) {
  jl <- jdiag(r15l$dir)
  rl <- if (is.null(jl)) NULL else jl$records[[1]]
  check("15b.4 logistic record: the LP checks separation (FALSE on healthy data)",
        !is.null(rl) && identical(rl$complete_or_quasi_separation, FALSE) && grepl("binomial", rl$outcome_model_family, fixed = TRUE))
  check("15b.4 logistic record: covariate-pattern fields are null with the continuous-variable reason",
        !is.null(rl) && is.null(rl$any_covariate_pattern_cell_below10) && grepl("continuous", rl$covariate_pattern_reason, fixed = TRUE))
}
r15s <- run("i2_logit_svy", c("--data", shQuote(csv), "--exposure", "bmi", "--outcome", "dead5", "--model", "logistic",
                              "--covars", "age,male", "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu"))
check("15b.5 a survey-weighted logistic run completes", r15s$ok, if (!r15s$ok) utils::tail(strsplit(r15s$log, "\n")[[1]], 4) else "")
if (r15s$ok) {
  js <- jdiag(r15s$dir)
  rs <- if (is.null(js)) NULL else js$records[[1]]
  check("15b.5 survey record: convergence/rank/finiteness reported, separation null with a reason",
        !is.null(rs) && isTRUE(rs$survey_weighted) && isTRUE(rs$converged) && isTRUE(rs$full_rank) &&
          is.null(rs$complete_or_quasi_separation) && grepl("survey", rs$separation_reason, fixed = TRUE))
}
# quasi-complete separation by a binary covariate: LP detects it, RC-22 fires, nothing blocks
d15s <- d
set.seed(1515)
d15s$sepz <- as.integer(stats::runif(nrow(d15s)) < 0.03)
d15s$dead5[d15s$sepz == 1L] <- 1L
csv15s <- file.path(tmp, "smoke_sepz.csv")
utils::write.csv(d15s, csv15s, row.names = FALSE)
r15q <- run("i2_sep", c("--data", shQuote(csv15s), "--exposure", "bmi", "--outcome", "dead5", "--model", "logistic",
                        "--covars", "age,sepz"))
check("15b.6 a quasi-separated logistic run completes", r15q$ok, if (!r15q$ok) utils::tail(strsplit(r15q$log, "\n")[[1]], 4) else "")
if (r15q$ok) {
  jq <- jdiag(r15q$dir)
  rq <- if (is.null(jq)) NULL else jq$records[[1]]
  check("15b.6 the LP detects the separation in the spline record", !is.null(rq) && identical(rq$complete_or_quasi_separation, TRUE))
  qq <- utils::read.csv(file.path(r15q$dir, "rcs_qc.csv"), stringsAsFactors = FALSE)
  row22 <- qq[qq$id == "RC-22", ]
  check("15b.6 RC-22 fires, is high severity and does not block",
        nrow(row22) == 1 && isTRUE(row22$triggered) && row22$severity == "high" && !isTRUE(row22$blocking) &&
          file.exists(file.path(r15q$dir, "rcs_draft.md")))
}
# RC-22 unit behaviour (rc22_row() reads md_problems() from the shared helper run_rcs.R also sources)
source(normalizePath(file.path(here, "..", "..", "_shared", "scripts", "model_diagnostics.R"), mustWork = TRUE))
ok_rec <- list(analysis_id = "rcs_spline", converged = TRUE, rank = 5L, parameters = 5L, full_rank = TRUE,
               finite_coefficients = TRUE, finite_standard_errors = TRUE, complete_or_quasi_separation = FALSE)
check("15b.7 rc22_row() is NULL for clean records and for no records",
      is.null(rc22_row(list(ok_rec))) && is.null(rc22_row(list())) && is.null(rc22_row(NULL)))
for (bad in list(list(converged = FALSE), list(full_rank = FALSE), list(finite_coefficients = FALSE),
                 list(finite_standard_errors = FALSE), list(complete_or_quasi_separation = TRUE))) {
  r22 <- rc22_row(list(utils::modifyList(ok_rec, bad)))
  check(sprintf("15b.7 rc22_row() fires for %s and never blocks", names(bad)),
        !is.null(r22) && isTRUE(r22$triggered) && !isTRUE(r22$blocking) && r22$id == "RC-22")
}
check("15b.7 the non-blocking set is unchanged by RC-22 (blocking ids still 6)", length(.RC_BLOCKING_IDS) == 6L)
# RC-12: severity and documentation agree (non-blocking, advisory => medium)
rc12 <- clean_res[clean_res$id == "RC-12", ]
check("15b.8 RC-12 is a medium-severity, non-blocking rule", nrow(rc12) == 1 && rc12$severity == "medium" && !isTRUE(rc12$blocking))
qr_doc <- readLines(file.path(here, "..", "references", "qc-rules.md"), warn = FALSE, encoding = "UTF-8")
qr_row <- qr_doc[grepl("^\\| RC-12 \\|", qr_doc)]
check("15b.8 references/qc-rules.md lists RC-12 as medium and non-blocking",
      length(qr_row) == 1 && grepl("^\\| RC-12 \\| medium \\| no \\|", qr_row))
check("15b.9 references/qc-rules.md documents RC-22", any(grepl("^\\| RC-22 \\|", qr_doc)))

# ------------------------------------------- 16. device hygiene (CONVENTIONS) -
# _shared/docs/CONVENTIONS.md's "figure device hygiene" section (added
# 2026-08-14) requires every module's smoke test to assert no stray
# Rplots.pdf was left in the working directory by an un-invisible()'d ggplot
# object or a grid measurement taken with no device open.
cat("\n16. No stray Rplots.pdf left behind (device hygiene)\n")
check("no Rplots.pdf in the test working directory after the full run",
      !file.exists("Rplots.pdf"))
check("no Rplots.pdf in the tests/ source directory either",
      !file.exists(file.path(here, "Rplots.pdf")))

# ------------------------------------------------------------------ done -----
cat("\n")
cat(sprintf("PASS %d / FAIL %d\n", n_checks - length(fails), length(fails)))
if (length(fails)) {
  cat(sprintf("FAILED %d check(s):\n  - %s\n", length(fails), paste(fails, collapse = "\n  - ")))
  quit(status = 1)
}
cat("All checks passed.\n")
cat(sprintf("Artefacts under %s\n", tmp))

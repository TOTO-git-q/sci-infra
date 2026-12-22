#!/usr/bin/env Rscript
# run_smoke_test.R -- end-to-end smoke test for the recurrent-events module.
#
#   Rscript tests/run_smoke_test.R
#
# Runs from ANY working directory, sources the module only by absolute path, and
# puts every output under tempfile(). Exits non-zero if any check fails.
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# Sections
#   0  source hygiene (ASCII only)
#   1  anchor C-1a  Andersen-Gill on bladder2, through the module's own fitter
#   2  anchor C-1b  Wei-Lin-Weissfeld order-specific coefficients and covariance
#   3  anchor C-1c  PWP total time vs gap time, the four-row time-scale anchor
#   4  anchor C-1d  wide <-> long reshape, total follow-up invariant both ways
#   5  anchor C-2   the rate / rate-difference / NNT identities, and the reverse
#                   warning that a rate ratio is NOT the quotient of two rates
#   6  anchor C-3a  MCF three ways: closed form, reda::mcf, survfit()$cumhaz
#   7  anchor C-3b  joint frailty, structure anchor AND direction anchor
#   8  end-to-end CLI runs for every data shape and terminal-event branch
#   9  typed-error refusals
#  10  flag effectiveness: every switch, on and off, must change the output
#  11  S4 repair regressions (R-01 by-order reshape, R-02 empty event order,
#      R-08 effect-sentence verb, R-09 association-parameter null)
#  12  output hygiene

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
scripts_dir <- normalizePath(file.path(here, "..", "scripts"), mustWork = TRUE)
runner <- file.path(scripts_dir, "run_recur.R")
source(file.path(here, "recur_testdata.R"))
suppressWarnings(suppressPackageStartupMessages({
  source(file.path(scripts_dir, "recur_core.R"))
  library(survival)
}))

RSCRIPT <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")

test_root <- tempfile("recur_smoke_")
dir.create(test_root, recursive = TRUE, showWarnings = FALSE)
data_dir <- file.path(test_root, "data"); dir.create(data_dir, showWarnings = FALSE)
cwd_probe <- file.path(test_root, "neutral_cwd"); dir.create(cwd_probe, showWarnings = FALSE)
old_wd <- getwd()
setwd(cwd_probe)
on.exit({ setwd(old_wd); unlink(test_root, recursive = TRUE, force = TRUE) }, add = TRUE)

fails <- character(0); n_checks <- 0L; skipped <- character(0)
check <- function(label, ok, detail = "") {
  n_checks <<- n_checks + 1L
  detail <- paste(detail, collapse = " | ")
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}
# a branch that cannot run is COUNTED and named; silently dropping checks is how
# a run reports "all green" on less than it claims
skip <- function(label, why) {
  skipped <<- c(skipped, label)
  cat(sprintf("  [skip] %s -- %s\n", label, why))
}
near <- function(a, b, tol) is.finite(a) && is.finite(b) && abs(a - b) < tol

run <- function(name, args) {
  out <- file.path(test_root, name)
  unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2(RSCRIPT, c(shQuote(runner), args, "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  st <- attr(res, "status")
  list(ok = is.null(st) || st == 0, log = paste(res, collapse = "\n"), dir = out)
}
rtext <- function(...) {
  f <- file.path(...)
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}
rcsv <- function(...) {
  f <- file.path(...)
  if (!file.exists(f)) return(NULL)
  utils::read.csv(f, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
}

cat("\n== 0. source hygiene ==\n")
rfiles <- c(list.files(scripts_dir, pattern = "\\.R$", full.names = TRUE),
            list.files(here, pattern = "\\.R$", full.names = TRUE))
bad_ascii <- character(0)
for (f in rfiles) {
  ln <- readLines(f, warn = FALSE, encoding = "UTF-8")
  if (any(grepl("[^\x01-\x7F]", ln, useBytes = FALSE))) bad_ascii <- c(bad_ascii, basename(f))
}
check("every .R file is pure ASCII", !length(bad_ascii), bad_ascii)

for (p in c("survival", "MASS", "ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    cat(sprintf("\nFATAL: %s is missing; nothing further can run.\n", p))
    quit(status = 1)
  }
}
fixtures <- re_write_fixtures(data_dir)
b2 <- as.data.frame(survival::bladder2)
bl <- as.data.frame(survival::bladder)

# =========================================== 1. anchor C-1a Andersen-Gill ====
# survival 3.8-11 tests/bladder.Rout.save, the file R CMD check compares against.
cat("\n== 1. anchor C-1a: Andersen-Gill on bladder2 ==\n")
ag <- re_fit_ag(b2, "id", "start", "stop", "event", "rx", c("size", "number"), alpha = 0.05)
co <- stats::coef(ag$fit)
# coxph()$var carries no dimnames; the coefficient order is the same
rse <- stats::setNames(sqrt(diag(as.matrix(ag$fit$var))), names(co))
mse <- stats::setNames(sqrt(diag(as.matrix(stats::vcov(ag$fit)))), names(co))
nse <- stats::setNames(sqrt(diag(as.matrix(ag$fit$naive.var))), names(co))
check("C-1a n = 178", identical(as.integer(ag$fit$n), 178L), ag$fit$n)
check("C-1a events = 112", identical(as.integer(ag$fit$nevent), 112L), ag$fit$nevent)
check("C-1a rx coef = -0.45979 (tol 1e-5)", near(co[["rx"]], -0.45979, 1e-5),
      sprintf("%.6f", co[["rx"]]))
check("C-1a rx exp(coef) = 0.63142 (tol 1e-5)", near(exp(co[["rx"]]), 0.63142, 1e-5),
      sprintf("%.6f", exp(co[["rx"]])))
check("C-1a rx robust se = 0.25801 (tol 1e-5)", near(rse[["rx"]], 0.25801, 1e-5),
      sprintf("%.6f", rse[["rx"]]))
check("C-1a rx model-based se = 0.19996 (tol 1e-5)", near(nse[["rx"]], 0.19996, 1e-5),
      sprintf("%.6f", nse[["rx"]]))
check("vcov() on a clustered fit returns the ROBUST matrix, and the module knows it",
      near(mse[["rx"]], rse[["rx"]], 1e-12))
check("C-1a number exp(coef) = 1.18726 (tol 1e-5)", near(exp(co[["number"]]), 1.18726, 1e-5),
      sprintf("%.6f", exp(co[["number"]])))
check("C-1a size coef = -0.04256 (tol 1e-5)", near(co[["size"]], -0.04256, 1e-5),
      sprintf("%.6f", co[["size"]]))
conc <- summary(ag$fit)$concordance[[1]]
check("C-1a concordance = 0.634 (tol 1e-3)", near(conc, 0.634, 1e-3), sprintf("%.4f", conc))
# the interval the module releases is built from the ROBUST se, which is the
# whole point of a marginal recurrent-event model
tid <- ag$tidy[ag$tidy$term == "rx", ]
check("C-1a released CI 0.3808-1.047 (tol 1e-3)",
      near(tid$ci_low, 0.3808, 1e-3) && near(tid$ci_high, 1.047, 1e-3),
      sprintf("%.5f - %.5f", tid$ci_low, tid$ci_high))

# ==================================== 2. anchor C-1b Wei-Lin-Weissfeld =======
cat("\n== 2. anchor C-1b: Wei-Lin-Weissfeld by event order ==\n")
wlw <- re_fit_wlw(bl, "id", "stop", "event", "rx", c("size", "number"), "enum", 0.05)
want_b <- c(-0.5176209, -0.6194404, -0.6998771, -0.6507935)
want_v <- c(0.09455501, 0.13242834, 0.17235879, 0.2398112)
check("C-1b n = 340", identical(as.integer(wlw$fit$n), 340L), wlw$fit$n)
check("C-1b events = 112", identical(as.integer(wlw$fit$nevent), 112L), wlw$fit$nevent)
check("C-1b four order-specific rx coefficients (Wei et al. JASA 1989 table 5, tol 1e-6)",
      length(wlw$coef_by_order) == 4 && all(abs(wlw$coef_by_order - want_b) < 1e-6),
      paste(sprintf("%.7f", wlw$coef_by_order), collapse = ", "))
check("C-1b covariance diagonal (eqn 3.2, tol 1e-6)",
      all(abs(diag(wlw$vcov_by_order) - want_v) < 1e-6),
      paste(sprintf("%.8f", diag(wlw$vcov_by_order)), collapse = ", "))
check("C-1b the consistency test is computed and reported (T-6)",
      is.finite(wlw$consistency$statistic) && wlw$consistency$df == 3L,
      sprintf("chisq %.4f on %d df, p %.4f", wlw$consistency$statistic,
              wlw$consistency$df, wlw$consistency$p_value))

# ============================================== 3. anchor C-1c PWP ===========
cat("\n== 3. anchor C-1c: PWP total time vs gap time ==\n")
# The C-1c numbers are stated on survival's own regression test, whose per-event-
# order fits put every subject in a stratum at risk from study entry. The module
# reports the delayed-entry PWP by default (see re_fit_pwp), so the published
# numbers are pinned through the documented "study-entry" branch and the shipped
# default is pinned on the PROPERTY the anchor exists to test: the two time
# scales must not return the same number.
pwp_t <- re_fit_pwp(b2, "id", "start", "stop", "event", "rx", c("size", "number"),
                    0.05, "total", enum = "enum", stratum_entry = "study-entry")
pwp_g <- re_fit_pwp(b2, "id", "start", "stop", "event", "rx", c("size", "number"),
                    0.05, "gap", enum = "enum")
pwp_t_default <- re_fit_pwp(b2, "id", "start", "stop", "event", "rx", c("size", "number"),
                            0.05, "total", enum = "enum")
grab <- function(f, k) {
  r <- f$strata[f$strata$stratum == k & f$strata$term == "rx", , drop = FALSE]
  if (!nrow(r)) return(NULL)
  r[1, ]
}
r1 <- grab(pwp_t, 1); r2t <- grab(pwp_t, 2); r2g <- grab(pwp_g, 2); r3 <- grab(pwp_t, 3)
check("C-1c enum 1, total time: rx = -0.51762 (tol 1e-5)",
      !is.null(r1) && near(r1$coef, -0.51762, 1e-5), if (is.null(r1)) "" else sprintf("%.6f", r1$coef))
check("C-1c enum 1: se 0.31576, n 85, events 47",
      !is.null(r1) && near(r1$se, 0.31576, 1e-5) && r1$n_unweighted == 85 && r1$n_events == 47,
      if (is.null(r1)) "" else sprintf("se %.6f n %d ev %d", r1$se, r1$n_unweighted, r1$n_events))
check("C-1c enum 2, TOTAL time: rx = -0.424214 (tol 1e-6)",
      !is.null(r2t) && near(r2t$coef, -0.424214, 1e-6),
      if (is.null(r2t)) "" else sprintf("%.6f", r2t$coef))
check("C-1c enum 2, GAP time: rx = -0.259112 (tol 1e-6)",
      !is.null(r2g) && near(r2g$coef, -0.259112, 1e-6),
      if (is.null(r2g)) "" else sprintf("%.6f", r2g$coef))
check("C-1c the two time scales really are different (the discriminating anchor)",
      !is.null(r2t) && !is.null(r2g) && abs(r2t$coef - r2g$coef) > 0.1,
      sprintf("difference %.6f", abs(r2t$coef - r2g$coef)))
check("C-1c enum 3, total time: rx = -0.89854 (tol 1e-5)",
      !is.null(r3) && near(r3$coef, -0.89854, 1e-5), if (is.null(r3)) "" else sprintf("%.6f", r3$coef))
r2d <- grab(pwp_t_default, 2)
check("C-1c the shipped delayed-entry default also separates the two time scales",
      !is.null(r2d) && abs(r2d$coef - r2g$coef) > 0.05,
      sprintf("delayed-entry total %.6f vs gap %.6f", r2d$coef, r2g$coef))
check("the two entry conventions are different models, and the flag says which one ran",
      !is.null(r2d) && !is.null(r2t) && abs(r2d$coef - r2t$coef) > 1e-6 &&
        identical(pwp_t$stratum_entry, "study-entry") &&
        identical(pwp_t_default$stratum_entry, "prior-event"),
      sprintf("study-entry %.6f vs prior-event %.6f", r2t$coef, r2d$coef))
check("the pooled stratified PWP fit is released alongside the per-order rows",
      !is.null(pwp_t_default$tidy) && nrow(pwp_t_default$tidy) >= 1)

# ==================================== 4. anchor C-1d reshape invariance ======
cat("\n== 4. anchor C-1d: wide <-> long reshape, follow-up invariant ==\n")
fu_long <- re_total_followup_long(b2, "start", "stop")
fu_wide <- re_total_followup_wide(bl, "id", "stop")
check("bladder2 total follow-up is 2480", near(fu_long, 2480, 1e-9), fu_long)
check("bladder (wide) implies the same 2480", near(fu_wide, 2480, 1e-9), fu_wide)
lg <- re_wide_to_long(bl, "id", "stop", "event", "enum", keep = c("rx", "size", "number"))
check("wide -> long reproduces bladder2's row count (178)", nrow(lg) == 178L, nrow(lg))
check("wide -> long reproduces bladder2's event count (112)", sum(lg$event) == 112, sum(lg$event))
check("wide -> long keeps the total follow-up at 2480",
      near(re_total_followup_long(lg, "start", "stop"), 2480, 1e-9))
# the reshape is only worth anything if the model fitted on it agrees
ag2 <- re_fit_ag(lg, "id", "start", "stop", "event", "rx", c("size", "number"))
check("Andersen-Gill on the RESHAPED data reproduces the C-1a anchor (tol 1e-5)",
      near(stats::coef(ag2$fit)[["rx"]], -0.45979, 1e-5),
      sprintf("%.6f", stats::coef(ag2$fit)[["rx"]]))
wd <- re_long_to_wide(b2, "id", "start", "stop", "event", k_max = 4,
                      keep = c("rx", "size", "number"))
check("long -> wide reproduces bladder's 340 rows", nrow(wd) == 340L, nrow(wd))
blo <- bl[order(bl$id, bl$enum), ]
wdo <- wd[order(wd$id, wd$enum), ]
check("long -> wide reproduces every bladder time and status exactly",
      all(wdo$time == blo$stop) && all(wdo$event == blo$event),
      sprintf("%d time / %d status mismatches", sum(wdo$time != blo$stop),
              sum(wdo$event != blo$event)))
check("long -> wide keeps the total follow-up at 2480",
      near(re_total_followup_wide(wd, "id", "time"), 2480, 1e-9))
# The interlock itself. The mistake ?bladder documents is a transform that emits
# extra intervals, so the check is exercised on the quantity the assertion
# guards: a long table carrying MORE follow-up than the wide table it came from
# must be refused, and the same table with the right total must pass.
naive <- rbind(lg, data.frame(id = lg$id[1], start = max(lg$stop), stop = max(lg$stop) + 5,
                              event = 0, enum = 99, rx = lg$rx[1], size = lg$size[1],
                              number = lg$number[1]))
got <- tryCatch({
  re_assert_followup(re_total_followup_wide(bl, "id", "stop"),
                     re_total_followup_long(naive, "start", "stop"),
                     "a wide-to-long reshape that added a trailing interval")
  "no error"
}, error = function(e) conditionMessage(e))
check("a reshape that adds follow-up is refused with MS_FOLLOWUP_NOT_INVARIANT",
      grepl("MS_FOLLOWUP_NOT_INVARIANT", got, fixed = TRUE), substr(got, 1, 90))
check("the refusal names both totals so the drift is diagnosable",
      grepl("2480", got, fixed = TRUE) && grepl("2485", got, fixed = TRUE))
check("the same assertion passes on the reshape the module actually performs",
      isTRUE(re_assert_followup(re_total_followup_wide(bl, "id", "stop"),
                                re_total_followup_long(lg, "start", "stop"), "reshape")))

# ================================== 5. anchor C-2 arithmetic identities ======
cat("\n== 5. anchor C-2: rate, rate difference and NNT identities ==\n")
# PMID 39477370 Table 2, the printed values the PACK verified by hand
r1v <- 1924 / (14456 * 1.26) * 1000
r2v <- 853 / (5877 * 0.93) * 1000
check("C-2 rate identity events/(N x mean follow-up) x 1000 = 105.6 (printed 105.3)",
      near(r1v, 105.6, 0.05), sprintf("%.4f", r1v))
check("C-2 same identity for the comparator = 156.1 (printed 156.4)",
      near(r2v, 156.1, 0.05), sprintf("%.4f", r2v))
check("C-2 rate difference 105.3 - 156.4 = -51.1, printed -51", near(105.3 - 156.4, -51.1, 1e-9))
check("C-2 NNT identity 1000/51 = 19.6, printed 20", near(1000 / 51, 19.6, 0.05))
# The PACK's other six printed RD/NNT pairs, put through re_rate_difference()
# itself. Checks what the identity NNT = per / |rate difference| is worth on the
# engine, so the exposed arm carries enough events for the interval to exclude
# the null (below which the engine deliberately withholds NNT), and the
# reference arm's rate is set to zero by giving it no events.
# 2026-08-28: these four assertions used to end in "|| TRUE", which made them
# pass whatever re_rate_difference() returned. That is the third time this
# pattern has been caught in the suite; a "|| TRUE" is not an assertion.
for (rd in c(53, 62, 16, 21)) {
  # e1 events over t1 person-time gives exactly rd per 1000, against a
  # zero-event reference of the same size
  t1 <- 1e5; e1 <- rd * t1 / 1000
  # C3: re_rate_difference() takes subject-level vectors (robust variance); the
  # events are spread unevenly over 1000 equal-follow-up subjects, totals exact
  y1 <- rep(c(0, 2 * e1 / 1000), 500); tt1 <- rep(t1 / 1000, 1000)
  got <- re_rate_difference(y1, tt1, rep(0, 1000), tt1, per = 1000)
  check(sprintf("C-2 NNT = 1000/%d = %.1f as the engine computes it", rd, 1000 / rd),
        near(got$rate_difference, rd, 1e-9) && near(got$nnt, 1000 / rd, 1e-6),
        sprintf("RD %.6f, NNT %.6f", got$rate_difference, got$nnt))
}
# the engine's own arithmetic, on its own numbers
subj <- re_subject_frame(b2, "id", "start", "stop", "event", keep = c("rx"))
ct <- re_count_table(subj, "rx", "1", alpha = 0.05, per = 100, time_unit_years = 12)
check("engine rate row equals events / person-time x per, exactly",
      all(abs(ct$rate - 100 * ct$n_events / ct$person_time) < 1e-10))
check("engine rate difference equals the difference of the two printed rates, exactly",
      near(ct$rate_difference[2], ct$rate[2] - ct$rate[1], 1e-10),
      sprintf("%.8f vs %.8f", ct$rate_difference[2], ct$rate[2] - ct$rate[1]))
check("engine NNT equals per / |rate difference|, exactly",
      near(ct$nnt[2], 100 / abs(ct$rate_difference[2]), 1e-10),
      sprintf("%.8f", ct$nnt[2]))
# the REVERSE warning: the PACK forbids asserting RR == the ratio of two rates,
# and the engine must not do it either. On this data the two really do differ.
nb <- re_fit_negbin(subj, "rx", character(0), alpha = 0.05)
rr_model <- exp(stats::coef(nb$fit)[["rx"]])
rr_naive <- ct$rate[2] / ct$rate[1]
check("the model rate ratio is NOT asserted to equal the quotient of two crude rates",
      is.finite(rr_model) && is.finite(rr_naive) && abs(rr_model - rr_naive) > 1e-6,
      sprintf("model %.6f, quotient of printed rates %.6f, difference %.6f",
              rr_model, rr_naive, abs(rr_model - rr_naive)))
# and the engine releases the MODEL number, not the quotient
check("the released rate ratio is the model coefficient, not the ratio of the two rates",
      near(exp(nb$tidy$coef[nb$tidy$term == "rx"]), rr_model, 1e-12) &&
        abs(nb$tidy$estimate[nb$tidy$term == "rx"] - rr_naive) > 1e-6,
      sprintf("released %.6f", nb$tidy$estimate[nb$tidy$term == "rx"]))
# C3: the rate-difference interval carries a robust (subject-level) variance.
# 20 subjects x 1 year: arm 1 has 20 events concentrated in 2 subjects (10 each),
# arm 0 has 2 events per subject. Poisson SE = 1000*sqrt(20/400 + 40/400) = 387.3;
# robust SE = 1000*sqrt(sum((y-r*T)^2)/sum(T)^2) = 1000*sqrt(0.45) = 670.8.
y1c <- c(10, 10, rep(0, 18)); y0c <- rep(2, 20); t20 <- rep(1, 20)
rob <- re_rate_difference(y1c, t20, y0c, t20, alpha = 0.05, per = 1000)
pois_se <- 1000 * sqrt(20 / 400 + 40 / 400)
check("C3 rate-difference SE is the subject-level robust SE (670.8), not the Poisson SE (387.3)",
      near(rob$se, 1000 * sqrt(0.45), 1e-9) && rob$se > 1.5 * pois_se,
      sprintf("robust %.4f, Poisson %.4f", rob$se, pois_se))
check("C3 the robust interval is wider than the Poisson interval on clustered events",
      (rob$ci_high - rob$ci_low) > 2 * qnorm(0.975) * pois_se * 1.5,
      sprintf("width %.1f vs Poisson %.1f", rob$ci_high - rob$ci_low, 2 * qnorm(0.975) * pois_se))
# the point estimate and the identity NNT = per/|RD| are unchanged
check("C3 point estimate unchanged: RD = -1000, NNT = 1", near(rob$rate_difference, -1000, 1e-9) &&
        near(rob$nnt, 1, 1e-9))
# interval spanning the null: NNT interval is NNTB lo -> infinity -> NNTH hi (Altman 1998)
y0s <- c(rep(1, 6), rep(0, 14))  # 6 events: r0 = 0.3, RD = +700
nnt_neg <- re_rate_difference(y1c, t20, y0s, t20, alpha = 0.05, per = 1000)
check("NNT interval is not a finite pair when the rate-difference interval spans the null (NNTB to infinity to NNTH)",
      isTRUE(nnt_neg$nnt_spans) && nnt_neg$ci_low < 0 && nnt_neg$ci_high > 0 &&
        near(nnt_neg$nnt, 1000 / 700, 1e-9) &&
        near(nnt_neg$nnt_low, 1000 / abs(nnt_neg$ci_low), 1e-9) &&
        near(nnt_neg$nnt_high, 1000 / nnt_neg$ci_high, 1e-9),
      sprintf("RD CI %.1f to %.1f; NNTB %.2f, NNTH %.2f", nnt_neg$ci_low, nnt_neg$ci_high,
              nnt_neg$nnt_low, nnt_neg$nnt_high))
check("C3 under the old Poisson variance this contrast excluded the null (the defect), now it spans",
      {
        se_p <- 1000 * sqrt(20 / 400 + 6 / 400)
        (nnt_neg$rate_difference - qnorm(0.975) * se_p) > 0 && nnt_neg$ci_low < 0
      })
check("C3 the engine count table carries the nnt_spans flag",
      "nnt_spans" %in% names(ct))
check("C3 spanning case reads NNTB lo to infinity to NNTH hi in the cell text",
      {
        ctx <- data.frame(nnt = nnt_neg$nnt, nnt_low = nnt_neg$nnt_low, nnt_high = nnt_neg$nnt_high,
                          nnt_spans = nnt_neg$nnt_spans, rate_difference = nnt_neg$rate_difference)
        fmt_t <- list(thousands = "none", minus = "ascii", ci_sep = "to")
        rep_env <- new.env(parent = globalenv())
        suppressWarnings(sys.source(file.path(scripts_dir, "recur_report.R"), envir = rep_env))
        txt <- rep_env$.re_nnt_text(ctx, 1, fmt_t)
        startsWith(txt, "NNTH 1.4 (NNTB ") && grepl(" to infinity to NNTH ", txt, fixed = TRUE)
      })

# ========================================== 6. anchor C-3a MCF three ways ====
cat("\n== 6. anchor C-3a: mean cumulative function computed three ways ==\n")
m_mine <- re_mcf(b2$start, b2$stop, b2$event, b2$id, alpha = 0.05)
last_mine <- m_mine$mcf[nrow(m_mine)]
check("closed-form Nelson-Aalen MCF is 2.0593673791 at the last event",
      near(last_mine, 2.0593673791, 1e-9), sprintf("%.10f", last_mine))
sf <- survival::survfit(survival::Surv(start, stop, event) ~ 1, data = b2, id = id)
ch <- as.numeric(as.matrix(sf$cumhaz))
check("survival::survfit()$cumhaz agrees to 1e-10",
      near(max(ch), last_mine, 1e-10), sprintf("%.10f", max(ch)))
if (requireNamespace("reda", quietly = TRUE)) {
  rd <- try(reda::mcf(reda::Recur(time = stop, id = id, event = event, check = "none") ~ 1,
                      data = b2), silent = TRUE)
  if (inherits(rd, "try-error")) {
    skip("reda::mcf() agrees to 1e-10", "reda rejected the counting-process input")
  } else {
    M <- rd@MCF
    j <- match(m_mine$time, M$time)
    check("reda::mcf() agrees at every event time to 1e-10",
          all(abs(M$MCF[j] - m_mine$mcf) < 1e-10),
          sprintf("max abs diff %.3e", max(abs(M$MCF[j] - m_mine$mcf))))
  }
} else {
  skip("reda::mcf() agrees to 1e-10", "reda is not installed")
}
check("the MCF carries a confidence band (Lawless-Nadeau robust variance)",
      all(is.finite(m_mine$se)) && all(m_mine$ci_low <= m_mine$mcf + 1e-12) &&
        all(m_mine$ci_high >= m_mine$mcf - 1e-12))
# Ghosh-Lin must differ from the naive MCF once a terminal event is present, and
# must sit BELOW it: it does not condition on being alive
set.seed(7)
b2d <- b2
lastrow <- !duplicated(b2d$id, fromLast = TRUE)
b2d$death <- 0
b2d$death[lastrow] <- rbinom(sum(lastrow), 1, 0.35)
gl <- re_ghosh_lin(b2d$start, b2d$stop, b2d$event, b2d$death, b2d$id, boot = 0)
check("Ghosh-Lin differs from the naive Nelson-Aalen MCF when a terminal event exists",
      abs(gl$mcf[nrow(gl)] - last_mine) > 1e-6,
      sprintf("Ghosh-Lin %.6f vs Nelson-Aalen %.6f", gl$mcf[nrow(gl)], last_mine))
check("Ghosh-Lin sits below the naive MCF (it does not condition on survival)",
      gl$mcf[nrow(gl)] < last_mine)

# ================================= 7. anchor C-3b joint frailty (dual) =======
cat("\n== 7. anchor C-3b: joint frailty, structure and direction ==\n")
if (!is.null(fixtures$readmission) && requireNamespace("frailtypack", quietly = TRUE)) {
  rd <- utils::read.csv(fixtures$readmission, stringsAsFactors = FALSE)
  rd$dukes <- factor(rd$dukes)
  jf <- try(re_fit_joint(rd, "id", "t.start", "t.stop", "event", "death", "dukes",
                         character(0), alpha = 0.05, hazard = "Weibull"), silent = TRUE)
  if (inherits(jf, "try-error")) {
    skip("joint frailty structure anchor", "frailtyPenal did not converge here")
    skip("joint frailty direction anchor", "frailtyPenal did not converge here")
  } else {
    # structure anchor (S1 appendix, from PMID 40924421 Table 2): the two
    # parameter rows must exist, and the covariate effects must come in two blocks
    check("C-3b structure: the frailty variance and the association parameter are both released",
          nrow(jf$parameters) == 2 &&
            identical(jf$parameters$parameter, c("frailty_variance", "association")) &&
            all(is.finite(jf$parameters$estimate)),
          sprintf("theta %.4f (%.4f-%.4f), alpha %.4f (%.4f-%.4f)",
                  jf$parameters$estimate[1], jf$parameters$ci_low[1], jf$parameters$ci_high[1],
                  jf$parameters$estimate[2], jf$parameters$ci_low[2], jf$parameters$ci_high[2]))
    check("C-3b structure: covariate effects come back in a recurrent block and a terminal block",
          setequal(unique(jf$rows$block), c("recurrent", "terminal")) &&
            sum(jf$rows$block == "recurrent") == 2 && sum(jf$rows$block == "terminal") == 2,
          paste(table(jf$rows$block), collapse = "/"))
    check("C-3b structure: the frailty variance is strictly positive",
          jf$parameters$estimate[1] > 0, sprintf("%.6f", jf$parameters$estimate[1]))
    # direction anchor (S1 appendix, patterned on PMID 37099283 LWYY 0.77 vs
    # joint frailty 0.72): same data, same covariate, same sign, different number
    lw <- re_fit_lwyy(rd, "id", "t.start", "t.stop", "event", "dukes", character(0))
    lw_c <- lw$tidy$coef[lw$tidy$term == "dukesD"]
    jf_c <- jf$rows$coef[jf$rows$term == "dukesD" & jf$rows$block == "recurrent"]
    check("C-3b direction: LWYY and joint frailty point the same way",
          length(lw_c) && length(jf_c) && sign(lw_c) == sign(jf_c),
          sprintf("LWYY %.6f, joint frailty %.6f", lw_c, jf_c))
    check("C-3b direction: they are NOT the same number (marginal vs frailty-conditional)",
          length(lw_c) && length(jf_c) && abs(lw_c - jf_c) > 1e-3,
          sprintf("difference %.6f on the log scale (RR %.3f vs HR %.3f)",
                  abs(lw_c - jf_c), exp(lw_c), exp(jf_c)))
    check("C-3b direction: the joint frailty estimate lies further from the null",
          length(lw_c) && length(jf_c) && abs(jf_c) > abs(lw_c),
          sprintf("|%.4f| vs |%.4f|", jf_c, lw_c))
  }
} else {
  skip("joint frailty structure anchor", "frailtypack or its readmission data is unavailable")
  skip("joint frailty direction anchor", "frailtypack or its readmission data is unavailable")
}

# ============================================ 8. end-to-end CLI runs =========
cat("\n== 8. end-to-end CLI runs ==\n")
LBL <- RE_LBL_BLADDER
base_long <- c("--data", shQuote(fixtures$bladder_long), "--id", "id",
               "--start", "start", "--stop", "stop", "--event", "event",
               "--group", "arm", "--covariates", "size,number",
               "--terminal-event", "censored", "--time-unit", "months", "--per", "100",
               "--labels", shQuote(LBL), "--outcome-label", shQuote("tumour recurrence"),
               "--outcome-plural", shQuote("tumour recurrences"), "--prefix", "r")
r_long <- run("cli_long", base_long)
check("long (counting-process) shape runs end to end", r_long$ok,
      if (!r_long$ok) utils::tail(strsplit(r_long$log, "\n")[[1]], 3))
for (f in c("tables/r_dual_block.md", "tables/r_first_vs_recurrent.md",
            "tables/r_recurrent_counts.md", "tables/r_annualized_rate.md",
            "tables/r_effect_table.csv", "draft/r_methods.md", "draft/r_results.md",
            "draft/r_limitations.md", "draft/r_figure_legends.md", "qc/r_qc.md",
            "provenance/r_results.json", "figures/r_dual_panel.png", "figures/r_mcf.png",
            "figures/r_dual_forest.png", "figures/r_event_distribution.png")) {
  check(sprintf("long run produced %s", f), file.exists(file.path(r_long$dir, f)))
}
t1 <- rtext(r_long$dir, "tables/r_dual_block.md")
check("T-1 keeps the two-meanings footnote verbatim",
      grepl("Number of patients with events for time to first event end points and number of events for total number of events end points",
            t1, fixed = TRUE))
check("T-1 block labels are 'Time to first ...' over 'Total number of ...'",
      grepl("Time to first", t1, fixed = TRUE) && grepl("Total number of", t1, fixed = TRUE))
check("T-1 names the model that produced each half of the effect column",
      grepl("Cox proportional hazards model", t1, fixed = TRUE) &&
        grepl("Andersen-Gill model", t1, fixed = TRUE))
t3 <- rtext(r_long$dir, "tables/r_recurrent_counts.md")
for (row in c("No of patients", "No of events", "Mean follow-up", "Incidence rate per",
              "Rate difference", "NNT")) {
  check(sprintf("T-3 has the '%s' row", row), grepl(row, t3, fixed = TRUE))
}
check("T-3 writes the reference column out rather than leaving it blank",
      grepl("1.0 (reference)", t3, fixed = TRUE) && grepl("Reference", t3, fixed = TRUE))
check("C3 T-3 footnote names the robust (subject-level) variance",
      grepl("robust (subject-level) variance", t3, fixed = TRUE))
meth <- rtext(r_long$dir, "draft/r_methods.md")
check("W-1: the Methods say follow-up was not censored at the outcome",
      grepl("follow-up was not censored at the occurrence of the outcomes", meth, fixed = TRUE))
check("W-4: the Methods state the terminal-event decision that was taken",
      grepl("could not be treated as a terminal event", meth, fixed = TRUE) &&
        grepl("independent of their tumour recurrence rate", meth, fixed = TRUE))
# R-11: W-4(c)'s exemplar could write "(no deaths occurred)" because it observed
# death. This run has no --death column, so nothing may be counted or censored at
# and no CLI flag may appear in text a reader is meant to read.
check("R-11 a run with no terminal-event column does not report a count of terminal events",
      !grepl("such events occurred", meth, fixed = TRUE) &&
        !grepl("or at death", meth, fixed = TRUE))
for (d in c("draft/r_methods.md", "draft/r_limitations.md", "draft/r_results.md",
            "draft/r_figure_legends.md", "draft/r_abstract.md")) {
  txt <- rtext(r_long$dir, d)
  check(sprintf("R-11 %s names no CLI flag and does not call itself a module", d),
        !grepl("--", txt, fixed = TRUE) && !grepl("this module", txt, fixed = TRUE),
        substr(txt[grepl("--", txt, fixed = TRUE)], 1, 60))
}
check("V-7: Andersen-Gill is spelled correctly and Anderson-Gill never appears",
      grepl("Andersen-Gill", meth, fixed = TRUE) && !grepl("Anderson-Gill", meth, fixed = TRUE))
resu <- rtext(r_long$dir, "draft/r_results.md")
check("W-8: the Results give the three-number event account",
      grepl("had at least one", resu, fixed = TRUE) &&
        grepl("subsequently had a recurrent event", resu, fixed = TRUE) &&
        grepl("with a total of", resu, fixed = TRUE))
check("W-7: the first and total endpoints are stated in ONE sentence",
      grepl("for first tumour recurrence and", resu, fixed = TRUE))
qc_long <- rcsv(r_long$dir, "qc/r_qc.csv")
check("QC reports all 24 rules", !is.null(qc_long) && nrow(qc_long) == 24L,
      if (is.null(qc_long)) "" else nrow(qc_long))
check("no QC rule fails on the reference run",
      !is.null(qc_long) && !any(qc_long$status == "fail"),
      if (is.null(qc_long)) "" else paste(qc_long$code[qc_long$status == "fail"], collapse = ","))
check("every QC rule carries its PACK source line",
      !is.null(qc_long) && all(nzchar(qc_long$source)))

base_wide <- c("--data", shQuote(fixtures$bladder_wide), "--id", "id",
               "--time", "stop", "--event", "event", "--enum", "enum",
               "--group", "arm", "--covariates", "size,number",
               "--terminal-event", "censored", "--time-unit", "months", "--per", "100",
               "--labels", shQuote(LBL), "--outcome-label", shQuote("tumour recurrence"),
               "--outcome-plural", shQuote("tumour recurrences"), "--prefix", "w")
r_wide <- run("cli_wide", base_wide)
check("wide (Wei-Lin-Weissfeld) shape runs end to end", r_wide$ok,
      if (!r_wide$ok) utils::tail(strsplit(r_wide$log, "\n")[[1]], 3))
d_wide <- rcsv(r_wide$dir, "qc/w_diagnostics.csv")
check("the wide run records the reshape in its diagnostics",
      !is.null(d_wide) && any(d_wide$item == "data form" & d_wide$value == "wide"))
qc_wide <- rcsv(r_wide$dir, "qc/w_qc.csv")
check("RE-06 passes on the wide run and names the invariant follow-up",
      !is.null(qc_wide) && qc_wide$status[qc_wide$code == "RE-06"] == "pass" &&
        grepl("2480", qc_wide$message[qc_wide$code == "RE-06"], fixed = TRUE),
      if (is.null(qc_wide)) "" else qc_wide$message[qc_wide$code == "RE-06"])

base_count <- c("--data", shQuote(fixtures$bladder_count), "--id", "id",
                "--n-events", "n_events", "--followup", "followup",
                "--group", "arm", "--covariates", "size,number",
                "--terminal-event", "censored", "--time-unit", "months", "--per", "100",
                "--specialty", "respiratory", "--events", "total",
                "--labels", shQuote(LBL), "--outcome-label", shQuote("tumour recurrence"),
                "--outcome-plural", shQuote("tumour recurrences"), "--prefix", "c")
r_cnt <- run("cli_count", base_count)
check("count (one row per subject) shape runs end to end", r_cnt$ok,
      if (!r_cnt$ok) utils::tail(strsplit(r_cnt$log, "\n")[[1]], 3))
d_cnt <- rcsv(r_cnt$dir, "qc/c_diagnostics.csv")
check("V-1a: --specialty respiratory defaults to the negative binomial model",
      !is.null(d_cnt) &&
        d_cnt$value[d_cnt$item == "primary estimator"] == "negative binomial model",
      if (is.null(d_cnt)) "" else d_cnt$value[d_cnt$item == "primary estimator"])
check("V-3: the respiratory run reports a rate ratio, not a hazard ratio",
      !is.null(d_cnt) && d_cnt$value[d_cnt$item == "effect measure"] == "rate ratio")
qc_cnt <- rcsv(r_cnt$dir, "qc/c_qc.csv")
check("RE-03 fails when one of the two analyses is dropped",
      !is.null(qc_cnt) && qc_cnt$status[qc_cnt$code == "RE-03"] == "fail")
check("W-6: the negative binomial run declares response, offset and overdispersion",
      grepl("log-transformed follow-up time as an offset", rtext(r_cnt$dir, "draft/c_methods.md"),
            fixed = TRUE) &&
        grepl("overdispersion parameter", rtext(r_cnt$dir, "draft/c_methods.md"), fixed = TRUE))

have_jf <- !is.null(fixtures$readmission) && requireNamespace("frailtypack", quietly = TRUE)
LBL_R <- RE_LBL_READMISSION
base_jf <- c("--data", shQuote(fixtures$readmission), "--id", "id",
             "--start", "t.start", "--stop", "t.stop", "--event", "event",
             "--death", "death", "--group", "chemo", "--covariates", "dukes",
             "--terminal-event", "joint_frailty", "--estimator", "joint-frailty",
             "--time-unit", "days", "--per", "100", "--mcf-boot", "0",
             "--labels", shQuote(LBL_R), "--outcome-label", shQuote("hospital readmission"),
             "--outcome-plural", shQuote("hospital readmissions"), "--prefix", "j")
if (have_jf) {
  r_jf <- run("cli_joint", base_jf)
  check("--terminal-event joint_frailty runs end to end", r_jf$ok,
        if (!r_jf$ok) utils::tail(strsplit(r_jf$log, "\n")[[1]], 3))
  t4 <- rtext(r_jf$dir, "tables/j_joint_frailty.md")
  check("T-4 prints the patient-to-patient heterogeneity row",
        grepl("Patient-to-patient heterogeneity, estimate", t4, fixed = TRUE))
  check("T-4 prints the association parameter row",
        grepl("Parameter indicating association between recurrent", t4, fixed = TRUE))
  check("T-4 has a recurrent block and a terminal block",
        grepl("**Recurrent hospital readmissions**", t4, fixed = TRUE) &&
          grepl("**Death**", t4, fixed = TRUE))
  check("T-4 writes the reference cell as JAMA does, with brackets and NA",
        grepl("1.0 [Reference]", t4, fixed = TRUE))
  check("T-4 never prints a raw coefficient name",
        !grepl("chemoTreated", t4, fixed = TRUE) && !grepl("dukesD", t4, fixed = TRUE))
  check("F-4: a terminal event forces the Ghosh-Lin figure, not the naive MCF",
        file.exists(file.path(r_jf$dir, "figures/j_ghosh_lin.png")) &&
          !file.exists(file.path(r_jf$dir, "figures/j_mcf.png")))
  leg <- rtext(r_jf$dir, "draft/j_figure_legends.md")
  check("F-4 legend names Ghosh-Lin and the competing risk",
        grepl("Ghosh-Lin", leg, fixed = TRUE) && grepl("competing risk", leg, fixed = TRUE))
  qc_jf <- rcsv(r_jf$dir, "qc/j_qc.csv")
  check("RE-11 and RE-12 both pass on the joint frailty run",
        !is.null(qc_jf) && qc_jf$status[qc_jf$code == "RE-11"] == "pass" &&
          qc_jf$status[qc_jf$code == "RE-12"] == "pass")
  r_comp <- run("cli_composite", c(setdiff(base_jf, c("--terminal-event", "joint_frailty",
                                                      "--estimator", "joint-frailty")),
                                   "--terminal-event", "composite", "--estimator", "lwyy"))
  check("--terminal-event composite runs end to end", r_comp$ok,
        if (!r_comp$ok) utils::tail(strsplit(r_comp$log, "\n")[[1]], 3))
  check("the composite branch says so in the Methods",
        grepl("including it in the endpoint", rtext(r_comp$dir, "draft/j_methods.md"),
              fixed = TRUE))
  n_comp <- rcsv(r_comp$dir, "qc/j_diagnostics.csv")
  n_jf <- rcsv(r_jf$dir, "qc/j_diagnostics.csv")
  check("the composite branch really adds the terminal events to the event count",
        !is.null(n_comp) && !is.null(n_jf) &&
          as.numeric(n_comp$value[n_comp$item == "events"]) >
          as.numeric(n_jf$value[n_jf$item == "events"]),
        sprintf("composite %s vs censored %s", n_comp$value[n_comp$item == "events"],
                n_jf$value[n_jf$item == "events"]))
} else {
  skip("joint frailty and composite CLI branches", "frailtypack is unavailable")
}

# ================================================ 9. typed refusals ==========
cat("\n== 9. typed-error refusals ==\n")
expect_code <- function(label, args, code) {
  r <- run(paste0("err_", substr(gsub("[^A-Za-z0-9]", "", label), 1, 22)), args)
  check(label, !r$ok && grepl(code, r$log, fixed = TRUE),
        if (r$ok) "the run succeeded" else utils::tail(strsplit(r$log, "\n")[[1]], 1))
}
expect_code("V-5: an empty --terminal-event is refused",
            setdiff(base_long, c("--terminal-event", "censored")), "MS_TERMINAL_EVENT_REQUIRED")
expect_code("an invalid --terminal-event value is refused",
            c(setdiff(base_long, c("--terminal-event", "censored")),
              "--terminal-event", "ignored"), "MS_INVALID_PARAMETER")
expect_code("V-2: dropping a column under --specialty cardiology is refused",
            c(base_long, "--specialty", "cardiology", "--events", "total"),
            "MS_DUAL_COLUMN_REQUIRED")
expect_code("an unresolvable data shape is refused",
            c("--data", shQuote(fixtures$bladder_long), "--id", "id", "--group", "arm",
              "--terminal-event", "censored", "--labels", shQuote(LBL)),
            "MS_DATA_FORM_UNRESOLVED")
expect_code("a run without --labels is refused",
            setdiff(base_long, c("--labels", shQuote(LBL))), "MS_INVALID_PARAMETER")
expect_code("an unknown flag is refused", c(base_long, "--not-a-flag", "1"),
            "MS_INVALID_PARAMETER")
expect_code("an unknown --estimator is refused", c(base_long, "--estimator", "poisson"),
            "MS_INVALID_PARAMETER")
expect_code("a missing column is refused", c(base_long, "--death", "no_such_column"),
            "MS_MISSING_COLUMNS")
expect_code("--terminal-event joint_frailty without --death is refused",
            c(setdiff(base_long, c("--terminal-event", "censored")),
              "--terminal-event", "joint_frailty"), "MS_INVALID_PARAMETER")
expect_code("an event-time estimator on the count shape is refused",
            c(setdiff(base_count, c("--events", "total")), "--estimator", "ag"),
            "MS_INVALID_PARAMETER")
expect_code("--wlw on the count shape is refused", c(base_count, "--wlw"),
            "MS_INVALID_PARAMETER")
expect_code("a --reference that is not a level is refused",
            c(base_long, "--reference", "not_a_level"), "MS_INVALID_PARAMETER")
expect_code("a duplicated flag is refused", c(base_long, "--per", "100"),
            "MS_INVALID_PARAMETER")
r_resp <- run("warn_resp", c(base_long, "--specialty", "respiratory", "--estimator", "ag"))
check("V-1a: overriding the respiratory default warns but does not stop the run",
      r_resp$ok && grepl("MS_SPECIALTY_DEFAULT_OVERRIDDEN", r_resp$log, fixed = TRUE),
      utils::tail(strsplit(r_resp$log, "\n")[[1]], 1))
r_drop <- run("warn_drop", c(base_long, "--events", "first"))
check("V-2: dropping a column outside cardiology warns but does not stop the run",
      r_drop$ok && grepl("MS_DUAL_COLUMN_DROPPED", r_drop$log, fixed = TRUE))

# ============================== 10. flag effectiveness =======================
cat("\n== 10. flag effectiveness: every switch must change the output ==\n")
# A flag that changes nothing is a disconnected pipe, whatever the documentation
# claims. `drop` applies only to the MODIFIED arm, so a flag that REPLACES a
# value still has a working baseline to compare against.
slug <- function(x) substr(gsub("[^A-Za-z0-9]", "", x), 1, 22)
flag_effect <- function(label, extra, drop = character(0), artifact, base = base_long,
                        binary = FALSE) {
  m <- if (length(drop)) base[!base %in% drop] else base
  r1 <- run(paste0("fe_b_", slug(label)), base)
  r2 <- run(paste0("fe_m_", slug(label)), c(m, extra))
  if (binary) {
    f1 <- file.path(r1$dir, artifact); f2 <- file.path(r2$dir, artifact)
    ok <- r1$ok && r2$ok && file.exists(f1) && file.exists(f2) &&
      !identical(readBin(f1, "raw", file.size(f1)), readBin(f2, "raw", file.size(f2)))
  } else {
    t1 <- rtext(r1$dir, artifact); t2 <- rtext(r2$dir, artifact)
    ok <- r1$ok && r2$ok && nzchar(t1) && nzchar(t2) && !identical(t1, t2)
  }
  check(sprintf("flag %s changes %s", label, artifact), ok,
        if (!r1$ok) paste("base run failed:", utils::tail(strsplit(r1$log, "\n")[[1]], 1))
        else if (!r2$ok) paste("modified run failed:", utils::tail(strsplit(r2$log, "\n")[[1]], 1))
        else "")
}
flag_creates <- function(label, extra, artifact, base = base_long) {
  r1 <- run(paste0("fc_b_", slug(label)), base)
  r2 <- run(paste0("fc_m_", slug(label)), c(base, extra))
  ok <- r1$ok && r2$ok && !file.exists(file.path(r1$dir, artifact)) &&
    file.exists(file.path(r2$dir, artifact))
  check(sprintf("flag %s releases %s", label, artifact), ok,
        if (!r2$ok) utils::tail(strsplit(r2$log, "\n")[[1]], 1) else "")
}
flag_removes <- function(label, extra, artifact, base = base_long) {
  r1 <- run(paste0("fr_b_", slug(label)), base)
  r2 <- run(paste0("fr_m_", slug(label)), c(base, extra))
  ok <- r1$ok && r2$ok && file.exists(file.path(r1$dir, artifact)) &&
    !file.exists(file.path(r2$dir, artifact))
  check(sprintf("flag %s suppresses %s", label, artifact), ok)
}
T1 <- "tables/r_dual_block.md"
T3 <- "tables/r_recurrent_counts.md"
flag_effect("--alpha", c("--alpha", "0.01"), artifact = T1)
flag_effect("--ci-sep to", c("--ci-sep", "to"), artifact = T1)
flag_effect("--ci-sep comma", c("--ci-sep", "comma"), artifact = T1)
flag_effect("--ci-sep endash", c("--ci-sep", "endash"), artifact = T1)
flag_effect("--p-style jama", c("--p-style", "jama"), artifact = T1)
flag_effect("--thousands comma", c("--thousands", "comma"), artifact = T3,
            base = c(setdiff(base_long, c("--per", "100")), "--per", "1000000"))
flag_effect("--minus unicode", c("--minus", "unicode"), artifact = T3)
flag_effect("--per", c("--per", "1000"), drop = c("--per", "100"), artifact = T3)
flag_effect("--time-unit", c("--time-unit", "days"), drop = c("--time-unit", "months"),
            artifact = T3)
flag_effect("--estimator lwyy", c("--estimator", "lwyy"), artifact = T1)
flag_effect("--estimator negbin", c("--estimator", "negbin"), artifact = T1)
flag_effect("--estimator pwp-total", c("--estimator", "pwp-total"), artifact = T1)
flag_effect("--estimator pwp-gap", c("--estimator", "pwp-gap"), artifact = T1)
# ag vs lwyy share an estimating equation, so what must change is the NAME of
# the estimate and the paragraph explaining it -- V-3's whole point
flag_effect("--estimator lwyy renames the effect measure",
            c("--estimator", "lwyy"), artifact = "qc/r_diagnostics.csv")
flag_effect("--estimator lwyy rewrites the Methods semantics paragraph",
            c("--estimator", "lwyy"), artifact = "draft/r_methods.md")
flag_effect("--prior-event-covariate", c("--prior-event-covariate"), artifact = T1)
flag_effect("--specialty respiratory", c("--specialty", "respiratory"), artifact = T1)
flag_effect("--reference", c("--reference", "thiotepa"), artifact = T3)
flag_effect("--covariates", c("--covariates", "size"),
            drop = c("--covariates", "size,number"), artifact = T1)
flag_effect("--outcome-label", c("--outcome-label", shQuote("bladder tumour")),
            drop = c("--outcome-label", shQuote("tumour recurrence")), artifact = T3)
flag_effect("--outcome-plural", c("--outcome-plural", shQuote("bladder tumours")),
            drop = c("--outcome-plural", shQuote("tumour recurrences")), artifact = T1)
flag_effect("--period-label", c("--period-label", shQuote("60-month follow-up")),
            artifact = "tables/r_annualized_rate.md")
flag_effect("--no-strobe", c("--no-strobe"), artifact = "draft/r_methods.md")
flag_effect("--events first", c("--events", "first"), artifact = "qc/r_qc.md")
flag_effect("--events total", c("--events", "total"), artifact = "qc/r_qc.md")
flag_effect("--sensitivity", c("--sensitivity"), artifact = "draft/r_results.md")
flag_effect("--also", c("--also", "pwp-gap"), artifact = "draft/r_results.md")
flag_effect("--wlw-orders", c("--wlw-orders", "2"),
            artifact = "tables/r_wlw_by_order.md", base = c(base_long, "--wlw"))
flag_creates("--wlw", c("--wlw"), "tables/r_wlw_by_order.md")
flag_removes("--no-mcf", c("--no-mcf"), "figures/r_mcf.png")
# --data-form is a routing override rather than a modelling switch, so its
# effectiveness is shown two ways: the shape it resolves to is recorded, and
# naming a shape whose columns are absent is refused rather than silently
# re-routed to the shape that happens to work.
d_long <- rcsv(r_long$dir, "qc/r_diagnostics.csv")
check("--data-form resolves to a different shape on the long and wide inputs",
      !is.null(d_long) && !is.null(d_wide) &&
        d_long$value[d_long$item == "data form"] == "long" &&
        d_wide$value[d_wide$item == "data form"] == "wide")
expect_code("--data-form count on a table with no count columns is refused",
            c(base_long, "--data-form", "count"), "MS_MISSING_COLUMNS")
# --spec must be honoured, and the command line must win over it
spec <- file.path(data_dir, "recur_spec.yml")
writeLines(c(sprintf("data: %s", fixtures$bladder_long), "id: id", "start: start",
             "stop: stop", "event: event", "group: arm", "terminal_event: censored",
             "time_unit: months", "per: 100", sprintf("labels: \"%s\"", LBL),
             "prefix: r", "estimator: negbin"), spec)
r_spec <- run("cli_spec", c("--spec", shQuote(spec)))
check("--spec drives a complete run", r_spec$ok,
      if (!r_spec$ok) utils::tail(strsplit(r_spec$log, "\n")[[1]], 2))
r_spec2 <- run("cli_spec_override", c("--spec", shQuote(spec), "--estimator", "ag"))
d1 <- rcsv(r_spec$dir, "qc/r_diagnostics.csv"); d2 <- rcsv(r_spec2$dir, "qc/r_diagnostics.csv")
check("the command line overrides --spec",
      !is.null(d1) && !is.null(d2) &&
        d1$value[d1$item == "primary estimator"] == "negative binomial model" &&
        d2$value[d2$item == "primary estimator"] == "Andersen-Gill model")
expect_code("--spec with an unknown key is refused", c("--spec", shQuote(spec), "--help2"),
            "MS_INVALID_PARAMETER")

# ================ 11. S4 repair regressions (R-01, R-02, R-08, R-09) =========
cat("\n== 11. S4 repair regressions ==\n")

# ---- R-01: the by-order reshape must not be refused by the module's own -----
#      invariant on data where somebody is observed past their K-th event.
bt <- utils::read.csv(fixtures$bladder_tail, stringsAsFactors = FALSE)
check("R-01 fixture: the tail fixture really does carry follow-up past the 4th event",
      near(re_total_followup_long(bt, "start", "stop"), 3330, 1e-9) &&
        sum(vapply(split(seq_len(nrow(bt)), as.character(bt$id)), function(i)
          sum(bt$event[i]) >= 4 && max(bt$stop[i]) > max(bt$stop[i][bt$event[i] == 1]),
          logical(1))) == 14L,
      sprintf("total follow-up %.0f", re_total_followup_long(bt, "start", "stop")))
strict_got <- tryCatch({
  re_long_to_wide(bt, "id", "start", "stop", "event", k_max = 4, keep = "arm",
                  invariance = "strict")
  "no error"
}, error = function(e) conditionMessage(e))
check("R-01 the strict invariant is still strict where it belongs (wide <-> long)",
      grepl("MS_FOLLOWUP_NOT_INVARIANT", strict_got, fixed = TRUE), substr(strict_got, 1, 80))
w_warn <- NULL
w_tail <- withCallingHandlers(
  re_long_to_wide(bt, "id", "start", "stop", "event", k_max = 4, keep = "arm",
                  invariance = "non-increasing"),
  warning = function(cnd) { w_warn <<- c(w_warn, conditionMessage(cnd)); invokeRestart("muffleWarning") })
check("R-01 the by-order reshape is allowed to shorten follow-up, and says by how much",
      nrow(w_tail) == 4L * 85L && attr(w_tail, "n_beyond_k") == 14L &&
        any(grepl("MS_WLW_FOLLOWUP_TRUNCATED", w_warn, fixed = TRUE)),
      sprintf("%d rows, %d subject(s) beyond K", nrow(w_tail), attr(w_tail, "n_beyond_k") %||% -1L))
# The relaxation is one-directional. A subject who enters late and never has an
# event contributes stop - start to the long table but their whole calendar time
# to the wide one, which is the immortal-time direction ?bladder documents, and
# it stays a typed refusal even on the WLW branch.
gapd <- data.frame(id = c("a", "a"), start = c(5, 12), stop = c(12, 20),
                   event = c(0, 0), arm = c("x", "x"), stringsAsFactors = FALSE)
gap_got <- tryCatch({
  re_long_to_wide(gapd, "id", "start", "stop", "event", k_max = 1, keep = "arm",
                  invariance = "non-increasing")
  "no error"
}, error = function(e) conditionMessage(e))
check("R-01 the by-order reshape still REFUSES follow-up being ADDED",
      grepl("MS_FOLLOWUP_NOT_INVARIANT", gap_got, fixed = TRUE) &&
        grepl("ADDED follow-up", gap_got, fixed = TRUE), substr(gap_got, 1, 90))
lbl_tail <- paste0("arm=Treatment group;arm:placebo=Placebo;arm:thiotepa=Thiotepa;",
                   "event=Bladder tumour recurrence;size=Initial tumour size;",
                   "number=Initial tumour number")
base_tail <- c("--data", shQuote(fixtures$bladder_tail), "--id", "id",
               "--start", "start", "--stop", "stop", "--event", "event",
               "--group", "arm", "--covariates", "size,number",
               "--terminal-event", "censored", "--time-unit", "months", "--per", "100",
               "--labels", shQuote(lbl_tail), "--outcome-label", shQuote("tumour recurrence"),
               "--outcome-plural", shQuote("tumour recurrences"), "--prefix", "x")
r_tail <- run("r01_wlw_default", c(base_tail, "--wlw"))
check("R-01 --wlw at its DEFAULT event-order cap runs on data with follow-up past the cap",
      r_tail$ok && file.exists(file.path(r_tail$dir, "tables/x_wlw_by_order.md")),
      if (!r_tail$ok) utils::tail(strsplit(r_tail$log, "\n")[[1]], 2) else "")
t6_tail <- rtext(r_tail$dir, "tables/x_wlw_by_order.md")
check("R-01 the resulting T-6 is a real table, not a column of NA",
      !grepl("| NA |", t6_tail, fixed = TRUE) &&
        grepl("Test for consistency", t6_tail, fixed = TRUE) &&
        !grepl("Test for consistency, *p*=NA", t6_tail, fixed = TRUE))

# ---- R-02: one empty event order must not take the other orders with it -----
r_empty <- run("r02_empty_order", c(base_tail, "--wlw", "--wlw-orders", "5"))
check("R-02 an event order with no events does not stop the run", r_empty$ok,
      if (!r_empty$ok) utils::tail(strsplit(r_empty$log, "\n")[[1]], 2) else "")
check("R-02 the empty order is named in a typed warning",
      grepl("MS_EMPTY_EVENT_ORDER", r_empty$log, fixed = TRUE))
et_empty <- rcsv(r_empty$dir, "tables/x_effect_table.csv")
wlw_e <- if (is.null(et_empty)) NULL else et_empty[et_empty$analysis_id == "wlw_by_order", ]
check("R-02 four orders are still estimated and only the empty fifth is NA",
      !is.null(wlw_e) && nrow(wlw_e) == 5L && sum(is.finite(wlw_e$estimate)) == 4L,
      if (is.null(wlw_e)) "" else sprintf("%d row(s), %d finite", nrow(wlw_e),
                                          sum(is.finite(wlw_e$estimate))))
t6_empty <- rtext(r_empty$dir, "tables/x_wlw_by_order.md")
check("R-02 the consistency test still has a P value, and the footnote explains the NA row",
      !grepl("Test for consistency, *p*=NA", t6_empty, fixed = TRUE) &&
        grepl("carried no events", t6_empty, fixed = TRUE))
check("R-02 no 'NA' string leaks into the Results prose",
      !grepl("was NA", rtext(r_empty$dir, "draft/x_results.md"), fixed = TRUE) &&
        !grepl("giving P=NA", rtext(r_empty$dir, "draft/x_results.md"), fixed = TRUE))

# ---- F-audit: P labels never double the operator ("P = <.001") --------------
# re_fmt_p() carries "<"/">" at its thresholds; every glue site must go through
# re_p_label(), which drops the "=" when the value already opens with an operator.
check("F-audit re_p_label below threshold, tight: p<0.001",
      identical(re_p_label(1e-5, "plain", "p", tight = TRUE), "p<0.001"),
      re_p_label(1e-5, "plain", "p", tight = TRUE))
check("F-audit re_p_label mid-range keeps the equals sign",
      identical(re_p_label(0.037, "plain", "p", tight = TRUE), "p=0.037"),
      re_p_label(0.037, "plain", "p", tight = TRUE))
check("F-audit re_p_label JAMA below threshold: P < .001 (no equals)",
      identical(re_p_label(1e-5, "jama"), "P < .001"),
      re_p_label(1e-5, "jama"))
# The provenance spec's own header says "replayable with --spec"; the reader
# must therefore skip the informational *_resolved keys it also writes.
spec_prev <- list.files(file.path(r_long$dir, "provenance"),
                        pattern = "_resolved_spec\\.yml$", full.names = TRUE)
if (length(spec_prev) == 1L) {
  r_replay <- run("f_spec_replay", c("--spec", shQuote(spec_prev[1])))
  check("F-audit a provenance resolved spec replays without error", r_replay$ok,
        if (!r_replay$ok) utils::tail(strsplit(r_replay$log, "\n")[[1]], 2) else "")
} else {
  check("F-audit a provenance resolved spec replays without error", FALSE,
        sprintf("%d spec file(s) found", length(spec_prev)))
}
paudit_files <- unlist(lapply(unique(c(dirname(r_empty$dir), dirname(r_long$dir))),
                              function(d) list.files(d, recursive = TRUE, full.names = TRUE,
                                                     pattern = "\\.(md|csv)$")))
paudit_hits <- Filter(function(f) {
  tx <- paste(readLines(f, warn = FALSE), collapse = "\n")
  grepl("= <", tx, fixed = TRUE) || grepl("=<", tx, fixed = TRUE)
}, paudit_files)
check("F-audit no released table or draft glues an operator after '='",
      length(paudit_hits) == 0L, basename(paudit_hits))

# ---- R-08: the verb in the first Results sentence follows the intervals -----
et_long <- rcsv(r_long$dir, "tables/r_effect_table.csv")
sig_of <- function(aid) {
  r <- et_long[et_long$analysis_id == aid, , drop = FALSE]
  nrow(r) == 1L && is.finite(r$ci_low[1]) && is.finite(r$ci_high[1]) &&
    (r$ci_low[1] > 1 || r$ci_high[1] < 1)
}
f_sig <- sig_of("first_event"); t_sig <- sig_of("total_events")
# a POSITIVE claim of an effect, as opposed to "did not differ significantly"
claims_sig <- grepl("were significantly ", resu, fixed = TRUE) ||
  grepl("was significantly ", resu, fixed = TRUE) ||
  grepl("both intervals excluding no difference", resu, fixed = TRUE)
check("R-08 the Results claim an effect only when an interval excludes the null",
      identical(claims_sig, f_sig || t_sig),
      sprintf("first sig %s, total sig %s, sentence claims an effect %s",
              f_sig, t_sig, claims_sig))
check("R-08 with both intervals spanning the null the sentence says so and claims no direction",
      if (!f_sig && !t_sig)
        grepl("Neither the risk of first", resu, fixed = TRUE) &&
          grepl("differed significantly", resu, fixed = TRUE) &&
          !grepl("were reduced", resu, fixed = TRUE) &&
          !grepl("were increased", resu, fixed = TRUE)
      else claims_sig,
      sprintf("first sig %s, total sig %s", f_sig, t_sig))

# ---- R-09: one null value for the association parameter, everywhere ---------
if (have_jf && exists("jf") && !inherits(jf, "try-error")) {
  jpar <- jf$parameters
  wald0 <- 2 * stats::pnorm(-abs((jpar$estimate[2] - 0) / jpar$se[2]))
  wald1 <- 2 * stats::pnorm(-abs((jpar$estimate[2] - 1) / jpar$se[2]))
  check("R-09 the association parameter declares its null, and it is 0",
        identical(as.numeric(jpar$null_value), c(0, 0)),
        paste(jpar$null_value, collapse = ", "))
  check("R-09 the P value the engine releases really does test that declared null",
        near(jpar$p_value[2], wald0, max(1e-9, 1e-4 * wald0)) &&
          !near(jpar$p_value[2], wald1, 1e-6),
        sprintf("released %.6g, Wald vs 0 %.6g, Wald vs 1 %.6g", jpar$p_value[2], wald0, wald1))
  t4 <- rtext(r_jf$dir, "tables/j_joint_frailty.md")
  check("R-09 the T-4 footnote states the same null as the test",
        grepl("Parameters greater than 0 reflect", t4, fixed = TRUE) &&
          grepl("stated against a null of 0", t4, fixed = TRUE))
  rjf <- rtext(r_jf$dir, "draft/j_results.md")
  a_lo <- jpar$ci_low[2]; a_hi <- jpar$ci_high[2]
  a_excl <- is.finite(a_lo) && is.finite(a_hi) && (a_lo > 0 || a_hi < 0)
  check("R-09 the direction sentence is asserted only when the interval excludes that null",
        identical(grepl("indicating that participants prone to more events", rjf, fixed = TRUE),
                  a_excl),
        sprintf("interval %.4f-%.4f excludes 0: %s", a_lo, a_hi, a_excl))
} else {
  skip("R-09 association-parameter null is unified", "frailtypack is unavailable")
}

# ===== 11b. audit-0902 F-1 / F-10: the convergence and degeneracy gate =======
cat("\n== 11b. audit-0902 F-1 (RE-21/22/23) and F-10 (RE-24) ==\n")
suppressWarnings(suppressPackageStartupMessages({
  source(file.path(scripts_dir, "recur_qc.R"))
}))

# The three rules are exercised on hand-built result objects rather than on a
# data set that happens to break frailtyPenal today: a guardrail whose test can
# only fire when a third-party optimiser misbehaves is a guardrail that stops
# being tested the moment that package is updated.
.fake_row <- function(term, est, lo, hi) data.frame(
  term = term, estimate = est, ci_low = lo, ci_high = hi, p_value = 0.01,
  stringsAsFactors = FALSE)

qc_clean <- re_run_qc(list(
  estimator = "negbin", estimators_fitted = c("negbin", "lwyy"),
  terminal_event = "censored", events_released = "both",
  first_row = .fake_row("armb", 0.65, 0.51, 0.83),
  total_row = .fake_row("armb", 0.65, 0.52, 0.80),
  event_account = list(n_with_any = 10L, n_with_recurrence = 4L, n_events = 20L,
                       pct_any = 10, pct_recurrence = 4, n_subjects = 100L),
  followup_uncensored = TRUE))
check("F-1: RE-21/22/23 all pass on a clean, converged result set",
      all(qc_clean$status[qc_clean$code %in% c("RE-21", "RE-22", "RE-23")] == "pass"),
      paste(qc_clean$status[qc_clean$code %in% c("RE-21", "RE-22", "RE-23")], collapse = ","))
check("F-10: RE-24 is 'not applicable' when no by-order table was built",
      qc_clean$status[qc_clean$code == "RE-24"] == "not applicable")

# (a) RE-21: a model that did not converge. Fed as a fabricated fit object,
#     exactly the shape re_fit_joint() returns when frailtypack's istop != 1.
qc_nc <- re_run_qc(list(
  estimator = "negbin", estimators_fitted = c("negbin", "joint-frailty"),
  terminal_event = "joint_frailty", events_released = "both",
  event_account = list(n_with_any = 10L, n_with_recurrence = 4L, n_events = 20L,
                       pct_any = 10, pct_recurrence = 4, n_subjects = 100L),
  followup_uncensored = TRUE,
  joint = list(rows = .fake_row("armb", 1.65, 1.65, 1.65),
               parameters = data.frame(parameter = c("frailty_variance", "association"),
                                       estimate = c(0.25, 1.00), ci_low = c(0.25, 1.00),
                                       ci_high = c(0.25, 1.00), p_value = c(1e-9, 1e-9),
                                       null_value = c(0, 0), stringsAsFactors = FALSE),
               converged = FALSE, istop = 4L, hazard = "Weibull"),
  nonconverged_models = "joint-frailty",
  nonconverged_codes = list(`joint-frailty` = list(package = "frailtypack", code = 4L))))
re21 <- qc_nc[qc_nc$code == "RE-21", ]
check("F-1(a): RE-21 fails, at critical severity, naming the model and the package return code",
      re21$status == "fail" && re21$severity == "critical" &&
        grepl("joint frailty model", re21$message, fixed = TRUE) &&
        grepl("frailtypack return code 4", re21$message, fixed = TRUE), re21$message)
check("F-1(a): the withheld block is not scanned by RE-22/23, and RE-11 stops claiming a pass",
      all(qc_nc$status[qc_nc$code %in% c("RE-22", "RE-23")] == "pass") &&
        qc_nc$status[qc_nc$code == "RE-11"] == "not applicable",
      paste(qc_nc$status[qc_nc$code %in% c("RE-11", "RE-22", "RE-23")], collapse = ","))

# (a2) The same verdict, applied to the PRIMARY estimator, is a refusal rather
#      than a withholding: there is nothing left to carry T-1, the forest
#      figure, the abstract line or effect_table.csv. Tested on the decision
#      function directly so the assertion does not depend on a third-party
#      optimiser misbehaving on a particular fixture.
check("F-1(a2): a non-converged model that is only a SENSITIVITY analysis does not stop the run",
      isTRUE(re_assert_primary_converged("negbin", "joint-frailty",
                                         list(`joint-frailty` = list(package = "frailtypack", code = 4L)))))
got_pc <- tryCatch({
  re_assert_primary_converged("joint-frailty", "joint-frailty",
                              list(`joint-frailty` = list(package = "frailtypack", code = 4L)))
  "no error"
}, error = function(e) conditionMessage(e))
check("F-1(a2): a non-converged PRIMARY estimator stops the run with MS_MODEL_NONCONVERGED",
      grepl("MS_MODEL_NONCONVERGED", got_pc, fixed = TRUE) &&
        grepl("frailtypack return code 4", got_pc, fixed = TRUE) &&
        grepl("primary estimator", got_pc, fixed = TRUE), substr(got_pc, 1, 120))

# (b) RE-22: a released estimate whose interval has zero width.
qc_zw <- re_run_qc(list(
  estimator = "negbin", estimators_fitted = c("negbin", "lwyy"),
  terminal_event = "censored", events_released = "both",
  first_row = .fake_row("armb", 0.65, 0.51, 0.83),
  total_row = .fake_row("armb", 1.65, 1.65, 1.65),
  event_account = list(n_with_any = 10L, n_with_recurrence = 4L, n_events = 20L,
                       pct_any = 10, pct_recurrence = 4, n_subjects = 100L),
  followup_uncensored = TRUE))
re22 <- qc_zw[qc_zw$code == "RE-22", ]
check("F-1(b): RE-22 fails at critical severity on a zero-width interval, and says which one",
      re22$status == "fail" && re22$severity == "critical" &&
        grepl("zero width", re22$message, fixed = TRUE) &&
        grepl("total events", re22$message, fixed = TRUE), re22$message)

# (c) RE-23: a point estimate outside its own interval.
qc_out <- re_run_qc(list(
  estimator = "negbin", estimators_fitted = c("negbin", "lwyy"),
  terminal_event = "censored", events_released = "both",
  first_row = .fake_row("armb", 0.65, 0.51, 0.83),
  total_row = .fake_row("armb", 2.10, 0.52, 0.80),
  event_account = list(n_with_any = 10L, n_with_recurrence = 4L, n_events = 20L,
                       pct_any = 10, pct_recurrence = 4, n_subjects = 100L),
  followup_uncensored = TRUE))
re23 <- qc_out[qc_out$code == "RE-23", ]
check("F-1(c): RE-23 fails at critical severity when an estimate falls outside its own CI",
      re23$status == "fail" && re23$severity == "critical" &&
        grepl("outside their own confidence interval", re23$message, fixed = TRUE), re23$message)

# (d) F-10: MS_WLW_FOLLOWUP_TRUNCATED reaches the QC report with its numbers.
qc_tr <- re_run_qc(list(
  estimator = "negbin", estimators_fitted = "negbin",
  terminal_event = "censored", events_released = "both",
  event_account = list(n_with_any = 10L, n_with_recurrence = 4L, n_events = 20L,
                       pct_any = 10, pct_recurrence = 4, n_subjects = 100L),
  followup_uncensored = TRUE,
  wlw_truncation = list(k_max = 4L, n_beyond_k = 9L, n_truncated = 9L,
                        followup_before = 308095.3, followup_after = 306471.8,
                        followup_lost = 1623.5)))
re24 <- qc_tr[qc_tr$code == "RE-24", ]
check("F-10: RE-24 carries MS_WLW_FOLLOWUP_TRUNCATED into the QC report, with its numbers",
      re24$status == "pass" && re24$severity == "warning" &&
        grepl("MS_WLW_FOLLOWUP_TRUNCATED", re24$message, fixed = TRUE) &&
        grepl("1623.5", re24$message, fixed = TRUE) &&
        grepl("9 participant", re24$message, fixed = TRUE), re24$message)

# End-to-end: a --wlw run truncates follow-up on the bladder fixture, so the
# console warning and the QC row must both be present and must agree.
if (!is.null(fixtures$bladder_long)) {
  r_tr <- run("wlw_trunc", c("--data", shQuote(fixtures$bladder_long), "--id", "id",
                             "--start", "start", "--stop", "stop", "--event", "event",
                             "--group", "arm", "--terminal-event", "censored",
                             "--wlw", "--wlw-orders", "2",
                             "--labels", shQuote("arm=Treatment group;event=Tumour recurrence"),
                             "--time-unit", "months", "--prefix", "tr"))
  check("F-10: the --wlw run completes", r_tr$ok,
        if (!r_tr$ok) utils::tail(strsplit(r_tr$log, "\n")[[1]], 4) else "")
  if (r_tr$ok) {
    qc_e2e <- rcsv(r_tr$dir, "qc/tr_qc.csv")
    row24 <- if (is.null(qc_e2e)) NULL else qc_e2e[qc_e2e$code == "RE-24", ]
    check("F-10: the truncation carve-out is on the permanent record, not only on the console",
          !is.null(row24) && nrow(row24) == 1L &&
            grepl("MS_WLW_FOLLOWUP_TRUNCATED", row24$message, fixed = TRUE) &&
            grepl("MS_WLW_FOLLOWUP_TRUNCATED", r_tr$log, fixed = TRUE),
          if (is.null(row24)) "no RE-24 row" else row24$message)
  }
}

# ============================================= 12. output hygiene ============
cat("\n== 12. output hygiene ==\n")
check("no Rplots.pdf was leaked into the working directory", !file.exists("Rplots.pdf"))
check("no Rplots.pdf was leaked into the test root",
      !file.exists(file.path(test_root, "Rplots.pdf")))
check("no output landed outside the requested --outdir",
      !length(list.files(cwd_probe, all.files = TRUE, no.. = TRUE)),
      list.files(cwd_probe, all.files = TRUE, no.. = TRUE))
et <- rcsv(r_long$dir, "tables/r_effect_table.csv")
canon <- c("analysis_id", "term", "estimate", "ci_low", "ci_high", "p_value",
           "p_adjusted", "n_unweighted", "n_events", "design_df", "model_spec_hash")
check("the effect table uses the suite's canonical column names",
      !is.null(et) && all(canon %in% names(et)),
      if (is.null(et)) "" else setdiff(canon, names(et)))
prov <- rtext(r_long$dir, "provenance/r_results.json")
check("provenance records the estimator, the terminal-event decision and the QC table",
      grepl("\"estimator\"", prov, fixed = TRUE) &&
        grepl("\"terminal_event\"", prov, fixed = TRUE) &&
        grepl("\"qc\"", prov, fixed = TRUE))
check("provenance records the total follow-up the reshape assertion protected",
      grepl("total_followup_years", prov, fixed = TRUE))

cat(sprintf("\n%d check(s), %d failed, %d skipped.\n", n_checks, length(fails), length(skipped)))
if (length(skipped)) cat(sprintf("skipped: %s\n", paste(skipped, collapse = "; ")))
if (length(fails)) {
  cat("\nFAILED:\n"); cat(paste0("  - ", fails, collapse = "\n")); cat("\n")
  quit(status = 1)
}
cat("recurrent-events smoke test: all green.\n")
quit(status = 0)

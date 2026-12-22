#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise run_meta.R end to end and check the invariants
# that must hold regardless of the data. Runnable from any working directory
# (CONVENTIONS.md graphics-device-hygiene rule 3).
#
#   Rscript tests/run_smoke_test.R
#
# Test data: meta::Fleiss1993bin / meta::Fleiss1993cont / metadat::dat.bcg
# (real published meta-analysis datasets) PLUS the five constructed pools
# from P2-meta-engine.md sec 0.8, copied VERBATIM below (SPARSE8, PROP_LOW,
# PROP_BOUNDARY/PROP_ALL100, PROP_ZERO, PROP_PLAIN) -- sec 0.8 is the sole
# authority for these numbers; nothing here is invented independently.
#
# KNOWN, DOCUMENTED DEVIATION from the spec's own literal numbers (see this
# module's worklog / final report for the full derivation): P2 sec 13.7
# asserts Q = 9.946052897 for "Fleiss1993bin + --measure OR --pool-method mh
# --tau2 dl", but P2 sec 3.2 separately and explicitly rules that Q.Cochrane
# is left at the meta package's own default (TRUE) -- "no cost to keep the
# default". Verified directly against meta 8.5.0 (R 4.6.0), fitting the SAME
# data both before and after this module's own metareg-motivated data=/NSE
# refactor: under tau2=dl, Q.Cochrane=TRUE reproducibly gives Q=9.9460559832
# (matching sec 3.2's own quoted TRUE-branch figure "9.946056"); under
# tau2=reml or tau2=pm on the identical data it gives Q=9.9460528969, which
# DOES match sec 13.7's literal number to 1e-8. This looks like sec 13.7's
# Q figure was transcribed from a different tau2 configuration than the one
# named in its own bullet point, not a bug in this module. This test asserts
# the reproducible tau2=dl number (9.9460559832), not the sec 13.7 literal.

suppressPackageStartupMessages({ library(meta) })

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
scripts_dir <- normalizePath(file.path(here, "..", "scripts"), mustWork = TRUE)
runner <- file.path(scripts_dir, "run_meta.R")
tmp <- file.path(tempdir(), "meta_engine_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a
fails <- character(0)
check <- function(label, ok, detail = "") {
  detail <- paste(detail, collapse = " | ")
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}
close_to <- function(a, b, tol) is.finite(a) && is.finite(b) && abs(a - b) <= tol

# ================================================================= 0. ASCII =
cat("0. Every shipped .R file is pure ASCII (CONVENTIONS.md rule 2)\n")
r_files <- list.files(scripts_dir, pattern = "\\.R$", full.names = TRUE)
for (f in r_files) {
  b <- readBin(f, "raw", file.info(f)$size)
  check(sprintf("%s has no non-ASCII bytes", basename(f)), sum(b > as.raw(127)) == 0)
}

cat("  grep: no meta::forest( call passes width= (ME-R16 / MUST #18)\n")
core_txt <- paste(readLines(file.path(scripts_dir, "meta_core.R"), warn = FALSE), collapse = "\n")
runner_txt <- paste(readLines(runner, warn = FALSE), collapse = "\n")
check("meta_core.R's me_forest_save() never sets width=/height=",
      !grepl("forest\\([^)]*\\bwidth\\s*=", core_txt))
check("run_meta.R never sets width=/height= on a forest( call",
      !grepl("forest\\([^)]*\\bwidth\\s*=", runner_txt))
check("meta_core.R never calls as.data.frame( directly on metacum(/metainf( output",
      !grepl("as\\.data\\.frame\\(\\s*met(acum|ainf)\\(", core_txt))

## wave4 gate static checks (cheaper/more direct than a PNG pixel/text scan)
check("run_meta.R's forest_singlearm rightlabs names the estimate column 'Prevalence (%)', not the metaprop default 'Events' (M8/B5)",
      grepl("rightlabs_singlearm", runner_txt) && grepl('"Prevalence \\(%\\)"', runner_txt))
check("meta_core.R's me_forest_save() forwards digits.pval/scientific.pval (fixes forest figures' P-value format divergence from fmt_p, MUST #19)",
      grepl("digits\\.pval", core_txt) && grepl("scientific\\.pval", core_txt))
check("meta_core.R's me_forest_save() forwards test.subgroup=FALSE by default (fixes the text.addline1/x-axis overlap bug, B5)",
      grepl("test\\.subgroup\\s*=\\s*FALSE", core_txt))
check("meta_core.R's me_forest_save() writes a PDF twin by default (spec sec 12/13.2, M7)",
      grepl("pdf_twin", core_txt))
check("run_meta.R's funnel xlab is measure-specific (.me_funnel_xlab), not the generic hardcoded 'Log effect' (minor)",
      grepl("\\.me_funnel_xlab", runner_txt) && !grepl('xlab\\s*=\\s*"Log effect"', runner_txt))
check("all module-local PNG writers request an opaque white background",
      grepl('bg = "white"', core_txt, fixed = TRUE) && grepl('ggsave', runner_txt) &&
        grepl('bg = "white"', runner_txt, fixed = TRUE))
check("forest and funnel legends use reader-facing labels for line and point types",
      grepl("Favours \\[", runner_txt) && grepl("Pooled effect", runner_txt) &&
        grepl("Observed studies", runner_txt) && grepl("Trim-and-fill adjusted effect", runner_txt) &&
        grepl("label.tau2", runner_txt) && grepl("label.I2", runner_txt))
check("sensitivity overview exposes numeric estimate [95% CI] labels and its null-line explanation",
      grepl("display_ci", runner_txt) && grepl("Points are estimates; whiskers are 95%% CIs", runner_txt, fixed = TRUE))

# ============================================================== test data ===
SPARSE8 <- data.frame(
  study = paste0("S", 1:8),
  event_e = c(  2,   0,  1,   0,   5,  0,   3,  1),
  n_e = c(100, 120, 90, 150, 200, 80, 110, 95),
  event_c = c(  5,   3,  0,   2,   9,  0,   4,  2),
  n_c = c(100, 118, 88, 148, 205, 82, 108, 97))

PROP_LOW <- data.frame(
  study = paste0("B", 1:6),
  events = c( 1,  0,  3,    2,   40,  1),
  n  = c(20, 25, 30, 1500, 2000, 18))

PROP_BOUNDARY <- data.frame(
  study = paste0("C", 1:6),
  events = c(30, 25, 40, 28, 33, 19),
  n  = c(30, 25, 40, 30, 33, 20))
PROP_ALL100 <- PROP_BOUNDARY[PROP_BOUNDARY$events == PROP_BOUNDARY$n, ]

PROP_ZERO <- data.frame(
  study = paste0("Z", 1:5),
  events = c( 0,  0,  2,  5,  1),
  n  = c(40, 55, 60, 90, 33))

PROP_PLAIN <- data.frame(
  study = paste0("P", 1:12),
  events = c( 23,  45, 12,  67,  8,  90,  34, 15,  21,  55,  9,  40),
  n  = c(120, 210, 88, 300, 60, 400, 175, 95, 130, 260, 70, 199))

data(Fleiss1993bin, package = "meta")
FB <- Fleiss1993bin
FB$event_e <- FB$d.asp; FB$n_e <- FB$n.asp; FB$event_c <- FB$d.plac; FB$n_c <- FB$n.plac
FB$era <- ifelse(FB$year < 1980, "pre-1980", "1980+")   # sec 0.8, verbatim cut

data(Fleiss1993cont, package = "meta")
FC <- Fleiss1993cont
FC$n_e <- FC$n.psyc; FC$mean_e <- FC$mean.psyc; FC$sd_e <- FC$sd.psyc
FC$n_c <- FC$n.cont; FC$mean_c <- FC$mean.cont; FC$sd_c <- FC$sd.cont

library(metadat)
data(dat.bcg)
BCG <- dat.bcg
BCG$event_e <- BCG$tpos; BCG$n_e <- BCG$tpos + BCG$tneg
BCG$event_c <- BCG$cpos; BCG$n_c <- BCG$cpos + BCG$cneg
BCG$study <- paste(BCG$author, BCG$year)   # gives "Hart & Sutherland 1977" etc, see header note
## `region`: an UNUSED-by-default subgroup column, deliberately named an
## ordinary English word that also appears in this module's OWN template
## prose (the contour-funnel legend's "the non-significant (white) region")
## -- wave4 gate regression coverage for the raw-column-leak scope bug (B1):
## an unused column sharing template vocabulary must never false-positive
## the MS_MISSING_LABEL leak check, and --subgroup region WITH a supplied
## label must produce a labelled, non-leaking figure/draft.
BCG$region <- ifelse(BCG$ablat < 30, "Low latitude", "High latitude")

RARE <- data.frame(   # constructed for ME-02 branch coverage (P2 sec 0.8 has
                      # no named rare-event table -- SPARSE8's own doc
                      # comment states its rate is 1.96%, i.e. NOT <1%)
  study = paste0("R", 1:6),
  event_e = c(1, 0, 2, 1, 0, 1), n_e = c(2000, 1800, 2200, 1900, 1700, 2100),
  event_c = c(3, 2, 4, 3, 2, 3), n_c = c(2000, 1800, 2200, 1900, 1700, 2100))

## RARE_RR: the same rare-event branch coverage as RARE, but the run below
## uses --measure RR (RARE itself is exercised with --measure OR in section
## 2e) -- wave4 gate regression for B3 (Peto/GLMM are OR-only in meta 8.5.0
## and previously silently failed/were swallowed for any non-OR --measure).
RARE_RR <- RARE

## OR8: 8 trials, control-group risk ~31.6%, --measure OR -- wave4 gate
## regression coverage for B7 (the events-per-1000 absolute-effect number
## must convert OR to an implied RR before applying the RR-only ARR formula,
## not treat OR and RR as interchangeable).
OR8 <- data.frame(
  study = paste0("T", 1:8),
  event_e = c(20, 25, 15, 22, 18, 24, 19, 21), n_e = c(100, 120, 90, 110, 95, 115, 100, 105),
  event_c = c(30, 40, 28, 35, 29, 38, 31, 33), n_c = c(100, 120, 90, 110, 95, 115, 100, 105))

GENERIC_HR <- data.frame(   # constructed for the generic-input branch (P2
                            # sec 2.3: only pre-extracted log HR + CI accepted)
  study = paste0("H", 1:9),
  effect = c(1.20, 1.35, 0.95, 1.50, 1.10, 1.28, 0.88, 1.42, 1.05),
  ci_low = c(1.02, 1.10, 0.78, 1.20, 0.90, 1.05, 0.70, 1.15, 0.85),
  ci_high = c(1.41, 1.66, 1.16, 1.88, 1.35, 1.56, 1.11, 1.75, 1.30),
  n = c(210, 340, 180, 410, 260, 300, 150, 380, 220))  # optional sample-size col (n_unweighted)

write_csv <- function(d, name) { p <- file.path(tmp, name); utils::write.csv(d, p, row.names = FALSE); p }
sparse_csv <- write_csv(SPARSE8, "sparse8.csv")
prop_low_csv <- write_csv(PROP_LOW, "prop_low.csv")
prop_boundary_csv <- write_csv(PROP_BOUNDARY, "prop_boundary.csv")
prop_all100_csv <- write_csv(PROP_ALL100, "prop_all100.csv")
prop_zero_csv <- write_csv(PROP_ZERO, "prop_zero.csv")
prop_plain_csv <- write_csv(PROP_PLAIN, "prop_plain.csv")
fb_csv <- write_csv(FB, "fleiss_bin.csv")
BOOLEAN_SUBGROUP <- FB; BOOLEAN_SUBGROUP$flag <- rep(c(FALSE, TRUE), length.out = nrow(BOOLEAN_SUBGROUP))
boolean_subgroup_csv <- write_csv(BOOLEAN_SUBGROUP, "boolean_subgroup.csv")
fb3_csv <- write_csv(FB[1:3, ], "fleiss_bin_k3.csv")
fc_csv <- write_csv(FC, "fleiss_cont.csv")
bcg_csv <- write_csv(BCG, "bcg.csv")
rare_csv <- write_csv(RARE, "rare.csv")
rare_rr_csv <- write_csv(RARE_RR, "rare_rr.csv")
or8_csv <- write_csv(OR8, "or8.csv")
generic_csv <- write_csv(GENERIC_HR, "generic_hr.csv")

bad_sparse <- SPARSE8; bad_sparse$event_e[1] <- -1
bad_sparse_csv <- write_csv(bad_sparse, "sparse8_bad.csv")

## LOO_OUTLIER -- constructed for ME-16 branch coverage (P2 sec 0.8 has no
## named dataset for this trigger; dat.bcg's own LOO max is only 8.99%,
## nowhere near the >20% threshold). Verified directly: omitting "B" changes
## the pooled OR by 22.0%.
LOO_OUTLIER <- data.frame(
  study = c("A", "B", "C", "D"),
  event_e = c(10, 12, 9, 2), n_e = c(100, 110, 95, 100),
  event_c = c(20, 22, 19, 20), n_c = c(100, 110, 95, 100))
loo_outlier_csv <- write_csv(LOO_OUTLIER, "loo_outlier.csv")

## GENERIC_ASYM -- one row with a deliberately asymmetric log-scale CI, for
## ME-17 branch coverage (P2 sec 2.2's own worked example has max asym only
## 0.00317, i.e. does not trigger the >0.01 threshold).
GENERIC_ASYM <- rbind(GENERIC_HR[, c("study", "effect", "ci_low", "ci_high")],
                      data.frame(study = "H10", effect = 1.20, ci_low = 1.02, ci_high = 1.90))
generic_asym_csv <- write_csv(GENERIC_ASYM, "generic_asym.csv")

# ================================================================= helpers ==
## .me_smoke_quote(): system2() on Windows passes each character-vector
## element through as its own argv token WITHOUT quoting it first (verified
## directly: c("--group-e", "BCG vaccine") reaches the child process as the
## THREE separate tokens "--group-e", "BCG", "vaccine", not two) -- any
## multi-word CLI value (a label containing a space) silently splits in two,
## corrupting the value the target script receives with no error raised.
## This was a latent, pre-existing bug in every multi-word --outcome-label/
## --group-e/--covariate-labels value this suite ever passed (masked because
## no existing assertion checked a label's text was intact end to end, only
## that runs "completed" -- the wave4 gate's B1 regression check, which DOES
## verify a covariate-label's full text survives into the draft, is what
## surfaced it). Quote every element that is not already shQuote()'d (a
## path the call site pre-quoted, recognisable by a leading/trailing `"`) so
## every value survives as a single argv token regardless of embedded
## spaces.
.me_smoke_quote <- function(x) if (grepl('^".*"$', x) || grepl("^'.*'$", x)) x else shQuote(x)
run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  args <- vapply(args, .me_smoke_quote, character(1), USE.NAMES = FALSE)
  res <- suppressWarnings(system2("Rscript", c(shQuote(runner), args, "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status")
  list(ok = is.null(status) || status == 0, log = paste(res, collapse = "\n"), dir = out)
}
j <- function(dir) jsonlite::fromJSON(file.path(dir, "results.json"))
draft_text <- function(dir, part) {
  f <- file.path(dir, "draft", sprintf("meta_%s.md", part))
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = " ")
}
qc_text <- function(dir) {
  f <- file.path(dir, "qc", "warnings.md")
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = " ")
}
qc_fired <- function(dir, code) grepl(sprintf("\\*\\*%s\\*\\* \\[(LOW|MEDIUM|HIGH|INFO)\\]", code), qc_text(dir))
png_dims <- function(path) {
  con <- file(path, "rb"); on.exit(close(con))
  sig <- readBin(con, "raw", 8)
  readBin(con, "raw", 4); readBin(con, "raw", 4)  # IHDR chunk length + type
  w <- readBin(con, "integer", 1, size = 4, endian = "big")
  h <- readBin(con, "integer", 1, size = 4, endian = "big")
  c(width = w, height = h)
}
check_png_dir_opaque <- local({
  png_available <- requireNamespace("png", quietly = TRUE)
  skip_reported <- FALSE
  function(dir, label) {
    files <- list.files(file.path(dir, "figures"), pattern = "\\.png$", full.names = TRUE)
    if (!length(files)) return(check(label, FALSE, "no PNG figures emitted"))
    if (!png_available) {
      if (!skip_reported) {
        cat("  [skip] package 'png' is unavailable; PNG alpha-channel checks skipped.\\n")
        skip_reported <<- TRUE
      }
      return(check(label, TRUE, "skipped: package 'png' unavailable"))
    }
    opaque <- vapply(files, function(path) {
      image <- png::readPNG(path)
      dims <- dim(image)
      length(dims) != 3L || dims[3] < 4L || all(image[, , 4] >= 1 - 1e-8)
    }, logical(1))
    check(label, all(opaque), paste(basename(files)[!opaque], collapse = ", "))
  }
})
if (!requireNamespace("jsonlite", quietly = TRUE)) { cat("jsonlite not available; cannot run smoke test.\n"); quit(status = 1) }
library(jsonlite)

# =========================================== 1. numeric (direct meta_core.R) =
cat("\n1. Numeric assertions against meta_core.R directly (fast, exact)\n")
source(file.path(scripts_dir, "meta_core.R"))
source(file.path(scripts_dir, "meta_report.R"))

f_or_mh <- me_fit_binary(FB, measure = "OR", pool_method = "mh", tau2 = "reml", hk = FALSE,
                         prediction_ok = TRUE, pi_method = "HTS", level = 0.95, zero_cell = "none")
check("Fleiss1993bin MH common OR = 0.8968655609", close_to(exp(f_or_mh$TE.common), 0.8968655609, 1e-8))

f_or_dl <- me_fit_binary(FB, measure = "OR", pool_method = "mh", tau2 = "dl", hk = FALSE,
                         prediction_ok = TRUE, pi_method = "HTS", level = 0.95, zero_cell = "none")
check("Fleiss1993bin DL tau2 = 0.009637293187", close_to(f_or_dl$tau2, 0.009637293187, 1e-8))
check("Fleiss1993bin DL I2 = 39.67456%", close_to(f_or_dl$I2 * 100, 39.67456, 1e-4))
check("Fleiss1993bin DL Q = 9.9460559832 (reproducible; see header note re sec 13.7's literal 9.946052897)",
      close_to(f_or_dl$Q, 9.9460559832, 1e-6))

f_or_reml <- f_or_mh
fs_reml <- fit_summary(f_or_reml)
check("Fleiss1993bin REML+HTS PI = (0.60506812, 1.24598720)",
      close_to(fs_reml$pi_lo, 0.60506812, 1e-6) && close_to(fs_reml$pi_hi, 1.24598720, 1e-6))
check("Fleiss1993bin REML CI (no HK) upper 0.9973 does NOT cross 1", fs_reml$hi_random < 1)
f_or_hk <- me_fit_binary(FB, measure = "OR", pool_method = "mh", tau2 = "reml", hk = TRUE,
                         prediction_ok = TRUE, pi_method = "HTS", level = 0.95, zero_cell = "none")
fs_hk <- fit_summary(f_or_hk)
check("Fleiss1993bin HK CI upper 1.018 DOES cross 1 (ME-09 behaviour)", fs_hk$hi_random > 1)

f_peto <- me_fit_binary(SPARSE8, measure = "OR", pool_method = "peto", tau2 = "reml", hk = FALSE,
                        prediction_ok = FALSE, pi_method = "HTS", level = 0.95, zero_cell = "none")
check("SPARSE8 Peto common OR = 0.4888641873", close_to(exp(f_peto$TE.common), 0.4888641873, 1e-8))

f_mh_none <- me_fit_binary(SPARSE8, measure = "OR", pool_method = "mh", tau2 = "reml", hk = FALSE,
                           prediction_ok = FALSE, pi_method = "HTS", level = 0.95, zero_cell = "none")
check("SPARSE8 MH (no correction) common OR = 0.4728512103", close_to(exp(f_mh_none$TE.common), 0.4728512103, 1e-8))
f_mh_addhalf <- me_fit_binary(SPARSE8, measure = "OR", pool_method = "mh", tau2 = "reml", hk = FALSE,
                              prediction_ok = FALSE, pi_method = "HTS", level = 0.95, zero_cell = "add-half")
check("SPARSE8 MH (0.5 correction) common OR = 0.5019 (RevMan)", close_to(exp(f_mh_addhalf$TE.common), 0.5019, 1e-3))
check("SPARSE8 OR branch: k=7, k.all=8 (S6 double-zero excluded)", f_mh_none$k == 7 && f_mh_none$k.all == 8)
check("SPARSE8 double-zero excluded study is S6", identical(f_mh_none$studlab[is.na(f_mh_none$TE)], "S6"))
f_rd <- me_fit_binary(SPARSE8, measure = "RD", pool_method = "mh", tau2 = "reml", hk = FALSE,
                      prediction_ok = FALSE, pi_method = "HTS", level = 0.95, zero_cell = "none")
check("SPARSE8 RD branch: k=8 (double-zero retained for RD)", f_rd$k == 8)

f_bcg <- me_fit_binary(BCG, measure = "RR", pool_method = "mh", tau2 = "reml", hk = FALSE,
                       prediction_ok = TRUE, pi_method = "HTS", level = 0.95, zero_cell = "none")
egger <- meta::metabias(f_bcg, method.bias = "Egger", k.min = 10)
harbord <- meta::metabias(f_bcg, method.bias = "Harbord", k.min = 10)
check("dat.bcg Egger P = 0.188707", close_to(egger$p.value, 0.188707, 1e-6))
check("dat.bcg Harbord P = 0.31783", close_to(harbord$p.value, 0.31783, 1e-5))

loo_bcg <- leave_one_out(f_bcg)
check("dat.bcg LOO max relative change = 8.994%", close_to(loo_bcg$max_pct, 8.994, 1e-2))
check("dat.bcg LOO driver study = 'Hart & Sutherland 1977'", identical(loo_bcg$driver_study, "Hart & Sutherland 1977"))

tf_bcg <- meta::trimfill(f_bcg)
check("dat.bcg trim-and-fill k0 = 4", tf_bcg$k0 == 4)
check("dat.bcg trim-and-fill adjusted RR = 0.710175", close_to(exp(tf_bcg$TE.random), 0.710175, 1e-5))

mr_bcg <- metareg_wrap(f_bcg, "ablat")
check("dat.bcg metareg(ablat) R2 = 75.62448", close_to(mr_bcg$r2, 75.62448, 1e-4))
check("metareg R2 <= 100 (MUST #11, no *100 bug)", mr_bcg$r2 <= 100)

f_sg <- me_fit_binary(FB, measure = "OR", pool_method = "mh", tau2 = "reml", hk = FALSE,
                      prediction_ok = FALSE, pi_method = "HTS", level = 0.95, zero_cell = "none",
                      subgroup_col = "era", tau_common = FALSE)
check("Fleiss1993bin subgroup(era) Q.b.random = 3.02590", close_to(f_sg$Q.b.random, 3.02590, 1e-4))
check("Fleiss1993bin subgroup(era) P = 0.0819", close_to(f_sg$pval.Q.b.random, 0.0819, 1e-4))

f_smd <- me_fit_continuous(FC, measure = "SMD", tau2 = "reml", hk = FALSE, prediction_ok = FALSE, pi_method = "HTS", level = 0.95)
check("Fleiss1993cont SMD study1 TE = -0.3398760871", close_to(f_smd$TE[1], -0.3398760871, 1e-8))
check("Fleiss1993cont SMD study1 seTE = 0.3955262589", close_to(f_smd$seTE[1], 0.3955262589, 1e-8))

f_pft <- me_fit_prop(PROP_LOW, transform = "pft", prediction_ok = FALSE, pi_method = "HTS", level = 0.95)
harm_n <- harmonic_mean(PROP_LOW$n)
bt_harm <- meta::backtransf(f_pft$TE.random, sm = "PFT", n = harm_n)
check("PROP_LOW PFT backtransform @ harmonic n = 0.015786", close_to(bt_harm, 0.015786, 1e-5))

f_glmm_zero <- me_fit_prop(PROP_ZERO, transform = "logit-glmm", prediction_ok = FALSE, pi_method = "HTS", level = 0.95)
check("PROP_ZERO GLMM pooled = 0.025994", close_to(fit_summary(f_glmm_zero)$est_random, 0.025994, 1e-4))
f_lit_zero <- me_fit_prop(PROP_ZERO, transform = "logit-iv", prediction_ok = FALSE, pi_method = "HTS", level = 0.95)
check("PROP_ZERO logit-IV pooled = 0.038357", close_to(fit_summary(f_lit_zero)$est_random, 0.038357, 1e-4))

f_bound <- me_fit_prop(PROP_BOUNDARY, transform = "logit-glmm", prediction_ok = FALSE, pi_method = "HTS", level = 0.95)
bc_bound <- boundary_check(f_bound, PROP_BOUNDARY)
check("PROP_BOUNDARY: ME-13 boundary-degenerate (4/6 at boundary, frac >= 1/3)", isTRUE(bc_bound$degenerate))

f_all100 <- me_fit_prop(PROP_ALL100, transform = "logit-glmm", prediction_ok = FALSE, pi_method = "HTS", level = 0.95)
bc_all100 <- boundary_check(f_all100, PROP_ALL100)
check("PROP_ALL100: ME-13 boundary-degenerate, CI width > 0.9 (optimizer-dependent TE NOT asserted)",
      isTRUE(bc_all100$degenerate) && bc_all100$ci_width > 0.9)

f_plain <- me_fit_prop(PROP_PLAIN, transform = "logit-glmm", prediction_ok = FALSE, pi_method = "HTS", level = 0.95)
egger_plain <- meta::metabias(f_plain, method.bias = "Egger", k.min = 10)
check("PROP_PLAIN Egger P = 1.21066e-07 (mechanical correlation, not real bias)", close_to(egger_plain$p.value, 1.21066e-07, 1e-9))

ct_bcg <- cumulative_table(f_bcg, sortvar = BCG$year)
check("cumulative_table(dat.bcg): 13 rows", nrow(ct_bcg) == 13)
check("cumulative_table(dat.bcg): 0 NA in TE", sum(is.na(ct_bcg$TE)) == 0)
check("cumulative_table(dat.bcg): i2[1] is NA (k=1 step undefined, not filled with 0)", is.na(ct_bcg$i2[1]))
check("cumulative_table(dat.bcg): no weight column", !("w.random" %in% names(ct_bcg)))

f_glmm_plain <- me_fit_prop(PROP_PLAIN, transform = "logit-glmm", prediction_ok = FALSE, pi_method = "HTS", level = 0.95)
check("GLMM single-arm: w.random all NA", all(is.na(f_glmm_plain$w.random)) && length(f_glmm_plain$w.random) == 12)
check("GLMM single-arm: tau2 CI is NA", is.na(f_glmm_plain$lower.tau2) && is.na(f_glmm_plain$upper.tau2))

f_k1 <- me_fit_binary(FB[1, , drop = FALSE], measure = "OR", pool_method = "mh", tau2 = "reml", hk = FALSE,
                      prediction_ok = FALSE, pi_method = "HTS", level = 0.95, zero_cell = "none")
check("k=1 fit succeeds without error", f_k1$k == 1)

rc_sparse <- rare_event_check(SPARSE8)
check("SPARSE8 rare_event_check: rate=1.96%, NOT rare (<1% threshold; sec 0.8's own doc comment)",
      close_to(rc_sparse$rate, 0.0196, 5e-4) && !isTRUE(rc_sparse$is_rare))

## wave4 gate regressions -- B2: metabias() on a fit carrying subgroup= is a
## stub with $p.value genuinely NULL at ANY k, not just k < k.min (the bug
## bias_test_all(bias_fit) in run_meta.R now works around by refitting
## without subgroup= before calling this).
f_bcg_sg <- me_fit_binary(BCG, measure = "RR", pool_method = "mh", tau2 = "reml", hk = FALSE,
                          prediction_ok = FALSE, pi_method = "HTS", level = 0.95, zero_cell = "none",
                          subgroup_col = "region")
harbord_sg_stub <- meta::metabias(f_bcg_sg, method.bias = "Harbord", k.min = 10)
check("dat.bcg WITH subgroup=: metabias() IS the NULL-p.value stub this module must route around",
      is.null(harbord_sg_stub$p.value))
harbord_nosub <- meta::metabias(f_bcg, method.bias = "Harbord", k.min = 10)
check("dat.bcg WITHOUT subgroup=: metabias() gives the real P value (0.318) the module falls back to",
      close_to(harbord_nosub$p.value, 0.31783, 1e-5))

## wave4 gate regressions -- B4/ME-20: number self-consistency scan
## (meta_report.R .me_flatten_numeric()/check_number_consistency()).
flat_test <- .me_flatten_numeric(list(a = 0.4894, b = list(c = 0.34, d = 0.70), e = NA_real_))
check("ME-20 .me_flatten_numeric: NA dropped, x100 percentage form auto-added",
      all(c(0.4894, 48.94, 0.34, 34, 0.7, 70) %in% flat_test) && !any(is.na(flat_test)))
r_ok <- check_number_consistency("The pooled estimate was 0.4894 (95% CI 0.34-0.70).", flat_test)
check("ME-20 check_number_consistency: real, traceable numbers PASS", !r_ok$failed)
r_bad <- check_number_consistency("The pooled estimate was 0.9999 (95% CI 0.34-0.70).", flat_test)
check("ME-20 check_number_consistency: a fabricated 0.9999 FAILS and is identified",
      isTRUE(r_bad$failed) && 0.9999 %in% r_bad$unmatched)
r_hyphen <- check_number_consistency("95% CI 0.34-0.70 (fmt_ci's own no-space hyphen format).", flat_test)
check("ME-20 check_number_consistency: fmt_ci's '0.34-0.70' hyphen-CI is NOT misread as the negative token -0.70",
      !r_hyphen$failed)
flat_sci <- .me_flatten_numeric(list(tau2 = 3.629e-07))
r_sci <- check_number_consistency("tau-squared = 3.629e-07.", flat_sci)
check("ME-20 check_number_consistency: scientific notation ('3.629e-07', a real %.4g tau-squared) is read as ONE token, not truncated to its mantissa '3.629'",
      !r_sci$failed)

# =========================================================== 2. CLI, binary =
cat("\n2. CLI: binary-2x2, OR, subgroup, absolute effect, labels, figures\n")
r1 <- run("bin_or_subgroup", c("--data", shQuote(fb_csv), "--design", "pairwise", "--input", "binary-2x2",
                               "--measure", "OR", "--outcome-label", "Death", "--group-e", "Aspirin", "--group-c", "Placebo",
                               "--subgroup", "era", "--covariate-labels", "era=Study era"))
check("bin_or_subgroup run completes", r1$ok, utils::tail(strsplit(r1$log, "\n")[[1]], 5))
if (r1$ok) {
  rj <- j(r1$dir)
  check("results.json: k=7, k_all=7", rj$k == 7 && rj$k_all == 7)
  check("results.json: estimate_common = 0.8968655609", close_to(rj$estimate_common, 0.8968655609, 1e-6))
  check("ME-09 fired (classic vs HK disagree)", qc_fired(r1$dir, "ME-09"))
  check("subgroup.csv produced", file.exists(file.path(r1$dir, "tables", "subgroup.csv")))
  check("ME-08 fired (era's '1980+' subgroup has only k=3 < 4 studies)", qc_fired(r1$dir, "ME-08"))
  rtxt <- draft_text(r1$dir, "results")
  mtxt <- draft_text(r1$dir, "methods")
  ltxt <- draft_text(r1$dir, "legends")
  alltxt <- paste(rtxt, mtxt, ltxt)
  check("draft mentions absolute effect ('per 1000 participants')", grepl("per 1000 participants", rtxt))
  check("'Q.b.common' never appears anywhere in the draft (MUST #10/NEVER #4)", !grepl("Q\\.b\\.common", alltxt, ignore.case = TRUE))
  check("draft never leaks raw column name 'event_e'", !grepl("\\bevent_e\\b", alltxt))
  check("draft never leaks raw column name 'n_e'", !grepl("\\bn_e\\b", alltxt))
  check("no 'P = 0.000' anywhere in draft", !grepl("P = 0\\.000", alltxt))
  check("no 'P = <0.001' anywhere in draft", !grepl("P = <0\\.001", alltxt))
  check("no bare 'P = ' immediately followed by end-of-sentence", !grepl("P = [\\.\\)]", alltxt))
  et <- utils::read.csv(file.path(r1$dir, "tables", "effect_table.csv"), stringsAsFactors = FALSE)
  check("effect_table.csv has canonical 20 columns", ncol(et) == 20 || ncol(et) >= 20)
  summary_txt <- paste(readLines(file.path(r1$dir, "tables", "summary_estimates.md")), collapse = " ")
  subgroup_txt <- paste(readLines(file.path(r1$dir, "tables", "subgroup.md")), collapse = " ")
  check("summary_estimates.md uses reader-facing names and hides model IDs", !grepl("primary_random|analysis_id|I2|tau2", summary_txt) && grepl("I-squared", summary_txt))
  check("subgroup.md uses publication-facing headings", grepl("Study era|OR \\(95% CI\\)|I-squared|Tau-squared", subgroup_txt) && !grepl("\\| level \\||\\| estimate \\|", subgroup_txt))
  legend_figures <- gregexpr("\\*\\*Figure [0-9]+\\.", ltxt, perl = TRUE)[[1]]
  png_figures <- list.files(file.path(r1$dir, "figures"), pattern = "\\.png$")
  caption_numbers <- as.integer(sub(".*Figure ([0-9]+)\\.", "\\1", regmatches(ltxt, list(legend_figures))[[1]]))
  check("legend draft has one sequential caption for every produced figure", length(legend_figures) == length(png_figures) && identical(seq_along(legend_figures), caption_numbers))
  fmain <- file.path(r1$dir, "figures", "forest_main.png")
  check("figures/forest_main.png exists and >= 100KB", file.exists(fmain) && file.info(fmain)$size >= 100 * 1024)
  if (file.exists(fmain)) {
    d <- png_dims(fmain)
    check("forest_main.png >= 1500x400 px", d["width"] >= 1500 && d["height"] >= 400, sprintf("%dx%d", d["width"], d["height"]))
  }
  fcontour <- file.path(r1$dir, "figures", "funnel_contour.png")
  check("figures/funnel_contour.png exists and >= 30KB", file.exists(fcontour) && file.info(fcontour)$size >= 30 * 1024)
  check("no Rplots.pdf leaked into --outdir", !file.exists(file.path(r1$dir, "Rplots.pdf")))
  check_png_dir_opaque(r1$dir, "all pairwise/subgroup PNG figures are opaque")
}

## --- audit-0902 F-3 / F-12 --------------------------------------------------
cat("\n2a-0. audit-0902 F-3 (console collapse line) and F-12 (singular 'study')\n")
if (r1$ok) {
  # F-3: this module used to end after three "[ok]" lines and say nothing about
  # QC, while rules -- including HIGH ones -- had fired. Every other module in
  # the suite ends with a triggered count and a reading order.
  check("F-3: the run ends with the suite's triggered-rule collapse line",
        grepl("rule(s) triggered ;", r1$log, fixed = TRUE) &&
          grepl("blocking", r1$log, fixed = TRUE),
        utils::tail(strsplit(r1$log, "\n")[[1]], 6))
  check("F-3: the collapse line names the rules that actually fired (ME-08, ME-09)",
        grepl("triggered: ", r1$log, fixed = TRUE) &&
          grepl("ME-08", sub("^.*triggered: ", "", r1$log), fixed = TRUE) &&
          grepl("ME-09", sub("^.*triggered: ", "", r1$log), fixed = TRUE))
  check("F-3: the run points at the draft and the QC file by path, as the rest of the suite does",
        grepl("Read draft/meta_results.md first", r1$log, fixed = TRUE) &&
          grepl("qc/warnings.md", r1$log, fixed = TRUE))
  n_trig_json <- length(j(r1$dir)$qc_triggered)
  console_n <- suppressWarnings(as.integer(sub("^.*[^0-9]([0-9]+)/23 rule\\(s\\) triggered.*$", "\\1",
                                               gsub("\n", " ", r1$log))))
  check("F-3: the count on the console equals results.json's own qc_triggered list",
        identical(console_n, n_trig_json), sprintf("console %s vs json %d", console_n, n_trig_json))
  hi_json <- j(r1$dir)$qc_triggered
  if (any(grepl("ME-", hi_json))) {
    check("F-3: a HIGH-severity trigger is called out by name when one fires",
          !grepl("HIGH-severity", r1$log, fixed = TRUE) ||
            grepl("read qc/warnings.md before quoting anything", r1$log, fixed = TRUE))
  }
}
# F-12: a subgroup containing exactly one study. The pluraliser had no singular
# branch, so the drafted Results said "; 1 studies)" and its own refusal
# sentence said "contained only 1 studies".
SINGLETON_SUBGROUP <- FB
SINGLETON_SUBGROUP$region <- c(rep("Europe", nrow(FB) - 1L), "Americas")
singleton_csv <- write_csv(SINGLETON_SUBGROUP, "singleton_subgroup.csv")
r_sing <- run("singleton_subgroup",
              c("--data", shQuote(singleton_csv), "--design", "pairwise", "--input", "binary-2x2",
                "--measure", "OR", "--outcome-label", "Death",
                "--group-e", "Aspirin", "--group-c", "Placebo",
                "--subgroup", "region", "--covariate-labels", "region=Geographic region"))
check("F-12: a run with a one-study subgroup completes", r_sing$ok,
      utils::tail(strsplit(r_sing$log, "\n")[[1]], 5))
if (r_sing$ok) {
  sing_txt <- paste(draft_text(r_sing$dir, "results"), qc_text(r_sing$dir))
  check("F-12: the one-study subgroup reads '1 study', never '1 studies'",
        grepl("1 study", sing_txt, fixed = TRUE) && !grepl("1 studies", sing_txt, fixed = TRUE),
        regmatches(sing_txt, regexpr("Americas[^;]*;[^)]*\\)", sing_txt)))
  check("F-12: the multi-study subgroup still reads 'studies'",
        grepl("studies", sing_txt, fixed = TRUE))
}

cat("\n2a-i. CLI: Boolean subgroup display labels\n")
r1b <- run("boolean_subgroup", c("--data", shQuote(boolean_subgroup_csv), "--design", "pairwise", "--input", "binary-2x2",
                                  "--measure", "OR", "--outcome-label", "Death", "--group-e", "Aspirin", "--group-c", "Placebo",
                                  "--subgroup", "flag", "--covariate-labels", "flag=Allocation category"))
check("boolean_subgroup run completes", r1b$ok, utils::tail(strsplit(r1b$log, "\n")[[1]], 5))
if (r1b$ok) {
  reader_subgroup <- paste(readLines(file.path(r1b$dir, "tables", "subgroup.md")), draft_text(r1b$dir, "results"), draft_text(r1b$dir, "legends"), collapse = " ")
  check("Boolean subgroup reader artifacts use generic category labels, never TRUE/FALSE", grepl("Category 1|Category 2", reader_subgroup) && !grepl("\\bTRUE\\b|\\bFALSE\\b", reader_subgroup))
}
cat("\n2b. CLI: binary-2x2, RD (retains double-zero studies), zero-cell variants\n")
r2 <- run("sparse_rd", c("--data", shQuote(sparse_csv), "--design", "pairwise", "--input", "binary-2x2",
                        "--measure", "RD", "--outcome-label", "Event", "--group-e", "E", "--group-c", "C"))
check("sparse_rd run completes", r2$ok, utils::tail(strsplit(r2$log, "\n")[[1]], 5))
if (r2$ok) { rj <- j(r2$dir); check("RD branch k=8 (double-zero retained)", rj$k == 8) }

r3 <- run("sparse_or_none", c("--data", shQuote(sparse_csv), "--design", "pairwise", "--input", "binary-2x2",
                              "--measure", "OR", "--outcome-label", "Event", "--group-e", "E", "--group-c", "C",
                              "--zero-cell", "none"))
check("sparse_or_none run completes", r3$ok, utils::tail(strsplit(r3$log, "\n")[[1]], 5))
if (r3$ok) {
  rj <- j(r3$dir)
  check("OR branch k=7, k_all=8 (ME-01)", rj$k == 7 && rj$k_all == 8)
  check("ME-01 fired (double-zero exclusion)", qc_fired(r3$dir, "ME-01"))
  check("ME-04 fired (k=7 < 10, bias test skipped)", qc_fired(r3$dir, "ME-04"))
  check("draft mentions the excluded study count", grepl("of 8 studies reported no events", draft_text(r3$dir, "results")))
}

cat("\n2c. CLI: k=3 (ME-19 + ME-03), invalid input (ME-18), design/input mismatch\n")
r4 <- run("k3", c("--data", shQuote(fb3_csv), "--design", "pairwise", "--input", "binary-2x2",
                  "--measure", "OR", "--outcome-label", "Death", "--group-e", "A", "--group-c", "B"))
check("k3 run completes", r4$ok, utils::tail(strsplit(r4$log, "\n")[[1]], 5))
if (r4$ok) {
  check("ME-19 fired (2<=k<5)", qc_fired(r4$dir, "ME-19"))
  check("ME-03 fired (k<5, no PI)", qc_fired(r4$dir, "ME-03"))
  ## wave4 gate B6: ME-03's claim must be TRUE, not just fired -- MUST #5
  ## (k>=5 gate) previously never consulted k at all, so a k=3 run printed a
  ## prediction interval in results.json/draft/figure while ME-03 simultaneously
  ## claimed it had been withheld.
  rj4 <- j(r4$dir)
  check("k3: results.json pi_reported is FALSE (MUST #5)", isFALSE(rj4$pi_reported))
  check("k3: the sec 11.6 'fewer than five studies' PI-refusal sentence is present in Results",
        grepl("fewer than five studies", draft_text(r4$dir, "results")))
  check("k3: draft never prints a 'prediction interval' number despite k<5",
        !grepl("prediction interval [0-9]", draft_text(r4$dir, "results")))
}

r5 <- run("bad_input", c("--data", shQuote(bad_sparse_csv), "--design", "pairwise", "--input", "binary-2x2",
                         "--measure", "OR", "--outcome-label", "Event", "--group-e", "E", "--group-c", "C"))
check("negative event count is a hard, labelled error (MS_INVALID_INPUT / ME-18)",
      !r5$ok && grepl("MS_INVALID_INPUT", r5$log))

r6 <- run("mismatch", c("--data", shQuote(fb_csv), "--design", "pairwise", "--input", "single-arm",
                        "--measure", "PROP", "--outcome-label", "X"))
check("design=pairwise + input=single-arm is a hard, labelled error (MS_INVALID_DESIGN)",
      !r6$ok && grepl("MS_INVALID_DESIGN", r6$log))

r7 <- run("no_label", c("--data", shQuote(fb_csv), "--design", "pairwise", "--input", "binary-2x2", "--measure", "OR"))
check("missing --outcome-label is MS_MISSING_LABEL", !r7$ok && grepl("MS_MISSING_LABEL", r7$log))

r8 <- run("no_measure", c("--data", shQuote(fb_csv), "--design", "pairwise", "--input", "binary-2x2", "--outcome-label", "X"))
check("missing --measure is MS_MISSING_MEASURE", !r8$ok && grepl("MS_MISSING_MEASURE", r8$log))

cat("\n2d. CLI: dat.bcg -- metareg, trim-and-fill (ME-06), LOO, small-study effects\n")
r9 <- run("bcg", c("--data", shQuote(bcg_csv), "--design", "pairwise", "--input", "binary-2x2",
                   "--measure", "RR", "--outcome-label", "TB", "--group-e", "BCG", "--group-c", "Control",
                   "--metareg", "ablat", "--covariate-labels", "ablat=Absolute latitude"))
check("bcg run completes", r9$ok, utils::tail(strsplit(r9$log, "\n")[[1]], 5))
if (r9$ok) {
  rj <- j(r9$dir)
  check("results.json metareg r2 = 75.62448", close_to(rj$metareg$ablat$r2, 75.62448, 1e-4))
  check("results.json loo_driver = 'Hart & Sutherland 1977'", identical(rj$loo_driver, "Hart & Sutherland 1977"))
  mrcsv <- utils::read.csv(file.path(r9$dir, "tables", "metaregression.csv"))
  check("tables/metaregression.csv R2 column all <= 100", all(mrcsv$R2 <= 100))
  check("ME-06 fired (trim-and-fill + I2>50%)", qc_fired(r9$dir, "ME-06"))
  check("ME-05 fired (bias tests disagree: Harbord P=0.32 vs Macaskill P=0.001)", qc_fired(r9$dir, "ME-05"))
  rtxt <- draft_text(r9$dir, "results")
  check("trim-and-fill adjusted RR (0.710175) is not in the PRIMARY headline sentence",
        !grepl("^Pooling.*0\\.71", strsplit(rtxt, "\\. ")[[1]][1]))
  senscsv <- utils::read.csv(file.path(r9$dir, "qc", "sensitivity.csv"))
  check("qc/sensitivity.csv contains the trim-and-fill row (~0.7102)",
        any(close_to(senscsv$estimate[grepl("Trim-and-fill", senscsv$term)], 0.710175, 1e-3)))
  check("qc/small_study_effects.* produced (k=13 >= 10)", file.exists(file.path(r9$dir, "qc", "small_study_effects.csv")))
  check("figures/forest_loo.png produced", file.exists(file.path(r9$dir, "figures", "forest_loo.png")))
  check("figures/bubble_ablat.png produced", file.exists(file.path(r9$dir, "figures", "bubble_ablat.png")))
  check("figures/sensitivity_overview.png produced", file.exists(file.path(r9$dir, "figures", "sensitivity_overview.png")))
  check("figures/*.pdf twin produced for every *.png figure (wave4 gate, spec sec 12/13.2)",
        { pngs <- list.files(file.path(r9$dir, "figures"), pattern = "\\.png$")
          all(file.exists(file.path(r9$dir, "figures", sub("\\.png$", ".pdf", pngs)))) })
  check("qc/sensitivity.md does not leak internal effect_table columns (analysis_id/effect_type)",
        !grepl("analysis_id|effect_type", paste(readLines(file.path(r9$dir, "qc", "sensitivity.md")), collapse = " ")))
  check("tables/study_characteristics.md uses the supplied group labels, not 'exposed'/'comparator'",
        grepl("Events/Total, BCG", paste(readLines(file.path(r9$dir, "tables", "study_characteristics.md")), collapse = " ")))
  check("tables/study_characteristics.md title no longer asserts unconditional 'synthetic example data' on real dat.bcg",
        !grepl("synthetic example data", readLines(file.path(r9$dir, "tables", "study_characteristics.md"))[1]))
  check_png_dir_opaque(r9$dir, "all pairwise diagnostic PNG figures are opaque")
}

cat("\n2d-ii. CLI: dat.bcg WITH --subgroup region (wave4 gate: B1/B2/B5)\n")
r9b <- run("bcg_subgroup", c("--data", shQuote(bcg_csv), "--design", "pairwise", "--input", "binary-2x2",
                             "--measure", "RR", "--outcome-label", "TB", "--group-e", "BCG vaccine", "--group-c", "No vaccine",
                             "--subgroup", "region", "--covariate-labels", "region=WHO region"))
check("bcg_subgroup run completes (B1: unused-word-colliding column + subgroup does not false-fail MS_MISSING_LABEL)",
      r9b$ok, utils::tail(strsplit(r9b$log, "\n")[[1]], 5))
if (r9b$ok) {
  ## Note: "region" legitimately appears in this run's draft TWICE over: as
  ## part of the supplied label ("WHO region") AND, unrelatedly, in the
  ## funnel-legend template's own fixed prose ("...the non-significant
  ## (white) region..." -- this is exactly the ordinary-English-word usage
  ## B1's fix must NOT flag). The actual leak this guards against is the
  ## subgroup-analysis sentence naming the RAW column instead of the label --
  ## check that specific sentence, not every occurrence of the word.
  alltxt9b <- paste(draft_text(r9b$dir, "results"), draft_text(r9b$dir, "methods"), draft_text(r9b$dir, "legends"))
  check("B1: 'WHO region' (the supplied label) appears in the draft", grepl("WHO region", alltxt9b))
  check("B1: the subgroup-analysis sentence names 'WHO region', not the raw column 'region'",
        grepl("Subgroup analysis by WHO region", draft_text(r9b$dir, "results")) &&
          !grepl("Subgroup analysis by region\\b", draft_text(r9b$dir, "results")))
  ## B2: bias_test_all.md must show REAL numbers, not "not estimable", once
  ## a subgroup-free refit is used for the bias test (bug: metabias() on a
  ## fit carrying subgroup= is a NULL-p.value stub at ANY k).
  bt_txt <- paste(readLines(file.path(r9b$dir, "qc", "bias_test_all.md")), collapse = " ")
  check("B2: bias_test_all.md is NOT all 'not estimable' despite k=13 (>= k.min=10) with --subgroup",
        !grepl("Harbord: statistic=NA, P=not estimable", bt_txt))
  check("B2: bias_test_all.md Harbord P matches the spec's subgroup-free number (0.318)",
        grepl("Harbord: statistic=-1\\.0[0-9]*, P=0\\.3", bt_txt))
  ## B5: forest_main (collapsed) and forest_subgroup (broken out) must differ
  ## -- previously identical calls on the same subgroup-carrying fit produced
  ## byte-identical files whenever --report defaulted to random-only.
  fmain <- file.path(r9b$dir, "figures", "forest_main.png"); fsub <- file.path(r9b$dir, "figures", "forest_subgroup.png")
  check("B5: forest_main.png and forest_subgroup.png are NOT byte-identical",
        file.exists(fmain) && file.exists(fsub) &&
          !identical(tools::md5sum(fmain), tools::md5sum(fsub)))
  check("B5: no stderr MS_NOTE spam from the old forest_plot(preset='subgroup') sensitivity_overview path",
        !grepl("MS_NOTE: effect_table has no 'group' column", r9b$log))
  check("figures/sensitivity_overview.png produced (hand-rolled ggplot2 path)",
        file.exists(file.path(r9b$dir, "figures", "sensitivity_overview.png")))
}
## B5/MUST #10: run_meta.R must never call forest_plot(preset="subgroup") for
## sensitivity_overview -- that shared-layer preset hard-codes a "P for
## interaction" column header (forbidden vocabulary) and was the root cause
## of both the text.addline1/axis-overlap bug and the stderr MS_NOTE spam.
## Comment lines are excluded -- run_meta.R's own header comment on this
## rewrite legitimately DESCRIBES the removed forest_plot(preset="subgroup")
## call in prose (for future maintainers), which would otherwise false-
## positive an "it's still called" check that only ever meant to catch
## executable code.
runner_code_lines <- Filter(function(l) !grepl("^\\s*#", l), readLines(runner, warn = FALSE))
runner_code_txt <- paste(runner_code_lines, collapse = "\n")
check("run_meta.R no longer calls forest_plot(...preset = \"subgroup\"...) anywhere in executable code",
      !grepl("forest_plot\\([^)]*preset\\s*=\\s*\"subgroup\"", runner_code_txt))

cat("\n2d-iii. CLI: dat.bcg --adjust limit,copas (wave4 gate M5)\n")
r9c <- run("bcg_adjust", c("--data", shQuote(bcg_csv), "--design", "pairwise", "--input", "binary-2x2",
                           "--measure", "RR", "--outcome-label", "TB", "--group-e", "BCG", "--group-c", "Control",
                           "--adjust", "limit,copas"))
check("bcg_adjust (--adjust limit,copas) run completes", r9c$ok, utils::tail(strsplit(r9c$log, "\n")[[1]], 5))
if (r9c$ok) {
  senscsv9c <- utils::read.csv(file.path(r9c$dir, "qc", "sensitivity.csv"))
  copas_rows <- senscsv9c[senscsv9c$term == "Copas selection model", ]
  ## M5: previously $TE.slope (a 9-11 length vector over copas()'s own
  ## gamma-diagnostic grid) was recycled against a length-1 term, producing
  ## one row per gamma level, all identically labelled, with lo/hi hard-coded
  ## NA. $TE.adjust/$lower.adjust/$upper.adjust give the package's own single
  ## "Adjusted estimate" instead.
  check("M5: EXACTLY ONE 'Copas selection model' row (was 9-11 identical rows before the fix)", nrow(copas_rows) == 1)
  check("M5: the Copas row has a REAL confidence interval (was hard-coded NA before the fix)",
        nrow(copas_rows) == 1 && !is.na(copas_rows$ci_low[1]) && !is.na(copas_rows$ci_high[1]))
  check("M5: Copas adjusted RR is close to the package's own reported 0.4911 [0.3501; 0.6888]",
        nrow(copas_rows) == 1 && close_to(copas_rows$estimate[1], 0.4911, 1e-3))
  limit_rows <- senscsv9c[senscsv9c$term == "Limit meta-analysis (Rucker)", ]
  check("--adjust limit: exactly one 'Limit meta-analysis' row with a real CI", nrow(limit_rows) == 1 && !is.na(limit_rows$ci_low[1]))
}

cat("\n2e. CLI: rare event (ME-02), continuous SMD, generic HR\n")
r10 <- run("rare", c("--data", shQuote(rare_csv), "--design", "pairwise", "--input", "binary-2x2",
                     "--measure", "OR", "--outcome-label", "Rare event", "--group-e", "E", "--group-c", "C"))
check("rare run completes", r10$ok, utils::tail(strsplit(r10$log, "\n")[[1]], 5))
if (r10$ok) {
  check("ME-02 fired (event rate <1%)", qc_fired(r10$dir, "ME-02"))
  check("qc/rare_event_sensitivity.* produced", file.exists(file.path(r10$dir, "qc", "rare_event_sensitivity.csv")))
  re10 <- utils::read.csv(file.path(r10$dir, "qc", "rare_event_sensitivity.csv"))
  check("rare (OR): Table 8 has 4 DISTINCT rows (MH/MH-corrected/Peto/GLMM), not 2 identical MH rows",
        nrow(re10) == 4 && length(unique(round(re10$estimate, 6))) >= 3)
}

## wave4 gate B3: Peto/GLMM are odds-ratio-only in meta 8.5.0 (metabin errors
## for any sm= other than "OR") -- previously silently swallowed for any
## OTHER --measure (RR/RD), leaving only 2 identical MH rows while the
## Methods draft and ME-02 both still asserted the Peto analysis ran.
r10b <- run("rare_rr", c("--data", shQuote(rare_rr_csv), "--design", "pairwise", "--input", "binary-2x2",
                        "--measure", "RR", "--outcome-label", "Rare event", "--group-e", "E", "--group-c", "C"))
check("rare_rr (--measure RR) run completes", r10b$ok, utils::tail(strsplit(r10b$log, "\n")[[1]], 5))
if (r10b$ok) {
  re10b <- utils::read.csv(file.path(r10b$dir, "qc", "rare_event_sensitivity.csv"))
  check("B3: rare_rr (--measure RR) Table 8 STILL has 4 distinct rows incl. 'Peto odds ratio'/'GLMM odds ratio'",
        nrow(re10b) == 4 && any(grepl("^Peto odds ratio$", re10b$method)) && any(grepl("^GLMM odds ratio$", re10b$method)))
  mtxt10b <- draft_text(r10b$dir, "methods")
  check("B3: Methods correctly says the Peto analysis WAS computed (it succeeded)",
        grepl("the Peto one-step odds ratio was computed as an additional analysis", mtxt10b))
  check("B3: ME-02 message matches (does not claim success when it failed, and here it succeeded)",
        grepl("The Peto one-step odds ratio has been added as a parallel analysis", qc_text(r10b$dir)))
}

r11 <- run("cont_smd", c("--data", shQuote(fc_csv), "--design", "pairwise", "--input", "continuous",
                         "--measure", "SMD", "--outcome-label", "Symptom score", "--group-e", "Psychotherapy", "--group-c", "Control"))
check("cont_smd run completes", r11$ok, utils::tail(strsplit(r11$log, "\n")[[1]], 5))

r12 <- run("generic_hr", c("--data", shQuote(generic_csv), "--design", "pairwise", "--input", "generic",
                           "--measure", "HR", "--outcome-label", "Progression", "--group-e", "Exposed", "--group-c", "Unexposed"))
check("generic_hr run completes", r12$ok, utils::tail(strsplit(r12$log, "\n")[[1]], 5))
if (r12$ok) {
  check("generic_hr: no effect_table validation warning in the run log (optional --n column picked up)",
        !grepl("did not pass validate_effect_table", r12$log))
  et12 <- utils::read.csv(file.path(r12$dir, "tables", "effect_table.csv"))
  check("generic_hr: effect_table.csv primary row has non-NA n_unweighted", !is.na(et12$n_unweighted[1]))
}

## wave4 gate M1/M2: --input generic with NEITHER --group-e NOR --group-c
## must NOT hard-stop (an already-extracted table has no arms of its own to
## name -- SKILL.md calls this branch "the one most observational
## meta-analyses actually need"), and its headline sentence must never print
## a literal "NA events" (generic has no event-count column at all).
r12d <- run("generic_no_group_labels", c("--data", shQuote(generic_csv), "--design", "pairwise", "--input", "generic",
                                         "--measure", "HR", "--outcome-label", "All-cause mortality",
                                         "--exposure-label", "High dietary sodium"))
check("M1: generic run with NO --group-e/--group-c completes (was MS_MISSING_LABEL before the fix)",
      r12d$ok, utils::tail(strsplit(r12d$log, "\n")[[1]], 5))
if (r12d$ok) {
  rtxt12d <- draft_text(r12d$dir, "results")
  check("M2: results draft never prints the literal 'NA events'", !grepl("NA events", rtxt12d))
  check("M2: n_total is comma-formatted in prose (matches table formatting)", grepl("2,450 participants", rtxt12d))
  ltxt12d <- draft_text(r12d$dir, "legends")
  check("M1: Figure 1 legend omits the 'for X versus Y' clause when no group labels were supplied",
        !grepl(" for .* versus ", ltxt12d))
}

## wave4 gate B7: --measure OR absolute-effect events-per-1000 must convert
## OR to an implied RR (RR = OR/(1 - p0*(1-OR))) before applying the RR-only
## ARR formula -- applying the RR formula to a raw OR overstates the
## absolute benefit whenever the outcome is not rare.
r12e <- run("or8", c("--data", shQuote(or8_csv), "--design", "pairwise", "--input", "binary-2x2",
                     "--measure", "OR", "--outcome-label", "Event", "--group-e", "E", "--group-c", "C"))
check("or8 run completes", r12e$ok, utils::tail(strsplit(r12e$log, "\n")[[1]], 5))
if (r12e$ok) {
  rj12e <- j(r12e$dir)
  ae <- rj12e$absolute_effect
  expected_rr <- rj12e$estimate_random / (1 - ae$baseline * (1 - rj12e$estimate_random))
  expected_arr <- ae$baseline * (1 - expected_rr) * 1000
  check("B7: results.json absolute_effect$n matches the OR->RR-converted ARR formula (not the naive OR-as-RR one)",
        close_to(ae$n, expected_arr, 0.5))
  naive_arr <- ae$baseline * (1 - rj12e$estimate_random) * 1000
  check("B7: the corrected ARR is NOT the naive (OR treated as RR) number -- they differ by design on non-rare data",
        abs(ae$n - naive_arr) > 5)
}

r12b <- run("generic_asym", c("--data", shQuote(generic_asym_csv), "--design", "pairwise", "--input", "generic",
                              "--measure", "HR", "--outcome-label", "Progression", "--group-e", "Exposed", "--group-c", "Unexposed"))
check("generic_asym run completes", r12b$ok, utils::tail(strsplit(r12b$log, "\n")[[1]], 5))
if (r12b$ok) check("ME-17 fired (H10's log-CI asymmetry = 0.297 > 0.01)", qc_fired(r12b$dir, "ME-17"))

r12c <- run("loo_outlier", c("--data", shQuote(loo_outlier_csv), "--design", "pairwise", "--input", "binary-2x2",
                             "--measure", "OR", "--outcome-label", "Event", "--group-e", "E", "--group-c", "C"))
check("loo_outlier run completes", r12c$ok, utils::tail(strsplit(r12c$log, "\n")[[1]], 5))
if (r12c$ok) check("ME-16 fired (omitting 'B' changes the pooled OR by 22.0% > 20%)", qc_fired(r12c$dir, "ME-16"))

cat("\n3. CLI: single-arm proportions -- GLMM default, logit-IV, PFT, boundary, funnel refusal\n")
r13 <- run("prop_zero_glmm", c("--data", shQuote(prop_zero_csv), "--design", "single-arm", "--input", "single-arm",
                               "--measure", "PROP", "--outcome-label", "Complication rate"))
check("prop_zero_glmm run completes", r13$ok, utils::tail(strsplit(r13$log, "\n")[[1]], 5))
if (r13$ok) {
  rj <- j(r13$dir)
  check("results.json estimate_random = 0.025994 (GLMM default)", close_to(rj$estimate_random, 0.025994, 1e-4))
  check("ME-15 fired (GLMM)", qc_fired(r13$dir, "ME-15"))
  check("figures/forest_singlearm.png produced", file.exists(file.path(r13$dir, "figures", "forest_singlearm.png")))
  check("figures/forest_singlearm.pdf twin produced (wave4 gate M7)", file.exists(file.path(r13$dir, "figures", "forest_singlearm.pdf")))
  check_png_dir_opaque(r13$dir, "all single-arm PNG figures are opaque")
  check("no funnel_contour.png for single-arm design (never produced regardless of flags)",
        !file.exists(file.path(r13$dir, "figures", "funnel_contour.png")))
  ## wave4 gate M4: single-arm never produces forest_loo.png/sensitivity_overview.png
  ## (no comparable pooling-method sensitivity plot is defined for single-arm);
  ## the legend draft must not describe a figure that does not exist.
  check("M4: no figures/forest_loo.png for single-arm (never produced)", !file.exists(file.path(r13$dir, "figures", "forest_loo.png")))
  check("M4: no figures/sensitivity_overview.png for single-arm (never produced)", !file.exists(file.path(r13$dir, "figures", "sensitivity_overview.png")))
  check("M4: draft/meta_legends.md does NOT describe a leave-one-out FIGURE for single-arm (was present with no matching file before the fix)",
        !grepl("Leave-one-out sensitivity analysis", draft_text(r13$dir, "legends")))
  check("M4: tables/leave_one_out.md STILL produced for single-arm (the table, unlike the figure, is legitimate)",
        file.exists(file.path(r13$dir, "tables", "leave_one_out.csv")))
  loo_txt13 <- paste(readLines(file.path(r13$dir, "tables", "leave_one_out.md")), collapse = " ")
  check("single-arm leave-one-out reader table is percentage-scale with publication-facing headers", grepl("Pooled proportion \\(%\\)|Change from primary \\(%\\)", loo_txt13) && !grepl("estimate|ci_low|ci_high", loo_txt13))
  check("single-arm Results includes the default small-study-effects limitation", grepl("No funnel plot or formal small-study-effects test", draft_text(r13$dir, "results")))
  ## wave4 gate M6: the Primary sensitivity row's method label is read back
  ## off the fitted object (ML for the GLMM default), not the unused CLI
  ## --tau2 default ("reml"), so it no longer contradicts the Methods
  ## draft's own "estimated by maximum likelihood" sentence.
  senscsv13 <- utils::read.csv(file.path(r13$dir, "qc", "sensitivity.csv"))
  check("M6: single-arm Primary row reads 'ML' (from the fitted object), not the unused CLI default 'REML'",
        grepl("^Primary \\(random effects, ML,", senscsv13$term[1]))
  check("M6: Methods draft's own tau2-estimation sentence agrees (maximum likelihood)",
        grepl("estimated by maximum likelihood", draft_text(r13$dir, "methods")))
  ## minor: a literal "%%" reaching a deliverable (single-arg add() calls are
  ## literal text, never re-run through sprintf() -- "95%%" must be written
  ## as a single "%" or it survives verbatim into the Methods paragraph).
  check("minor: draft/meta_methods.md never contains a literal '%%' (single-arg add() is not sprintf'd)",
        !grepl("%%", draft_text(r13$dir, "methods")))
  check("minor: draft/meta_results.md never contains a literal '%%'",
        !grepl("%%", draft_text(r13$dir, "results")))
  check("minor: draft/meta_legends.md never contains a literal '%%'",
        !grepl("%%", draft_text(r13$dir, "legends")))
}

r14 <- run("prop_zero_logitiv", c("--data", shQuote(prop_zero_csv), "--design", "single-arm", "--input", "single-arm",
                                  "--measure", "PROP", "--outcome-label", "Complication rate", "--prop-transform", "logit-iv"))
check("prop_zero_logitiv run completes", r14$ok, utils::tail(strsplit(r14$log, "\n")[[1]], 5))
if (r14$ok) { rj <- j(r14$dir); check("results.json estimate_random = 0.038357 (logit-IV)", close_to(rj$estimate_random, 0.038357, 1e-4)) }

r15 <- run("prop_low_pft", c("--data", shQuote(prop_low_csv), "--design", "single-arm", "--input", "single-arm",
                             "--measure", "PROP", "--outcome-label", "Prevalence", "--prop-transform", "pft"))
check("prop_low_pft run completes", r15$ok, utils::tail(strsplit(r15$log, "\n")[[1]], 5))
if (r15$ok) {
  check("PFT forced footnote appears in draft (sec 11.4)", grepl("Freeman-Tukey double-arcsine", draft_text(r15$dir, "results")))
}

r16 <- run("prop_boundary", c("--data", shQuote(prop_boundary_csv), "--design", "single-arm", "--input", "single-arm",
                              "--measure", "PROP", "--outcome-label", "Response rate"))
check("prop_boundary run completes", r16$ok, utils::tail(strsplit(r16$log, "\n")[[1]], 5))
if (r16$ok) check("ME-13 fired (PROP_BOUNDARY, 4/6 at boundary)", qc_fired(r16$dir, "ME-13"))

r17 <- run("prop_all100", c("--data", shQuote(prop_all100_csv), "--design", "single-arm", "--input", "single-arm",
                            "--measure", "PROP", "--outcome-label", "Response rate"))
check("prop_all100 run completes", r17$ok, utils::tail(strsplit(r17$log, "\n")[[1]], 5))
if (r17$ok) {
  rj <- j(r17$dir)
  check("ME-13 fired (PROP_ALL100, all at boundary)", qc_fired(r17$dir, "ME-13"))
  check("CI width > 0.9 (optimizer-dependent point estimate NOT asserted)",
        (rj$ci_high_random - rj$ci_low_random) > 0.9)
}

r18 <- run("prop_plain_funnel", c("--data", shQuote(prop_plain_csv), "--design", "single-arm", "--input", "single-arm",
                                  "--measure", "PROP", "--outcome-label", "Prevalence", "--funnel"))
check("prop_plain_funnel run completes", r18$ok, utils::tail(strsplit(r18$log, "\n")[[1]], 5))
if (r18$ok) {
  check("ME-14 fired (funnel requested on single-arm)", qc_fired(r18$dir, "ME-14"))
  check("no funnel_contour.png produced despite --funnel", !file.exists(file.path(r18$dir, "figures", "funnel_contour.png")))
  check("fixed refusal sentence present in draft", grepl("deterministic function of the proportion and the sample size", draft_text(r18$dir, "results")))
}

# ============================================================ 4. --spec.yaml =
cat("\n4. --spec spec.yaml path (module-local reader)\n")
if (requireNamespace("yaml", quietly = TRUE)) {
  spec_path <- file.path(tmp, "spec.yaml")
  writeLines(c(
    sprintf("data: %s", gsub("\\\\", "/", fb_csv)),
    "meta_engine:",
    "  design: pairwise", "  input: binary-2x2", "  measure: OR",
    "  labels:", "    outcome: Death", "    group_e: Aspirin", "    group_c: Placebo",
    sprintf("  outdir: %s", gsub("\\\\", "/", file.path(tmp, "spec_out"))),
    "  prefix: sp"
  ), spec_path)
  old_wd <- getwd(); setwd(tmp)
  res_spec <- suppressWarnings(system2("Rscript", c(shQuote(runner), "--spec", "spec.yaml"), stdout = TRUE, stderr = TRUE))
  setwd(old_wd)
  ok_spec <- is.null(attr(res_spec, "status")) || attr(res_spec, "status") == 0
  check("run via --spec completes", ok_spec, utils::tail(res_spec, 5))
  if (ok_spec) check("--spec run produced results.json", file.exists(file.path(tmp, "spec_out", "results.json")))
} else {
  cat("  [skip] package 'yaml' not installed -- --spec path not exercised\n")
}

# ======================================================== 5. cumulative ====
cat("\n5. --cumulative (ME-R18)\n")
r19 <- run("bcg_cumulative", c("--data", shQuote(bcg_csv), "--design", "pairwise", "--input", "binary-2x2",
                               "--measure", "RR", "--outcome-label", "TB", "--group-e", "BCG", "--group-c", "Control",
                               "--cumulative"))
check("bcg_cumulative run completes", r19$ok, utils::tail(strsplit(r19$log, "\n")[[1]], 5))
if (r19$ok) {
  cc <- utils::read.csv(file.path(r19$dir, "tables", "cumulative.csv"))
  check("cumulative.csv rows == k (13)", nrow(cc) == 13)
  check("cumulative.csv no NA in TE", sum(is.na(cc$TE)) == 0)
  check("cumulative.csv has no weight column", !("w.random" %in% names(cc)))
}

# ======================================================== 6. QC completeness =
cat("\n6. qc/warnings.md covers all 23 ME codes on at least one run\n")
if (r1$ok) {
  qtxt <- qc_text(r1$dir)
  all22 <- all(vapply(sprintf("ME-%02d", 1:23), function(cd) grepl(cd, qtxt, fixed = TRUE), logical(1)))
  check("qc/warnings.md lists all 23 ME-xx codes", all22)
}

# ============================================ F4 audit regressions (D2/D6/D7/D13/D14) =
cat("\nF4. Audit fixes D2 / D6 / D7 / D13 / D14\n")

## ---- D2: single-arm leave-one-out must be back-transformed to the proportion scale
if (r13$ok) {
  loo13 <- utils::read.csv(file.path(r13$dir, "tables", "leave_one_out.csv"))
  check("D2: single-arm leave-one-out estimates and CI limits lie in [0, 1] (old code left them on the logit scale, e.g. -1.13)",
        nrow(loo13) > 0 && all(loo13$estimate >= 0 & loo13$estimate <= 1 & loo13$ci_low >= 0 & loo13$ci_high <= 1),
        paste(round(loo13$estimate, 4), collapse = ","))
}
f_plain_loo <- me_fit_prop(PROP_PLAIN, transform = "logit-glmm", prediction_ok = FALSE, pi_method = "HTS", level = 0.95)
loo_plain <- leave_one_out(f_plain_loo)
indep_loo <- vapply(seq_len(nrow(PROP_PLAIN)), function(i)
  stats::plogis(me_fit_prop(PROP_PLAIN[-i, ], transform = "logit-glmm", prediction_ok = FALSE, pi_method = "HTS", level = 0.95)$TE.random), numeric(1))
check("D2: leave_one_out() on a GLMM metaprop fit equals an independent refit without each study (proportion scale)",
      isTRUE(loo_plain$is_prop) && max(abs(loo_plain$table$estimate - indep_loo)) < 1e-3,
      sprintf("max abs diff %.2e", max(abs(loo_plain$table$estimate - indep_loo))))
check("D2: single-arm pct_change is computed on the proportion scale (< 100 percent)", is.finite(loo_plain$max_pct) && loo_plain$max_pct < 100,
      sprintf("max_pct=%.2f", loo_plain$max_pct))

if (r15$ok) {
  loo15 <- utils::read.csv(file.path(r15$dir, "tables", "leave_one_out.csv"))
  check("D2: PFT single-arm leave-one-out gives finite proportions in [0, 1] for EVERY omitted study (meta::backtransf is not vectorised for PFT)",
        nrow(loo15) > 1 && all(is.finite(loo15$estimate)) && all(loo15$estimate >= 0 & loo15$estimate <= 1), paste(round(loo15$estimate, 4), collapse = ","))
}

## ---- D13: difference measures -- change scaled by CI half-width; null-crossing flag per omitted study
MD5 <- data.frame(study = paste0("M", 1:5), TE = c(0.21, 0.19, 0.20, 0.205, 0.195), seTE = rep(0.215, 5))
f_md5 <- meta::metagen(TE = TE, seTE = seTE, studlab = study, data = MD5, sm = "MD", method.tau = "REML")
loo_md5 <- leave_one_out(f_md5)
hw5 <- (f_md5$upper.random - f_md5$lower.random) / 2
check("D13: MD leave-one-out change is scaled by the summary CI half-width, not |estimate|",
      identical(loo_md5$change_basis, "ci_half_width") &&
        all(abs(loo_md5$table$pct_change - 100 * abs(loo_md5$table$estimate - f_md5$TE.random) / hw5) < 1e-8))
full_sig5 <- f_md5$lower.random > 0 || f_md5$upper.random < 0
indep_sig5 <- vapply(seq_len(nrow(MD5)), function(i) {
  g <- meta::metagen(TE = TE, seTE = seTE, studlab = study, data = MD5[-i, ], sm = "MD", method.tau = "REML")
  (g$lower.random > 0 || g$upper.random < 0) != full_sig5
}, logical(1))
check("D13: per-omitted-study sig_changed flag matches independent refits and flags the CI that now crosses the null",
      any(loo_md5$table$sig_changed) && identical(unname(loo_md5$table$sig_changed), unname(indep_sig5)))
md5_csv <- write_csv(data.frame(study = MD5$study, te = MD5$TE, se_te = MD5$seTE), "md5_generic.csv")
r_d13 <- run("generic_md5", c("--data", shQuote(md5_csv), "--design", "pairwise", "--input", "generic",
                              "--measure", "MD", "--outcome-label", "Mean change", "--group-e", "Exposed", "--group-c", "Unexposed"))
check("D13: generic MD run completes", r_d13$ok, utils::tail(strsplit(r_d13$log, "\n")[[1]], 5))
if (r_d13$ok) {
  rtxt_d13 <- draft_text(r_d13$dir, "results")
  check("D13: Results does NOT claim 'direction and statistical significance ... unchanged' when a leave-one-out CI crosses the null",
        !grepl("were unchanged", rtxt_d13) && grepl("statistical significance \\(whether the confidence interval excluded the null value\\)", rtxt_d13))
  mtxt_d13 <- draft_text(r_d13$dir, "methods")
  check("D14: generic MD Methods does not apply log() to the recovered-SE formula", !grepl("log(upper limit)", mtxt_d13, fixed = TRUE) &&
          grepl("(upper limit - lower limit) / 3.92", mtxt_d13, fixed = TRUE))
}

## ---- D6: generic ratio input must use Egger (Harbord errors on metagen fits)
if (r12b$ok) {
  rj12b <- j(r12b$dir)
  check("D6: generic HR input (k = 10) reports a finite Egger P (Harbord used to give 'not estimable')",
        is.finite(rj12b$bias_default_p) && grepl("Egger", draft_text(r12b$dir, "results")) && !grepl("Harbord", draft_text(r12b$dir, "results")),
        sprintf("bias_default_p=%s", format(rj12b$bias_default_p)))
  check("D6: Methods names the test actually run (Egger), not Harbord", grepl("Egger", draft_text(r12b$dir, "methods")) && !grepl("Harbord", draft_text(r12b$dir, "methods")))
}

## ---- D7: single-arm Methods/legends follow --prop-transform
if (r15$ok) {
  m15 <- draft_text(r15$dir, "methods")
  check("D7: --prop-transform pft Methods names Freeman-Tukey and never the generalised linear mixed model",
        grepl("Freeman-Tukey", m15, fixed = TRUE) && !grepl("generalised linear mixed model", m15, fixed = TRUE) && !grepl("lme4", m15, fixed = TRUE))
  check("D7: --prop-transform pft Results does not call the primary Freeman-Tukey estimate a 'sensitivity analysis'",
        !grepl("As a sensitivity analysis the Freeman-Tukey", draft_text(r15$dir, "results"), fixed = TRUE))
  check("D7: --prop-transform pft figure legend does not describe a logistic regression or a GLMM-only weight remark",
        !grepl("logistic regression", draft_text(r15$dir, "legends"), fixed = TRUE) && !grepl("generalised linear mixed", draft_text(r15$dir, "legends"), fixed = TRUE))
}
if (r14$ok) {
  m14 <- draft_text(r14$dir, "methods")
  check("D7: --prop-transform logit-iv Methods says inverse-variance / REML and not the GLMM",
        grepl("inverse-variance", m14, fixed = TRUE) && grepl("REML|restricted maximum likelihood", m14) && !grepl("generalised linear mixed model", m14, fixed = TRUE))
}
if (r13$ok) check("D7: default (logit-glmm) Methods still describes the GLMM", grepl("generalised linear mixed model", draft_text(r13$dir, "methods"), fixed = TRUE))

## ---- D14: labels follow the pooling method actually used
if (r12$ok) {
  sens12 <- utils::read.csv(file.path(r12$dir, "qc", "sensitivity.csv"))
  check("D14: generic HR common-effect sensitivity row is labelled inverse-variance, not Mantel-Haenszel",
        any(grepl("Common effect \\(inverse-variance\\)", sens12$term)) && !any(grepl("Mantel-Haenszel", sens12$term)))
  check("D14: generic HR Methods does not claim a Mantel-Haenszel common-effect estimate", !grepl("Mantel-Haenszel", draft_text(r12$dir, "methods"), fixed = TRUE))
}
r_inv <- run("or8_inverse", c("--data", shQuote(or8_csv), "--design", "pairwise", "--input", "binary-2x2", "--pool-method", "inverse",
                              "--measure", "OR", "--outcome-label", "Event", "--group-e", "E", "--group-c", "C"))
check("D14: --pool-method inverse run completes", r_inv$ok, utils::tail(strsplit(r_inv$log, "\n")[[1]], 5))
if (r_inv$ok) {
  sens_inv <- utils::read.csv(file.path(r_inv$dir, "qc", "sensitivity.csv"))
  check("D14: --pool-method inverse row is labelled 'Common effect (inverse-variance)', not Mantel-Haenszel",
        any(grepl("Common effect \\(inverse-variance\\)", sens_inv$term)) && !any(grepl("Mantel-Haenszel", sens_inv$term)))
  check("D14: --pool-method inverse Methods names the inverse-variance common-effect method (no Mantel-Haenszel, no 'no continuity correction' MH claim)",
        grepl("inverse-variance method", draft_text(r_inv$dir, "methods"), fixed = TRUE) && !grepl("Mantel-Haenszel", draft_text(r_inv$dir, "methods"), fixed = TRUE))
}
r_ah <- run("sparse_addhalf", c("--data", shQuote(sparse_csv), "--design", "pairwise", "--input", "binary-2x2",
                                "--measure", "OR", "--outcome-label", "Event", "--group-e", "E", "--group-c", "C", "--zero-cell", "add-half"))
check("D14: --zero-cell add-half run completes", r_ah$ok, utils::tail(strsplit(r_ah$log, "\n")[[1]], 5))
if (r_ah$ok) {
  m_ah <- draft_text(r_ah$dir, "methods")
  check("D14: --zero-cell add-half Methods does NOT claim 'No continuity correction was applied' and states the 0.5 correction",
        !grepl("No continuity correction was applied", m_ah, fixed = TRUE) && grepl("continuity correction of 0.5", m_ah, fixed = TRUE))
}
if (r3$ok) check("D14: --zero-cell none Methods still says 'No continuity correction was applied'",
                 grepl("No continuity correction was applied", draft_text(r3$dir, "methods"), fixed = TRUE))
r_lim <- run("bcg_limit90", c("--data", shQuote(bcg_csv), "--design", "pairwise", "--input", "binary-2x2",
                              "--measure", "RR", "--outcome-label", "TB", "--group-e", "BCG", "--group-c", "Control",
                              "--adjust", "limit", "--level", "0.90"))
check("D14: --adjust limit --level 0.90 run completes", r_lim$ok, utils::tail(strsplit(r_lim$log, "\n")[[1]], 5))
if (r_lim$ok) {
  f_bcg90 <- meta::metabin(event.e = event_e, n.e = n_e, event.c = event_c, n.c = n_c, studlab = study, data = BCG, sm = "RR",
                           method = "MH", method.tau = "REML", level = 0.90, level.ma = 0.90)
  lim90 <- metasens::limitmeta(f_bcg90)
  z90 <- stats::qnorm(0.95)
  sens_lim <- utils::read.csv(file.path(r_lim$dir, "qc", "sensitivity.csv"))
  lrow <- sens_lim[sens_lim$term == "Limit meta-analysis (Rucker)", ]
  check("D14: limitmeta CI uses qnorm(1 - alpha/2) for --level 0.90 (not a hard-coded 1.96)",
        nrow(lrow) == 1 && close_to(lrow$ci_low[1], exp(lim90$TE.adjust - z90 * lim90$seTE.adjust), 1e-6) &&
          close_to(lrow$ci_high[1], exp(lim90$TE.adjust + z90 * lim90$seTE.adjust), 1e-6))
}

# =============================================================== 7. hygiene =
cat("\n7. Device / file hygiene from a neutral cwd\n")
neutral <- file.path(tmp, "neutral_cwd"); dir.create(neutral, showWarnings = FALSE)
before <- list.files(neutral, all.files = TRUE, no.. = TRUE)
old_wd <- getwd(); setwd(neutral)
r_neutral <- suppressWarnings(system2("Rscript", c(shQuote(runner), "--data", shQuote(fb_csv), "--design", "pairwise",
                                                   "--input", "binary-2x2", "--measure", "OR", "--outcome-label", "Death",
                                                   "--group-e", "A", "--group-c", "B", "--outdir", shQuote(file.path(neutral, "out"))),
                                      stdout = TRUE, stderr = TRUE))
setwd(old_wd)
after <- setdiff(list.files(neutral, all.files = TRUE, no.. = TRUE), before)
check("run from a neutral empty cwd completes", is.null(attr(r_neutral, "status")) || attr(r_neutral, "status") == 0)
check("no stray files in the neutral cwd besides --outdir ('out')", identical(after, "out"), paste(after, collapse = ","))

# ======= WP-F3.5 --ci-level-input: the input CI level is honoured, ME-23 =====
cat("\nF3.5. derive_generic_te() honours the input CI level; ME-23 states a non-95 conversion\n")
d35 <- GENERIC_HR
t95 <- derive_generic_te(d35, "HR")
t99 <- derive_generic_te(d35, "HR", ci_level = 0.99)
t90 <- derive_generic_te(d35, "HR", ci_level = 0.90)
w35 <- log(d35$ci_high) - log(d35$ci_low)
check("default (0.95): seTE = log-width / (2 * 1.959964), unchanged", max(abs(t95$seTE - w35 / (2 * stats::qnorm(0.975)))) < 1e-12)
check("ci_level 0.99: seTE = log-width / (2 * qnorm(0.995)) -- the old code divided by 3.92 whatever the level",
      max(abs(t99$seTE - w35 / (2 * stats::qnorm(0.995)))) < 1e-12)
check("ci_level 0.90: seTE = log-width / (2 * qnorm(0.95))", max(abs(t90$seTE - w35 / (2 * stats::qnorm(0.95)))) < 1e-12)
check("a 99% interval gives a SMALLER standard error than the same numbers read as a 95% interval (ratio 1.96/2.576)",
      abs(mean(t99$seTE / t95$seTE) - stats::qnorm(0.975) / stats::qnorm(0.995)) < 1e-12)
check("an out-of-range --ci-level-input is refused with MS_INVALID_PARAMETER",
      grepl("MS_INVALID_PARAMETER", tryCatch(derive_generic_te(d35, "HR", ci_level = 95), error = function(e) conditionMessage(e)), fixed = TRUE))
r35 <- run("generic_ci99", c("--data", shQuote(generic_csv), "--design", "pairwise", "--input", "generic", "--measure", "HR",
                             "--outcome-label", "Progression", "--group-e", "Exposed", "--group-c", "Unexposed",
                             "--ci-level-input", "0.99"))
check("generic run with --ci-level-input 0.99 completes", r35$ok, utils::tail(strsplit(r35$log, "\n")[[1]], 5))
if (r35$ok && r12$ok) {
  check("ME-23 fires for a non-95 input level and names the level", qc_fired(r35$dir, "ME-23") && grepl("99% intervals", qc_text(r35$dir), fixed = TRUE))
  check("ME-23 does NOT fire at the default 95% input level", !qc_fired(r12$dir, "ME-23"))
  es35 <- utils::read.csv(file.path(r35$dir, "tables", "effect_table.csv"), stringsAsFactors = FALSE)
  es12 <- utils::read.csv(file.path(r12$dir, "tables", "effect_table.csv"), stringsAsFactors = FALSE)
  check("the pooled interval actually changes when the same table is declared 99% (the derived SEs are not the 95% ones; the random-effects width can move either way because tau-squared re-estimates)",
        abs((es35$ci_high[1] - es35$ci_low[1]) - (es12$ci_high[1] - es12$ci_low[1])) > 1e-6,
        sprintf("width 99%%-declared %.4f vs 95%%-declared %.4f", es35$ci_high[1] - es35$ci_low[1], es12$ci_high[1] - es12$ci_low[1]))
  sp35 <- file.path(r35$dir, "provenance", "spec_used.yaml")
  check("spec_used.yaml records ci_level_input (replayable)", file.exists(sp35) && any(grepl("ci_level_input: 0.99", readLines(sp35, warn = FALSE), fixed = TRUE)))
}
r35b <- run("ci_level_input_binary", c("--data", shQuote(or8_csv), "--design", "pairwise", "--input", "binary-2x2", "--measure", "OR",
                                       "--outcome-label", "Death", "--group-e", "A", "--group-c", "B", "--ci-level-input", "0.99"))
check("--ci-level-input with a non-generic input is refused (nothing to convert), not silently ignored",
      !r35b$ok && grepl("MS_INVALID_PARAMETER", r35b$log, fixed = TRUE))

# ------------------------------------------------------------------ done -----
cat("\n")
check("no stray Rplots.pdf left in the working directory", !file.exists("Rplots.pdf"))
check("no stray .RData/.Rhistory left in the working directory",
      !file.exists(".RData") && !file.exists(".Rhistory"))

if (length(fails)) {
  cat(sprintf("\nFAILED %d check(s):\n  - %s\n", length(fails), paste(fails, collapse = "\n  - ")))
  quit(status = 1)
}
cat(sprintf("\nALL CHECKS PASSED\n"))
quit(status = 0)

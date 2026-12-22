#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise run_longitudinal.R end to end (trial MMRM,
# cohort LMM factor/continuous, GEE continuous/binary, svyglm, the LC-01..
# LC-10 guardrails, and every documented engine landmine's guard) and check
# the invariants that must hold regardless of the data.
#
#   Rscript tests/run_smoke_test.R
#
# All test data is synthetic and generated in-process (no bundled file, no
# network) -- matching assoc-workflow/rcs-analysis's own smoke test
# convention. Runnable from ANY working directory (CONVENTIONS.md's graphics
# hygiene rule 3: cwd independence + no stray Rplots.pdf). Exits non-zero if
# any check fails.

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
runner <- normalizePath(file.path(here, "..", "scripts", "run_longitudinal.R"), mustWork = TRUE)
rscript_bin <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
if (!file.exists(rscript_bin)) stop(sprintf("Rscript executable not found: %s", rscript_bin))
tmp <- file.path(tempdir(), "longitudinal_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
fails <- character(0)
n_checks <- 0L
check <- function(label, ok, detail = "") {
  n_checks <<- n_checks + 1L
  detail <- paste(detail, collapse = " | ")
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}

# --------------------------------------------------------------- 0. ASCII ----
cat("0. Every shipped .R file is pure ASCII (CONVENTIONS.md rule 2)\n")
r_files <- list.files(file.path(here, "..", "scripts"), pattern = "\\.R$", full.names = TRUE)
for (f in r_files) {
  b <- readBin(f, "raw", file.info(f)$size)
  check(sprintf("%s has no non-ASCII bytes", basename(f)), sum(b > as.raw(127)) == 0)
}

# ------------------------------------------------------------------- data ----
set.seed(20250813)

make_trial <- function(n_per_arm = 60) {
  id <- seq_len(2 * n_per_arm)
  grp <- rep(c("Placebo", "Active"), each = n_per_arm)
  base <- stats::rnorm(2 * n_per_arm, 40, 6)
  ri <- stats::rnorm(2 * n_per_arm, 0, 8)
  visits <- c(4, 8, 12, 16)
  rows <- list()
  for (i in seq_along(id)) {
    dropped <- FALSE
    for (v in visits) {
      if (dropped) next
      truetrt <- ifelse(grp[i] == "Active", -0.2 * v, 0)
      y <- base[i] + ri[i] + truetrt + stats::rnorm(1, 0, 6)
      site <- sample(c("A", "B", "C"), 1)
      rows[[length(rows) + 1]] <- data.frame(usubjid = id[i], trt = grp[i], visit = v, base = base[i], site = site, y = y)
      if (stats::runif(1) < stats::plogis(-3.4 + 0.11 * (y - 40))) dropped <- TRUE
    }
  }
  do.call(rbind, rows)
}
trial_csv <- file.path(tmp, "trial.csv")
utils::write.csv(make_trial(), trial_csv, row.names = FALSE)

make_cohort <- function(n = 80, degenerate_slope = FALSE) {
  id <- seq_len(n)
  grp <- rep(c("Male", "Female"), length.out = n)
  ri <- stats::rnorm(n, 0, 3)
  rslope <- if (degenerate_slope) rep(0, n) else stats::rnorm(n, 0, 0.3)
  ages <- c(8, 10, 12, 14)
  rows <- list()
  resid_sd <- if (degenerate_slope) 0.01 else 1.5
  for (i in seq_along(id)) {
    for (a in ages) {
      y <- 20 + ri[i] + (0.5 + rslope[i]) * a + ifelse(grp[i] == "Male", 0.3 * a, 0) + stats::rnorm(1, 0, resid_sd)
      rows[[length(rows) + 1]] <- data.frame(id = id[i], sex = grp[i], age = a, y = y)
    }
  }
  do.call(rbind, rows)
}
cohort_csv <- file.path(tmp, "cohort.csv")
utils::write.csv(make_cohort(), cohort_csv, row.names = FALSE)
cohort_degen_csv <- file.path(tmp, "cohort_degenerate.csv")
utils::write.csv(make_cohort(n = 40, degenerate_slope = TRUE), cohort_degen_csv, row.names = FALSE)
cohort_k2_csv <- file.path(tmp, "cohort_k2.csv")
d_k2 <- utils::read.csv(cohort_csv); d_k2 <- d_k2[d_k2$age %in% c(8, 10), ]
utils::write.csv(d_k2, cohort_k2_csv, row.names = FALSE)
cross_sectional_csv <- file.path(tmp, "cross_sectional.csv")
d_cs <- utils::read.csv(trial_csv); d_cs <- d_cs[!duplicated(d_cs$usubjid), ]
utils::write.csv(d_cs, cross_sectional_csv, row.names = FALSE)

make_gee_binary <- function(n = 50, nonmonotone = FALSE) {
  id <- rep(seq_len(n), each = 4); visit <- rep(1:4, n)
  grp <- rep(sample(c("A", "B"), n, replace = TRUE), each = 4)
  y <- stats::rbinom(n * 4, 1, stats::plogis(-0.5 + 0.3 * (grp == "B") + 0.1 * visit))
  d <- data.frame(id = id, visit = visit, grp = grp, y = y)
  if (nonmonotone) {
    drop_ids <- sample(unique(d$id), floor(n / 3))
    d <- d[!(d$id %in% drop_ids & d$visit == 2), ]
  }
  d
}
gee_bin_csv <- file.path(tmp, "gee_binary.csv")
utils::write.csv(make_gee_binary(), gee_bin_csv, row.names = FALSE)
gee_nonmono_csv <- file.path(tmp, "gee_nonmonotone.csv")
utils::write.csv(make_gee_binary(nonmonotone = TRUE), gee_nonmono_csv, row.names = FALSE)
gee_small_csv <- file.path(tmp, "gee_small.csv")
d_small <- utils::read.csv(gee_bin_csv); d_small <- d_small[d_small$id <= 25, ]
utils::write.csv(d_small, gee_small_csv, row.names = FALSE)

cohort_survey_csv <- file.path(tmp, "cohort_survey.csv")
d_sv <- utils::read.csv(cohort_csv)
uid <- unique(d_sv$id); w <- stats::setNames(stats::runif(length(uid), 0.5, 3), as.character(uid))
d_sv$wt <- as.numeric(w[as.character(d_sv$id)])
d_sv$strat <- sample(1:8, nrow(d_sv), replace = TRUE)
d_sv$psu <- sample(1:2, nrow(d_sv), replace = TRUE)
utils::write.csv(d_sv, cohort_survey_csv, row.names = FALSE)

# 6 strata x 2 PSU = 6 design df, fewer than this model's 8 parameters
# (sex * factor(age), 2x4 levels) -- must be rejected proactively, not
# silently return an all-"not estimable" draft (blocker: MS_DESIGN_DF_INSUFFICIENT).
cohort_survey_toofew_csv <- file.path(tmp, "cohort_survey_toofew.csv")
d_sv2 <- utils::read.csv(cohort_csv)
uid2 <- unique(d_sv2$id); w2 <- stats::setNames(stats::runif(length(uid2), 0.5, 3), as.character(uid2))
d_sv2$wt <- as.numeric(w2[as.character(d_sv2$id)])
d_sv2$strat <- sample(1:6, nrow(d_sv2), replace = TRUE)
d_sv2$psu <- sample(1:2, nrow(d_sv2), replace = TRUE)
utils::write.csv(d_sv2, cohort_survey_toofew_csv, row.names = FALSE)

# Same cohort generator, but with a non-numeric --subject id ("S001" style)
# instead of an integer -- the normal clinical case (usubjid/pid), and the
# exact shape that used to silently corrupt geepack's cluster map.
gee_char_id_csv <- file.path(tmp, "gee_char_id.csv")
d_char <- make_gee_binary(n = 60)
d_char$id <- sprintf("S%03d", d_char$id)
utils::write.csv(d_char, gee_char_id_csv, row.names = FALSE)

# A 3-arm trial (>2 groups) -- exercises the Tukey-default-adjust /
# wrong-timepoint-join defects, which are both inert with exactly 2 groups.
make_trial3 <- function(n_per_arm = 50) {
  id <- seq_len(3 * n_per_arm)
  grp <- rep(c("Placebo", "Active", "LowDose"), each = n_per_arm)
  base <- stats::rnorm(3 * n_per_arm, 40, 6)
  ri <- stats::rnorm(3 * n_per_arm, 0, 8)
  visits <- c(4, 8, 12, 16)
  eff <- c(Placebo = 0, Active = -0.35, LowDose = -0.15)
  rows <- list()
  for (i in seq_along(id)) {
    for (v in visits) {
      y <- base[i] + ri[i] + eff[[grp[i]]] * v + stats::rnorm(1, 0, 6)
      rows[[length(rows) + 1]] <- data.frame(usubjid = id[i], trt = grp[i], visit = v, base = base[i], y = y)
    }
  }
  do.call(rbind, rows)
}
trial3_csv <- file.path(tmp, "trial3.csv")
utils::write.csv(make_trial3(), trial3_csv, row.names = FALSE)

# Same cohort shape as make_cohort(), but --time is a non-numeric, non-
# alphabetically-sortable label ("Week 12" sorts before "Week 2"), with a
# genuine monotone-dropout pattern on the TRUE chronological order (some
# subjects miss only the last wave, Week 12) that a wrong (alphabetical)
# order would misclassify as non-monotone.
make_cohort_weeks <- function(n = 40) {
  dd <- make_cohort(n = n, degenerate_slope = FALSE)
  wk_map <- c(`8` = "Week 2", `10` = "Week 4", `12` = "Week 6", `14` = "Week 12")
  dd$week <- unname(wk_map[as.character(dd$age)])
  dd$age <- NULL
  drop_ids <- sample(unique(dd$id), floor(n / 3))
  dd <- dd[!(dd$id %in% drop_ids & dd$week == "Week 12"), ]
  dd
}
cohort_weeks_csv <- file.path(tmp, "cohort_weeks.csv")
utils::write.csv(make_cohort_weeks(), cohort_weeks_csv, row.names = FALSE)

# No per-subject random effect at all (true between-subject intercept
# variance is exactly 0), --time-type FACTOR (the default) so --random-
# effects auto picks "intercept" directly -- fit_cohort_lmm()'s primary
# (1 | id) branch, never the (1+t|id) fallback chain. Reproduces blocker
# LC-03b: the rule used to require re_structure == "intercept_fallback" to
# even be ELIGIBLE to trigger, so a degenerate fit on this direct-intercept
# path could never be flagged, no matter how singular lme4 found it.
make_cohort_zero_ri <- function(n = 90) {
  id <- seq_len(n)
  grp <- rep(c("Male", "Female"), length.out = n)
  ages <- c(8, 10, 12, 14)
  rows <- list()
  for (i in seq_along(id)) {
    for (a in ages) {
      y <- 20 + 0.5 * a + ifelse(grp[i] == "Male", 0.3 * a, 0) + stats::rnorm(1, 0, 2)
      rows[[length(rows) + 1]] <- data.frame(id = id[i], sex = grp[i], age = a, y = y)
    }
  }
  do.call(rbind, rows)
}
cohort_zero_ri_csv <- file.path(tmp, "cohort_zero_ri.csv")
utils::write.csv(make_cohort_zero_ri(), cohort_zero_ri_csv, row.names = FALSE)

run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2(rscript_bin, c(shQuote(runner), args, "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status")
  list(ok = is.null(status) || status == 0, log = paste(res, collapse = "\n"), dir = out)
}
files_in <- function(dir) list.files(dir, recursive = TRUE)
jread <- function(dir, prefix) {
  f <- file.path(dir, paste0(prefix, "_results.json"))
  if (!file.exists(f) || !requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  jsonlite::fromJSON(f)
}
draft_text <- function(dir, prefix) {
  f <- file.path(dir, "draft", paste0(prefix, "_draft.md"))
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = " ")
}
qc_text <- function(dir, prefix) {
  f <- file.path(dir, "qc", paste0(prefix, "_warnings.md"))
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = " ")
}
read_csv2 <- function(dir, relpath) utils::read.csv(file.path(dir, relpath), stringsAsFactors = FALSE)
ci_ok <- function(et) {
  nn <- !is.na(et$ci_low) & !is.na(et$ci_high) & !is.na(et$estimate)
  all(et$ci_low[nn] - 1e-6 <= et$estimate[nn] & et$estimate[nn] <= et$ci_high[nn] + 1e-6)
}
pngs_are_opaque <- function(dir) {
  pngs <- list.files(file.path(dir, "figures"), pattern = "\\.png$", full.names = TRUE)
  if (!length(pngs)) return(list(ok = FALSE, detail = "no PNG figures emitted"))
  if (!requireNamespace("png", quietly = TRUE)) {
    return(list(ok = TRUE, detail = "SKIP: png package unavailable"))
  }
  transparent <- vapply(pngs, function(f) {
    image <- png::readPNG(f, native = FALSE)
    length(dim(image)) == 3L && dim(image)[3] >= 4L && any(image[, , 4] < 1 - 1e-8)
  }, logical(1))
  list(ok = !any(transparent), detail = if (any(transparent)) paste(basename(pngs[transparent]), collapse = ", ") else paste(basename(pngs), collapse = ", "))
}

# ---------------------------------------------------- 1. trial MMRM + ANCOVA -
cat("1. Trial MMRM, ANCOVA baseline handling\n")
r1 <- run("trial", c("--data", shQuote(trial_csv), "--design", "trial", "--outcome", "y",
                     "--subject", "usubjid", "--time", "visit", "--group", "trt",
                     "--baseline", "base", "--baseline-handling", "ancova",
                     "--multiplicity", "bonferroni", "--group-ref", "Placebo",
                     "--covars", "site", "--prefix", "t1"))
check("runs without error", r1$ok, if (!r1$ok) utils::tail(strsplit(r1$log, "\n")[[1]], 8) else "")
if (r1$ok) {
  f <- files_in(r1$dir)
  for (want in c("tables/t1_emm_by_timepoint.csv", "tables/t1_emm_by_timepoint.md",
                 "tables/t1_differences_by_timepoint.csv", "tables/t1_differences_by_timepoint.md",
                 "tables/t1_interaction_test.csv", "figures/t1_emm_trajectory.png",
                 "figures/t1_emm_trajectory.pdf", "draft/t1_draft.md", "qc/t1_warnings.md",
                 "qc/t1_warnings.csv", "qc/t1_convergence.md", "provenance/t1_spec_used.yaml",
                 "provenance/session_info.txt", "t1_results.json")) {
    check(sprintf("produced %s", want), want %in% f)
  }
  png_opacity <- pngs_are_opaque(r1$dir)
  check("every emitted PNG has an opaque background", png_opacity$ok, png_opacity$detail)
  dt1 <- read_csv2(r1$dir, file.path("tables", "t1_differences_by_timepoint.csv"))
  check("differences table has 4 rows (one per timepoint)", nrow(dt1) == 4)
  check("CI never inverted (ci_low <= estimate <= ci_high)", ci_ok(dt1))
  check("p_adjusted is BH-consistent with bonferroni: p_adj == pmin(1, p_raw*4)",
        isTRUE(all.equal(dt1$p_adjusted, pmin(1, dt1$p_value * 4), tolerance = 1e-6)),
        paste(sprintf("%.4f vs %.4f", dt1$p_adjusted, pmin(1, dt1$p_value * 4)), collapse = "; "))
  check("effect_type is mean_diff (continuous outcome)", all(dt1$effect_type == "mean_diff"))
  emm1 <- read_csv2(r1$dir, file.path("tables", "t1_emm_by_timepoint.csv"))
  check("EMM table has 8 rows (2 groups x 4 timepoints)", nrow(emm1) == 8)
  check("EMM table CI never inverted", ci_ok(emm1))
  dtxt1 <- draft_text(r1$dir, "t1")
  check("draft has a Methods and a Results section", grepl("## Methods", dtxt1) && grepl("## Results", dtxt1))
  check("draft never prints 'P = 0.000'", !grepl("P = 0\\.000", dtxt1))
  check("draft never prints 'P = <'", !grepl("P = <", dtxt1, fixed = TRUE))
  check("Methods states the 7-component MMRM recipe (baseline-by-time mentioned)", grepl("interaction with visit", dtxt1))
  check("Methods states the --covars adjustment set (major finding: covariates were fitted but never mentioned in prose)",
        grepl("adjusted for site", dtxt1, fixed = TRUE))
  int1 <- paste(readLines(file.path(r1$dir, "tables", "t1_interaction_test.md"), warn = FALSE), collapse = " ")
  check("Table 3 (interaction test) goes through the AMA renderer -- no raw scientific-notation numbers",
        !grepl("[0-9]e[-+][0-9]", int1))
  # -- blocker fix: Methods no longer names the internal covariance CODE --
  check("Methods states the covariance structure in reader-facing English ('unstructured'), not the internal code 'us'",
        grepl("unstructured covariance structure", dtxt1, fixed = TRUE) && !grepl("using a us covariance", dtxt1, fixed = TRUE))
  # -- blocker fix: Table 3 is filtered to Group/Time/interaction only, with
  #    df1/df2 as real columns, and the nuisance covariate rows (base, site,
  #    visit:base) that leaked into the reader-facing md are gone (still in
  #    the csv) --
  check("Table 3 md is filtered to Group/Time/Group x time interaction (no raw model-term/covariate rows)",
        grepl("Group x time interaction", int1, fixed = TRUE) &&
          !grepl("\\bbase\\b", int1) && !grepl("\\bsite\\b", int1) && !grepl("\\.lc_time_c\\b", int1))
  check("Table 3 md carries real df1/df2 columns (not just a Notes-column F(df1,df2) string)",
        grepl("df1", int1, fixed = TRUE) && grepl("df2", int1, fixed = TRUE))
  int1_csv <- read_csv2(r1$dir, file.path("tables", "t1_interaction_test.csv"))
  check("Table 3's full nuisance-covariate term set (base, site) is still in the CSV even though filtered out of the md",
        all(c("base", "site") %in% int1_csv$term))
  check("Table 3 csv carries a df1 column (previously only inside the Notes text)", "df1" %in% names(int1_csv))
  # -- major fix: Table 1 (EMM) gets an SE column (to match the figure's and
  #    legend's +/- SE) and drops the always-empty P column --
  emm1_md <- paste(readLines(file.path(r1$dir, "tables", "t1_emm_by_timepoint.md"), warn = FALSE), collapse = " ")
  check("Table 1 md has an SE column", grepl("(SE)", emm1_md, fixed = TRUE))
  check("Table 1 md has no P-value column (an EMM/level row has no p_value to report)",
        !grepl("\\*P\\*", emm1_md) && !grepl("\\bP value\\b", emm1_md))
  check("Table 1 CI cells show bounds only, without repeating the EMM already shown in the EMM (SE) column",
        grepl(" to ", emm1_md, fixed = TRUE) &&
          !grepl("\\([0-9]+\\.[0-9]+, [0-9]+\\.[0-9]+\\)", emm1_md))
  emm1_csv2 <- read_csv2(r1$dir, file.path("tables", "t1_emm_by_timepoint.csv"))
  check("EMM csv carries an se column (previously computed but discarded)", "se" %in% names(emm1_csv2))
  # -- blocker fix: Table 2's estimate-column header is friendly text, not
  #    the raw internal schema token 'mean_diff' --
  diff1_md <- paste(readLines(file.path(r1$dir, "tables", "t1_differences_by_timepoint.md"), warn = FALSE), collapse = " ")
  check("Table 2 header reads 'Mean difference', not the raw schema token 'mean_diff'",
        grepl("Mean difference", diff1_md, fixed = TRUE) && !grepl("mean_diff (", diff1_md, fixed = TRUE))
  check("Table 2 is reader-facing: no Model column or mmrm_primary analysis ID leaks into the Markdown table",
        !grepl("| Model |", diff1_md, fixed = TRUE) && !grepl("mmrm_primary", diff1_md, fixed = TRUE))
  check("Methods uses publication prose for the shared-model calculation, without package, local-path, or QA language",
        grepl("same fitted model using the prespecified degrees-of-freedom method", dtxt1, fixed = TRUE) &&
          !grepl("emmeans::", dtxt1, fixed = TRUE) && !grepl("P2 sec", dtxt1, fixed = TRUE) &&
          !grepl("tables/*_differences_by_timepoint.csv", dtxt1, fixed = TRUE) &&
          !grepl("cannot silently disagree", dtxt1, fixed = TRUE))
  # -- minor fix: console never prints the banned "P = 0.0000" form (the
  #    written deliverables already correctly said "P < 0.001") --
  check("console interaction-P line uses '< 0.001' / a real number, never the banned 'P = 0.0000' form",
        !grepl("P = 0\\.0000", r1$log))
}

# ------------------------------------------------------- 2. cohort factor ----
cat("\n2. Cohort LMM, factor time (random intercept default)\n")
r2 <- run("cohort_f", c("--data", shQuote(cohort_csv), "--design", "cohort", "--outcome", "y",
                        "--subject", "id", "--time", "age", "--group", "sex",
                        "--time-type", "factor", "--prefix", "c2"))
check("runs without error", r2$ok, if (!r2$ok) utils::tail(strsplit(r2$log, "\n")[[1]], 8) else "")
if (r2$ok) {
  j2 <- jread(r2$dir, "c2")
  if (!is.null(j2)) check("design=cohort recorded", identical(j2$design, "cohort"))
  dt2 <- read_csv2(r2$dir, file.path("tables", "c2_differences_by_timepoint.csv"))
  check("CI never inverted", ci_ok(dt2))
  # Regression guard on the LC-01/baseline-clause fix: an ordinary cohort
  # (baseline_handling default "none" is EXPECTED and safe for a cohort,
  # unlike a trial) must NOT get the trial-only "Baseline was NOT included"
  # alarm sentence.
  dtxt2 <- draft_text(r2$dir, "c2")
  check("A cohort run (baseline_handling='none' is its normal default) does not get the trial-only naive-baseline warning sentence",
        !grepl("Baseline was NOT included as a covariate", dtxt2, fixed = TRUE))
  # -- minor fix: Table 2's footnote is no longer self-contradictory when
  #    --multiplicity none (the default) was used ("none (applied jointly
  #    ... never per-timepoint)" said both "none" and "applied" at once) --
  diff2_md <- paste(readLines(file.path(r2$dir, "tables", "c2_differences_by_timepoint.md"), warn = FALSE), collapse = " ")
  check("Table 2 footnote does not say 'none' and 'applied jointly ... never per-timepoint' in the same breath",
        !grepl("none (applied jointly", diff2_md, fixed = TRUE))
}

# ---------------------------------------------------- 3. cohort continuous ---
cat("\n3. Cohort LMM, continuous time (random slope auto)\n")
r3 <- run("cohort_c", c("--data", shQuote(cohort_csv), "--design", "cohort", "--outcome", "y",
                        "--subject", "id", "--time", "age", "--group", "sex",
                        "--time-type", "continuous", "--prefix", "c3"))
check("runs without error", r3$ok, if (!r3$ok) utils::tail(strsplit(r3$log, "\n")[[1]], 8) else "")
if (r3$ok) {
  check("slopes_by_group table produced (time-type continuous only)",
        "tables/c3_slopes_by_group.csv" %in% files_in(r3$dir))
  dt3 <- read_csv2(r3$dir, file.path("tables", "c3_differences_by_timepoint.csv"))
  check("EMM/diff still tabulated at the K observed timepoints even under continuous time", nrow(dt3) == 4)
  check("CI never inverted", ci_ok(dt3))
  # -- major fix: Table 6 now goes through render_effect_table_md() (2
  #    decimals, AMA-style P), and the primary continuous-time estimand
  #    (the slope DIFFERENCE) now reaches the drafted Results --
  slopes6_md <- paste(readLines(file.path(r3$dir, "tables", "c3_slopes_by_group.md"), warn = FALSE), collapse = " ")
  check("Table 6 has no raw 8-significant-figure estimate (e.g. '0.32180479')", !grepl("[0-9]\\.[0-9]{5,}", slopes6_md))
  check("Table 6 has no scientific-notation P value (e.g. '5.75177e-06')", !grepl("[0-9]e[-+][0-9]", slopes6_md))
  dtxt3 <- draft_text(r3$dir, "c3")
  check("Results states the slope DIFFERENCE for a continuous-time run (SKILL.md's own definition of --time-type continuous: 'how much faster did one group change')",
        grepl("slope difference", dtxt3, fixed = TRUE))
}

# ------------------------------------- 3b. C10: --df-method reaches lmer ----
cat("
3b. C10: --df-method really changes the lmer df (emmeans lmer.df), C11: baseline P per subject
")
# the trial fixture has informative dropout (unbalanced), where Kenward-Roger
# and Satterthwaite df genuinely differ; the old code ignored --df-method on
# the lmer route (emmeans defaulted to Kenward-Roger for both settings)
lmer_df_run <- function(nm, dfm) {
  r <- run(nm, c("--data", shQuote(trial_csv), "--design", "cohort", "--outcome", "y",
                 "--subject", "usubjid", "--time", "visit", "--group", "trt", "--engine", "lmer",
                 "--time-type", "factor", "--df-method", dfm, "--prefix", "d3"))
  spec <- if (r$ok) readLines(file.path(r$dir, "provenance", "d3_spec_used.yaml"), warn = FALSE) else character(0)
  dl <- grep("^# actual_df_values:", spec, value = TRUE)
  list(ok = r$ok, df = if (length(dl)) sub("^# actual_df_values: ", "", dl) else NA_character_,
       log = r$log)
}
dkr <- lmer_df_run("df_kr", "Kenward-Roger")
dsa <- lmer_df_run("df_sat", "Satterthwaite")
check("C10: lmer runs with --df-method Kenward-Roger and Satterthwaite", dkr$ok && dsa$ok,
      if (!dkr$ok) utils::tail(strsplit(dkr$log, "
")[[1]], 5) else if (!dsa$ok) utils::tail(strsplit(dsa$log, "
")[[1]], 5) else "")
check("C10: Kenward-Roger and Satterthwaite give DIFFERENT contrast df on the lmer route",
      !is.na(dkr$df) && !is.na(dsa$df) && !identical(dkr$df, dsa$df),
      sprintf("KR=%s | Satt=%s", dkr$df, dsa$df))
# C11: baseline imbalance P on one row per subject, not on all visit rows
d_tr <- utils::read.csv(trial_csv, stringsAsFactors = FALSE)
lc_env11 <- new.env()
sys.source(file.path(here, "..", "scripts", "longitudinal_core.R"), envir = lc_env11)
bi11 <- lc_env11$lc_baseline_imbalance(d_tr, "usubjid", "base", "trt")
d_tr1 <- d_tr[!duplicated(d_tr$usubjid), ]
p_subj <- stats::t.test(base ~ trt, data = d_tr1)$p.value
p_rows <- stats::t.test(base ~ trt, data = d_tr)$p.value
check("C11: baseline-imbalance P is computed on one row per subject (not pseudo-replicated over visits)",
      !is.null(bi11) && isTRUE(all.equal(bi11$p_value, p_subj)) && bi11$n_subjects == nrow(d_tr1) &&
        abs(bi11$p_value - p_rows) > 1e-6,
      sprintf("engine P=%.4g, per-subject P=%.4g, all-rows P=%.4g", bi11$p_value, p_subj, p_rows))

# ------------------------------------------------- 4. degenerate fallback ----
cat("\n4. Forced random-effects fallback -> UN gls sensitivity fit (rule LC-03/LC-03b)\n")
r4 <- run("degen", c("--data", shQuote(cohort_degen_csv), "--design", "cohort", "--outcome", "y",
                     "--subject", "id", "--time", "age", "--group", "sex",
                     "--time-type", "continuous", "--prefix", "d4"))
check("runs without error", r4$ok, if (!r4$ok) utils::tail(strsplit(r4$log, "\n")[[1]], 8) else "")
if (r4$ok) {
  conv4 <- paste(readLines(file.path(r4$dir, "qc", "d4_convergence.md"), warn = FALSE), collapse = " ")
  check("convergence log records the random-effects fallback chain", grepl("random effects", conv4))
  sens4_path <- file.path(r4$dir, "tables", "d4_engine_sensitivity.csv")
  if (file.exists(sens4_path)) {
    sens4 <- read_csv2(r4$dir, file.path("tables", "d4_engine_sensitivity.csv"))
    check("engine_sensitivity table includes a UN (gls) row when the fallback triggers",
          "gls_UN" %in% sens4$engine, paste(unique(sens4$engine), collapse = ","))
  } else {
    check("engine_sensitivity table produced when fallback/borderline-P triggers", FALSE, "file not found")
  }
}

# --------------------------------------------------------- 5. GEE binary -----
cat("\n5. GEE, binary outcome (population-averaged OR; response-scale EMM)\n")
r5 <- run("gee_bin", c("--data", shQuote(gee_bin_csv), "--design", "cohort", "--outcome", "y",
                       "--subject", "id", "--time", "visit", "--group", "grp",
                       "--outcome-type", "binary", "--engine", "gee", "--prefix", "g5"))
check("runs without error", r5$ok, if (!r5$ok) utils::tail(strsplit(r5$log, "\n")[[1]], 8) else "")
if (r5$ok) {
  emm5 <- read_csv2(r5$dir, file.path("tables", "g5_emm_by_timepoint.csv"))
  check("binary-outcome EMM is on the [0,1] probability scale, not raw log-odds",
        all(emm5$estimate >= 0 & emm5$estimate <= 1), paste(range(emm5$estimate), collapse = ","))
  dt5 <- read_csv2(r5$dir, file.path("tables", "g5_differences_by_timepoint.csv"))
  check("binary-outcome per-timepoint contrasts are effect_type OR", all(dt5$effect_type == "OR"))
  check("OR estimates are strictly positive (ratio scale)", all(dt5$estimate > 0))
  check("CI never inverted", ci_ok(dt5))
  dtxt5 <- draft_text(r5$dir, "g5")
  check("Methods states population-averaged for a GEE ratio outcome", grepl("population-averaged", dtxt5))
  # -- blocker fix: grammatically correct article + reader-facing label for
  #    the GEE working-correlation structure (was "A exchangeable working
  #    correlation structure was used") --
  check("Methods uses the grammatically correct article ('An exchangeable ...'), not 'A exchangeable ...'",
        grepl("An exchangeable working correlation structure was used", dtxt5, fixed = TRUE) &&
          !grepl("A exchangeable", dtxt5, fixed = TRUE))
  # -- minor fix: a ratio (OR/IRR) contrast is labelled with 'vs', not the
  #    difference operator '-' --
  check("A ratio-scale (OR) contrast term uses 'vs', not the difference operator ' - '",
        any(grepl(" vs ", dt5$term, fixed = TRUE)) && !any(grepl(" - ", dt5$term, fixed = TRUE)))
  check("Results prose for a ratio outcome also uses 'vs', not ' - '",
        grepl(" vs ", dtxt5, fixed = TRUE))
  # -- blocker fix: Table 2's footnote for a GEE run states the df method in
  #    reader-facing English, not the internal token 'robust_sandwich_or_CR2' --
  diff5_md <- paste(readLines(file.path(r5$dir, "tables", "g5_differences_by_timepoint.md"), warn = FALSE), collapse = " ")
  check("Table 2 footnote (GEE) never leaks the internal token 'robust_sandwich_or_CR2'",
        !grepl("robust_sandwich_or_CR2", diff5_md, fixed = TRUE))
}

# ---------------------------------------------- 6. GEE non-monotone guard ----
cat("\n6. GEE non-monotone missingness + corstr=unstructured is REJECTED, not crashed (rule LC-06)\n")
r6 <- run("gee_nonmono", c("--data", shQuote(gee_nonmono_csv), "--design", "cohort", "--outcome", "y",
                           "--subject", "id", "--time", "visit", "--group", "grp",
                           "--outcome-type", "binary", "--engine", "gee", "--gee-corstr", "unstructured", "--prefix", "nm"))
check("run is rejected (not a crash) with MS_INVALID_CORSTR", !r6$ok && grepl("MS_INVALID_CORSTR", r6$log))
check("the rejection message names the segfault risk, not just 'invalid'", grepl("segfault", r6$log))
# Same corstr, but exchangeable is fine on non-monotone data (no waves= issue).
r6b <- run("gee_nonmono_exch", c("--data", shQuote(gee_nonmono_csv), "--design", "cohort", "--outcome", "y",
                                 "--subject", "id", "--time", "visit", "--group", "grp",
                                 "--outcome-type", "binary", "--engine", "gee", "--gee-corstr", "exchangeable", "--prefix", "nm2"))
check("exchangeable corstr on the same non-monotone data runs fine", r6b$ok,
      if (!r6b$ok) utils::tail(strsplit(r6b$log, "\n")[[1]], 5) else "")

# ------------------------------------------------- 7. GEE small-cluster CR2 --
cat("\n7. GEE small cluster count (<40) -- CR2 informational table + honest LC-07 caveat\n")
r7 <- run("gee_small", c("--data", shQuote(gee_small_csv), "--design", "cohort", "--outcome", "y",
                         "--subject", "id", "--time", "visit", "--group", "grp",
                         "--outcome-type", "binary", "--engine", "gee", "--prefix", "sm7"))
check("runs without error", r7$ok, if (!r7$ok) utils::tail(strsplit(r7$log, "\n")[[1]], 8) else "")
if (r7$ok) {
  qc7 <- qc_text(r7$dir, "sm7")
  check("LC-07 triggers for <40 clusters", grepl("\\[TRIGGERED\\][^|]*\\*\\*LC-07\\*\\*", qc7))
  check("LC-07 is honest that CR2 is coefficient-level, not substituted into the primary table",
        grepl("does NOT yet propagate", qc7))
}

# ------------------------------------------------------------- 8. svyglm -----
cat("\n8. Weighted cohort -- forced to svyglm\n")
r8 <- run("svy", c("--data", shQuote(cohort_survey_csv), "--design", "cohort", "--outcome", "y",
                   "--subject", "id", "--time", "age", "--group", "sex",
                   "--weights", "wt", "--svy-strata", "strat", "--svy-psu", "psu", "--prefix", "sv8"))
check("runs without error", r8$ok, if (!r8$ok) utils::tail(strsplit(r8$log, "\n")[[1]], 8) else "")
if (r8$ok) {
  j8 <- jread(r8$dir, "sv8")
  if (!is.null(j8)) check("engine forced to svyglm", identical(j8$engine, "svyglm"))
  # -- blocker fix: Table 2's footnote for a svyglm run states the df method
  #    in reader-facing English, not the internal token 'design_df' --
  diff8_md <- paste(readLines(file.path(r8$dir, "tables", "sv8_differences_by_timepoint.md"), warn = FALSE), collapse = " ")
  check("Table 2 footnote (svyglm) never leaks the internal token 'design_df' as a bare word",
        !grepl("\\bdesign_df\\b", diff8_md))
}

# ------------------------------------------------------- 9. guardrails ------
cat("\n9. Required-parameter and structural guardrails\n")
r9 <- run("no_design", c("--data", shQuote(trial_csv), "--outcome", "y", "--subject", "usubjid",
                         "--time", "visit", "--group", "trt"))
check("missing --design is rejected with MS_MISSING_DESIGN", !r9$ok && grepl("MS_MISSING_DESIGN", r9$log))

r10 <- run("no_baseline_handling", c("--data", shQuote(trial_csv), "--design", "trial", "--outcome", "y",
                                     "--subject", "usubjid", "--time", "visit", "--group", "trt", "--baseline", "base"))
check("trial without --baseline-handling is rejected with MS_MISSING_BASELINE_HANDLING",
      !r10$ok && grepl("MS_MISSING_BASELINE_HANDLING", r10$log))

r11 <- run("cross_sectional", c("--data", shQuote(cross_sectional_csv), "--design", "trial", "--outcome", "y",
                                "--subject", "usubjid", "--time", "visit", "--group", "trt",
                                "--baseline", "base", "--baseline-handling", "ancova"))
check("data where every subject appears once is rejected with MS_NOT_LONGITUDINAL",
      !r11$ok && grepl("MS_NOT_LONGITUDINAL", r11$log))

r12 <- run("k2_slope", c("--data", shQuote(cohort_k2_csv), "--design", "cohort", "--outcome", "y",
                         "--subject", "id", "--time", "age", "--group", "sex",
                         "--time-type", "continuous", "--random-effects", "intercept_slope"))
check("K<=2 timepoints with an explicit random slope is rejected with MS_INVALID_RANDOM_EFFECTS",
      !r12$ok && grepl("MS_INVALID_RANDOM_EFFECTS", r12$log))

r13 <- run("clda", c("--data", shQuote(trial_csv), "--design", "trial", "--outcome", "y",
                     "--subject", "usubjid", "--time", "visit", "--group", "trt",
                     "--baseline", "base", "--baseline-handling", "clda"))
check("--baseline-handling clda is rejected as not-yet-implemented (not silently substituted)",
      !r13$ok && grepl("MS_NOT_IMPLEMENTED", r13$log))

r14 <- run("partial_survey", c("--data", shQuote(cohort_survey_csv), "--design", "cohort", "--outcome", "y",
                               "--subject", "id", "--time", "age", "--group", "sex", "--weights", "wt"))
check("partial survey declaration is rejected with MS_SURVEY_INCOMPLETE",
      !r14$ok && grepl("MS_SURVEY_INCOMPLETE", r14$log))

r14b <- run("lmer_binary", c("--data", shQuote(gee_bin_csv), "--design", "cohort", "--outcome", "y",
                             "--subject", "id", "--time", "visit", "--group", "grp",
                             "--outcome-type", "binary", "--engine", "lmer"))
check("--engine lmer with --outcome-type binary is refused, not silently fit as a linear-probability model",
      !r14b$ok && grepl("MS_NOT_IMPLEMENTED", r14b$log))

# --------------------------------------------------- 10. LC-01 blocking -----
cat("\n10. LC-01 blocks the draft for a naive (baseline-unadjusted) trial analysis; --force overrides\n")
r15 <- run("lc01_block", c("--data", shQuote(trial_csv), "--design", "trial", "--outcome", "y",
                           "--subject", "usubjid", "--time", "visit", "--group", "trt",
                           "--baseline", "base", "--baseline-handling", "none", "--prefix", "b15"))
check("run completes (a blocked draft is not a crash)", r15$ok)
if (r15$ok) {
  dt15 <- draft_text(r15$dir, "b15")
  check("draft was withheld", grepl("DRAFT WITHHELD", dt15))
  check("Methods was NOT produced when blocked", !grepl("## Methods", dt15))
  qc15 <- utils::read.csv(file.path(r15$dir, "qc", "b15_warnings.csv"))
  check("LC-01 is the blocking rule", any(qc15$id == "LC-01" & qc15$triggered & qc15$blocking))
}
r16 <- run("lc01_forced", c("--data", shQuote(trial_csv), "--design", "trial", "--outcome", "y",
                            "--subject", "usubjid", "--time", "visit", "--group", "trt",
                            "--baseline", "base", "--baseline-handling", "none", "--force", "--prefix", "f16"))
check("run completes with --force", r16$ok)
if (r16$ok) {
  dt16 <- draft_text(r16$dir, "f16")
  check("--force produces the Methods/Results despite the blocking rule", grepl("## Methods", dt16))
  spec16 <- readLines(file.path(r16$dir, "provenance", "f16_spec_used.yaml"), warn = FALSE)
  check("the override is recorded in provenance/", any(grepl("force_override_used: TRUE", spec16)))
  # -- major fix: a --force'd naive (baseline-unadjusted) trial Methods
  #    paragraph must say so explicitly -- previously indistinguishable from
  #    a correctly-specified ANCOVA MMRM (the baseline clause was emitted
  #    ONLY when baseline_handling == 'ancova', so its absence was silent) --
  check("forced draft states baseline was NOT used as a covariate (no longer silently indistinguishable from an ANCOVA MMRM)",
        grepl("Baseline was NOT included as a covariate", dt16, fixed = TRUE))
  # -- major fix: a --force'd draft that overrode a BLOCKING rule carries an
  #    explicit override banner, not just a line buried in provenance/ --
  check("forced draft carries an explicit QC OVERRIDE banner", grepl("QC OVERRIDE IN EFFECT", dt16, fixed = TRUE))
}

# ---------------------------------------------------------- 11. --spec ------
cat("\n11. --spec route (this module's own reader, not _shared/scripts/spec.R -- see run_longitudinal.R)\n")
spec_path <- file.path(tmp, "spec.yaml")
writeLines(c(
  sprintf("data: %s", gsub("\\\\", "/", basename(trial_csv))),
  # var: 'y' MUST be quoted -- YAML 1.1 parses a bare y/n (also yes/no/on/off/
  # true/false) as a boolean, not a string; this module's own --spec reader
  # catches an unquoted one with a clear MS_YAML_PARSE_ERROR rather than
  # silently carrying a TRUE forward (see run_longitudinal.R's .lc_str()).
  "outcome: {var: 'y', time: visit, subject: usubjid, type: continuous}",
  "exposure: {var: trt, ref: Placebo}",
  "longitudinal:",
  "  design: trial",
  "  baseline: base",
  "  baseline_handling: ancova",
  "output: {outdir: spec_out, prefix: sp, lang: en}"
), spec_path)
old_wd <- getwd(); setwd(tmp)
res_spec <- suppressWarnings(system2(rscript_bin, c(shQuote(runner), "--spec", "spec.yaml"), stdout = TRUE, stderr = TRUE))
setwd(old_wd)
ok_spec <- is.null(attr(res_spec, "status")) || attr(res_spec, "status") == 0
check("run via --spec completes", ok_spec, paste(utils::tail(res_spec, 6), collapse = " | "))
if (ok_spec) {
  check("--spec run produced the differences table", file.exists(file.path(tmp, "spec_out", "tables", "sp_differences_by_timepoint.csv")))
}

# --------------------------------------------------------------- 12. help ---
cat("\n12. --help / no-args\n")
help_out <- suppressWarnings(system2(rscript_bin, shQuote(runner), stdout = TRUE, stderr = TRUE))
check("no-args prints usage and exits 0", grepl("Longitudinal group x time workflow", paste(help_out, collapse = " ")))

# --------------------------------------------------------- 13. lang guard ---
cat("\n13. --lang guard (English-only house rule)\n")
r17 <- run("bad_lang", c("--data", shQuote(trial_csv), "--design", "trial", "--outcome", "y",
                         "--subject", "usubjid", "--time", "visit", "--group", "trt",
                         "--baseline", "base", "--baseline-handling", "ancova", "--lang", "cn"))
check("--lang cn is rejected (module is English-only)", !r17$ok && grepl("MS_INVALID_PARAMETER", r17$log))

# --------------------------------------- 14. non-numeric --subject id (GEE) --
cat("\n14. Non-numeric --subject id does not corrupt geepack's cluster map (blocker fix)\n")
r18 <- run("gee_char_id", c("--data", shQuote(gee_char_id_csv), "--design", "cohort", "--outcome", "y",
                            "--subject", "id", "--time", "visit", "--group", "grp",
                            "--outcome-type", "binary", "--engine", "gee", "--prefix", "ci18"))
check("runs without error on a character --subject id", r18$ok, if (!r18$ok) utils::tail(strsplit(r18$log, "\n")[[1]], 8) else "")
if (r18$ok) {
  dt18 <- read_csv2(r18$dir, file.path("tables", "ci18_differences_by_timepoint.csv"))
  check("no p_value is exactly 0 (the id-coercion failure's signature)",
        all(is.na(dt18$p_value) | dt18$p_value > 0), paste(dt18$p_value, collapse = ","))
  check("no contrast CI has zero width (the id-coercion failure's other signature)",
        all(is.na(dt18$ci_low) | (dt18$ci_high - dt18$ci_low) > 1e-6))
  check("CI never inverted", ci_ok(dt18))
}

# ------------------------------- 15. 3-arm multiplicity join + Tukey default -
cat("\n15. >2 groups: raw P/CI are not silently Tukey-adjusted, and adjusted P joins on (contrast, timepoint)\n")
r19 <- run("trial3", c("--data", shQuote(trial3_csv), "--design", "trial", "--outcome", "y",
                       "--subject", "usubjid", "--time", "visit", "--group", "trt",
                       "--baseline", "base", "--baseline-handling", "ancova",
                       "--multiplicity", "bonferroni", "--group-ref", "Placebo", "--prefix", "m19"))
check("runs without error (3 arms)", r19$ok, if (!r19$ok) utils::tail(strsplit(r19$log, "\n")[[1]], 8) else "")
if (r19$ok) {
  dt19 <- read_csv2(r19$dir, file.path("tables", "m19_differences_by_timepoint.csv"))
  check("12 rows (3 contrasts x 4 timepoints)", nrow(dt19) == 12)
  check("CI never inverted (raw P/CI were not silently Tukey-adjusted in a way that breaks self-consistency)", ci_ok(dt19))
  check("p_adjusted == pmin(1, p_value*12) for EVERY row -- only true if (a) p_value is truly unadjusted (not Tukey) and (b) the adjusted-P join is by (contrast, timepoint), not timepoint alone",
        isTRUE(all.equal(dt19$p_adjusted, pmin(1, dt19$p_value * 12), tolerance = 1e-5)),
        paste(sprintf("%.6f vs %.6f", dt19$p_adjusted, pmin(1, dt19$p_value * 12)), collapse = "; "))
}

# ------------------------------------------- 16. --alpha widens the CI ------
cat("\n16. --alpha actually widens the CI (not just its printed label), and LC-05 follows --alpha\n")
r20 <- run("alpha01", c("--data", shQuote(trial_csv), "--design", "trial", "--outcome", "y",
                        "--subject", "usubjid", "--time", "visit", "--group", "trt",
                        "--baseline", "base", "--baseline-handling", "ancova",
                        "--alpha", "0.01", "--prefix", "a20"))
check("runs without error", r20$ok, if (!r20$ok) utils::tail(strsplit(r20$log, "\n")[[1]], 8) else "")
if (r20$ok) {
  dt20 <- read_csv2(r20$dir, file.path("tables", "a20_differences_by_timepoint.csv"))
  check("ci_level column reflects --alpha (0.99), not a hard-coded 0.95", all(abs(dt20$ci_level - 0.99) < 1e-8))
  dt1_cmp <- read_csv2(r1$dir, file.path("tables", "t1_differences_by_timepoint.csv"))
  w20 <- dt20$ci_high - dt20$ci_low
  w1 <- dt1_cmp$ci_high - dt1_cmp$ci_low
  check("the 99% CI is actually WIDER than the default 95% CI on the same data (not just relabelled)",
        all(w20 > w1 - 1e-9), paste(sprintf("%.4f vs %.4f", w20, w1), collapse = "; "))
  dtxt20 <- draft_text(r20$dir, "a20")
  check("Methods' alpha statement and the 99% CI in Results agree (self-consistency)",
        grepl("P < 0.01", dtxt20, fixed = TRUE) && grepl("99% CI", dtxt20, fixed = TRUE))
}
# Direct unit check that rule LC-05's significance threshold is driven by
# --alpha, not hard-coded 0.05 (longitudinal_qc.R::run_qc()).
source(file.path(here, "..", "scripts", "longitudinal_qc.R"))
ctx_a <- list(design = "cohort", interaction_p = 0.07,
             diff_table = data.frame(p_value = c(0.03, 0.5)), alpha = 0.05)
ctx_b <- ctx_a; ctx_b$alpha <- 0.01
lc05_a <- run_qc(ctx_a); lc05_a <- lc05_a[lc05_a$id == "LC-05", ]
lc05_b <- run_qc(ctx_b); lc05_b <- lc05_b[lc05_b$id == "LC-05", ]
check("LC-05 triggers at alpha=0.05 (interaction P=0.07 not sig, one timepoint P=0.03 IS sig at 0.05)",
      isTRUE(lc05_a$triggered))
check("the SAME data does NOT trigger LC-05 at alpha=0.01 (P=0.03 is not < 0.01) -- proves alpha, not a hard-coded 0.05, drives this rule",
      !isTRUE(lc05_b$triggered))

# ----------------------------------- 17. --time-levels / non-numeric --time -
cat("\n17. Non-numeric --time requires --time-levels; supplying it fixes ordering and monotone detection\n")
r21 <- run("weeks_noorder", c("--data", shQuote(cohort_weeks_csv), "--design", "cohort", "--outcome", "y",
                              "--subject", "id", "--time", "week", "--group", "sex"))
check("a non-numeric, unordered --time with no --time-levels is REJECTED, not silently sorted alphabetically",
      !r21$ok && grepl("MS_TIME_ORDER_UNSPECIFIED", r21$log))

r22 <- run("weeks_ordered", c("--data", shQuote(cohort_weeks_csv), "--design", "cohort", "--outcome", "y",
                              "--subject", "id", "--time", "week", "--group", "sex",
                              "--time-levels", shQuote("Week 2,Week 4,Week 6,Week 12"), "--prefix", "wk22"))
check("the same data runs fine once --time-levels supplies the chronological order",
      r22$ok, if (!r22$ok) utils::tail(strsplit(r22$log, "\n")[[1]], 8) else "")
if (r22$ok) {
  j22 <- jread(r22$dir, "wk22")
  if (!is.null(j22)) check("monotone dropout is correctly detected once the true chronological order is known (old bug: false 'non-monotone' under alphabetical order)", isTRUE(j22$monotone))
  emm22 <- read_csv2(r22$dir, file.path("tables", "wk22_emm_by_timepoint.csv"))
  first_seen <- emm22$level[!duplicated(emm22$level)]
  check("the EMM table lists timepoints in the SUPPLIED chronological order, not alphabetical",
        identical(as.character(first_seen), c("Week 2", "Week 4", "Week 6", "Week 12")), paste(first_seen, collapse = ","))
}

# ------------------------ 18. GEE baseline handling matches the primary fit -
cat("\n18. fit_gee() includes the baseline covariate (rule LC-04 apples-to-apples fix)\n")
source(file.path(here, "..", "..", "_shared", "scripts", "effect_table.R"))
source(file.path(here, "..", "scripts", "longitudinal_core.R"))
trial_df23 <- utils::read.csv(trial_csv, stringsAsFactors = FALSE)
trial_df23$trt <- factor(trial_df23$trt)
prep23 <- prep_longitudinal(trial_df23, subject = "usubjid", time = "visit", outcome = "y",
                            group = "trt", baseline = "base")
gee23 <- fit_gee(prep23, corstr = "exchangeable", family = stats::gaussian())
check("fit_gee() includes the baseline covariate when the primary analysis is baseline-adjusted (previously omitted -- silently compared a baseline-adjusted MMRM against a baseline-UNadjusted GEE and called the difference an 'engine' difference)",
      "base" %in% names(stats::coef(gee23$model)), paste(names(stats::coef(gee23$model)), collapse = ","))

# --------------------------- 19. svyglm design-df-vs-parameters hard stop ---
cat("\n19. Complex survey design with fewer design df than model parameters is rejected, not silently non-estimable\n")
r24 <- run("svy_toofew_df", c("--data", shQuote(cohort_survey_toofew_csv), "--design", "cohort", "--outcome", "y",
                              "--subject", "id", "--time", "age", "--group", "sex",
                              "--weights", "wt", "--svy-strata", "strat", "--svy-psu", "psu", "--prefix", "sv24"))
check("6 strata x 2 PSU (6 design df) against an 8-parameter model is rejected with MS_DESIGN_DF_INSUFFICIENT, not a silent all-'not estimable' draft",
      !r24$ok && grepl("MS_DESIGN_DF_INSUFFICIENT", r24$log))
check("the 8-strata version (design df == n_params, the boundary case) still runs fine", r8$ok)

# ------------------------- 20. reader-facing labels, no raw engine tokens ---
cat("\n20. --outcome-label/--group-label/--time-label and no raw engine-vocabulary tokens in prose\n")
r25 <- run("cohort_labels", c("--data", shQuote(cohort_csv), "--design", "cohort", "--outcome", "y",
                              "--subject", "id", "--time", "age", "--group", "sex",
                              "--outcome-label", shQuote("Body weight (kg)"), "--group-label", shQuote("Sex"),
                              "--time-label", shQuote("Age (years)"), "--prefix", "lb25"))
check("run with label overrides succeeds", r25$ok, if (!r25$ok) utils::tail(strsplit(r25$log, "\n")[[1]], 8) else "")
if (r25$ok) {
  dtxt25 <- draft_text(r25$dir, "lb25")
  check("draft prose uses --outcome-label, not the raw column name", grepl("Body weight (kg)", dtxt25, fixed = TRUE))
  # -- major fix: --time-label is now actually used in Methods/Results prose
  #    (--help promised this; previously it reached only the figure's axis
  #    title, and Results read "At 1, ..." / "At 2, ..." with no unit) --
  check("--time-label ('Age (years)') now reaches Methods/Results prose, not just the figure axis",
        grepl("Age (years)", dtxt25, fixed = TRUE))
}
if (r5$ok) {
  dtxt5b <- draft_text(r5$dir, "g5")
  check("GEE Methods never leaks the internal df-method token 'robust_sandwich_or_CR2'", !grepl("robust_sandwich_or_CR2", dtxt5b, fixed = TRUE))
  check("GEE Methods does not claim a random intercept was fitted (major fix: design_para now branches on engine, not design)",
        !grepl("random intercept per subject", dtxt5b, fixed = TRUE))
}
if (r8$ok) {
  dtxt8b <- draft_text(r8$dir, "sv8")
  check("svyglm Methods never leaks the internal df-method token 'design_df'", !grepl("\\bdesign_df\\b", dtxt8b))
  check("svyglm Methods does not claim a random intercept was fitted", !grepl("random intercept per subject", dtxt8b, fixed = TRUE))
}

# --------------------------------- 21. LC-03b on the DEFAULT intercept path -
cat("\n21. LC-03b fires on a degenerate DEFAULT random-intercept fit (blocker fix)\n")
r26 <- run("zero_ri", c("--data", shQuote(cohort_zero_ri_csv), "--design", "cohort", "--outcome", "y",
                        "--subject", "id", "--time", "age", "--group", "sex",
                        "--time-type", "factor", "--prefix", "zr26"))
check("runs without error", r26$ok, if (!r26$ok) utils::tail(strsplit(r26$log, "\n")[[1]], 8) else "")
if (r26$ok) {
  conv26 <- paste(readLines(file.path(r26$dir, "qc", "zr26_convergence.md"), warn = FALSE), collapse = " ")
  is_degenerate_26 <- grepl("flagged degenerate[^:]*: TRUE", conv26)
  qc26 <- utils::read.csv(file.path(r26$dir, "qc", "zr26_warnings.csv"))
  lc03b_row <- qc26[qc26$id == "LC-03b", ]
  if (is_degenerate_26) {
    # This is the exact previously-impossible case: re_structure == "intercept"
    # (the DEFAULT path, never entered the (1+t|id) fallback chain at all),
    # yet the fit is degenerate -- LC-03b used to require
    # re_structure == "intercept_fallback" to even be eligible to trigger,
    # so this run's own qc/warnings.md used to say "Not triggered" while its
    # own qc/convergence.md said "flagged degenerate: TRUE" one file over.
    check("LC-03b TRIGGERS when the default random-intercept fit is degenerate (previously could never fire outside the fallback-chain path)",
          isTRUE(lc03b_row$triggered))
    dtxt26 <- draft_text(r26$dir, "zr26")
    check("Methods states the fit is flagged degenerate when it is (previously silent: 'a random intercept per subject' with no hint the variance is ~0)",
          grepl("flagged degenerate", dtxt26, fixed = TRUE))
  } else {
    # lme4's isSingular()/convergence flags are RNG/optimiser-sensitive at
    # the boundary; if this particular synthetic draw did not land on a
    # degenerate fit, at least confirm the two files remain consistent with
    # each other (the actual bug: they used to be able to disagree).
    check("qc/warnings.md and qc/convergence.md agree on whether the fit is degenerate",
          !isTRUE(lc03b_row$triggered))
  }
}

# --------------------- 22. every emitted spec_used.yaml replays (major fix) --
cat("\n22. --spec round-trip: --time-levels, the four *_label flags, and --alpha now survive a replay\n")
replay_spec <- function(name, src_dir, prefix) {
  spec_path <- file.path(src_dir, "provenance", paste0(prefix, "_spec_used.yaml"))
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2(rscript_bin, c(shQuote(runner), "--spec", shQuote(spec_path), "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status")
  list(ok = is.null(status) || status == 0, log = paste(res, collapse = "\n"), dir = out)
}
if (r22$ok) {
  # r22's own run needed --time-levels (a non-numeric, non-chronologically-
  # sorting --time); its spec_used.yaml previously could not be replayed at
  # all (MS_TIME_ORDER_UNSPECIFIED) because the writer never emitted
  # time_levels and the reader never looked for it.
  rp22 <- replay_spec("replay_wk22", r22$dir, "wk22")
  check("wk22's spec_used.yaml (needed --time-levels) now replays without MS_TIME_ORDER_UNSPECIFIED",
        rp22$ok, if (!rp22$ok) utils::tail(strsplit(rp22$log, "\n")[[1]], 8) else "")
  if (rp22$ok) {
    j22r <- jread(rp22$dir, "wk22")
    if (!is.null(j22r)) check("replayed run still detects monotone dropout under the correct chronological order",
                               isTRUE(j22r$monotone))
  }
}
if (r25$ok) {
  rp25 <- replay_spec("replay_lb25", r25$dir, "lb25")
  check("lb25's spec_used.yaml (used --outcome-label/--group-label/--time-label) now replays",
        rp25$ok, if (!rp25$ok) utils::tail(strsplit(rp25$log, "\n")[[1]], 8) else "")
  if (rp25$ok) {
    dtxt_rp25 <- draft_text(rp25$dir, "lb25")
    check("the replayed run's draft still uses the label 'Body weight (kg)', not the raw column name 'y' (previously the labels silently reverted on replay)",
          grepl("Body weight (kg)", dtxt_rp25, fixed = TRUE))
  }
}
if (r20$ok) {
  rp20 <- replay_spec("replay_a20", r20$dir, "a20")
  check("a20's spec_used.yaml (used --alpha 0.01) now replays",
        rp20$ok, if (!rp20$ok) utils::tail(strsplit(rp20$log, "\n")[[1]], 8) else "")
  if (rp20$ok) {
    dt_rp20 <- read_csv2(rp20$dir, file.path("tables", "a20_differences_by_timepoint.csv"))
    check("the replayed run's ci_level is still 0.99, not silently reverted to the default 0.95",
          nrow(dt_rp20) > 0 && all(abs(dt_rp20$ci_level - 0.99) < 1e-8))
  }
}

# ------------- 23. WP-F3.1 survey design built on the FULL rows, then subset ---
cat("\n23. fit_survey(): design built once on the full rows, analysis rows reached by subset() (WP-F3.1)\n")
suppressMessages(library(survey))
source(file.path(here, "..", "..", "_shared", "scripts", "survey_design.R"))
set.seed(11)
f31_n <- 240
f31_strat <- rep(1:10, each = 24); f31_psu <- rep(rep(1:3, each = 8), 10)
f31_sex <- rep(c("M", "F"), length.out = f31_n)
f31_rows <- do.call(rbind, lapply(seq_len(f31_n), function(i) data.frame(
  id = i, sex = f31_sex[i], strat = f31_strat[i], psu = f31_psu[i], wt = stats::runif(1, 0.5, 3),
  age = c(8, 10, 12, 14), y = 20 + 0.5 * c(8, 10, 12, 14) + stats::rnorm(1, 0, 3) + stats::rnorm(4, 0, 2))))
# strata 1 and 2 lose PSU 3 ENTIRELY through outcome missingness: the filtered
# rows no longer carry that PSU's bookkeeping.
f31_rows$y[f31_rows$strat %in% c(1, 2) & f31_rows$psu == 3] <- NA
f31_rows$sex <- factor(f31_rows$sex)
f31_prep <- prep_longitudinal(f31_rows, subject = "id", time = "age", outcome = "y", group = "sex")
check("prep_longitudinal() keeps the FULL rows (data_full) and an analysis flag (.lc_keep); prep$data is still the filtered set",
      is.data.frame(f31_prep$data_full) && nrow(f31_prep$data_full) == nrow(f31_rows) &&
        ".lc_keep" %in% names(f31_prep$data_full) && sum(f31_prep$data_full$.lc_keep) == nrow(f31_prep$data) &&
        nrow(f31_prep$data) < nrow(f31_rows))
f31_old_opt <- getOption("survey.lonely.psu")
f31_fit <- tryCatch(fit_survey(f31_prep, weights = "wt", svy_strata = "strat", svy_psu = "psu"), error = function(e) e)
check("thinned-PSU fixture (a PSU wholly dropped by missingness) runs", !inherits(f31_fit, "error"),
      if (inherits(f31_fit, "error")) conditionMessage(f31_fit) else "")
check("fit_survey() restores survey.lonely.psu on exit", identical(getOption("survey.lonely.psu"), f31_old_opt))
if (!inherits(f31_fit, "error")) {
  # reference: design on the full rows -> subset -> svyglm, built independently of fit_survey()
  f31_des_full <- build_design(f31_rows, weights = "wt", svy_strata = "strat", svy_psu = "psu")
  f31_des_dom <- subset(f31_des_full, !is.na(y))
  f31_ref <- withCallingHandlers(survey::svyglm(y ~ sex * factor(age), design = f31_des_dom), warning = function(w) invokeRestart("muffleWarning"))
  f31_se_new <- summary(f31_fit$model)$coefficients["sexM", "Std. Error"]
  f31_se_ref <- summary(f31_ref)$coefficients["sexM", "Std. Error"]
  check("fit_survey() SE equals the independent full-design + subset() reference", abs(f31_se_new - f31_se_ref) < 1e-8,
        sprintf("%.7f vs %.7f", f31_se_new, f31_se_ref))
  # old path (filter, then svydesign()) -- the defect: SE of the sexM main effect was 0.4546979 here, new is 0.4636697
  f31_old_des <- build_design(f31_prep$data, weights = "wt", svy_strata = "strat", svy_psu = "psu")
  f31_old <- survey::svyglm(y ~ sex * factor(age), design = f31_old_des)
  f31_se_old <- summary(f31_old)$coefficients["sexM", "Std. Error"]
  check("the filter-then-svydesign() path gives a different (understated) SE -- the regression would have FAILED before the fix",
        abs(f31_se_old - f31_se_new) / f31_se_new > 0.005, sprintf("old %.7f, new %.7f", f31_se_old, f31_se_new))
  check("design df is computed on the domain (PSU - strata of the analysis rows)", identical(as.numeric(f31_fit$design_df), 18))
}
# a stratum left with ONE PSU in the domain: lonely-PSU option comes from the attribute ("adjust"), not a crash
f31_rows2 <- f31_rows
f31_rows2$y[f31_rows2$strat == 3 & f31_rows2$psu %in% c(2, 3)] <- NA
options(survey.lonely.psu = "fail")
f31_prep2 <- prep_longitudinal(f31_rows2, subject = "id", time = "age", outcome = "y", group = "sex")
f31_fit2 <- tryCatch(fit_survey(f31_prep2, weights = "wt", svy_strata = "strat", svy_psu = "psu"), error = function(e) e)
check("a stratum reduced to a single PSU in the domain runs under the library's lonely-PSU default even when the session option is 'fail'",
      !inherits(f31_fit2, "error"), if (inherits(f31_fit2, "error")) conditionMessage(f31_fit2) else "")
check("the session survey.lonely.psu option is restored after the call", identical(getOption("survey.lonely.psu"), "fail"))
options(survey.lonely.psu = f31_old_opt)
# out-of-domain rows with no design information are dropped before the design is built (not a crash)
f31_rows3 <- f31_rows; f31_rows3$wt[is.na(f31_rows3$y)] <- NA
f31_prep3 <- prep_longitudinal(f31_rows3, subject = "id", time = "age", outcome = "y", group = "sex")
f31_fit3 <- tryCatch(fit_survey(f31_prep3, weights = "wt", svy_strata = "strat", svy_psu = "psu"), error = function(e) e)
check("out-of-domain rows with a missing weight do not break the design build", !inherits(f31_fit3, "error"),
      if (inherits(f31_fit3, "error")) conditionMessage(f31_fit3) else "")

# ------------------- 24. WP-N6 subject-specific GLMM route (--engine glmm) -----
cat("\n24. --engine glmm: subject-specific (conditional) OR / IRR for binary and count outcomes (WP-N6)\n")
source(file.path(here, "..", "scripts", "longitudinal_glmm.R"))
set.seed(240601)

# Random-intercept logistic data with a group x time effect. The TRUE
# conditional log-OR (group B vs A) at visit v is bg + bgt * (v - 1).
n24_bin <- function(n, sd_u = 1.5, K = 4, b0 = -0.8, bt = 0.2, bg = 0.4, bgt = 0.5) {
  id <- rep(seq_len(n), each = K); visit <- rep(seq_len(K), n)
  grp <- rep(rep(c("A", "B"), length.out = n), each = K)
  u <- rep(stats::rnorm(n, 0, sd_u), each = K)
  eta <- b0 + bt * (visit - 1) + (bg + bgt * (visit - 1)) * (grp == "B") + u
  data.frame(id = id, visit = visit, grp = grp, y = stats::rbinom(n * K, 1, stats::plogis(eta)))
}
# Count data with a log-exposure offset; TRUE IRR at visit v is exp(0.3 * (v - 1)).
n24_cnt <- function(n, K = 4, sd_u = 0.6, nb_size = NULL, with_offset = TRUE, b0 = -0.2) {
  id <- rep(seq_len(n), each = K); visit <- rep(seq_len(K), n)
  grp <- rep(rep(c("A", "B"), length.out = n), each = K)
  u <- rep(stats::rnorm(n, 0, sd_u), each = K)
  expo <- if (with_offset) stats::runif(n * K, 0.5, 2) else rep(1, n * K)
  mu <- exp(log(expo) + b0 + 0.1 * (visit - 1) + 0.3 * (grp == "B") * (visit - 1) + u)
  y <- if (is.null(nb_size)) stats::rpois(n * K, mu) else stats::rnbinom(n * K, mu = mu, size = nb_size)
  data.frame(id = id, visit = visit, grp = grp, expo = expo, y = y)
}
w24 <- function(d, nm) { f <- file.path(tmp, nm); utils::write.csv(d, f, row.names = FALSE); f }
bin24_csv <- w24(n24_bin(260), "glmm_bin.csv")
bin24s_csv <- w24(n24_bin(100), "glmm_bin_small.csv")
cnt24_csv <- w24(n24_cnt(100), "glmm_cnt.csv")
ovd24_csv <- w24(n24_cnt(100, nb_size = 0.5, with_offset = FALSE, b0 = 0.2), "glmm_cnt_overdispersed.csv")
# complete separation: the binary outcome is exactly the group indicator, so the group effect
# diverges and the random-intercept GLMM cannot converge (deterministic, no random draws)
sep24 <- local({
  n <- 60; id <- rep(seq_len(n), each = 4); visit <- rep(1:4, n)
  grp <- rep(rep(c("A", "B"), length.out = n), each = 4)
  data.frame(id = id, visit = visit, grp = grp, y = as.integer(grp == "B"))
})
sep24_csv <- w24(sep24, "glmm_separation.csv")
base24 <- function(csv, extra, outcome = "y", ot = "binary") c("--data", shQuote(csv), "--design", "cohort",
  "--outcome", outcome, "--subject", "id", "--time", "visit", "--group", "grp", "--outcome-type", ot, extra)

# ---- 24a. binary random-intercept GLMM vs GEE on the SAME data
r24 <- run("glmm_bin", base24(bin24_csv, c("--engine", "glmm", "--prefix", "gb")))
check("glmm binary random-intercept run completes", r24$ok, if (!r24$ok) utils::tail(strsplit(r24$log, "\n")[[1]], 8) else "")
r24g <- run("glmm_bin_gee", base24(bin24_csv, c("--engine", "gee", "--prefix", "gg")))
check("the GEE comparison run on the same data completes", r24g$ok, if (!r24g$ok) utils::tail(strsplit(r24g$log, "\n")[[1]], 8) else "")
if (r24$ok && r24g$ok) {
  f24 <- files_in(r24$dir)
  for (want in c("tables/gb_emm_by_timepoint.csv", "tables/gb_emm_by_timepoint.md", "tables/gb_differences_by_timepoint.csv",
                 "tables/gb_differences_by_timepoint.md", "tables/gb_interaction_test.csv", "tables/gb_interaction_test.md",
                 "figures/gb_emm_trajectory.png", "figures/gb_emm_trajectory.pdf", "draft/gb_draft.md", "qc/gb_warnings.md",
                 "qc/gb_warnings.csv", "qc/gb_convergence.md", "provenance/gb_spec_used.yaml", "provenance/session_info.txt",
                 "gb_results.json")) {
    check(sprintf("glmm run produced %s", want), want %in% f24)
  }
  dg <- read_csv2(r24$dir, "tables/gb_differences_by_timepoint.csv")
  dgee <- read_csv2(r24g$dir, "tables/gg_differences_by_timepoint.csv")
  check("glmm per-timepoint table has one OR row per visit, effect_type OR (same shape as the GEE table)",
        nrow(dg) == 4 && all(dg$effect_type == "OR") && identical(names(dg), names(dgee)) && nrow(dg) == nrow(dgee))
  check("glmm OR estimates are strictly positive and no CI is inverted", all(dg$estimate > 0) && ci_ok(dg))
  truth24 <- 0.4 + 0.5 * (0:3)
  check("the conditional OR is recovered within tolerance at every visit (|log OR - true| < 0.75)",
        all(abs(log(dg$estimate) - truth24) < 0.75), paste(sprintf("%.2f vs %.2f", log(dg$estimate), truth24), collapse = "; "))
  check("the conditional (glmm) OR is further from 1 than the population-averaged (GEE) OR at every visit (attenuation)",
        all(abs(log(dg$estimate)) > abs(log(dgee$estimate))),
        paste(sprintf("%.2f vs %.2f", dg$estimate, dgee$estimate), collapse = "; "))
  check("... and the mean log-OR ratio glmm/GEE exceeds 1.1", mean(log(dg$estimate) / log(dgee$estimate)) > 1.1,
        sprintf("%.2f", mean(log(dg$estimate) / log(dgee$estimate))))
  it24 <- read_csv2(r24$dir, "tables/gb_interaction_test.csv")
  check("the omnibus group x time interaction test exists for glmm (emmeans::joint_tests, finite P)",
        any(grepl("grp:visit", it24$term, fixed = TRUE)) && all(is.finite(it24$p_value[grepl("grp:visit", it24$term, fixed = TRUE)])))
  emm24 <- read_csv2(r24$dir, "tables/gb_emm_by_timepoint.csv")
  check("glmm EMM rows are on the [0,1] probability scale (8 = 2 groups x 4 visits)",
        nrow(emm24) == 8 && all(emm24$estimate > 0 & emm24$estimate < 1))
  dtxt24 <- draft_text(r24$dir, "gb")
  check("Methods states 'subject-specific (conditional) odds ratios from a generalised linear mixed model'",
        grepl("subject-specific (conditional) odds ratios from a generalised linear mixed model", dtxt24, fixed = TRUE))
  check("Methods names the random-intercept GLMM, the Laplace approximation and Wald z inference",
        grepl("random intercept per subject", dtxt24, fixed = TRUE) && grepl("Laplace approximation (nAGQ = 1)", dtxt24, fixed = TRUE) &&
          grepl("Wald z", dtxt24, fixed = TRUE))
  check("the glmm draft never describes the fit as a linear mixed model or a GEE",
        !grepl("A linear mixed model was fit", dtxt24, fixed = TRUE) && !grepl("working correlation", dtxt24, fixed = TRUE))
  check("the GEE draft on the same data still says population-averaged (and not subject-specific)",
        grepl("population-averaged", draft_text(r24g$dir, "gg"), fixed = TRUE) &&
          !grepl("subject-specific (conditional) odds ratios", draft_text(r24g$dir, "gg"), fixed = TRUE))
  check("Results use 'vs' and OR for the ratio contrast", grepl("B vs A: OR =", dtxt24, fixed = TRUE))
  check("Figure legend names the GLMM and says the EMM is for random effects = 0",
        grepl("generalised linear mixed model described in Methods", dtxt24, fixed = TRUE) &&
          grepl("random effects are zero", dtxt24, fixed = TRUE))
  md1 <- paste(readLines(file.path(r24$dir, "tables", "gb_emm_by_timepoint.md"), warn = FALSE), collapse = " ")
  md2 <- paste(readLines(file.path(r24$dir, "tables", "gb_differences_by_timepoint.md"), warn = FALSE), collapse = " ")
  check("Table 1 footnote says probabilities are conditional on the random effects being zero",
        grepl("conditional on the random effects being zero", md1, fixed = TRUE))
  check("Table 2 footnote states Wald z inference and never leaks the internal token 'wald_asymptotic'",
        grepl("Wald z", md2, fixed = TRUE) && !grepl("wald_asymptotic", md2, fixed = TRUE))
  qc24 <- read_csv2(r24$dir, "qc/gb_warnings.csv")
  check("QC table carries LC-11, LC-12, LC-13 on a glmm run (12 rows)", all(c("LC-11", "LC-12", "LC-13") %in% qc24$id) && nrow(qc24) == 12)
  check("a clean fit triggers neither LC-11 nor LC-12 nor LC-13",
        !any(qc24$triggered[qc24$id %in% c("LC-11", "LC-12", "LC-13")]))
  check("the draft is not withheld on a converged glmm run", !grepl("DRAFT WITHHELD", dtxt24, fixed = TRUE))
  qcg <- read_csv2(r24g$dir, "qc/gg_warnings.csv")
  check("the QC table of a non-glmm (gee) run is unchanged: still 9 rows, no LC-11..13", nrow(qcg) == 9 && !any(qcg$id %in% c("LC-11", "LC-12", "LC-13")))
  j24 <- jread(r24$dir, "gb")
  if (!is.null(j24)) check("results.json records the glmm fitter, nAGQ and convergence",
                           identical(j24$engine, "glmm") && isTRUE(j24$glmm$converged) && identical(as.integer(j24$glmm$nagq), 1L))
  cv24 <- paste(readLines(file.path(r24$dir, "qc", "gb_convergence.md"), warn = FALSE), collapse = " ")
  check("convergence.md reports the glmm optimizer code and the random-effect SD",
        grepl("optimizer code 0", cv24, fixed = TRUE) && grepl("random-effect SD", cv24, fixed = TRUE))
  sp24 <- paste(readLines(file.path(r24$dir, "provenance", "gb_spec_used.yaml"), warn = FALSE), collapse = " ")
  check("spec_used.yaml records engine glmm, random intercept, nagq 1 and the binomial family",
        grepl("engine: 'glmm'", sp24, fixed = TRUE) && grepl("random: 'intercept'", sp24, fixed = TRUE) &&
          grepl("nagq: '1'", sp24, fixed = TRUE) && grepl("family: 'binomial'", sp24, fixed = TRUE))
}

# ---- 24b. random slope on data with NO true slope variance -> LC-12 (singular), suggest intercept only
r24s <- run("glmm_slope", base24(bin24s_csv, c("--engine", "glmm", "--random", "slope", "--prefix", "gs")))
check("glmm --random slope run completes", r24s$ok, if (!r24s$ok) utils::tail(strsplit(r24s$log, "\n")[[1]], 8) else "")
if (r24s$ok) {
  qs <- read_csv2(r24s$dir, "qc/gs_warnings.csv")
  check("LC-12 (warning, not blocking) triggers on a singular random-slope fit", isTRUE(qs$triggered[qs$id == "LC-12"]) && !isTRUE(qs$blocking[qs$id == "LC-12"]))
  check("LC-12 suggests --random intercept", grepl("--random intercept", qs$message[qs$id == "LC-12"], fixed = TRUE))
  ds <- draft_text(r24s$dir, "gs")
  check("Methods names the random time slope with an unstructured correlation", grepl("random slope on follow-up time", ds, fixed = TRUE) &&
          grepl("unstructured intercept-slope correlation", ds, fixed = TRUE))
  check("the slope run still produces the per-timepoint OR table (4 rows)", nrow(read_csv2(r24s$dir, "tables/gs_differences_by_timepoint.csv")) == 4)
}

# ---- 24c. --nagq (adaptive Gauss-Hermite) and a spec replay
r24n <- run("glmm_nagq", base24(bin24s_csv, c("--engine", "glmm", "--nagq", "7", "--prefix", "gn")))
check("glmm --nagq 7 run completes", r24n$ok, if (!r24n$ok) utils::tail(strsplit(r24n$log, "\n")[[1]], 8) else "")
if (r24n$ok) {
  dn <- draft_text(r24n$dir, "gn")
  check("Methods states adaptive Gauss-Hermite quadrature with 7 nodes", grepl("adaptive Gauss-Hermite quadrature (7 nodes)", dn, fixed = TRUE))
  rp24 <- replay_spec("replay_glmm_nagq", r24n$dir, "gn")
  check("a glmm spec_used.yaml (engine, random, nagq, family) replays", rp24$ok, if (!rp24$ok) utils::tail(strsplit(rp24$log, "\n")[[1]], 8) else "")
  if (rp24$ok) {
    d1 <- read_csv2(r24n$dir, "tables/gn_differences_by_timepoint.csv"); d2 <- read_csv2(rp24$dir, "tables/gn_differences_by_timepoint.csv")
    check("the replayed glmm run reproduces the same ORs", isTRUE(all.equal(d1$estimate, d2$estimate, tolerance = 1e-6)))
  }
}

# ---- 24d. Poisson count outcome with a log-exposure offset
r24c <- run("glmm_cnt", base24(cnt24_csv, c("--engine", "glmm", "--offset", "expo", "--prefix", "gc"), ot = "count"))
check("glmm Poisson count run with --offset completes", r24c$ok, if (!r24c$ok) utils::tail(strsplit(r24c$log, "\n")[[1]], 8) else "")
if (r24c$ok) {
  dc <- read_csv2(r24c$dir, "tables/gc_differences_by_timepoint.csv")
  check("count glmm table is effect_type IRR with 4 rows, positive and non-inverted", nrow(dc) == 4 && all(dc$effect_type == "IRR") && all(dc$estimate > 0) && ci_ok(dc))
  check("the IRR at the last visit is recovered within tolerance (|log IRR - 0.9| < 0.5)", abs(log(dc$estimate[4]) - 0.9) < 0.5, sprintf("%.2f", log(dc$estimate[4])))
  ec <- read_csv2(r24c$dir, "tables/gc_emm_by_timepoint.csv")
  check("offset: EMM rates are per ONE unit of exposure (group A, visit 1 about exp(-0.2) = 0.82, not scaled by mean exposure ~1.25)",
        ec$estimate[1] > 0.55 && ec$estimate[1] < 1.1, sprintf("%.2f", ec$estimate[1]))
  dcx <- draft_text(r24c$dir, "gc")
  check("Methods states subject-specific (conditional) incidence rate ratios from a GLMM, Poisson family, and the offset",
        grepl("subject-specific (conditional) incidence rate ratios from a generalised linear mixed model", dcx, fixed = TRUE) &&
          grepl("Poisson family with a log link", dcx, fixed = TRUE) && grepl("entered the model as an offset", dcx, fixed = TRUE))
  check("Methods says 'rates' (not 'probabilities') for a count outcome", grepl("marginal rates reported", dcx, fixed = TRUE))
  qcc <- read_csv2(r24c$dir, "qc/gc_warnings.csv")
  check("LC-13 is not triggered on a well-dispersed Poisson GLMM", !isTRUE(qcc$triggered[qcc$id == "LC-13"]))
  check("a Poisson offset run records the offset in spec_used.yaml",
        grepl("offset: 'expo'", paste(readLines(file.path(r24c$dir, "provenance", "gc_spec_used.yaml"), warn = FALSE), collapse = " "), fixed = TRUE))
}

# ---- 24e. overdispersed counts: LC-13 on the Poisson GLMM, then the negative-binomial route
r24o <- run("glmm_ovd", base24(ovd24_csv, c("--engine", "glmm", "--prefix", "go"), ot = "count"))
check("glmm Poisson run on overdispersed counts completes", r24o$ok, if (!r24o$ok) utils::tail(strsplit(r24o$log, "\n")[[1]], 8) else "")
if (r24o$ok) {
  qo <- read_csv2(r24o$dir, "qc/go_warnings.csv")
  check("LC-13 (warning, not blocking) triggers when Pearson chi-square / df > 1.5", isTRUE(qo$triggered[qo$id == "LC-13"]) && !isTRUE(qo$blocking[qo$id == "LC-13"]),
        qo$message[qo$id == "LC-13"])
  check("LC-13 suggests the negative-binomial GLMM (--family nbinom2)", grepl("nbinom2", qo$message[qo$id == "LC-13"], fixed = TRUE))
  check("the draft is not withheld by LC-13", !grepl("DRAFT WITHHELD", draft_text(r24o$dir, "go"), fixed = TRUE))
}
r24nb <- run("glmm_nb", base24(ovd24_csv, c("--engine", "glmm", "--family", "nbinom2", "--prefix", "gnb"), ot = "count"))
if (requireNamespace("glmmTMB", quietly = TRUE)) {
  check("--family nbinom2 runs through glmmTMB when it is installed", r24nb$ok, if (!r24nb$ok) utils::tail(strsplit(r24nb$log, "\n")[[1]], 8) else "")
  if (r24nb$ok) {
    dnb <- draft_text(r24nb$dir, "gnb")
    check("nbinom2 Methods names the negative-binomial family and glmmTMB",
          grepl("negative-binomial", dnb, fixed = TRUE) && grepl("glmmTMB", dnb, fixed = TRUE))
    qnb <- read_csv2(r24nb$dir, "qc/gnb_warnings.csv")
    check("LC-13 is not applicable to a negative-binomial fit", !isTRUE(qnb$triggered[qnb$id == "LC-13"]))
    check("nbinom2 table is IRR with 4 rows", nrow(read_csv2(r24nb$dir, "tables/gnb_differences_by_timepoint.csv")) == 4)
  }
} else {
  check("--family nbinom2 without glmmTMB is a typed MS_MISSING_PACKAGE refusal with no scientific artifact",
        !r24nb$ok && grepl("MS_MISSING_PACKAGE", r24nb$log) && !file.exists(file.path(r24nb$dir, "draft", "gnb_draft.md")))
}
# the typed refusal itself, forced on any machine through the test hook
r24m_out <- file.path(tmp, "glmm_nb_missing"); unlink(r24m_out, recursive = TRUE)
Sys.setenv(MEDSTAT_SIMULATE_MISSING_PKG = "glmmTMB")   # inherited by the child process (and forwarded into the container)
r24m <- suppressWarnings(system2(rscript_bin, c(shQuote(runner), base24(ovd24_csv, c("--engine", "glmm", "--family", "nbinom2", "--prefix", "gm"), ot = "count"),
                                                "--outdir", shQuote(r24m_out)),
                                 stdout = TRUE, stderr = TRUE))
Sys.unsetenv("MEDSTAT_SIMULATE_MISSING_PKG")
r24m_txt <- paste(r24m, collapse = "\n")
check("nbinom2 with glmmTMB (simulated) absent -> MS_MISSING_PACKAGE", !is.null(attr(r24m, "status")) && attr(r24m, "status") != 0 && grepl("MS_MISSING_PACKAGE", r24m_txt))
check("... and NO scientific artifact was written (no tables, figures, draft)",
      !length(list.files(file.path(r24m_out, c("tables", "figures", "draft")), recursive = TRUE)))

# ---- 24f. non-convergence (complete separation) -> LC-11 blocks the draft; --force overrides
r24x <- run("glmm_sep", base24(sep24_csv, c("--engine", "glmm", "--prefix", "gx")))
check("a non-converging glmm fit still finishes the run (tables + QC), it does not crash", r24x$ok, if (!r24x$ok) utils::tail(strsplit(r24x$log, "\n")[[1]], 8) else "")
if (r24x$ok) {
  qx <- read_csv2(r24x$dir, "qc/gx_warnings.csv")
  check("LC-11 (blocking) triggers on a non-converged GLMM", isTRUE(qx$triggered[qx$id == "LC-11"]) && isTRUE(qx$blocking[qx$id == "LC-11"]), qx$message[qx$id == "LC-11"])
  check("the draft is withheld without --force", grepl("DRAFT WITHHELD", draft_text(r24x$dir, "gx"), fixed = TRUE) &&
          !grepl("subject-specific (conditional) odds ratios", draft_text(r24x$dir, "gx"), fixed = TRUE))
  check("convergence.md records converged = FALSE", grepl("converged \\(code 0[^)]*\\): FALSE", paste(readLines(file.path(r24x$dir, "qc", "gx_convergence.md"), warn = FALSE), collapse = " ")))
}
r24xf <- run("glmm_sep_force", base24(sep24_csv, c("--engine", "glmm", "--force", "--prefix", "gxf")))
if (r24xf$ok) {
  dxf <- draft_text(r24xf$dir, "gxf")
  check("--force produces the draft with the QC OVERRIDE banner", grepl("QC OVERRIDE IN EFFECT", dxf, fixed = TRUE) && grepl("generalised linear mixed model", dxf, fixed = TRUE))
} else check("the --force run on the non-converging fit completes", FALSE, utils::tail(strsplit(r24xf$log, "\n")[[1]], 6))

# ---- 24g. refusals (CLI) -- every one typed, none silently substituted
r24a <- run("glmm_survey", c("--data", shQuote(cohort_survey_csv), "--design", "cohort", "--outcome", "y", "--subject", "id", "--time", "age",
                             "--group", "sex", "--outcome-type", "binary", "--engine", "glmm", "--weights", "wt", "--svy-strata", "strat", "--svy-psu", "psu"))
check("--engine glmm with survey flags is MS_NOT_IMPLEMENTED (not silently switched to svyglm)", !r24a$ok && grepl("MS_NOT_IMPLEMENTED", r24a$log))
r24b <- run("glmm_cont", c("--data", shQuote(cohort_csv), "--design", "cohort", "--outcome", "y", "--subject", "id", "--time", "age", "--group", "sex", "--engine", "glmm"))
check("--engine glmm with a continuous outcome is MS_INVALID_PARAMETER (use lmer/mmrm)", !r24b$ok && grepl("MS_INVALID_PARAMETER", r24b$log))
r24d <- run("binary_no_engine", base24(bin24s_csv, c("--prefix", "ne")))
check("binary outcome with NO --engine is still refused (frozen behaviour) and the message names --engine glmm and --engine gee",
      !r24d$ok && grepl("MS_NOT_IMPLEMENTED", r24d$log) && grepl("--engine glmm", r24d$log, fixed = TRUE) && grepl("--engine gee", r24d$log, fixed = TRUE))
r24e <- run("gee_nagq", base24(bin24s_csv, c("--engine", "gee", "--nagq", "5")))
check("--nagq on a gee run is refused (MS_INVALID_PARAMETER), not silently ignored", !r24e$ok && grepl("MS_INVALID_PARAMETER", r24e$log))
r24f <- run("gee_offset", base24(cnt24_csv, c("--engine", "gee", "--offset", "expo"), ot = "count"))
check("--offset on a gee run is MS_NOT_IMPLEMENTED", !r24f$ok && grepl("MS_NOT_IMPLEMENTED", r24f$log))
r24h <- run("glmm_slope_nagq", base24(bin24s_csv, c("--engine", "glmm", "--random", "slope", "--nagq", "5")))
check("--random slope with --nagq > 1 is MS_INVALID_PARAMETER (lme4 cannot quadrature a random slope)", !r24h$ok && grepl("MS_INVALID_PARAMETER", r24h$log))
d24k2 <- utils::read.csv(bin24s_csv); d24k2 <- d24k2[d24k2$visit %in% 1:2, ]
r24k <- run("glmm_slope_k2", base24(w24(d24k2, "glmm_k2.csv"), c("--engine", "glmm", "--random", "slope")))
check("--random slope with K = 2 timepoints is MS_INVALID_RANDOM_EFFECTS", !r24k$ok && grepl("MS_INVALID_RANDOM_EFFECTS", r24k$log))
d24bad <- utils::read.csv(bin24s_csv); d24bad$y[1] <- 2
r24l <- run("glmm_bad_binary", base24(w24(d24bad, "glmm_bad_binary.csv"), c("--engine", "glmm")))
check("a binary outcome that is not 0/1 is MS_INVALID_PARAMETER under glmm", !r24l$ok && grepl("MS_INVALID_PARAMETER", r24l$log))
d24off <- utils::read.csv(cnt24_csv); d24off$expo[3] <- 0
r24p <- run("glmm_bad_offset", base24(w24(d24off, "glmm_bad_offset.csv"), c("--engine", "glmm", "--offset", "expo"), ot = "count"))
check("a zero exposure in --offset is MS_INVALID_PARAMETER (log(0))", !r24p$ok && grepl("MS_INVALID_PARAMETER", r24p$log))

# ---- 24h. in-process: flag validation and QC rule logic (fast, no model fit)
v_err <- function(...) tryCatch({ lc_glmm_validate(...); "" }, error = function(e) conditionMessage(e))
check("validate: defaults are random intercept, nAGQ 1, binomial (binary) / poisson (count)",
      identical(lc_glmm_validate("binary")[c("random", "nagq", "family")], list(random = "intercept", nagq = 1L, family = "binomial")) &&
        identical(lc_glmm_validate("count")$family, "poisson"))
check("validate: --nagq 0, 2.5, 'x' and 99 are rejected", all(vapply(list(0, 2.5, "x", 99), function(v) grepl("MS_INVALID_PARAMETER", v_err("binary", nagq = v)), logical(1))))
check("validate: --random must be intercept|slope", grepl("MS_INVALID_PARAMETER", v_err("binary", random = "both")))
check("validate: --nagq > 1 with a random slope is rejected", grepl("MS_INVALID_PARAMETER", v_err("binary", random = "slope", nagq = 3)))
check("validate: --nagq > 1 with nbinom2 is rejected", grepl("MS_INVALID_PARAMETER", v_err("count", family = "nbinom2", nagq = 3)))
check("validate: --offset on a binary outcome is rejected", grepl("MS_INVALID_PARAMETER", v_err("binary", offset = "expo")))
check("validate: a family not allowed for the outcome is rejected", grepl("MS_INVALID_PARAMETER", v_err("binary", family = "poisson")) &&
        grepl("MS_INVALID_PARAMETER", v_err("count", family = "gaussian")))
check("validate: --time-type continuous is MS_NOT_IMPLEMENTED", grepl("MS_NOT_IMPLEMENTED", v_err("binary", time_type = "continuous")))
check("validate: --random-effects (the lmer flag) is rejected under glmm, except the recorded default 'auto'",
      grepl("MS_INVALID_PARAMETER", v_err("binary", random_effects = "intercept")) && !nzchar(v_err("binary", random_effects = "auto")))
check("validate: a continuous outcome is rejected", grepl("MS_INVALID_PARAMETER", v_err("continuous")))
Sys.setenv(MEDSTAT_SIMULATE_MISSING_PKG = "glmmTMB")
check("lc_pkg_present() honours the MEDSTAT_SIMULATE_MISSING_PKG hook", !lc_pkg_present("glmmTMB") && lc_pkg_present("stats"))
check("validate: nbinom2 without glmmTMB is MS_MISSING_PACKAGE", grepl("MS_MISSING_PACKAGE", v_err("count", family = "nbinom2")))
Sys.unsetenv("MEDSTAT_SIMULATE_MISSING_PKG")
ctx24 <- list(design = "cohort", interaction_p = NA_real_, glmm = TRUE, glmm_converged = FALSE, glmm_conv_messages = "Model failed to converge",
              glmm_singular = TRUE, glmm_random = "slope", glmm_overdispersion = 2.4, glmm_family = "poisson",
              glmm_outcome_type = "count", glmm_nbinom_available = FALSE)
q24 <- run_qc(ctx24)
check("run_qc: LC-11 is blocking when the fit did not converge, and blocks the draft only without --force",
      q24$triggered[q24$id == "LC-11"] && q24$blocking[q24$id == "LC-11"] && qc_blocks_draft(q24, force = FALSE) && !qc_blocks_draft(q24, force = TRUE))
check("run_qc: LC-12 (slope) suggests random intercept only; LC-12 is a warning", q24$triggered[q24$id == "LC-12"] && !q24$blocking[q24$id == "LC-12"] &&
        grepl("--random intercept", q24$message[q24$id == "LC-12"], fixed = TRUE))
check("run_qc: LC-13 fires at ratio 2.4 > 1.5 and gives the typed install note when glmmTMB is absent",
      q24$triggered[q24$id == "LC-13"] && grepl("install.packages('glmmTMB')", q24$message[q24$id == "LC-13"], fixed = TRUE))
check("run_qc: LC-13 offers --family nbinom2 directly when glmmTMB is installed",
      grepl("re-run with --engine glmm --family nbinom2", run_qc(utils::modifyList(ctx24, list(glmm_nbinom_available = TRUE)))$message[12], fixed = TRUE))
check("run_qc: LC-13 does not fire at ratio 1.5 (the threshold is strict) or for a binary outcome",
      !run_qc(utils::modifyList(ctx24, list(glmm_overdispersion = 1.5)))$triggered[12] &&
        !run_qc(utils::modifyList(ctx24, list(glmm_outcome_type = "binary", glmm_overdispersion = 3)))$triggered[12])
check("run_qc: a clean converged non-singular fit triggers none of LC-11..13",
      !any(run_qc(utils::modifyList(ctx24, list(glmm_converged = TRUE, glmm_singular = FALSE, glmm_overdispersion = 1.0)))$triggered[10:12]))
check("run_qc: LC-12 on a random-intercept fit says the variance is ~0 and points to gee / GLM",
      grepl("variance is estimated at", run_qc(utils::modifyList(ctx24, list(glmm_random = "intercept")))$message[11], fixed = TRUE))
check("run_qc: without ctx$glmm the table has exactly the 9 pre-existing rows (byte-frozen for every other engine)",
      nrow(run_qc(list(design = "cohort", interaction_p = NA_real_))) == 9 && !any(run_qc(list(design = "cohort", interaction_p = NA_real_))$id %in% c("LC-11", "LC-12", "LC-13")))
check("render_qc_md: the heading widens to LC-13 only when glmm rules are present",
      grepl("LC-13", render_qc_md(q24)[1], fixed = TRUE) && grepl("LC-10", render_qc_md(run_qc(list(design = "cohort", interaction_p = NA_real_)))[1], fixed = TRUE))

# ------------------------------------------------------------------ done -----
cat("\n")
check("no stray Rplots.pdf left in the working directory", !file.exists("Rplots.pdf"))

cat(sprintf("PASS %d / FAIL %d\n", n_checks - length(fails), length(fails)))
if (length(fails)) {
  cat(sprintf("FAILED %d check(s):\n  - %s\n", length(fails), paste(fails, collapse = "\n  - ")))
  quit(status = 1)
}
cat("All checks passed.\n")
cat(sprintf("Artefacts under %s\n", tmp))

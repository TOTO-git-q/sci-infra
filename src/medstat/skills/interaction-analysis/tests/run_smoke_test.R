#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise run_interaction.R end to end and check the
# invariants that must hold regardless of the data.
#
#   Rscript tests/run_smoke_test.R
#
# Fixtures are built entirely in-line (no network, no bundled data file,
# matching rcs-analysis/assoc-workflow's own smoke-test convention):
#   - the interactionR::OCdata canonical dataset (Rothman & Keller oral
#     cancer case-control data, n=458), reconstructed from its own published
#     4-cell counts -- gives exact, externally-verifiable target numbers
#     (see references/troubleshooting.md) without depending on interactionR
#     being installed at all.
#   - a fully hand-solvable synthetic preventive-exposure dataset for the
#     auto-recode / SI-computability-gate tests (worked by hand in this
#     file's own comments, cross-checked against the engine's output).
#
# Exits non-zero if any check fails.

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
runner <- normalizePath(file.path(here, "..", "scripts", "run_interaction.R"), mustWork = TRUE)
tmp <- file.path(tempdir(), "interaction_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
fails <- character(0)
check <- function(label, ok, detail = "") {
  detail <- paste(detail, collapse = " | ")
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}
near <- function(a, b, tol = 1e-3) is.finite(a) && is.finite(b) && abs(a - b) < tol

# --------------------------------------------------------------- 0. ASCII ----
cat("0. Every shipped .R file is pure ASCII (CONVENTIONS.md rule 2)\n")
r_files <- list.files(file.path(here, "..", "scripts"), pattern = "\\.R$", full.names = TRUE)
for (f in r_files) {
  b <- readBin(f, "raw", file.info(f)$size)
  check(sprintf("%s has no non-ASCII bytes", basename(f)), sum(b > as.raw(127)) == 0)
}

# ------------------------------------------------------------------ data ----
mk_cell <- function(a, b, noncase, case) data.frame(a = a, b = b, y = c(rep(0, noncase), rep(1, case)))

# OCdata: alc x smk on oc (case=1). Published 4-cell counts (Rothman &
# Keller; interactionR::OCdata; Hosmer & Lemeshow 1992; Zou 2008 all use
# this exact table).
ocdata <- rbind(
  mk_cell(0, 0, 20, 3), mk_cell(0, 1, 18, 8), mk_cell(1, 0, 12, 6), mk_cell(1, 1, 166, 225))
names(ocdata) <- c("alc", "smk", "oc")
oc_csv <- file.path(tmp, "ocdata.csv"); utils::write.csv(ocdata, oc_csv, row.names = FALSE)

# Preventive-exposure fixture, hand-solved (verified against the engine
# during this module's build, and re-derivable by hand from these 4 cells):
#   (a=0,b=0): risk 40/100=0.40 (reference)
#   (a=1,b=0): risk 20/100=0.20  -> OR10 = (20/80)/(40/60) = 0.375
#   (a=0,b=1): risk 55/100=0.55  -> OR01 = (55/45)/(40/60) = 1.8333
#   (a=1,b=1): risk 30/100=0.30  -> OR11 = (30/70)/(40/60) = 0.6429
# min cell = "a" (OR10=0.375 is the smallest of {1, .375, 1.833, .643}), so
# the reference is NOT the lowest-risk cell -- flipping "a" alone should
# make (a=1,b=0)-relabeled-as-0 the new reference, giving (by the same
# arithmetic, recomputed against the new reference):
#   new OR10 = (40/60)/(20/80) = 2.6667
#   new OR01 = (30/70)/(20/80) = 1.7143
#   new OR11 = (55/45)/(20/80) = 4.8889
#   new RERI = 4.8889 - 2.6667 - 1.7143 + 1 = 1.5079
#   new SI   = (4.8889-1) / ((2.6667-1)+(1.7143-1)) = 3.8889/2.3810 = 1.6333
recode_data <- rbind(mk_cell(0, 0, 60, 40), mk_cell(1, 0, 80, 20), mk_cell(0, 1, 45, 55), mk_cell(1, 1, 70, 30))
names(recode_data) <- c("a", "b", "y")
set.seed(99)
recode_data$age <- round(stats::rnorm(nrow(recode_data), 50, 10))
rc_csv <- file.path(tmp, "recode.csv"); utils::write.csv(recode_data, rc_csv, row.names = FALSE)

set.seed(2026)
survey_data <- recode_data
survey_data$strat <- sample(1:15, nrow(survey_data), replace = TRUE)
survey_data$psu <- sample(1:2, nrow(survey_data), replace = TRUE)
survey_data$w <- stats::runif(nrow(survey_data), 0.5, 3)
sv_csv <- file.path(tmp, "survey.csv"); utils::write.csv(survey_data, sv_csv, row.names = FALSE)

multicat <- data.frame(a = sample(0:2, 60, replace = TRUE), b = sample(0:1, 60, replace = TRUE),
                        y = sample(0:1, 60, replace = TRUE))
mc_csv <- file.path(tmp, "multicat.csv"); utils::write.csv(multicat, mc_csv, row.names = FALSE)

# Same 4 cells as recode_data above, but exposure "a" is TEXT-coded
# ("Yes"/"No") rather than 0/1 -- regression fixture for B-03/B-04 (an
# auto-recode direction, and a non-0/1 exposure's original coding, that used
# to appear in NO output product at all). check_binary01() sorts unique
# values alphabetically, so "No" < "Yes" -> low_label="No"/high_label="Yes"
# BEFORE any Knol flip; min_cell="a" here too (same underlying 4 cells), so
# the flip makes "Yes" (originally x01=1) the new reference.
recode_txt <- recode_data[, c("a", "b", "y")]
recode_txt$a <- ifelse(recode_txt$a == 1, "Yes", "No")
rct_csv <- file.path(tmp, "recode_txt.csv"); utils::write.csv(recode_txt, rct_csv, row.names = FALSE)

# Sparse/separated fixture (n=45, doubly-unexposed cell has ZERO events) --
# regression fixture for B-05/IA-13: a converged glm() still produces an
# astronomical OR with an infinite CI bound and no other numeric warning.
sparse_data <- rbind(mk_cell(0, 0, 10, 0), mk_cell(1, 0, 8, 5), mk_cell(0, 1, 9, 6), mk_cell(1, 1, 15, 7))
names(sparse_data) <- c("a", "b", "y")
sparse_csv <- file.path(tmp, "sparse.csv"); utils::write.csv(sparse_data, sparse_csv, row.names = FALSE)

run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2("Rscript", c(shQuote(runner), args, "--outdir", shQuote(out)),
                                   stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status")
  list(ok = is.null(status) || status == 0, log = paste(res, collapse = "\n"), dir = out)
}
read_csv2 <- function(dir, relpath) utils::read.csv(file.path(dir, relpath), stringsAsFactors = FALSE)
draft_text <- function(dir, relpath) {
  f <- file.path(dir, relpath)
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = " ")
}

# ------------------------------------------------- 1. OCdata canonical run --
cat("1. OCdata canonical dataset -- exact fixture reproduction (em mode, no covariates)\n")
r1 <- run("oc", c("--data", shQuote(oc_csv), "--exposure-a", "alc", "--exposure-b", "smk",
                  "--outcome", "oc", "--model", "logistic", "--covars=", "--covars-b=",
                  "--mode", "em", "--prefix", "oc"))
check("runs without error", r1$ok, if (!r1$ok) utils::tail(strsplit(r1$log, "\n")[[1]], 8) else "")
if (r1$ok) {
  for (want in c("tables/oc_knol_cells.csv", "tables/oc_knol_strata.csv", "tables/oc_knol_table.md",
                 "tables/oc_interaction_measures.csv", "tables/oc_scale_sensitivity.csv",
                 "draft/oc_methods.md", "draft/oc_results.md", "qc/oc_warnings.md", "qc/oc_warnings.csv",
                 "provenance/oc_spec_used.yaml", "provenance/oc_session_info.txt", "oc_results.json")) {
    check(sprintf("produced %s", want), file.exists(file.path(r1$dir, want)))
  }

  j <- if (requireNamespace("jsonlite", quietly = TRUE)) jsonlite::fromJSON(file.path(r1$dir, "oc_results.json")) else NULL
  if (!is.null(j)) {
    check("OR10 matches OCdata's published value (3.333333)", near(j$OR10, 3.333333, 1e-4), sprintf("got %.6f", j$OR10))
    check("OR01 matches OCdata's published value (2.962963)", near(j$OR01, 2.962963, 1e-4), sprintf("got %.6f", j$OR01))
    check("OR11 matches OCdata's published value (9.036145)", near(j$OR11, 9.036145, 1e-4), sprintf("got %.6f", j$OR11))
    check("RERI matches OCdata's published/documented value (3.739848)", near(j$RERI, 3.739848, 1e-4), sprintf("got %.6f", j$RERI))
    check("delta CI RERI matches (-1.836675, 9.316372)", near(j$RERI_ci_low, -1.836675, 1e-3) && near(j$RERI_ci_high, 9.316372, 1e-3),
          sprintf("got (%.6f, %.6f)", j$RERI_ci_low, j$RERI_ci_high))
    check("AP matches OCdata's published/documented value (0.413877)", near(j$AP, 0.413877, 1e-4), sprintf("got %.6f", j$AP))
    check("delta CI AP matches (-0.073063, 0.900816)", near(j$AP_ci_low, -0.073063, 1e-3) && near(j$AP_ci_high, 0.900816, 1e-3),
          sprintf("got (%.6f, %.6f)", j$AP_ci_low, j$AP_ci_high))
    check("SI matches OCdata's published/documented value (1.870482)", near(j$SI, 1.870482, 1e-4), sprintf("got %.6f", j$SI))
    check("delta CI SI matches (0.646043, 5.415585)", near(j$SI_ci_low, 0.646043, 1e-3) && near(j$SI_ci_high, 5.415585, 1e-3),
          sprintf("got (%.6f, %.6f)", j$SI_ci_low, j$SI_ci_high))
    check("multiplicative ratio matches documented value (0.914910)", near(j$mult_ratio, 0.914910, 1e-4), sprintf("got %.6f", j$mult_ratio))
    check("multiplicative CI matches (0.154361, 5.422737)", near(j$mult_ci_low, 0.154361, 1e-3) && near(j$mult_ci_high, 5.422737, 1e-3),
          sprintf("got (%.6f, %.6f)", j$mult_ci_low, j$mult_ci_high))
    check("no recode happened (doubly-unexposed cell was already lowest-risk)", isFALSE(j$recoded))
    check("N is the full 458-row OCdata table", identical(as.integer(j$n_cc), 458L))
  }

  et <- read_csv2(r1$dir, "tables/oc_interaction_measures.csv")
  check("interaction_measures.csv passes as a valid effect_table (4 rows: multiplicative/RERI/AP/SI)",
        nrow(et) == 4 && setequal(et$term, c("multiplicative", "RERI", "AP", "SI")))
  nn <- !is.na(et$ci_low) & !is.na(et$ci_high) & !is.na(et$estimate)
  check("every row's estimate falls within its own CI (effect_table.R's own IA-C1-equivalent check)",
        all(et$ci_low[nn] - 1e-6 <= et$estimate[nn] & et$estimate[nn] <= et$ci_high[nn] + 1e-6))
  check("effect_type is 'other' (RERI/AP/SI/multiplicative are not in EFFECT_TYPE_VOCAB; P1 sec 10 open issue 1)",
        all(et$effect_type == "other"))
  check("P values are NA by default (--report-p not given)", all(is.na(et$p_value[et$term %in% c("RERI", "AP", "SI")])))

  cells <- read_csv2(r1$dir, "tables/oc_knol_cells.csv")
  ref_row <- cells[cells$a_level == 0 & cells$b_level == 0, ]
  check("reference cell has estimate exactly 1 and NA CI", near(ref_row$estimate, 1, 1e-9) && is.na(ref_row$ci_low))
  check("N with/without outcome in the reference cell match the published counts (3 with, 20 without)",
        ref_row$n_with_outcome == 3 && ref_row$n_without_outcome == 20)
  full11 <- cells[cells$a_level == 1 & cells$b_level == 1, ]
  check("N with/without outcome in the doubly-exposed cell match the published counts (225 with, 166 without)",
        full11$n_with_outcome == 225 && full11$n_without_outcome == 166)

  dt <- draft_text(r1$dir, "draft/oc_results.md")
  check("draft never double-embeds a CI (regression test for the format_ci() double-wrap bug)",
        !grepl("\\([0-9.-]+ \\([0-9.-]+, [0-9.-]+\\)\\)", dt))
  check("draft never prints 'P = <0.001' or similar malformed P", !grepl("P = <", dt, fixed = TRUE))
  check("draft's AP sentence uses the correct 'among participants exposed to BOTH' wording, not 'of all cases'",
        grepl("among participants exposed to BOTH", dt) && !grepl("of all .* cases", dt))
  mt <- draft_text(r1$dir, "draft/oc_methods.md")
  check("Methods contains all four named sections' content (model / recoding / additive / multiplicative)",
        grepl("product term", mt) && grepl("lowest.risk", mt) && grepl("delta method", mt) && grepl("multiplicative", mt, ignore.case = TRUE))

  qc_md <- draft_text(r1$dir, "qc/oc_warnings.md")
  check("QC report never prints a literal double percent sign (regression test for the %% bug)",
        !grepl("%%", qc_md, fixed = TRUE))
  qc <- read_csv2(r1$dir, "qc/oc_warnings.csv")
  check("all 13 IA rules are present (IA-13 added: sparse/separated Knol cell)",
        nrow(qc) == 13 && setequal(qc$id, sprintf("IA-%02d", 1:13)))
  check("no blocking rule triggered on a clean run", !any(qc$triggered & qc$blocking))
  check("IA-08..IA-11 report 'not applicable' (not 'pass') when no --scan-draft was given -- regression test for B-09 (these rules used to scan the engine's own guaranteed-safe text and could never trigger)",
        all(!qc$triggered[qc$id %in% sprintf("IA-%02d", 8:11)]) &&
          all(grepl("Not applicable", qc$message[qc$id %in% sprintf("IA-%02d", 8:11)])))

  knol_md <- draft_text(r1$dir, "tables/oc_knol_table.md")
  check("Knol table md contains the Reference cell and both footnote measures", grepl("Reference", knol_md) && grepl("RERI", knol_md) && grepl("ratio of ORs", knol_md))
  # Regression test for B-08/finding-4: every non-reference cell's P value
  # (already computed into knol_cells.csv/knol_strata.csv) must actually be
  # RENDERED in the human-readable table, not just sit unused in the CSV.
  # OCdata's own published example (P1 sec 9's table-1 spec) has these exact
  # numbers: 3.33 (0.70, 15.86); P=0.130 / 2.96 (0.68, 12.91); P=0.148 /
  # 9.04 (2.64, 30.91); P<0.001.
  check("Knol table body renders a P value for every non-reference cell (not just the CSV)",
        grepl("3.33 \\(0.70, 15.86\\); P = 0.130", knol_md) &&
          grepl("2.96 \\(0.68, 12.91\\); P = 0.148", knol_md) &&
          grepl("9.04 \\(2.64, 30.91\\); P < 0.001", knol_md))
  check("the Reference cell itself carries no P value", !grepl("\\[Reference\\]; P", knol_md, fixed = FALSE))
  cells_p <- read_csv2(r1$dir, "tables/oc_knol_cells.csv")
  check("knol_cells.csv's own p_value column matches what the table renders (both read the same computation)",
        near(cells_p$p_value[cells_p$a_level == 1 & cells_p$b_level == 0], 0.130, 1e-2))
}

# ------------------------------------------- 2. cross-package agreement ----
# Independent algebraic re-derivation (not calling interactionR/epiR, but
# using the SAME published external reference values those two packages'
# own documentation reports for this dataset) -- see references/
# troubleshooting.md for why this module does not call either package.
cat("\n2. MOVER (Zou 2008) CI matches the documented interactionR_mover() output for OCdata\n")
if (r1$ok) {
  j <- if (requireNamespace("jsonlite", quietly = TRUE)) jsonlite::fromJSON(file.path(r1$dir, "oc_results.json")) else NULL
}
r1m <- run("oc_mover", c("--data", shQuote(oc_csv), "--exposure-a", "alc", "--exposure-b", "smk",
                         "--outcome", "oc", "--model", "logistic", "--covars=", "--covars-b=",
                         "--mode", "em", "--ci-method", "mover", "--prefix", "oc"))
check("mover run completes", r1m$ok, if (!r1m$ok) utils::tail(strsplit(r1m$log, "\n")[[1]], 8) else "")
if (r1m$ok) {
  em <- read_csv2(r1m$dir, "tables/oc_interaction_measures.csv")
  reri_mover <- em[em$term == "RERI", ]
  check("MOVER RERI CI matches the documented interactionR_mover() output (-11.429725, 21.872158)",
        near(reri_mover$ci_low, -11.429725, 1e-2) && near(reri_mover$ci_high, 21.872158, 1e-2),
        sprintf("got (%.6f, %.6f)", reri_mover$ci_low, reri_mover$ci_high))

  # Regression test for B-01: under --ci-method mover, the SAME MOVER RERI CI
  # must appear in ALL FOUR reader/machine-facing products -- the Knol table
  # footnote, results.json, draft/results.md, and tables/*_interaction_
  # measures.csv (checked above). Before the fix, the footnote and
  # results.json silently kept delta's CI (0.831247, 2.827898-shaped numbers
  # on a different fixture) while results.md and the CSV correctly showed
  # MOVER's.
  jm <- if (requireNamespace("jsonlite", quietly = TRUE)) jsonlite::fromJSON(file.path(r1m$dir, "oc_results.json")) else NULL
  if (!is.null(jm)) {
    check("results.json's RERI CI is MOVER's (not delta's) under --ci-method mover",
          near(jm$RERI_ci_low, -11.429725, 1e-2) && near(jm$RERI_ci_high, 21.872158, 1e-2),
          sprintf("got (%.6f, %.6f)", jm$RERI_ci_low, jm$RERI_ci_high))
    check("results.json names the CI method it actually used", identical(jm$RERI_ci_method, "MOVER (Zou 2008)"))
  }
  knol_md_m <- draft_text(r1m$dir, "tables/oc_knol_table.md")
  check("Knol table footnote's RERI CI is MOVER's, matching results.json/the CSV -- regression test for B-01",
        grepl("RERI \\(95% CI\\) = 3.74 \\(-11.43, 21.87\\)", knol_md_m))
  dt_m <- draft_text(r1m$dir, "draft/oc_results.md")
  check("Results draft's RERI CI is also MOVER's (same number as the footnote)",
        grepl("RERI = 3.74 \\(-11.43, 21.87\\)", dt_m))
  mt_m <- draft_text(r1m$dir, "draft/oc_methods.md")
  check("Methods says MOVER (matches what all four products actually show)", grepl("MOVER", mt_m))
}

cat("\n2b. --ci-method both: footnote keeps delta but names the MOVER sensitivity CI explicitly\n")
r2b <- run("oc_both", c("--data", shQuote(oc_csv), "--exposure-a", "alc", "--exposure-b", "smk",
                        "--outcome", "oc", "--model", "logistic", "--covars=", "--covars-b=",
                        "--mode", "em", "--ci-method", "both", "--prefix", "oc"))
check("both run completes", r2b$ok)
if (r2b$ok) {
  knol_md_b <- draft_text(r2b$dir, "tables/oc_knol_table.md")
  check("footnote's primary RERI CI is delta's under --ci-method both",
        grepl("RERI \\(95% CI\\) = 3.74 \\(-1.84, 9.32\\)", knol_md_b))
  check("footnote explicitly names the MOVER sensitivity CI alongside delta's (not silently omitted)",
        grepl("delta method; MOVER sensitivity RERI 95% CI 3.74 \\(-11.43, 21.87\\) in tables", knol_md_b))
}

cat("\n2c. --report-p true renders into the Knol footnote and Results draft, not just the CSV\n")
r2c <- run("oc_reportp", c("--data", shQuote(oc_csv), "--exposure-a", "alc", "--exposure-b", "smk",
                           "--outcome", "oc", "--model", "logistic", "--covars=", "--covars-b=",
                           "--mode", "em", "--report-p", "true", "--prefix", "oc"))
check("report-p run completes", r2c$ok)
if (r2c$ok) {
  em_p <- read_csv2(r2c$dir, "tables/oc_interaction_measures.csv")
  # Exact values from this module's own build-time audit (tests/audit-
  # findings.md T-01/V-03): OCdata, em mode, no covariates, --report-p true.
  # Independently verified to equal interactionR 0.1.7's own (one-sided,
  # wrong) delta P values (0.09435 / 0.04787 / 0.12415) TIMES TWO -- the
  # regression target for "two_sided_p() must never be silently
  # unidirectionalized" (T-01: removing the "2 *" in either branch of
  # two_sided_p() makes the OLD test suite pass anyway; these exact digits
  # are the fix).
  reri_p <- em_p$p_value[em_p$term == "RERI"]; ap_p <- em_p$p_value[em_p$term == "AP"]; si_p <- em_p$p_value[em_p$term == "SI"]
  check("RERI P = 0.188700 (== interactionR's one-sided 0.09435 x 2)", near(reri_p, 0.188700, 1e-5), sprintf("got %.6f", reri_p))
  check("AP P = 0.095737 (== interactionR's one-sided 0.04787 x 2)", near(ap_p, 0.095737, 1e-5), sprintf("got %.6f", ap_p))
  check("SI P = 0.248299 (== interactionR's one-sided 0.12415 x 2)", near(si_p, 0.248299, 1e-5), sprintf("got %.6f", si_p))

  # Regression test for B-07: --report-p true used to fill the CSV's p_value
  # column (checked above) but never render into the two reader-facing
  # products (the Knol footnote, and draft/results.md).
  knol_md_p <- draft_text(r2c$dir, "tables/oc_knol_table.md")
  check("Knol footnote renders RERI/AP/SI's P values when --report-p true (not just the CSV) -- regression test for B-07",
        grepl("RERI \\(95% CI\\) = 3.74 \\(-1.84, 9.32\\); P = 0.189", knol_md_p) &&
          grepl("AP \\(95% CI\\) = 0.41 \\(-0.07, 0.90\\); P = 0.096", knol_md_p) &&
          grepl("SI \\(95% CI\\) = 1.87 \\(0.65, 5.42\\); P = 0.248", knol_md_p))
  dt_p <- draft_text(r2c$dir, "draft/oc_results.md")
  check("Results draft renders RERI/AP/SI's P values when --report-p true",
        grepl("RERI = 3.74 \\(-1.84, 9.32\\) \\(P = 0.189\\)", dt_p) && grepl("AP = 0.41 \\(-0.07, 0.90\\) \\(P = 0.096\\)", dt_p))
}

cat("\n2d. Additive-scale P formula description matches what two_sided_p() actually computed\n")
if (r2c$ok) {
  # Regression test for B-06: the plain (non-survey) OCdata run has
  # design_df=NA, so two_sided_p() takes the standard-normal branch --
  # Methods/notes must say "standard normal", never claim a t distribution
  # it did not use (and must never print the R function name "pnorm").
  mt_p <- draft_text(r2c$dir, "draft/oc_methods.md")
  check("Methods names the standard normal distribution for a non-survey run (not a fabricated t distribution)",
        grepl("standard normal distribution", mt_p))
  check("Methods/notes never print the R function name 'pnorm' -- regression test for B-06",
        !grepl("pnorm", mt_p, fixed = TRUE))
  em_notes <- read_csv2(r2c$dir, "tables/oc_interaction_measures.csv")
  check("interaction_measures.csv's notes column also avoids 'pnorm' and describes the real formula",
        !any(grepl("pnorm", em_notes$notes, fixed = TRUE)) && any(grepl("standard normal distribution", em_notes$notes)))
}

# ------------------------------------------------- 3. auto-recode & SI gate --
cat("\n3. Auto-recode-to-lowest-risk-reference and the SI computability gate\n")
r3 <- run("recode_auto", c("--data", shQuote(rc_csv), "--exposure-a", "a", "--exposure-b", "b",
                           "--outcome", "y", "--model", "logistic", "--covars=", "--covars-b=",
                           "--mode", "em", "--recode", "auto", "--prefix", "rc"))
check("recode=auto run completes", r3$ok, if (!r3$ok) utils::tail(strsplit(r3$log, "\n")[[1]], 8) else "")
if (r3$ok) {
  j3 <- if (requireNamespace("jsonlite", quietly = TRUE)) jsonlite::fromJSON(file.path(r3$dir, "rc_results.json")) else NULL
  if (!is.null(j3)) {
    check("recode was applied", isTRUE(j3$recoded))
    check("only exposure A was flipped (min-risk cell was the 'a alone' cell)", isTRUE(j3$flip_a) && isFALSE(j3$flip_b))
    check("post-recode RERI matches the hand-solved value (1.5079)", near(j3$RERI, 1.5079, 1e-2), sprintf("got %.6f", j3$RERI))
    check("post-recode SI matches the hand-solved value (1.6333)", near(j3$SI, 1.6333, 1e-2), sprintf("got %.6f", j3$SI))
    check("post-recode SI is estimable (finite, not NA)", is.finite(j3$SI))
  }
  qc3 <- read_csv2(r3$dir, "qc/rc_warnings.csv")
  check("IA-02 does not trigger when auto-recode succeeded", !qc3$triggered[qc3$id == "IA-02"])
}

cat("\n3a. Auto-recode direction is recorded in EVERY output product -- regression test for B-03/B-04\n")
r3a <- run("recode_labels", c("--data", shQuote(rct_csv), "--exposure-a", "a", "--exposure-b", "b",
                              "--outcome", "y", "--model", "logistic", "--covars=", "--covars-b=",
                              "--mode", "em", "--recode", "auto", "--prefix", "rct"))
check("recode with a text-coded (Yes/No) exposure completes", r3a$ok,
      if (!r3a$ok) utils::tail(strsplit(r3a$log, "\n")[[1]], 8) else "")
if (r3a$ok) {
  # Before this fix: the Knol table header showed a bare "a = 0"/"a = 1" even
  # for a Yes/No exposure (B-04, silently relabeled with no mapping recorded
  # anywhere), and after a Knol flip that "= 1" pointed at the WRONG original
  # category with no output product saying so (B-03).
  knol_md3a <- draft_text(r3a$dir, "tables/rct_knol_table.md")
  check("Knol table header shows the actual category label ('Yes'/'No'), not a bare '= 0'/'= 1'",
        grepl("a = Yes", knol_md3a) && grepl("a = No", knol_md3a) && !grepl("a = 0", knol_md3a) && !grepl("a = 1", knol_md3a))
  check("the recoded (post-flip) reference category is 'Yes' -- min-risk cell was 'a alone', so flip_a made the original high level ('Yes') the new reference",
        grepl("\\*\\*a = Yes\\*\\*", knol_md3a) || grepl("\\| a = Yes \\|", knol_md3a))
  mt3a <- draft_text(r3a$dir, "draft/rct_methods.md")
  check("Methods names the actual new reference category explicitly, e.g. '(a = Yes, b = 0)'",
        grepl("\\(a = Yes, b = 0\\)", mt3a))
  knol_footnote3a <- knol_md3a
  check("Knol footnote's recode line also names the actual reference category",
        grepl("lowest-risk cell \\(a = Yes, b = 0\\) is the reference", knol_footnote3a))
  spec3a <- draft_text(r3a$dir, "provenance/rct_spec_used.yaml")
  check("provenance/*_spec_used.yaml records the ORIGINAL as-observed coding (low: 'No', high: 'Yes') -- this did not exist anywhere before B-03/B-04's fix",
        grepl("exposure_a_original: \\{low: 'No', high: 'Yes'\\}", spec3a))
  check("provenance/*_spec_used.yaml records that the Knol flip was applied and the current reference",
        grepl("knol_flip_applied: true", spec3a) && grepl("flip_a: true", spec3a) && grepl("current_reference: \\{exposure_a: 'Yes'", spec3a))
}

cat("\n3b. --recode never keeps the wrong-sign reference and blocks the draft (IA-02)\n")
r3b <- run("recode_never", c("--data", shQuote(rc_csv), "--exposure-a", "a", "--exposure-b", "b",
                             "--outcome", "y", "--model", "logistic", "--covars=", "--covars-b=",
                             "--mode", "em", "--recode", "never", "--prefix", "nrc"))
check("recode=never run completes (a blocked draft is not a crash)", r3b$ok)
if (r3b$ok) {
  j3b <- if (requireNamespace("jsonlite", quietly = TRUE)) jsonlite::fromJSON(file.path(r3b$dir, "nrc_results.json")) else NULL
  if (!is.null(j3b)) {
    check("no recode happened", isFALSE(j3b$recoded))
    check("RERI has the un-recoded (negative) sign, per the hand-solved value (-0.5655)", near(j3b$RERI, -0.5655, 1e-2), sprintf("got %.6f", j3b$RERI))
    check("SI is NA (OR11 < 1, computability gate correctly refuses a number)", is.null(j3b$SI) || is.na(j3b$SI))
    check("draft was blocked (draft_blocked flag)", isTRUE(j3b$draft_blocked))
  }
  dt3b <- draft_text(r3b$dir, "draft/nrc_results.md")
  check("Results draft was actually withheld", grepl("WITHHELD", dt3b))
  qc3b <- read_csv2(r3b$dir, "qc/nrc_warnings.csv")
  check("IA-02 triggers and is blocking", qc3b$triggered[qc3b$id == "IA-02"] && qc3b$blocking[qc3b$id == "IA-02"])
  et3b <- read_csv2(r3b$dir, "tables/nrc_interaction_measures.csv")
  si_row <- et3b[et3b$term == "SI", ]
  check("SI row in interaction_measures.csv is NA with an explanatory note, never a number",
        is.na(si_row$estimate[1]) && grepl("not estimable", si_row$notes[1]))
}

cat("\n3c. --force overrides the IA-02 block and records the override\n")
r3c <- run("recode_never_force", c("--data", shQuote(rc_csv), "--exposure-a", "a", "--exposure-b", "b",
                                   "--outcome", "y", "--model", "logistic", "--covars=", "--covars-b=",
                                   "--mode", "em", "--recode", "never", "--force", "--prefix", "frc"))
check("run completes with --force", r3c$ok)
if (r3c$ok) {
  dt3c <- draft_text(r3c$dir, "draft/frc_results.md")
  check("--force produces the Results despite the blocking rule", grepl("Compared with participants", dt3c))
  spec_used <- draft_text(r3c$dir, "provenance/frc_spec_used.yaml")
  check("the override is recorded in provenance/", grepl("force_override_used: TRUE", spec_used))
  # Regression test for B-05's AP half: this fixture's un-recoded AP is
  # negative (RERI=-0.5655, OR11=0.6429 -> AP=-0.880) -- the sentence must
  # use the sub-additive wording, never a bare negative percentage
  # ("-88.0% of the ... risk is attributable to their interaction" was the
  # real, reproduced defect).
  check("negative AP uses the sub-additive wording, not a bare negative percentage",
        grepl("is negative, indicating a sub-additive", dt3c) && !grepl("-[0-9]+\\.[0-9]% of the", dt3c))
}

cat("\n3e. Sparse/separated Knol cell is caught and blocked (IA-13) -- regression test for B-05\n")
r3e <- run("sparse", c("--data", shQuote(sparse_csv), "--exposure-a", "a", "--exposure-b", "b",
                       "--outcome", "y", "--model", "logistic", "--covars=", "--covars-b=",
                       "--mode", "em", "--prefix", "sp"))
check("sparse run completes (a blocked draft is not a crash)", r3e$ok,
      if (!r3e$ok) utils::tail(strsplit(r3e$log, "\n")[[1]], 8) else "")
if (r3e$ok) {
  qc3e <- read_csv2(r3e$dir, "qc/sp_warnings.csv")
  check("IA-13 triggers and is blocking on a cell with 0 events", qc3e$triggered[qc3e$id == "IA-13"] && qc3e$blocking[qc3e$id == "IA-13"])
  dt3e <- draft_text(r3e$dir, "draft/sp_results.md")
  check("draft was withheld (an astronomical OR/RERI never reached the draft)", grepl("WITHHELD", dt3e))
  # Also confirm the OTHER standing checks (reference-cell CI is legitimately
  # NA) do NOT themselves trigger IA-13 -- regression test for a real bug
  # caught while building this fix: the gate initially included the
  # reference cell's own (always-NA-by-design) CI in its finite-CI check,
  # which made IA-13 fire on every single run, including the clean OCdata one.
  qc1_clean <- read_csv2(r1$dir, "qc/oc_warnings.csv")
  check("IA-13 does NOT trigger on the clean OCdata run (the reference cell's NA CI must not be misread as non-finite)",
        !qc1_clean$triggered[qc1_clean$id == "IA-13"])
}

cat("\n3f. --scan-draft feeds a user-supplied manuscript into IA-08..IA-11 -- regression test for B-09\n")
scan_draft_path <- file.path(tmp, "bad_draft.txt")
writeLines(c(
  "The association was significant in men but not in women, suggesting effect heterogeneity.",
  "30.2% of hypertension cases were caused by the interaction between trouble sleeping and depression."
), scan_draft_path)
r3f <- run("scandraft", c("--data", shQuote(oc_csv), "--exposure-a", "alc", "--exposure-b", "smk",
                          "--outcome", "oc", "--model", "logistic", "--covars=", "--covars-b=",
                          "--mode", "em", "--scan-draft", shQuote(scan_draft_path), "--prefix", "sd"))
check("--scan-draft run completes", r3f$ok, if (!r3f$ok) utils::tail(strsplit(r3f$log, "\n")[[1]], 8) else "")
if (r3f$ok) {
  qc3f <- read_csv2(r3f$dir, "qc/sd_warnings.csv")
  check("IA-10 triggers on the scanned draft's difference-in-significance fallacy",
        qc3f$triggered[qc3f$id == "IA-10"])
  check("IA-11 triggers on the scanned draft's AP over-generalisation",
        qc3f$triggered[qc3f$id == "IA-11"])
  check("IA-10/IA-11 are non-blocking (the run's OWN draft is still produced; only the scanned text is flagged)",
        !qc3f$blocking[qc3f$id == "IA-10"] && !qc3f$blocking[qc3f$id == "IA-11"])
}

# --------------------------------------------------------- 4. survey mode --
cat("\n4. Complex survey design (svyglm quasibinomial), interaction mode, ci-method both\n")
r4 <- run("svy", c("--data", shQuote(sv_csv), "--exposure-a", "a", "--exposure-b", "b",
                   "--outcome", "y", "--model", "logistic", "--covars", "age", "--covars-b", "age",
                   "--mode", "interaction", "--ci-method", "both",
                   "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu", "--prefix", "svy"))
check("survey run completes", r4$ok, if (!r4$ok) utils::tail(strsplit(r4$log, "\n")[[1]], 8) else "")
if (r4$ok) {
  j4 <- if (requireNamespace("jsonlite", quietly = TRUE)) jsonlite::fromJSON(file.path(r4$dir, "svy_results.json")) else NULL
  if (!is.null(j4)) check("results.json flags survey_weighted", isTRUE(j4$survey_weighted))
  et4 <- read_csv2(r4$dir, "tables/svy_interaction_measures.csv")
  check("interaction_measures.csv has 5 rows under ci-method both (RERI appears twice: delta + MOVER)",
        nrow(et4) == 5 && sum(et4$term == "RERI") == 2)
  check("survey-mode rows carry weighted=TRUE and a finite design_df", all(et4$weighted) && all(is.finite(et4$design_df)))
  knol_md4 <- draft_text(r4$dir, "tables/svy_knol_table.md")
  check("interaction-mode Knol table has the bottom 'within strata of a' row (Table 3, not Table 1)",
        grepl("within strata of a", knol_md4))
  mt4 <- draft_text(r4$dir, "draft/svy_methods.md")
  check("Methods states the design-df basis for the multiplicative test", grepl("design degrees of freedom", mt4))
  check("no duplicated 'design degrees of freedom' phrase (regression test)",
        !grepl("design degrees of freedom \\(design degrees of freedom", mt4))
  check("software statement names 'survey' (this run is weighted)", grepl("survey", mt4))
  check("produced tables/svy_cell_risks.csv (survey mode only; regression test for the svyby() se-column-naming bug)",
        file.exists(file.path(r4$dir, "tables", "svy_cell_risks.csv")))
  if (file.exists(file.path(r4$dir, "tables", "svy_cell_risks.csv"))) {
    cr4 <- read_csv2(r4$dir, "tables/svy_cell_risks.csv")
    check("cell_risks.csv has 4 rows (one per a x b cell) with finite weighted_risk/se, not an empty/mismatched table",
          nrow(cr4) == 4 && all(is.finite(cr4$weighted_risk)) && all(is.finite(cr4$se)))
  }
  # Regression tests for B-06 (weighted P formula) and the "A dimension 2"
  # function-name/CLI-flag blockers: a weighted run's design_df is finite
  # here, so Methods/notes must claim a t distribution (never a fabricated
  # standard normal), and neither Methods nor the CSV notes may print the R
  # function names "regTermTest"/"pnorm" or the package-qualified
  # "survey::regTermTest()".
  check("Methods claims a t distribution with the design df for a weighted run (not a fabricated normal)",
        grepl("t distribution with [0-9]+ design degrees of freedom", mt4))
  check("Methods never prints the function name 'regTermTest' or 'survey::' -- regression test for the 'A dimension 2' blocker",
        !grepl("regTermTest", mt4, fixed = TRUE) && !grepl("survey::", mt4, fixed = TRUE))
  et4_notes <- et4$notes[et4$term %in% c("RERI", "AP", "SI")]
  check("interaction_measures.csv's notes describe the t-distribution formula for a weighted run, never 'pnorm'",
        !any(grepl("pnorm", et4_notes, fixed = TRUE)))
}

cat("\n4a. Cox + high event rate: IA-05/Methods/console agree there is NO scale-sensitivity table -- regression test for B-02\n")
cox_fixture <- rbind(mk_cell(0, 0, 5, 15), mk_cell(1, 0, 8, 12), mk_cell(0, 1, 6, 14), mk_cell(1, 1, 4, 16))
names(cox_fixture) <- c("a", "b", "y")
set.seed(7)
cox_fixture$time <- round(stats::rexp(nrow(cox_fixture), rate = 0.2), 2) + 0.01
cox_csv <- file.path(tmp, "cox.csv"); utils::write.csv(cox_fixture, cox_csv, row.names = FALSE)
r4a <- run("cox_highprev", c("--data", shQuote(cox_csv), "--exposure-a", "a", "--exposure-b", "b",
                             "--outcome", "y", "--model", "cox", "--time", "time", "--covars=", "--covars-b=",
                             "--mode", "em", "--prefix", "cx"))
check("Cox run at high event rate completes", r4a$ok, if (!r4a$ok) utils::tail(strsplit(r4a$log, "\n")[[1]], 8) else "")
if (r4a$ok) {
  check("no tables/*_scale_sensitivity.csv was written for a Cox run (not implemented in this engine version)",
        !file.exists(file.path(r4a$dir, "tables", "cx_scale_sensitivity.csv")))
  qc4a <- read_csv2(r4a$dir, "qc/cx_warnings.csv")
  ia05_msg <- qc4a$message[qc4a$id == "IA-05"]
  check("IA-05 (if triggered) does NOT claim a sensitivity table was added for a Cox run",
        isFALSE(qc4a$triggered[qc4a$id == "IA-05"]) || !grepl("has been added", ia05_msg, fixed = TRUE))
  mt4a <- draft_text(r4a$dir, "draft/cx_methods.md")
  check("Methods never claims prevalence 'did not exceed 20%' when it demonstrably did (event rate here is 65%)",
        !grepl("did not exceed 20", mt4a))
  check("Methods says hazard ratios, not odds ratios, for a Cox run",
        grepl("hazard ratios", mt4a) && !grepl("computed from odds ratios", mt4a))
}

cat("\n4b. --scale or on a common outcome: IA-05/Methods/console agree there is NO scale-sensitivity table\n")
r4b <- run("scale_or", c("--data", shQuote(cox_csv), "--exposure-a", "a", "--exposure-b", "b",
                         "--outcome", "y", "--model", "logistic", "--scale", "or", "--covars=", "--covars-b=",
                         "--mode", "em", "--prefix", "orf"))
check("--scale or run completes", r4b$ok)
if (r4b$ok) {
  check("no tables/*_scale_sensitivity.csv was written when --scale or forced the primary scale",
        !file.exists(file.path(r4b$dir, "tables", "orf_scale_sensitivity.csv")))
  qc4b <- read_csv2(r4b$dir, "qc/orf_warnings.csv")
  ia05_msg_b <- qc4b$message[qc4b$id == "IA-05"]
  check("IA-05 (if triggered) explains --scale or is why no sensitivity table exists, not a false 'has been added'",
        isFALSE(qc4b$triggered[qc4b$id == "IA-05"]) || (grepl("--scale or", ia05_msg_b, fixed = TRUE) && !grepl("has been added", ia05_msg_b, fixed = TRUE)))
}

# ----------------------------------------------------------- 5. --labels ----
cat("\n5. --labels substitutes display names, with a multi-covariate list (regression test for .disp() vectorization)\n")
r5 <- run("labels", c("--data", shQuote(sv_csv), "--exposure-a", "a", "--exposure-b", "b",
                      "--outcome", "y", "--model", "logistic", "--covars", "age", "--covars-b", "age",
                      "--mode", "interaction",
                      "--labels", shQuote("a=Exposure A;b=Exposure B;y=Outcome Y;age=Age"), "--prefix", "lbl"))
check("run with --labels and multi-name covars completes without a length>1 condition error", r5$ok,
      if (!r5$ok) utils::tail(strsplit(r5$log, "\n")[[1]], 8) else "")
if (r5$ok) {
  mt5 <- draft_text(r5$dir, "draft/lbl_methods.md")
  check("--labels display name appears in the drafted Methods", grepl("Exposure A", mt5) && grepl("Outcome Y", mt5))
  et5 <- read_csv2(r5$dir, "tables/lbl_interaction_measures.csv")
  check("the underlying .csv still carries raw column semantics (machine-readable, unaffected by --labels)",
        nrow(et5) > 0)
}

cat("\n5b. --labels also applies to the Chinese summary -- regression test for the 'A dimension 2' blocker\n")
r5b <- run("labels_cn", c("--data", shQuote(sv_csv), "--exposure-a", "a", "--exposure-b", "b",
                          "--outcome", "y", "--model", "logistic", "--covars", "age", "--covars-b", "age",
                          "--mode", "interaction", "--lang", "both",
                          "--labels", shQuote("a=Exposure A;b=Exposure B;y=Outcome Y;age=Age"), "--prefix", "lblcn"))
check("run with --labels and --lang both completes", r5b$ok,
      if (!r5b$ok) utils::tail(strsplit(r5b$log, "\n")[[1]], 8) else "")
if (r5b$ok) {
  dt5b <- draft_text(r5b$dir, "draft/lblcn_results.md")
  cn_part <- sub(".*Chinese summary", "", dt5b)
  # Before this fix, methods_cn()/results_cn() read res$exposure_a/
  # res$exposure_b/res$covars directly (never through .disp()), so the
  # Chinese summary printed raw column names ("a", "b", "age") even on a
  # run that supplied full --labels and got a clean English Methods section.
  check("Chinese summary uses the --labels display names, not raw column names",
        grepl("Exposure A", cn_part, fixed = TRUE) && grepl("Exposure B", cn_part, fixed = TRUE))
  check("Chinese summary never prints the raw column names 'a'/'b' as bare tokens",
        !grepl("\\ba\\b x \\bb\\b", cn_part))
  check("Chinese summary never prints the R function name 'regTermTest'",
        !grepl("regTermTest", cn_part, fixed = TRUE))
}

# ------------------------------------------------------ 6. boot ci-method --
cat("\n6. --ci-method boot computes AP's bootstrap CI only, never RERI/SI's\n")
r6 <- run("boot", c("--data", shQuote(oc_csv), "--exposure-a", "alc", "--exposure-b", "smk",
                    "--outcome", "oc", "--model", "logistic", "--covars=", "--covars-b=",
                    "--mode", "em", "--ci-method", "boot", "--boot-r", "150", "--seed", "1", "--prefix", "bt"))
check("boot run completes", r6$ok, if (!r6$ok) utils::tail(strsplit(r6$log, "\n")[[1]], 8) else "")
if (r6$ok) {
  et6 <- read_csv2(r6$dir, "tables/bt_interaction_measures.csv")
  boot_rows <- et6[grepl("bootstrap", et6$test_name %||% "", fixed = TRUE) | grepl("percentile", et6$notes %||% "", fixed = TRUE), ]
  boot_ap_row <- et6[et6$term == "AP" & !is.na(et6$ci_level) & abs(et6$ci_level - 0.90) < 1e-9, ]
  check("a bootstrap AP row (90% CI) was added", nrow(boot_ap_row) == 1)
  check("RERI never got a bootstrap row (MUST-NEVER rule 6)",
        !any(et6$term == "RERI" & grepl("bootstrap", et6$test_name %||% rep("", nrow(et6)), fixed = TRUE)))
  check("SI never got a bootstrap row (MUST-NEVER rule 6)",
        !any(et6$term == "SI" & grepl("bootstrap", et6$test_name %||% rep("", nrow(et6)), fixed = TRUE)))
}

# ------------------------------------------------------- 7. hard guardrails --
cat("\n7. Hard-error guardrails\n")
r7a <- run("bad_covars_b", c("--data", shQuote(oc_csv), "--exposure-a", "alc", "--exposure-b", "smk",
                             "--outcome", "oc", "--model", "logistic", "--covars=", "--mode", "interaction", "--prefix", "e"))
check("--mode interaction without --covars-b is rejected (MS_MISSING_FIELD)",
      !r7a$ok && grepl("MS_MISSING_FIELD", r7a$log))

r7b <- run("bad_multicat", c("--data", shQuote(mc_csv), "--exposure-a", "a", "--exposure-b", "b",
                             "--outcome", "y", "--model", "logistic", "--covars=", "--covars-b=",
                             "--mode", "em", "--prefix", "e"))
check("a 3-level exposure is rejected (MS_INVALID_PARAMETER), not silently collapsed",
      !r7b$ok && grepl("MS_INVALID_PARAMETER", r7b$log))

r7c <- run("bad_samecol", c("--data", shQuote(oc_csv), "--exposure-a", "alc", "--exposure-b", "alc",
                            "--outcome", "oc", "--model", "logistic", "--covars=", "--covars-b=",
                            "--mode", "em", "--prefix", "e"))
check("exposure-a == exposure-b is rejected", !r7c$ok && grepl("MS_INVALID_PARAMETER", r7c$log))

r7d <- run("bad_expo_in_covars", c("--data", shQuote(oc_csv), "--exposure-a", "alc", "--exposure-b", "smk",
                                   "--outcome", "oc", "--model", "logistic", "--covars", "alc", "--covars-b=",
                                   "--mode", "em", "--prefix", "e"))
check("an exposure duplicated in --covars is rejected", !r7d$ok && grepl("MS_INVALID_PARAMETER", r7d$log))

r7e <- run("bad_cox_time", c("--data", shQuote(oc_csv), "--exposure-a", "alc", "--exposure-b", "smk",
                             "--outcome", "oc", "--model", "cox", "--covars=", "--covars-b=", "--mode", "em", "--prefix", "e"))
check("--model cox without --time is rejected", !r7e$ok)

r7f <- run("bad_model", c("--data", shQuote(oc_csv), "--exposure-a", "alc", "--exposure-b", "smk",
                          "--outcome", "oc", "--model", "linear", "--covars=", "--covars-b=", "--mode", "em", "--prefix", "e"))
check("--model linear is rejected (RERI/AP/SI are only defined on a ratio scale)", !r7f$ok && grepl("MS_INVALID_PARAMETER", r7f$log))

r7g <- run("bad_col", c("--data", shQuote(oc_csv), "--exposure-a", "not_a_column", "--exposure-b", "smk",
                        "--outcome", "oc", "--model", "logistic", "--covars=", "--covars-b=", "--mode", "em", "--prefix", "e"))
check("unknown exposure column is rejected", !r7g$ok && grepl("MS_MISSING_COLUMNS", r7g$log))

# ------------------------------------------------------------ 8. IA-12 -----
cat("\n8. IA-12 optional cross-module model_spec_hash check\n")
r8 <- run("ia12", c("--data", shQuote(oc_csv), "--exposure-a", "alc", "--exposure-b", "smk",
                    "--outcome", "oc", "--model", "logistic", "--covars=", "--covars-b=",
                    "--mode", "em", "--assoc-model-spec-hash", "deadbeef", "--prefix", "ia12"))
check("IA-12 run completes", r8$ok)
if (r8$ok) {
  qc8 <- read_csv2(r8$dir, "qc/ia12_warnings.csv")
  check("IA-12 triggers on a deliberately mismatched hash", qc8$triggered[qc8$id == "IA-12"])
}

# ------------------------------- 9. --covars-b enters the fitted model (B6) --
cat("\n9. --covars-b is part of the fitted adjustment set, the Methods says so, and IA-04 audits it (B6)\n")
set.seed(6060)
n9 <- 3000
sex9 <- stats::rbinom(n9, 1, 0.5)
age9 <- round(stats::rnorm(n9, 50, 10))
a9 <- stats::rbinom(n9, 1, stats::plogis(-0.5 + 0.02 * (age9 - 50)))
b9 <- stats::rbinom(n9, 1, stats::plogis(-1 + 1.5 * sex9))
y9 <- stats::rbinom(n9, 1, stats::plogis(-2.5 + 0.6 * a9 + 0.5 * b9 + 0.4 * a9 * b9 + 0.03 * (age9 - 50) + 1.0 * sex9))
d9 <- data.frame(a = a9, b = b9, y = y9, age = age9, sex = sex9)
cb_csv <- file.path(tmp, "covars_b.csv"); utils::write.csv(d9, cb_csv, row.names = FALSE)
reri_of <- function(f) {
  cf <- stats::coef(f)
  exp(cf["a"] + cf["b"] + cf["a:b"]) - exp(cf["a"]) - exp(cf["b"]) + 1
}
reri_union <- unname(reri_of(stats::glm(y ~ a * b + age + sex, data = d9, family = stats::binomial())))
reri_covars_only <- unname(reri_of(stats::glm(y ~ a * b + age, data = d9, family = stats::binomial())))
r9 <- run("covars_b", c("--data", shQuote(cb_csv), "--exposure-a", "a", "--exposure-b", "b",
                        "--outcome", "y", "--model", "logistic", "--covars", "age", "--covars-b", "sex",
                        "--mode", "interaction", "--prefix", "cb"))
check("--covars age --covars-b sex run completes", r9$ok, if (!r9$ok) utils::tail(strsplit(r9$log, "\n")[[1]], 8) else "")
if (r9$ok) {
  j9 <- jsonlite::fromJSON(file.path(r9$dir, "cb_results.json"))
  check("fixture separates the two models (RERI with vs without sex differ by > 0.05)",
        abs(reri_union - reri_covars_only) > 0.05, sprintf("union=%.4f covars-only=%.4f", reri_union, reri_covars_only))
  check("engine RERI == glm(y ~ a*b + age + sex) RERI (B6: --covars-b used to be ignored by the fit)",
        near(j9$RERI, reri_union, 1e-6), sprintf("engine=%.6f union=%.6f covars-only=%.6f", j9$RERI, reri_union, reri_covars_only))
  mt9 <- draft_text(r9$dir, "draft/cb_methods.md")
  check("Methods lists the fitted adjustment set including the --covars-b variable",
        grepl("adjusted for age, sex", mt9, fixed = TRUE))
  check("Methods no longer carries the 'additionally considered adjusted for' sentence",
        !grepl("additionally considered", mt9, fixed = TRUE))
  qc9 <- read_csv2(r9$dir, "qc/cb_warnings.csv")
  check("IA-04 is not triggered when --covars-b is in the fitted set", isFALSE(qc9$triggered[qc9$id == "IA-04"]))
}
# IA-04 as a real check (unit level): a covars_b variable missing from the fitted set triggers it
qc_env <- new.env()
qc_env$`%||%` <- `%||%`
sys.source(normalizePath(file.path(here, "..", "scripts", "interaction_qc.R"), mustWork = TRUE), envir = qc_env)
qc_bad <- qc_env$run_qc(list(mode = "interaction", covars_b = c("sex"), covars_fit = c("age"), additive_ok = TRUE))
qc_good <- qc_env$run_qc(list(mode = "interaction", covars_b = c("sex"), covars_fit = c("age", "sex"), additive_ok = TRUE))
check("IA-04 triggers when a --covars-b variable is absent from the fitted adjustment set (B6)",
      isTRUE(qc_bad$triggered[qc_bad$id == "IA-04"]))
check("IA-04 stays quiet when every --covars-b variable was fitted",
      isFALSE(qc_good$triggered[qc_good$id == "IA-04"]))

# Regression: an explicitly requested RR sensitivity leaves the OR primary.
check("requested RR sensitivity is described on its actual scale", isTRUE(tryCatch({
  source(file.path(here, "test_scale_claim.R"), local = TRUE)
  TRUE
}, error = function(e) { cat(conditionMessage(e), "\n"); FALSE })))

# Regression: paper-facing confidence levels agree with interval endpoints.
check("interaction interval labels follow alpha", isTRUE(tryCatch({
  source(file.path(here, "test_ci_level.R"), local = TRUE)
  TRUE
}, error = function(e) { cat(conditionMessage(e), "\n"); FALSE })))

# ------------------------------------------------------------------ done ----
cat("\n")
if (length(fails)) {
  cat(sprintf("FAILED %d check(s):\n  - %s\n", length(fails), paste(fails, collapse = "\n  - ")))
  quit(status = 1)
}
cat("All checks passed.\n")
cat(sprintf("Artefacts under %s\n", tmp))

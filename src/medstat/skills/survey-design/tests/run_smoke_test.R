#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise run_survey_audit.R end to end and check the
# invariants that must hold regardless of the data.
#
#   Rscript tests/run_smoke_test.R
#
# Data is synthesized in-process (no network, no bundled fixture file) using
# the same "15 strata x 2 PSU, one rare domain confined to a single PSU per
# stratum" construction the source report's s03/s05 scripts used to produce
# the reference numbers in research/phase2/P0-survey-design.md Sec 2.2.
# Exits non-zero if any check fails.

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
runner <- normalizePath(file.path(here, "..", "scripts", "run_survey_audit.R"), mustWork = TRUE)
tmp <- file.path(tempdir(), "survey_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
isnull <- function(v) is.null(v) || length(v) == 0 || (length(v) == 1 && is.na(v))
isnum  <- function(v) !isnull(v) && is.finite(suppressWarnings(as.numeric(v)))
fails <- character(0)
check <- function(label, ok, detail = "") {
  # detail may arrive as a multi-line vector; collapse so sprintf()/nzchar()
  # never see length > 1.
  detail <- paste(detail, collapse = " | ")
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}

# ------------------------------------------------------------------- data ----
# 15 strata x 2 PSU (mirrors a single standard NHANES 2-year cycle: 30 PSU,
# 15 strata, df = 15). A `rare` domain is confined to PSU 1 in strata 5-8,
# so subsetting to rare==1 empties PSU 2 in those strata -> lonely PSU.
set.seed(20260814)
n_per_cell <- 40
strat <- rep(1:15, each = 2 * n_per_cell)
psu <- rep(rep(1:2, each = n_per_cell), times = 15)
n <- length(strat)
d <- data.frame(
  SDMVSTRA = strat, SDMVPSU = psu,
  WTMEC2YR = stats::runif(n, 8000, 40000),
  WTINT2YR = stats::runif(n, 8000, 40000),
  age = round(stats::runif(n, 18, 80)),
  sex = sample(c("M", "F"), n, replace = TRUE),
  bmi = round(stats::rnorm(n, 27, 5), 1),
  cycle = "2015-2016",
  SDDSRVYR = 9
)
# rare covers strata 1-8 in full, but only PSU=1 within strata 5-8, so
# subsetting to rare==1 leaves strata 5-8 with a single surviving PSU each
# (lonely) while strata 1-4 keep both -- the same shape P0-survey-design.md
# Sec 2.2's s05_mech.R construction uses to produce a nonzero, non-degenerate
# domain design df.
d$rare <- 0L
d$rare[d$SDMVSTRA %in% 1:8] <- 1L
d$rare[d$SDMVSTRA %in% 5:8 & d$SDMVPSU == 2] <- 0L
d$bmi[sample(seq_len(n), 20)] <- NA
csv <- file.path(tmp, "synthetic_nhanes.csv")
utils::write.csv(d, csv, row.names = FALSE)
cat(sprintf("Test data: n = %d, %d strata x 2 PSU\n\n", nrow(d), length(unique(d$SDMVSTRA))))

run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  # Quote every not-already-quoted arg: on Unix system2() joins args into a
  # sh -c string, so an unquoted domain expression like age>=40 becomes a
  # shell REDIRECTION (writes a file literally named "=40" and truncates the
  # arg list); ';' likewise splits the command. Windows cmd has neither
  # behavior, which is why this only surfaced on the container route.
  .q <- function(a) if (grepl("^(['\"]).*\\1$", a)) a else shQuote(a)
  res <- suppressWarnings(system2("Rscript", c(shQuote(runner), vapply(args, .q, character(1)), "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status")
  list(ok = is.null(status) || status == 0, log = paste(res, collapse = "\n"), dir = out)
}
files_in <- function(dir) list.files(dir)
jread <- function(dir, prefix = "survey") {
  f <- file.path(dir, paste0(prefix, "_design_audit.json"))
  if (!file.exists(f) || !requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  jsonlite::fromJSON(f)
}

# ---------------------------------------------- 0. direct engine regression --
# audit-findings.md: mutating safe_domain()'s non-MI branch to the exact
# filter-then-rebuild anti-pattern it exists to prevent left all 44 prior
# smoke-test checks green, because nothing in this file ever compared an SE
# (or any quantity) between the sanctioned subset()-based domain and that
# anti-pattern. This section sources _shared/scripts/survey_design.R
# directly (read-only use of the shared library's own public functions --
# not a modification of it) and builds the SAME "rare==1" domain two ways:
# via safe_domain() (subset() on the full design) and via the anti-pattern
# (filter the data.frame first, then a fresh svydesign() on the filtered
# rows), then compares SE(svymean(~bmi)) under survey.lonely.psu="adjust"
# with survey.adjust.domain.lonely=TRUE -- the one combination where the
# two constructions are proven (empirically, not asserted on faith) to
# diverge, because adjust.domain.lonely only has an effect when the design
# survey recognizes as a genuine domain of a larger sample, which the
# filter-then-rebuild design is not. A future change that collapses
# safe_domain() to the anti-pattern makes this section fail.
cat("0. Direct engine regression: subset()-domain vs filter-then-rebuild must diverge\n")
shared_dir <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
source(file.path(shared_dir, "survey_design.R"))
des_full0  <- build_design(d, weights = "WTMEC2YR", svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU")
des_right0 <- safe_domain(des_full0, expr = "rare==1")
d_filtered0 <- d[d$rare == 1, , drop = FALSE]
des_wrong0 <- survey::svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTMEC2YR, nest = TRUE, data = d_filtered0)
old_lonely0 <- getOption("survey.lonely.psu"); old_adj0 <- getOption("survey.adjust.domain.lonely")
options(survey.lonely.psu = "adjust", survey.adjust.domain.lonely = TRUE)
se_right0 <- suppressWarnings(tryCatch(survey::SE(survey::svymean(~bmi, des_right0, na.rm = TRUE))[1], error = function(e) NA_real_))
se_wrong0 <- suppressWarnings(tryCatch(survey::SE(survey::svymean(~bmi, des_wrong0, na.rm = TRUE))[1], error = function(e) NA_real_))
options(survey.lonely.psu = old_lonely0, survey.adjust.domain.lonely = old_adj0)
check("safe_domain()'s subset()-based SE differs from the filter-then-rebuild anti-pattern's SE (adjust.domain.lonely=TRUE, the case this module's subset()-only design exists to get right)",
      isnum(se_right0) && isnum(se_wrong0) && abs(se_right0 - se_wrong0) / se_wrong0 > 0.02,
      sprintf("SE subset=%.6f SE filter-rebuild=%.6f (ratio %.4f)", se_right0, se_wrong0, se_right0 / se_wrong0))

# ------------------------------------------------------- 1. plain design -----
cat("1. Plain design, no domain, no cycle pooling\n")
r1 <- run("plain", c("--data", shQuote(csv), "--weights", "WTMEC2YR",
                     "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU"))
check("runs without error", r1$ok, if (!r1$ok) utils::tail(strsplit(r1$log, "\n")[[1]], 5) else "")
if (r1$ok) {
  f <- files_in(r1$dir)
  for (want in c("survey_design.rds", "survey_design_audit.md", "survey_design_audit.json",
                 "survey_methods_snippet.md")) {
    check(sprintf("produced %s", want), want %in% f)
  }
  a <- jread(r1$dir)
  if (!is.null(a)) {
    check("full design has df = 15 (30 PSU - 15 strata)", a$checks$design_df$value == 15,
          sprintf("got %s", a$checks$design_df$value))
    check("no lonely PSU on the full design", a$checks$lonely_psu_count$value == 0)
    check("cycle_combination PASS on single-cycle data with no cycle_var",
          a$checks$cycle_combination$status == "PASS")
    check("subset_provenance is not built-via-subset (this is the full design)",
          isnull(a$checks$subset_provenance$value$built_via_subset))
    check("nest_check PASS (nest=TRUE)", a$checks$nest_check$status == "PASS")
  }
  draft <- paste(readLines(file.path(r1$dir, "survey_methods_snippet.md"), warn = FALSE, encoding = "UTF-8"),
                collapse = " ")
  check("draft mentions Taylor series linearization", grepl("Taylor series linearization", draft))
  check("draft does not silently claim a domain that was not requested", !grepl("Subgroup/complete-case", draft))
}

# --------------------------------------------------- 2. lonely-PSU domain ----
cat("\n2. Domain that empties PSU 2 in strata 5-8 (lonely PSU, mirrors P0 Sec 2.2)\n")
r2 <- run("rare_domain", c("--data", shQuote(csv), "--weights", "WTMEC2YR",
                           "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU",
                           "--domain", "rare==1", "--domain-label", "rare==1"))
check("runs without error", r2$ok, if (!r2$ok) utils::tail(strsplit(r2$log, "\n")[[1]], 5) else "")
if (r2$ok) {
  a2 <- jread(r2$dir)
  if (!is.null(a2)) {
    check("lonely PSU detected in the domain", a2$checks$lonely_psu_count$value > 0,
          sprintf("count = %s", a2$checks$lonely_psu_count$value))
    check("subset_provenance is TRUE (built via subset())",
          isTRUE(a2$checks$subset_provenance$value$built_via_subset))
    check("design_df for the domain is smaller than the full design's 15 and > 0",
          isnum(a2$checks$design_df$value) && a2$checks$design_df$value < 15 &&
            a2$checks$design_df$value > 0,
          sprintf("df = %s", a2$checks$design_df$value))
  }
  check("lonely PSU sensitivity CSV was written", "survey_lonely_psu_sensitivity.csv" %in% files_in(r2$dir))
  if ("survey_lonely_psu_sensitivity.csv" %in% files_in(r2$dir)) {
    sens <- utils::read.csv(file.path(r2$dir, "survey_lonely_psu_sensitivity.csv"))
    check("sensitivity table has all 5 lonely.psu settings x 2 adjust settings (10 rows)", nrow(sens) == 10,
          sprintf("got %d rows", nrow(sens)))
    check("sensitivity SE spreads across settings (not a constant column)",
          length(unique(round(sens$se[is.finite(sens$se)], 6))) > 1)
  }
  draft2 <- paste(readLines(file.path(r2$dir, "survey_methods_snippet.md"), warn = FALSE, encoding = "UTF-8"),
                  collapse = " ")
  check("draft discloses the domain via subset()", grepl("Subgroup/complete-case", draft2))
  check("draft discloses the lonely PSU sensitivity file", grepl("lonely_psu_sensitivity.csv", draft2))
}

# -------------------------------------------------- 3. multi-cycle pooling ---
cat("\n3. Multi-cycle pooling (2 cycles): weight must be halved, not left raw\n")
d3 <- d; d3$cycle <- rep(c("2015-2016", "2017-2018"), length.out = nrow(d3))
csv3 <- file.path(tmp, "two_cycle.csv"); utils::write.csv(d3, csv3, row.names = FALSE)
r3 <- run("two_cycle", c("--data", shQuote(csv3), "--weights", "WTMEC2YR",
                         "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU",
                         "--cycle-var", "cycle"))
check("runs without error", r3$ok, if (!r3$ok) utils::tail(strsplit(r3$log, "\n")[[1]], 5) else "")
if (r3$ok) {
  a3 <- jread(r3$dir)
  if (!is.null(a3)) {
    coefs <- a3$checks$cycle_combination$value$coefficients
    check("both cycles got coefficient 0.5 (1/N for N=2 standard cycles)",
          all(abs(coefs - 0.5) < 1e-9), sprintf("coefs = %s", paste(coefs, collapse = ",")))
    check("cycle_combination PASS", a3$checks$cycle_combination$status == "PASS")
  }
  draft3 <- paste(readLines(file.path(r3$dir, "survey_methods_snippet.md"), warn = FALSE, encoding = "UTF-8"),
                  collapse = " ")
  check("draft mentions the combining-cycles coefficient", grepl("combining-cycles", draft3))
}

# --------------------------------------- 3b. pooled cycles without cycle_var -
cat("\n3b. Pooled cycles WITHOUT --cycle-var must FAIL, not silently PASS\n")
d3b <- d3; d3b$SDDSRVYR <- rep(c(9, 10), length.out = nrow(d3b))
csv3b <- file.path(tmp, "two_cycle_no_var.csv"); utils::write.csv(d3b, csv3b, row.names = FALSE)
r3b <- run("two_cycle_no_var", c("--data", shQuote(csv3b), "--weights", "WTMEC2YR",
                                 "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU"))
check("runs without error (audit still completes)", r3b$ok)
if (r3b$ok) {
  a3b <- jread(r3b$dir)
  if (!is.null(a3b)) {
    check("cycle_combination FAILs when SDDSRVYR has >1 value and no --cycle-var was given",
          a3b$checks$cycle_combination$status == "FAIL")
    check("overall status is FAIL", a3b$status == "FAIL")
  }
}

# ---------------------------------------------- 4. 2017-March 2020 special ---
cat("\n4. 2017-March 2020 special-case merge coefficient (3.2/5.2)\n")
d4 <- d; d4$cycle <- rep(c("2015-2016", "2017-2020"), length.out = nrow(d4))
csv4 <- file.path(tmp, "pp_cycle.csv"); utils::write.csv(d4, csv4, row.names = FALSE)
r4 <- run("pp_cycle", c("--data", shQuote(csv4), "--weights", "WTMEC2YR",
                        "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU",
                        "--cycle-var", "cycle"))
check("runs without error", r4$ok, if (!r4$ok) utils::tail(strsplit(r4$log, "\n")[[1]], 5) else "")
if (r4$ok) {
  a4 <- jread(r4$dir)
  if (!is.null(a4)) {
    check("2017-March 2020 special case flagged", isTRUE(a4$checks$cycle_combination$value$hit_2017_march2020))
    coefs4 <- a4$checks$cycle_combination$value$coefficients
    codes4 <- a4$checks$cycle_combination$value$codes
    exp2020 <- 3.2 / 5.2
    exp2016 <- 2.0 / 5.2
    got2020 <- coefs4[grepl("2017", codes4)]
    got2016 <- coefs4[grepl("2015", codes4)]
    check("2017-2020 coefficient is 3.2/5.2", abs(got2020 - exp2020) < 1e-6, sprintf("got %.6f", got2020))
    check("2015-2016 coefficient is 2/5.2", abs(got2016 - exp2016) < 1e-6, sprintf("got %.6f", got2016))
  }
  draft4 <- paste(readLines(file.path(r4$dir, "survey_methods_snippet.md"), warn = FALSE, encoding = "UTF-8"),
                  collapse = " ")
  check("draft cites PMID 35593699", grepl("35593699", draft4))
  check("draft states 2019-March 2020 was not compared as a trend",
        grepl("not analyzed or compared separately", draft4))
}

# --------------------------------------- 4b. forbidden standalone 2019-2020 --
cat("\n4b. 2019-March 2020 alone must be rejected (MS_CYCLE_FORBIDDEN_SPLIT)\n")
d4b <- d; d4b$cycle <- rep(c("2017-2018", "2019-2020"), length.out = nrow(d4b))
csv4b <- file.path(tmp, "forbidden_cycle.csv"); utils::write.csv(d4b, csv4b, row.names = FALSE)
r4b <- run("forbidden_cycle", c("--data", shQuote(csv4b), "--weights", "WTMEC2YR",
                                "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU",
                                "--cycle-var", "cycle"))
check("rejected with MS_CYCLE_FORBIDDEN_SPLIT", !r4b$ok && grepl("MS_CYCLE_FORBIDDEN_SPLIT", r4b$log))

# ----------------------------------------------------- 5. complete-vars ------
cat("\n5. --complete-vars reaches the complete-case domain via subset(), not filter\n")
r5 <- run("cc", c("--data", shQuote(csv), "--weights", "WTMEC2YR",
                  "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU",
                  "--complete-vars", "bmi,age"))
check("runs without error", r5$ok, if (!r5$ok) utils::tail(strsplit(r5$log, "\n")[[1]], 5) else "")
if (r5$ok) {
  a5 <- jread(r5$dir)
  if (!is.null(a5)) {
    check("n_unweighted equals rows with non-missing bmi", a5$checks$n_unweighted$value == sum(!is.na(d$bmi)),
          sprintf("%s vs %d", a5$checks$n_unweighted$value, sum(!is.na(d$bmi))))
    check("subset_provenance built_via_subset TRUE", isTRUE(a5$checks$subset_provenance$value$built_via_subset))
    check("domain_retention reported against original_data",
          a5$checks$domain_retention$status == "PASS")
  }
}

# -------------------------------------------------- 6. weight_advisor path ---
cat("\n6. --advise-weight-vars cross-checks the chosen weight\n")
r6 <- run("advise", c("--data", shQuote(csv), "--weights", "WTMEC2YR",
                      "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU",
                      "--advise-weight-vars", "bmi,age"))
check("runs without error", r6$ok, if (!r6$ok) utils::tail(strsplit(r6$log, "\n")[[1]], 5) else "")
if (r6$ok) {
  check("weight_advisor CSV written", "survey_weight_advisor.csv" %in% files_in(r6$dir))
  wtab <- utils::read.csv(file.path(r6$dir, "survey_weight_advisor.csv"))
  check("weight_advisor table has one row per checked variable", nrow(wtab) == 2)
}

# ------------------------------------------------- 7. multiple imputation ----
cat("\n7. Multiply-imputed design (--mi-object): pooled M=3 imputations\n")
imps <- lapply(1:3, function(i) {
  di <- d
  miss <- is.na(di$bmi)
  di$bmi[miss] <- stats::rnorm(sum(miss), mean(di$bmi, na.rm = TRUE), stats::sd(di$bmi, na.rm = TRUE))
  di
})
mi_path <- file.path(tmp, "mi_list.rds")
saveRDS(imps, mi_path)
r7 <- run("mi", c("--mi-object", shQuote(mi_path), "--weights", "WTMEC2YR",
                  "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU"))
check("runs without error", r7$ok, if (!r7$ok) utils::tail(strsplit(r7$log, "\n")[[1]], 5) else "")
if (r7$ok) {
  a7 <- jread(r7$dir)
  if (!is.null(a7)) {
    check("audit reports is_mi TRUE", isTRUE(a7$is_mi))
    check("audit reports n_imputations = 3", a7$n_imputations == 3)
    check("mi_order_check PASS (design built inside each imputation)",
          a7$checks$mi_order_check$status == "PASS")
  }
  draft7 <- paste(readLines(file.path(r7$dir, "survey_methods_snippet.md"), warn = FALSE, encoding = "UTF-8"),
                  collapse = " ")
  check("draft discloses M=3 imputations and MIcombine", grepl("M = 3", draft7) && grepl("MIcombine", draft7))
}
check("--data and --mi-object together is rejected",
      local({ rr <- run("mi_and_data", c("--data", shQuote(csv), "--mi-object", shQuote(mi_path),
                                         "--weights", "WTMEC2YR"))
              !rr$ok && grepl("MS_INVALID_PARAMETER", rr$log) }))

# --------------------------------------------------- 8. guardrail checks -----
cat("\n8. Guardrails\n")
r8 <- run("no_weights", c("--data", shQuote(csv), "--svy-strata", "SDMVSTRA"))
check("missing --weights is rejected", !r8$ok && grepl("MS_INVALID_PARAMETER", r8$log))
r9 <- run("bad_col", c("--data", shQuote(csv), "--weights", "not_a_column"))
check("unknown weight column is rejected with a named error", !r9$ok && grepl("MS_MISSING_COLUMNS", r9$log))
r10 <- run("no_nest_no_reason", c("--data", shQuote(csv), "--weights", "WTMEC2YR",
                                  "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU", "--no-nest"))
check("--no-nest without --nest-reason is rejected", !r10$ok && grepl("MS_INVALID_PARAMETER", r10$log))
r11 <- run("typo_flag", c("--data", shQuote(csv), "--weights", "WTMEC2YR", "--domian", "age>18"))
check("misspelled flag (--domian) is rejected, not silently dropped", !r11$ok && grepl("MS_UNKNOWN_ARGUMENT", r11$log))
r12 <- run("typo_flag2", c("--data", shQuote(csv), "--weights", "WTMEC2YR", "--svy-strat", "SDMVSTRA"))
check("misspelled flag (--svy-strat) is rejected, not silently dropped", !r12$ok && grepl("MS_UNKNOWN_ARGUMENT", r12$log))
r13 <- run("stray_token", c("--data", shQuote(csv), "--weights", "WTMEC2YR", "extra_positional_token"))
check("stray positional argument is rejected", !r13$ok && grepl("MS_UNKNOWN_ARGUMENT", r13$log))
r14 <- run("nest_noop", c("--data", shQuote(csv), "--weights", "WTMEC2YR",
                          "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU", "--nest"))
check("--nest (documented no-op alias, default is already nest=TRUE) is accepted, not rejected", r14$ok)

# ---------------------------------------------------- 9. draft never fakes ---
cat("\n9. Draft text never claims a number it could not compute\n")
if (r1$ok) {
  a1 <- jread(r1$dir)
  draft1 <- paste(readLines(file.path(r1$dir, "survey_methods_snippet.md"), warn = FALSE, encoding = "UTF-8"),
                  collapse = " ")
  check("no literal 'NA' leaks into the English Methods paragraph",
        !grepl("NA\\)", draft1) && !grepl(": NA;", draft1))
}

# --------------------------------------------- 10. GAP-1: never self-contra --
cat("\n10. GAP-1: core sentence never claims a design element it does not have\n")
r15 <- run("no_strata_no_psu", c("--data", shQuote(csv), "--weights", "WTMEC2YR"))
check("runs without error", r15$ok)
if (r15$ok) {
  draft15 <- paste(readLines(file.path(r15$dir, "survey_methods_snippet.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("draft does NOT claim 'accounting for the survey's stratified, multistage ... design' when neither strata nor PSU was supplied",
        !grepl("accounting for the survey's stratified, multistage", draft15))
  check("draft does NOT claim strata/PSU were incorporated in the closing weighting-disclosure sentence either",
        !grepl("sampling weights, strata, and primary sampling units", draft15))
  check("draft states no stratification/PSU variable was supplied",
        grepl("no stratification or primary sampling unit variable", draft15))
}
r16 <- run("strata_only", c("--data", shQuote(csv), "--weights", "WTMEC2YR", "--svy-strata", "SDMVSTRA"))
check("runs without error", r16$ok)
if (r16$ok) {
  draft16 <- paste(readLines(file.path(r16$dir, "survey_methods_snippet.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("draft with strata-only never claims 'primary sampling units: SDMVSTRA' or a full stratified/PSU design",
        !grepl("accounting for the survey's stratified, multistage", draft16) &&
          !grepl("sampling weights, strata, and primary sampling units", draft16))
  check("draft with strata-only does mention the stratification variable was used",
        grepl("SDMVSTRA", draft16))
}

# --------------------------- 11. GAP-2: --complete-vars natural-language ----
cat("\n11. GAP-2: --complete-vars drafts plain language, not a raw complete.cases() literal\n")
r17 <- run("complete_vars_labels", c("--data", shQuote(csv), "--weights", "WTMEC2YR",
                                     "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU",
                                     "--complete-vars", "bmi,age",
                                     "--var-labels", shQuote("bmi=body mass index;age=age in years")))
check("runs without error", r17$ok)
if (r17$ok) {
  draft17 <- paste(readLines(file.path(r17$dir, "survey_methods_snippet.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("draft does NOT print the raw complete.cases(...) code literal",
        !grepl("complete.cases(", draft17, fixed = TRUE))
  check("draft uses the --var-labels plain-language label(s) instead",
        grepl("body mass index", draft17) && grepl("age in years", draft17))
}
r18 <- run("complete_vars_no_labels", c("--data", shQuote(csv), "--weights", "WTMEC2YR",
                                        "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU",
                                        "--complete-vars", "bmi,age"))
check("runs without error even with no --var-labels", r18$ok)
if (r18$ok) {
  draft18 <- paste(readLines(file.path(r18$dir, "survey_methods_snippet.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("draft still does not print the raw complete.cases(...) literal when no --var-labels was given (falls back to humanized column names)",
        !grepl("complete.cases(", draft18, fixed = TRUE))
}
r19 <- run("bare_domain_no_label", c("--data", shQuote(csv), "--weights", "WTMEC2YR",
                                     "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU",
                                     "--domain", "age>=40"))
check("runs without error", r19$ok)
if (r19$ok) {
  draft19 <- paste(readLines(file.path(r19$dir, "survey_methods_snippet.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("a bare --domain EXPR with no --domain-label drafts as 'the analytic subgroup' + TODO marker, not the raw R expression as prose",
        grepl("the analytic subgroup", draft19) && grepl("TODO", draft19))
}

# ------------------------------ 12. GAP-3: QC notes out of Methods ----------
cat("\n12. GAP-3: internal QC diagnostics are not printed inside '## Methods'\n")
r20 <- run("qc_notes_pass", c("--data", shQuote(csv), "--weights", "WTMEC2YR",
                              "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU",
                              "--known-pop-total", "24000000"))
check("runs without error", r20$ok)
if (r20$ok) {
  lines20 <- readLines(file.path(r20$dir, "survey_methods_snippet.md"), warn = FALSE, encoding = "UTF-8")
  methods_start <- grep("^## Methods", lines20)[1]
  qc_start <- grep("^## Design QC notes", lines20)[1]
  methods_block <- if (!is.na(methods_start) && !is.na(qc_start)) paste(lines20[methods_start:(qc_start - 1)], collapse = " ") else paste(lines20, collapse = " ")
  check("a 'Design QC notes' section exists, separate from Methods", !is.na(qc_start))
  check("the implied-population-total sanity-check sentence is NOT inside '## Methods'",
        !grepl("differed from the known population figure", methods_block))
  check("the implied-population-total sanity-check sentence IS present under Design QC notes",
        any(grepl("differed from the known population figure", lines20)))
}

# ------------------- 13. blocker: weight_lcd_crosscheck reaches the verdict -
cat("\n13. weight_lcd_crosscheck: an LCD weight mismatch reaches overall status, JSON, and md\n")
d_g <- d
d_g$WTINT2YR <- stats::runif(nrow(d_g), 8000, 40000)
d_g$WTSAF2YR <- 0
subs <- sample(seq_len(nrow(d_g)), floor(nrow(d_g) * 0.4))
d_g$WTSAF2YR[subs] <- stats::runif(length(subs), 8000, 40000)
d_g$fasting_glucose <- NA_real_
d_g$fasting_glucose[subs] <- stats::rnorm(length(subs), 95, 10)
csv_g <- file.path(tmp, "lcd_mismatch.csv"); utils::write.csv(d_g, csv_g, row.names = FALSE)
r21 <- run("lcd_mismatch", c("--data", shQuote(csv_g), "--weights", "WTINT2YR",
                             "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU",
                             "--advise-weight-vars", "age,bmi,fasting_glucose"))
check("runs without error", r21$ok)
if (r21$ok) {
  a21 <- jread(r21$dir)
  if (!is.null(a21)) {
    check("weight_lcd_crosscheck check is present in the JSON", "weight_lcd_crosscheck" %in% names(a21$checks))
    if ("weight_lcd_crosscheck" %in% names(a21$checks)) {
      check("weight_lcd_crosscheck status is WARN (recommendation differs from --weights)",
            a21$checks$weight_lcd_crosscheck$status == "WARN")
      check("weight_lcd_crosscheck records the chosen weight ('WTINT2YR')",
            identical(a21$checks$weight_lcd_crosscheck$value$chosen_weight, "WTINT2YR"))
      check("weight_lcd_crosscheck recommends the tighter-covering weight ('WTSAF2YR')",
            identical(a21$checks$weight_lcd_crosscheck$value$recommended_weight, "WTSAF2YR"))
    }
    check("overall audit status is WARN, not PASS, because of the LCD mismatch",
          a21$status == "WARN")
  }
  md21 <- paste(readLines(file.path(r21$dir, "survey_design_audit.md"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  check("the md report names the chosen weight explicitly in the weight_advisor detail section",
        grepl("--weights chosen for this analysis: WTINT2YR", md21, fixed = TRUE))
}

# --------------------- 14. cycle-pooling module-level guardrails -----------
cat("\n14. Cycle-pooling guardrails: span override / overlap FAIL; 1999-2000+2001-2002 rejected\n")
d_over <- d; d_over$cycle <- rep(c("2015-2016", "2017-2020"), length.out = nrow(d_over))
csv_over <- file.path(tmp, "span_override.csv"); utils::write.csv(d_over, csv_over, row.names = FALSE)
r22 <- run("span_override", c("--data", shQuote(csv_over), "--weights", "WTMEC2YR",
                              "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU",
                              "--cycle-var", "cycle", "--cycle-weight-map", "2017-2020=2"))
check("runs without error (audit still completes)", r22$ok)
if (r22$ok) {
  a22 <- jread(r22$dir)
  if (!is.null(a22)) {
    check("cycle_combination FAILs when the 2017-March 2020 code is given a non-standard user span",
          a22$checks$cycle_combination$status == "FAIL")
    check("overall status is FAIL", a22$status == "FAIL")
  }
  draft22 <- paste(readLines(file.path(r22$dir, "survey_methods_snippet.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("draft does NOT cite PMID 35593699 as compliant when the span was overridden",
        !grepl("Coefficients follow NCHS guidance.*PMID 35593699", draft22))
}
d_ovl <- d; d_ovl$cycle <- rep(c("2017-2018", "2017-2020"), length.out = nrow(d_ovl))
csv_ovl <- file.path(tmp, "overlap.csv"); utils::write.csv(d_ovl, csv_ovl, row.names = FALSE)
r23 <- run("overlap", c("--data", shQuote(csv_ovl), "--weights", "WTMEC2YR",
                        "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU", "--cycle-var", "cycle"))
check("runs without error (audit still completes)", r23$ok)
if (r23$ok) {
  a23 <- jread(r23$dir)
  if (!is.null(a23)) {
    check("cycle_combination FAILs when a standalone 2017-2018 code is pooled with a 2017-March2020 code",
          a23$checks$cycle_combination$status == "FAIL")
  }
}
r24 <- run("forbidden_map", c("--data", shQuote(csv), "--weights", "WTMEC2YR",
                              "--cycle-weight-map", "1999-2000=4;2001-2002=4"))
check("--cycle-weight-map with 1999-2000/2001-2002 as separate entries is rejected",
      !r24$ok && grepl("MS_CYCLE_WEIGHT_MAP_FORBIDDEN", r24$log))
r25 <- run("allowed_map", c("--data", shQuote(csv), "--weights", "WTMEC2YR",
                            "--cycle-weight-map", "1999-2002=4"))
check("--cycle-weight-map with the already-combined '1999-2002' code is NOT rejected by the forbidden-cycle guard",
      !(!r25$ok && grepl("MS_CYCLE_WEIGHT_MAP_FORBIDDEN", r25$log)))

# --------------------- 15. weight-column sanity (module-level guard) -------
cat("\n15. Weight-column sanity: all-zero / negative / non-numeric rejected; partial-zero still excluded correctly\n")
d_allzero <- d; d_allzero$WTMEC2YR <- 0
csv_allzero <- file.path(tmp, "allzero.csv"); utils::write.csv(d_allzero, csv_allzero, row.names = FALSE)
r26 <- run("allzero_weight", c("--data", shQuote(csv_allzero), "--weights", "WTMEC2YR"))
check("all-zero weight column is rejected", !r26$ok && grepl("MS_INVALID_WEIGHT", r26$log))

d_negwt <- d; d_negwt$WTMEC2YR[1:5] <- -100
csv_negwt <- file.path(tmp, "negwt.csv"); utils::write.csv(d_negwt, csv_negwt, row.names = FALSE)
r27 <- run("negative_weight", c("--data", shQuote(csv_negwt), "--weights", "WTMEC2YR"))
check("a negative weight is rejected", !r27$ok && grepl("MS_INVALID_WEIGHT", r27$log))

d_partzero <- d; d_partzero$WTMEC2YR[1:5] <- 0
csv_partzero <- file.path(tmp, "partzero.csv"); utils::write.csv(d_partzero, csv_partzero, row.names = FALSE)
r28 <- run("partial_zero_weight", c("--data", shQuote(csv_partzero), "--weights", "WTMEC2YR",
                                    "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU"))
check("a partially-zero weight column (legitimate non-participants) still runs", r28$ok)
if (r28$ok) {
  a28 <- jread(r28$dir)
  if (!is.null(a28)) {
    check("n_unweighted excludes exactly the zero-weight rows, not all rows and not zero of them",
          a28$checks$n_unweighted$value == nrow(d) - 5,
          sprintf("got %s, expected %d", a28$checks$n_unweighted$value, nrow(d) - 5))
  }
}

# --------------------------- 16. empty domain hard-fails -------------------
cat("\n16. A domain matching zero rows fails loudly instead of writing a degenerate report\n")
r29 <- run("empty_domain", c("--data", shQuote(csv), "--weights", "WTMEC2YR",
                             "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU", "--domain", "age>200"))
check("a domain matching zero rows is rejected with MS_EMPTY_DOMAIN, not written as a WARN report",
      !r29$ok && grepl("MS_EMPTY_DOMAIN", r29$log))

# ------------------------- 17. design_df < 8 boundary (not < 2) ------------
cat("\n17. design_df < 8 (not < 2) triggers WARN on a genuinely non-degenerate design\n")
strat5 <- rep(1:5, each = 2 * n_per_cell)
psu5 <- rep(rep(1:2, each = n_per_cell), times = 5)
n5 <- length(strat5)
d5 <- data.frame(SDMVSTRA = strat5, SDMVPSU = psu5, WTMEC2YR = stats::runif(n5, 8000, 40000),
                 bmi = round(stats::rnorm(n5, 27, 5), 1))
csv5 <- file.path(tmp, "five_strata.csv"); utils::write.csv(d5, csv5, row.names = FALSE)
r30 <- run("small_df", c("--data", shQuote(csv5), "--weights", "WTMEC2YR",
                         "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU"))
check("runs without error", r30$ok)
if (r30$ok) {
  a30 <- jread(r30$dir)
  if (!is.null(a30)) {
    check("design_df is 5 (10 PSU - 5 strata), a genuine (non-degenerate) design", a30$checks$design_df$value == 5,
          sprintf("got %s", a30$checks$design_df$value))
    check("design_df < 8 triggers WARN even though strata/PSU were both supplied (not the degenerate-design WARN)",
          a30$checks$design_df$status == "WARN" && grepl("< 8", a30$checks$design_df$note))
    check("strata_n/psu_n are NOT flagged degenerate (real strata/PSU were supplied)",
          a30$checks$strata_n$status == "PASS" && a30$checks$psu_n$status == "PASS")
  }
}

# ------------------- 18. KNHANES / non-NHANES weight name fallback ---------
cat("\n18. A WT*-named weight from a non-NHANES survey is not labelled 'NHANES ...'\n")
d_kn <- d; names(d_kn)[names(d_kn) == "WTMEC2YR"] <- "wt_tot"
csv_kn <- file.path(tmp, "knhanes.csv"); utils::write.csv(d_kn, csv_kn, row.names = FALSE)
r31 <- run("knhanes_weight", c("--data", shQuote(csv_kn), "--weights", "wt_tot",
                               "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU"))
check("runs without error", r31$ok)
if (r31$ok) {
  draft31 <- paste(readLines(file.path(r31$dir, "survey_methods_snippet.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("a generic WT*-named weight with no recognized NCHS prefix is NOT labelled 'NHANES ...'",
        !grepl("NHANES sampling weight", draft31) && !grepl("NHANES .* weight \\(wt_tot\\)", draft31))
}

# ------------------- 19. lonely-PSU probe statistic named honestly ---------
cat("\n19. Lonely-PSU sensitivity sentence names the probe statistic (population total), not a generic 'SE'\n")
if (r2$ok) {
  draft2b <- paste(readLines(file.path(r2$dir, "survey_methods_snippet.md"), warn = FALSE, encoding = "UTF-8"), collapse = " ")
  check("draft explicitly names the SE-ratio number as the population-total probe, not any analysis estimate",
        grepl("estimated population total", draft2b) && grepl("design-only probe", draft2b))
}

# ------------- 20. SD-01..SD-21 QC guardrails, end to end ------------------
# The guardrail family (scripts/survey_qc.R) is additive: it reads what a run
# already produced and writes <prefix>_qc.md / <prefix>_qc.csv. Every rule
# carries a `source` column naming the Hard rule, audited finding, or NCHS
# analytic-guideline rule it exists for; a rule with an empty source would be
# an invented interception, which references/qc-rules.md forbids.
cat("\n20. QC guardrail family: artefacts, rule inventory, and end-to-end triggers\n")
qcread <- function(dir, prefix = "survey") {
  f <- file.path(dir, paste0(prefix, "_qc.csv"))
  if (!file.exists(f)) return(NULL)
  utils::read.csv(f, stringsAsFactors = FALSE)
}
qcstat <- function(q, code) if (is.null(q)) NA_character_ else q$status[match(code, q$code)]
qcmsg  <- function(q, code) if (is.null(q)) "" else q$message[match(code, q$code)]
qcflag <- function(q) if (is.null(q)) character(0) else sort(q$code[q$status == "fail"])

if (r1$ok) {
  f1 <- files_in(r1$dir)
  check("plain run writes survey_qc.md", "survey_qc.md" %in% f1)
  check("plain run writes survey_qc.csv", "survey_qc.csv" %in% f1)
  q1 <- qcread(r1$dir)
  check("QC report has one row per rule, SD-01..SD-21",
        !is.null(q1) && nrow(q1) == 21 && identical(sort(q1$code), sort(sprintf("SD-%02d", 1:21))),
        if (is.null(q1)) "no CSV" else sprintf("%d rows", nrow(q1)))
  check("every QC rule carries a non-empty source (no invented interception)",
        !is.null(q1) && all(nzchar(trimws(q1$source))))
  check("every QC status is one of pass / fail / not applicable",
        !is.null(q1) && all(q1$status %in% c("pass", "fail", "not applicable")))
  check("the plain run flags exactly SD-03 (no LCD cross-check requested) and SD-06 (WTINT2YR lands in the default DEFF table -- audit-findings m1)",
        identical(qcflag(q1), c("SD-03", "SD-06")),
        sprintf("flagged: %s", paste(qcflag(q1), collapse = ",")))
  check("SD-21 is a standing advisory naming the survey NEVER list",
        grepl("AIC", qcmsg(q1, "SD-21")) && grepl("svychisq", qcmsg(q1, "SD-21")))
}

if (r2$ok) {
  q2 <- qcread(r2$dir)
  check("SD-01 passes on a subset()-reached domain, backed by the fpc cross-check and not only by the ms_provenance stamp",
        identical(qcstat(q2, "SD-01"), "pass") &&
          grepl("FULL design's per-stratum sample size", qcmsg(q2, "SD-01")))
  check("SD-02 reports the domain's own recomputed df alongside the full design's",
        identical(qcstat(q2, "SD-02"), "pass") && grepl("full design's df is 15", qcmsg(q2, "SD-02")),
        qcmsg(q2, "SD-02"))
  check("SD-11 confirms all 10 lonely-PSU sensitivity cells were released",
        identical(qcstat(q2, "SD-11"), "pass") && grepl("5 survey.lonely.psu values x 2", qcmsg(q2, "SD-11")))
  check("SD-12 confirms the drafted SE ratio is named as the population-total probe",
        identical(qcstat(q2, "SD-12"), "pass"))
  check("SD-18 confirms the drafted n is the unweighted count, not svytotal",
        identical(qcstat(q2, "SD-18"), "pass"))
  # This run passes --domain-label "rare==1", i.e. hands the drafter the R
  # expression itself as the human-readable label. The CLI accepts that (the
  # GAP-2 fix only governs the AUTO-drafted label), so the guardrail is the
  # only thing that notices a code literal reached the Methods prose.
  check("SD-14 flags a --domain-label that is the R expression verbatim",
        identical(qcstat(q2, "SD-14"), "fail") && grepl("rare==1", qcmsg(q2, "SD-14")),
        qcmsg(q2, "SD-14"))
}

# A. a run that gives the DEFF scan an explicit variable list and drafts both
#    languages: SD-06 and SD-17 both clear, leaving SD-03 as the only finding.
r40 <- run("qc_clean", c("--data", shQuote(csv), "--weights", "WTMEC2YR",
                         "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU",
                         "--deff-vars", "age,bmi", "--lang", "both"))
check("explicit --deff-vars run completes", r40$ok, if (!r40$ok) utils::tail(strsplit(r40$log, "\n")[[1]], 5) else "")
if (r40$ok) {
  q40 <- qcread(r40$dir)
  check("SD-06 clears once --deff-vars names real analysis variables",
        identical(qcstat(q40, "SD-06"), "pass"))
  check("SD-17 clears when the English paragraphs are drafted (--lang both)",
        identical(qcstat(q40, "SD-17"), "pass"))
  check("with the DEFF list fixed, SD-03 is the only remaining finding",
        identical(qcflag(q40), "SD-03"), sprintf("flagged: %s", paste(qcflag(q40), collapse = ",")))
}

# B. cycle codes that are not NHANES releases (audit-findings m10) plus a
#    negative --known-pop-total (m13).
d_fc <- d
d_fc$cycle <- ifelse(d_fc$SDMVSTRA <= 7, "2016-2017", "2018-2019")
d_fc$SDDSRVYR <- ifelse(d_fc$SDMVSTRA <= 7, 9L, 10L)
csv_fc <- file.path(tmp, "fake_cycles.csv"); utils::write.csv(d_fc, csv_fc, row.names = FALSE)
r41 <- run("qc_fake_cycles", c("--data", shQuote(csv_fc), "--weights", "WTMEC2YR",
                               "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU",
                               "--cycle-var", "cycle", "--deff-vars", "age,bmi",
                               "--known-pop-total", "-100"))
check("a run with non-existent cycle codes still completes (the engine assigns span=2 silently)", r41$ok,
      if (!r41$ok) utils::tail(strsplit(r41$log, "\n")[[1]], 5) else "")
if (r41$ok) {
  q41 <- qcread(r41$dir)
  check("SD-07 flags cycle codes that are not documented NHANES releases",
        identical(qcstat(q41, "SD-07"), "fail") &&
          grepl("2016-2017", qcmsg(q41, "SD-07")) && grepl("2018-2019", qcmsg(q41, "SD-07")))
  check("SD-09 flags a negative --known-pop-total instead of reporting a percentage difference against it",
        identical(qcstat(q41, "SD-09"), "fail"))
  check("the fake-cycle run flags exactly SD-03, SD-07 and SD-09",
        identical(qcflag(q41), c("SD-03", "SD-07", "SD-09")),
        sprintf("flagged: %s", paste(qcflag(q41), collapse = ",")))
}

# C. a body-weight column named `wt` wins the least-common-denominator race
#    (audit-findings m9), drafted in Chinese only (m8).
d_bw <- cbind(wt = round(stats::runif(nrow(d), 45, 95), 1), d)
csv_bw <- file.path(tmp, "body_weight_col.csv"); utils::write.csv(d_bw, csv_bw, row.names = FALSE)
r42 <- run("qc_bodyweight", c("--data", shQuote(csv_bw), "--weights", "WTMEC2YR",
                              "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU",
                              "--advise-weight-vars", "bmi,age", "--deff-vars", "age,bmi",
                              "--lang", "cn"))
check("a dataset carrying a body-weight column named 'wt' still completes", r42$ok,
      if (!r42$ok) utils::tail(strsplit(r42$log, "\n")[[1]], 5) else "")
if (r42$ok) {
  q42 <- qcread(r42$dir)
  check("SD-05 flags a recommended 'weight' its own scan could not classify as an NCHS component",
        identical(qcstat(q42, "SD-05"), "fail") && grepl("'wt'", qcmsg(q42, "SD-05")),
        qcmsg(q42, "SD-05"))
  check("SD-17 flags a Chinese-only draft as missing what the English draft carries",
        identical(qcstat(q42, "SD-17"), "fail"))
  check("SD-12 stands down on a Chinese-only draft (SD-17 owns that gap)",
        identical(qcstat(q42, "SD-12"), "not applicable"))
}

# D. a --advise-weight-vars column that does not exist (audit-findings m7),
#    on a file whose PSU codes are globally unique so --no-nest is legal.
d_up <- d; d_up$PSUUNIQ <- d_up$SDMVSTRA * 10L + d_up$SDMVPSU
csv_up <- file.path(tmp, "unique_psu.csv"); utils::write.csv(d_up, csv_up, row.names = FALSE)
r43 <- run("qc_advisor_degraded", c("--data", shQuote(csv_up), "--weights", "WTMEC2YR",
                                    "--svy-strata", "SDMVSTRA", "--svy-psu", "PSUUNIQ",
                                    "--no-nest", "--nest-reason", shQuote("PSU codes are globally unique in this file"),
                                    "--advise-weight-vars", "bmi,nosuchvar", "--deff-vars", "age,bmi"))
check("a run with a nonexistent --advise-weight-vars column still exits 0 (the degradation this rule exists to surface)",
      r43$ok, if (!r43$ok) utils::tail(strsplit(r43$log, "\n")[[1]], 5) else "")
if (r43$ok) {
  q43 <- qcread(r43$dir)
  check("SD-04 flags a requested weight cross-check that silently did not happen",
        identical(qcstat(q43, "SD-04"), "fail") && grepl("nosuchvar", qcmsg(q43, "SD-04")))
  check("SD-03 stands down when the cross-check produced no verdict (SD-04 owns that case)",
        identical(qcstat(q43, "SD-03"), "not applicable"))
  check("SD-19 records the nest=FALSE reason AND that nest_check cannot corroborate it (audit-findings m11)",
        identical(qcstat(q43, "SD-19"), "pass") &&
          grepl("globally unique", qcmsg(q43, "SD-19")) && grepl("nest_check", qcmsg(q43, "SD-19")),
        qcmsg(q43, "SD-19"))
  check("the degraded-advisor run flags exactly SD-04",
        identical(qcflag(q43), "SD-04"), sprintf("flagged: %s", paste(qcflag(q43), collapse = ",")))
}

# E. an MI domain whose condition touches an imputed column, so the kept-row
#    count differs between imputations (audit-findings m12).
r44 <- run("qc_mi_domain", c("--mi-object", shQuote(mi_path), "--weights", "WTMEC2YR",
                             "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU",
                             "--domain", "bmi>30", "--deff-vars", "age,bmi"))
check("an MI run with a domain on an imputed column completes", r44$ok,
      if (!r44$ok) utils::tail(strsplit(r44$log, "\n")[[1]], 5) else "")
if (r44$ok) {
  q44 <- qcread(r44$dir)
  check("SD-08 reports a domain that differs between imputations, which otherwise only reaches stderr",
        identical(qcstat(q44, "SD-08"), "fail"), qcmsg(q44, "SD-08"))
}

# ------------- 21. SD rule evaluator: one trigger case per rule ------------
# scripts/survey_qc.R is a pure function of a context list, so each rule is
# exercised directly against a clean context and one minimally-perturbed copy.
# The clean context is assembled from the SAME shared-library calls the CLI
# makes (build_design/safe_domain/audit_design/weight_advisor, read-only use
# of _shared), not from hand-written fixtures.
cat("\n21. Each SD rule: clean context does not trigger, one perturbation does\n")
source(normalizePath(file.path(here, "..", "scripts", "survey_qc.R"), mustWork = TRUE))
check("SD_QC_RULES declares 21 rules, each with a title and a source",
      nrow(SD_QC_RULES) == 21 && all(nzchar(SD_QC_RULES$title)) && all(nzchar(SD_QC_RULES$source)))

qc_audit0 <- audit_design(des_right0, original_data = d, known_pop_total = 245000000,
                          deff_vars = c("age", "bmi"))
qc_audit0$checks$weight_lcd_crosscheck <- list(
  value = list(chosen_weight = "WTMEC2YR", recommended_weight = "WTMEC2YR"),
  status = "PASS", note = "weight_advisor()'s recommendation matches --weights.")
qc_wa0 <- weight_advisor(d, vars = c("bmi", "age"))
qc_n_unw <- qc_audit0$checks$n_unweighted$value
qc_draft0 <- c(
  "# Survey design audit -- Methods draft", "",
  "Status: **WARN** (see survey_design_audit.md for the full field-by-field report).", "",
  "## Methods (English)", "",
  "Analyses incorporated the NHANES examination (MEC) sample weight (WTMEC2YR), accounting for the survey's stratified, multistage probability sampling design (strata: SDMVSTRA; primary sampling units: SDMVPSU; nest = TRUE). Variance estimation used Taylor series linearization.",
  "",
  sprintf("Subgroup analyses were conducted using the subset() method on the full survey design object (domain: the rare subgroup), so that the stratum and PSU structure of excluded observations was preserved. Design degrees of freedom were recomputed for this domain (df = 4; n = %s participants with non-zero sampling weight).", qc_n_unw),
  "",
  "At least one stratum in this design/domain contained a single primary sampling unit after weighting. Sensitivity of the standard error of the estimated population total (svytotal(~1), a design-only probe, not any analysis estimate) to the five documented survey.lonely.psu settings is reported in survey_lonely_psu_sensitivity.csv.",
  "")
qc_ctx0 <- list(
  audit = qc_audit0, des_used = des_right0, des_full = des_full0,
  rep_used = des_right0, rep_full = des_full0,
  is_mi = FALSE, n_imputations = 1L,
  weights = "WTMEC2YR", svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU",
  svy_nest = TRUE, nest_reason = NULL,
  domain_requested = TRUE, domain_expr = "rare==1", complete_vars = NULL,
  domain_label = "the rare subgroup",
  domain_n_kept = attr(des_right0, "ms_domain_n_kept"),
  df_full = survey::degf(des_full0), df_domain = survey::degf(des_right0),
  cycle_info = NULL, known_pop_total = 245000000,
  adv_vars = c("bmi", "age"), adv_missing = character(0), wa = qc_wa0,
  deff_vars_user = c("age", "bmi"), sens_csv_written = TRUE,
  prefix = "survey", outdir = tmp, lang = "en", draft = qc_draft0)

qc0 <- sd_run_qc(qc_ctx0)
check("the clean context triggers no rule at all",
      nrow(qc0) == 21 && !any(qc0$status == "fail"),
      sprintf("flagged: %s", paste(qc0$code[qc0$status == "fail"], collapse = ",")))
check("the clean context leaves no rule status blank",
      all(nzchar(qc0$status)) && all(nzchar(qc0$message)))

# One perturbation per rule; each must flip exactly that rule to "fail".
qc_fires <- function(label, code, mutate) {
  ctx <- mutate(qc_ctx0)
  res <- sd_run_qc(ctx)
  st <- res$status[match(code, res$code)]
  check(sprintf("%s triggers %s", label, code), identical(st, "fail"),
        sprintf("status=%s; flagged=%s", st, paste(res$code[res$status == "fail"], collapse = ",")))
  invisible(res)
}

# SD-01: the exact mutation audit-findings.md M6 documents -- filter the
# data.frame, rebuild svydesign(), and copy the ms_* attributes across so the
# provenance stamp still reads "subset_of_full".
qc_fires("filter-then-rebuild wearing the subset() provenance stamp", "SD-01", function(ctx) {
  faked <- des_wrong0
  for (a in c("ms_provenance", "ms_weight_var", "ms_svy_strata", "ms_svy_psu",
              "ms_svy_nest", "ms_lonely_psu_default", "ms_mi", "ms_domain_desc")) {
    attr(faked, a) <- attr(des_right0, a)
  }
  ctx$des_used <- faked; ctx$rep_used <- faked; ctx
})
qc_fires("the full-sample df reported for a subgroup", "SD-02", function(ctx) {
  ctx$audit$checks$design_df$value <- ctx$df_full; ctx })
qc_fires("an LCD cross-check that came back WARN", "SD-03", function(ctx) {
  ctx$audit$checks$weight_lcd_crosscheck$status <- "WARN"; ctx })
qc_fires("a requested cross-check that never ran", "SD-04", function(ctx) {
  ctx$wa <- NULL; ctx$adv_missing <- "nosuchvar"; ctx })
qc_fires("an unclassifiable column recommended as the sampling weight", "SD-05", function(ctx) {
  ctx$wa$recommended_weight <- "wt"
  ctx$wa$weight_candidates <- rbind(ctx$wa$weight_candidates,
    data.frame(weight_var = "wt", component = "unclassified", n_positive = 1200L,
               stringsAsFactors = FALSE))
  ctx })
qc_fires("another weight column sitting in the DEFF table", "SD-06", function(ctx) {
  ctx$audit$checks$deff_table$value <- data.frame(
    variable = c("WTINT2YR", "bmi"), deff_true = c(1.67, 1.2), deff_replace = c(1.67, 1.2),
    stringsAsFactors = FALSE)
  ctx })
qc_fires("a cycle code that is not an NHANES release", "SD-07", function(ctx) {
  ctx$cycle_info <- list(codes = c("2016-2017", "2015-2016"), spans = c(2, 2),
                         coefficients = c(0.5, 0.5), total_span = 4,
                         sources = c("auto", "auto"), hit_2017_2020 = FALSE)
  ctx })
qc_fires("a domain that keeps different rows in different imputations", "SD-08", function(ctx) {
  ctx$is_mi <- TRUE; ctx$n_imputations <- 4L; ctx$domain_n_kept <- c(549, 557, 545, 537); ctx })
qc_fires("a negative --known-pop-total", "SD-09", function(ctx) {
  ctx$known_pop_total <- -245000000; ctx })
qc_fires("a --prefix that escapes --outdir", "SD-10", function(ctx) {
  ctx$prefix <- "../escaped"; ctx })
qc_fires("a truncated lonely-PSU sensitivity table", "SD-11", function(ctx) {
  ctx$audit$checks$adjust_domain_lonely_sensitivity$value <-
    ctx$audit$checks$adjust_domain_lonely_sensitivity$value[1:3, , drop = FALSE]
  ctx })
qc_fires("an SE ratio drafted without naming the probe statistic", "SD-12", function(ctx) {
  ctx$draft <- gsub("of the estimated population total (svytotal(~1), a design-only probe, not any analysis estimate)",
                    "", ctx$draft, fixed = TRUE)
  ctx })
qc_fires("a draft claiming a stratified multistage design that was never supplied", "SD-13", function(ctx) {
  ctx$svy_strata <- NULL; ctx$svy_psu <- NULL; ctx })
qc_fires("complete.cases(...) printed into the Methods prose", "SD-14", function(ctx) {
  ctx$draft <- sub("domain: the rare subgroup", "domain: complete.cases(bmi, age)",
                   ctx$draft, fixed = TRUE)
  ctx })
qc_fires("the weight_advisor cross-check left inside ## Methods", "SD-15", function(ctx) {
  ctx$draft <- c(ctx$draft, "An independent weight_advisor() check recommended WTMEC2YR.")
  ctx })
qc_fires("a KNHANES weight attributed to NHANES", "SD-16", function(ctx) {
  ctx$weights <- "wt_tot"
  ctx$draft <- sub("the NHANES examination (MEC) sample weight (WTMEC2YR)",
                   "the NHANES sampling weight (wt_tot)", ctx$draft, fixed = TRUE)
  ctx })
qc_fires("a Chinese-only draft", "SD-17", function(ctx) { ctx$lang <- "cn"; ctx })
qc_fires("a weighted population total presented as the sample size", "SD-18", function(ctx) {
  ctx$draft <- sub(sprintf("n = %s participants", qc_n_unw), "n = 11766574 participants",
                   ctx$draft, fixed = TRUE)
  ctx })
qc_fires("nest = FALSE with no recorded reason", "SD-19", function(ctx) {
  ctx$svy_nest <- FALSE; ctx$nest_reason <- ""; ctx })
qc_fires("a saved design object stripped of its audit trail", "SD-20", function(ctx) {
  bare <- ctx$des_used
  for (a in c("ms_provenance", "ms_weight_var", "ms_svy_nest", "ms_lonely_psu_default")) {
    attr(bare, a) <- NULL
  }
  ctx$des_used <- bare; ctx })
qc21 <- sd_run_qc(qc_ctx0)
check("SD-21 is a standing advisory that never fails and never blocks",
      identical(qc21$status[qc21$code == "SD-21"], "pass") &&
        identical(qc21$severity[qc21$code == "SD-21"], "info"))
check("the rendered QC markdown lists every rule and its source",
      local({ md <- sd_qc_markdown(qc0)
              all(vapply(sprintf("SD-%02d", 1:21), function(cc) grepl(cc, md, fixed = TRUE), logical(1))) &&
                grepl("Where each rule comes from", md, fixed = TRUE) }))

# ------------------------------------------------------------------ done -----
cat("\n")
if (length(fails)) {
  cat(sprintf("FAILED %d check(s):\n  - %s\n", length(fails), paste(fails, collapse = "\n  - ")))
  quit(status = 1)
}
cat("All checks passed.\n")
cat(sprintf("Artefacts under %s\n", tmp))

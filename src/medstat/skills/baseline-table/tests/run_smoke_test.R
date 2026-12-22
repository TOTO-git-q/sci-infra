#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise the baseline-table CLI end to end and check the
# invariants that must hold regardless of the data.
#
#   Rscript tests/run_smoke_test.R
#
# Uses survival::pbc and survey::nhanes, both of which ship with R / the
# survey package, so the test needs no network and no bundled data file.
# Exits non-zero if any check fails.

suppressPackageStartupMessages({ library(survival); library(survey) })

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
runner <- normalizePath(file.path(here, "..", "scripts", "run_table1.R"), mustWork = TRUE)
tmp <- file.path(tempdir(), "table1_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
fails <- character(0)
n_pass <- 0L
check <- function(label, ok, detail = "") {
  if (isTRUE(ok)) n_pass <<- n_pass + 1L
  # detail may arrive as a multi-line vector (e.g. tail() of a failed run's
  # log); collapse it so sprintf()/nzchar() never see length > 1.
  detail <- paste(detail, collapse = " | ")
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}

# The Rscript of the platform THIS test runs on (container R or native Windows R); a bare
# "Rscript" would resolve to the router shim on a Windows PATH and test the wrong platform.
RSCRIPT <- file.path(R.home("bin"), "Rscript")
run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  # Quote every not-already-quoted arg: on Unix system2() joins args into a
  # sh -c string, so unquoted ';' or '>=' inside a value truncates the arg
  # list or becomes a shell redirection (Windows cmd has neither behavior).
  .q <- function(a) if (grepl("^(['\"]).*\\1$", a)) a else shQuote(a)
  res <- suppressWarnings(system2(RSCRIPT, c(shQuote(runner), vapply(args, .q, character(1)), "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status")
  list(ok = is.null(status) || status == 0, log = paste(res, collapse = "\n"), dir = out)
}
files_in <- function(dir) list.files(dir)
read_lines_of <- function(dir, f) paste(readLines(file.path(dir, f), warn = FALSE, encoding = "UTF-8"), collapse = "\n")

# docx_text(): pull the run-level <w:t> text out of a .docx's
# word/document.xml, joined with " | " between runs -- enough to grep for a
# literal string (e.g. a raw "*P*" that should have been stripped to "P" for
# the docx path; see audit-resolution.md finding F-14) without a full docx
# parser. utils::unzip() reads .docx natively (it is a zip container).
docx_text <- function(path) {
  ex <- file.path(tempdir(), paste0("docxtext_", basename(path), "_", as.integer(Sys.time())))
  dir.create(ex, showWarnings = FALSE, recursive = TRUE)
  utils::unzip(path, files = "word/document.xml", exdir = ex)
  xml <- paste(readLines(file.path(ex, "word", "document.xml"), warn = FALSE, encoding = "UTF-8"), collapse = "")
  m <- gregexpr("<w:t[^>]*>([^<]*)</w:t>", xml)
  runs <- regmatches(xml, m)[[1]]
  runs <- sub("^<w:t[^>]*>", "", runs); runs <- sub("</w:t>$", "", runs)
  paste(runs, collapse = " | ")
}

# For the table1_table1_data.csv schema-completeness check (14) below --
# baseline_table_schema() is the authoritative column list
# (references/baseline-table-schema.md: "If this document and that function
# disagree, the R object is authoritative"); sourcing it here (read-only,
# never calling build_table1()) lets the smoke test assert the tidy CSV
# actually matches it, rather than re-typing the column list by hand where it
# could silently drift from the real schema.
shared_dir <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
source(file.path(shared_dir, "var_typing.R"))
source(file.path(shared_dir, "survey_design.R"))
source(file.path(shared_dir, "report_engine.R"))
source(file.path(shared_dir, "render_md.R"))
source(file.path(shared_dir, "render_docx.R"))
source(file.path(here, "..", "scripts", "baseline_table.R"))
# WP-N2 engines (paired route, ordered-group trend); sourced for the unit-level assertions.
have_new <- all(file.exists(file.path(here, "..", "scripts", c("baseline_trend.R", "baseline_paired.R"))))
if (have_new) for (.f in c("baseline_trend.R", "baseline_paired.R")) source(file.path(here, "..", "scripts", .f))

# ------------------------------------------------------------------- data ----
d <- pbc
d$sex <- ifelse(d$sex == "m", "m", "f")
d$trt2 <- ifelse(is.na(d$trt), NA, ifelse(d$trt == 1, "D-penicillamine", "Placebo"))
d <- d[!is.na(d$trt2), ]
d$konst <- 1
d$rare <- c(rep(1, 4), rep(0, nrow(d) - 4))
csv <- file.path(tmp, "pbc_t1.csv")
utils::write.csv(d, csv, row.names = FALSE)

data(nhanes)
set.seed(1)
nhanes$bmi_sim <- stats::rnorm(nrow(nhanes), 27, 5)
nhanes$bmi_sim[sample(nrow(nhanes), 15)] <- NA
csv_nh <- file.path(tmp, "nhanes_t1.csv")
utils::write.csv(nhanes, csv_nh, row.names = FALSE)
cat(sprintf("Test data: pbc n=%d (trt2 known), nhanes n=%d\n\n", nrow(d), nrow(nhanes)))

# Independently re-derived (not copy-pasted from baseline_table.R) unweighted
# cross-tab, for the survey-branch body-cell check below (B1/F-1,
# audit-findings.md / acceptance.md): race and RIAGENDR carry no missingness
# in the stock survey::nhanes data, so a plain table() is the ground truth
# for the unweighted n a correct survey table body should show.
race_by_sex_tab <- table(nhanes$race, nhanes$RIAGENDR)

# nhanes-derived lonely-PSU-on-filter repro data for check 11 below (B2,
# tests/audit-findings.md): every SDMVSTRA stratum in the stock nhanes data
# has exactly 2 PSUs except stratum 86 (which has 3) -- NA-ing out an
# analysis-strata column ONLY for the rows in stratum 75/PSU 1 (ordinary item
# nonresponse on the grouping variable) leaves stratum 75 with a single PSU
# if the design were (incorrectly) built AFTER dropping those rows.
nhanes_lonely <- nhanes
lonely_idx <- which(nhanes_lonely$SDMVSTRA == 75 & nhanes_lonely$SDMVPSU == 1)
n_lonely_dropped <- length(lonely_idx)
nhanes_lonely$grp <- ifelse(nhanes_lonely$RIAGENDR == 1, "A", "B")
nhanes_lonely$grp[lonely_idx] <- NA
csv_lonely <- file.path(tmp, "nhanes_lonely_t1.csv")
utils::write.csv(nhanes_lonely, csv_lonely, row.names = FALSE)
# Sanity-check the repro actually exercises the bug condition (a naive
# filter-then-svydesign() would see only one PSU in stratum 75): if this ever
# stops being true (e.g. survey::nhanes changes upstream), the check below
# should be revisited rather than silently testing nothing.
naive_filtered <- nhanes_lonely[!is.na(nhanes_lonely$grp), ]
n_psu_stratum75_naive <- length(unique(naive_filtered$SDMVPSU[naive_filtered$SDMVSTRA == 75]))

# Hand-verified reference values (see this module's SKILL.md / P0-baseline-table.md
# section 2.1): tableone::ExtractSmd() on pbc$age by trt gives 0.27026193,
# cross-checked against a direct (mean1-mean2)/sqrt((var1+var2)/2) calculation
# to 8 significant figures. Re-derived independently here (not copy-pasted from
# this module's own code) so a bug that corrupts the SMD computation and a bug
# that corrupts this test in the same way cannot both hide the defect.
age1 <- d$age[d$trt2 == "D-penicillamine"]; age2 <- d$age[d$trt2 == "Placebo"]
smd_ref <- (mean(age1) - mean(age2)) / sqrt((stats::var(age1) + stats::var(age2)) / 2)

# --------------------------------------------------- 1. unweighted, 2-group --
cat("1. Unweighted, 2-group, SMD + P + docx\n")
r1 <- run("pbc2", c("--data", shQuote(csv), "--strata", "trt2",
                    "--vars", "age,sex,bili,stage", "--factor-vars", "stage",
                    "--smd", "--docx", "--journal", "ama"))
check("runs without error", r1$ok, if (!r1$ok) utils::tail(strsplit(r1$log, "\n")[[1]], 5) else "")
if (r1$ok) {
  f <- files_in(r1$dir)
  for (want in c("table1_table1.md", "table1_table1.docx", "table1_table1_data.csv",
                 "table1_test_log.csv", "table1_missing.csv", "table1_smd.csv",
                 "table1_methods_snippet.md", "table1_footnote.md", "session_info.txt")) {
    check(sprintf("produced %s", want), want %in% f)
  }
  smd_csv <- utils::read.csv(file.path(r1$dir, "table1_smd.csv"))
  age_row <- smd_csv[smd_csv$variable == "age", ]
  check("SMD(age) matches an independently hand-computed reference",
        abs(age_row[[2]] - smd_ref) < 1e-6,
        sprintf("%.7f vs %.7f", age_row[[2]], smd_ref))
  tl <- utils::read.csv(file.path(r1$dir, "table1_test_log.csv"))
  check("continuous normal var routed to t.test", tl$test_alias_used[tl$variable == "age"] == "t.test")
  check("card-derived test name identifies Welch's t test",
        identical(tl$test_name_actual[tl$variable == "age"], "Welch's t test"))
  check("card-derived 2x2 test name records Yates' correction",
        identical(tl$test_name_actual[tl$variable == "sex"],
                  "the chi-squared test with Yates' continuity correction"))
  tidy <- utils::read.csv(file.path(r1$dir, "table1_table1_data.csv"))
  check("table audit uses the observed test names",
        identical(unique(tidy$test_name[tidy$variable == "age"]), "Welch's t test") &&
        identical(unique(tidy$test_name[tidy$variable == "sex"]),
                  "the chi-squared test with Yates' continuity correction"))
  check("categorical var routed to chisq.test", tl$test_alias_used[tl$variable == "stage"] == "chisq.test")
  md <- read_lines_of(r1$dir, "table1_table1.md")
  check("AMA style: italic P header present", grepl("\\*P\\*", md))
  check("no 'P = 0.000' anywhere in the table", !grepl("0\\.000", md))
  # Was check(..., TRUE) -- a tautology. Now asserted on the rendered table:
  # bili has no missing values in this subset, so its row must exist once and
  # must NOT be followed by a "Missing" row, and the missing table agrees.
  md1_lines <- strsplit(md, "\n")[[1]]
  bili_i <- grep("^\\| bili \\|", md1_lines)
  mi1 <- utils::read.csv(file.path(r1$dir, "table1_missing.csv"))
  check("table has a Missing-free bili row (no missing values in pbc$bili subset used)",
        sum(is.na(d$bili)) == 0 && length(bili_i) == 1L &&
          !grepl("^\\|\\s+Missing \\|", md1_lines[bili_i + 1L]) &&
          isTRUE(mi1$n_missing[mi1$variable == "bili"] == 0),
        if (length(bili_i) == 1L) md1_lines[bili_i + 1L] else sprintf("%d bili rows", length(bili_i)))
  check("docx file is non-trivial size", file.size(file.path(r1$dir, "table1_table1.docx")) > 2000)
  # F-14 (major, audit-findings.md): render_docx_table() (shared, out of this
  # module's scope) never applies gt::md() to column headers, so the AMA
  # style's markdown-emphasis P header ("*P*") used to reach the .docx file
  # as the four literal characters "*P*" instead of an italic P (confirmed by
  # inspecting word/document.xml). run_table1.R now strips the markdown
  # syntax from a docx-only copy of the header before rendering -- this
  # checks the shipped .docx has the plain word "P", not the raw markup.
  dtxt <- docx_text(file.path(r1$dir, "table1_table1.docx"))
  check("docx header has no literal markdown asterisks around P (F-14 mitigation)",
        !grepl("*P*", dtxt, fixed = TRUE) && grepl("| P |", dtxt, fixed = TRUE),
        substr(dtxt, 1, 200))

  # M4 (major, audit-findings.md): the normality-criterion values
  # classify_variable() computes (skewness, Filliben r, Shapiro P) used to
  # not be copied into test_log.csv even though the Methods draft claims
  # "reported for reference" -- so nothing backed that claim anywhere in the
  # module's output.
  tl_full <- utils::read.csv(file.path(r1$dir, "table1_test_log.csv"))
  check("test_log.csv carries skewness/filliben_r/shapiro_p columns",
        all(c("skewness", "filliben_r", "shapiro_p") %in% names(tl_full)))
  check("normality-criterion values are populated for a continuous variable (age)",
        is.finite(tl_full$skewness[tl_full$variable == "age"]) &&
        is.finite(tl_full$filliben_r[tl_full$variable == "age"]) &&
        is.finite(tl_full$shapiro_p[tl_full$variable == "age"]))

  # F-3/M6 (blocker/major, audit-findings.md + acceptance.md): the Methods
  # draft and the table footnote used to paste raw R/gtsummary alias and
  # internal-file names (t.test, bt_svy_wald_test, svy.chisq.test,
  # "see var_typing.R") straight into reader-facing prose instead of naming
  # the tests in words, and the footnote pointed at the test-log CSV filename
  # in place of naming any test at all.
  methods_txt <- read_lines_of(r1$dir, "table1_methods_snippet.md")
  foot_txt <- read_lines_of(r1$dir, "table1_footnote.md")
  check("Methods draft never leaks the internal source file name (var_typing.R)",
        !grepl("var_typing\\.R", methods_txt, fixed = FALSE))
  check("Methods draft names the actual tests in words, not raw aliases",
        grepl("Welch's t test", methods_txt, fixed = TRUE) &&
        grepl("the chi-squared test with Yates' continuity correction", methods_txt, fixed = TRUE) &&
        !grepl("\\bt\\.test\\b", methods_txt) && !grepl("chisq\\.test", methods_txt))
  check("Footnote names the actual tests in words (not only a CSV filename)",
        grepl("Welch's t test", foot_txt, fixed = TRUE) &&
        grepl("the chi-squared test with Yates' continuity correction", foot_txt, fixed = TRUE))
}

# ------------------------------------------------- 2. 3+ groups (pairwise avg)
cat("\n2. 3+ groups: pairwise-average SMD, Kruskal-Wallis routing\n")
r2 <- run("pbc3", c("--data", shQuote(csv), "--strata", "stage",
                    "--vars", "age,bili", "--smd"))
check("runs without error", r2$ok, if (!r2$ok) utils::tail(strsplit(r2$log, "\n")[[1]], 5) else "")
if (r2$ok) {
  smd_csv <- utils::read.csv(file.path(r2$dir, "table1_smd.csv"))
  check("3+ group SMD table has an 'average' column", "average" %in% names(smd_csv))
  tl <- utils::read.csv(file.path(r2$dir, "table1_test_log.csv"))
  check("skewed continuous var (bili) routed to kruskal.test with 4 groups",
        tl$test_alias_used[tl$variable == "bili"] == "kruskal.test")
}

# --------------------------------------------------------- 2b. --p-adjust ---
cat("\n2b. --p-adjust adds a q.value column alongside raw P\n")
r2b <- run("padj", c("--data", shQuote(csv), "--strata", "trt2",
                     "--vars", "age,bili", "--p-adjust", "BH"))
check("runs without error", r2b$ok, if (!r2b$ok) utils::tail(strsplit(r2b$log, "\n")[[1]], 5) else "")
if (r2b$ok) {
  md <- read_lines_of(r2b$dir, "table1_table1.md")
  check("both raw and BH-adjusted P columns appear", grepl("\\| ?P ?\\|", md) && grepl("BH-adjusted P", md))
  dat_csv <- utils::read.csv(file.path(r2b$dir, "table1_table1_data.csv"))
  check("p_adjusted column is populated (not all NA) in the tidy export", any(is.finite(dat_csv$p_adjusted)))
}

# ------------------------------------------------------------- 3. RCT mode ---
cat("\n3. RCT mode: no P column, SMD forced on, CONSORT footnote\n")
r3 <- run("rct", c("--data", shQuote(csv), "--strata", "trt2",
                   "--vars", "age,sex", "--rct"))
check("runs without error", r3$ok, if (!r3$ok) utils::tail(strsplit(r3$log, "\n")[[1]], 5) else "")
if (r3$ok) {
  md <- read_lines_of(r3$dir, "table1_table1.md")
  check("no P-value column header in RCT mode", !grepl("\\| ?P ?\\|", md) && !grepl("\\*P\\*", md))
  check("SMD column present in RCT mode", grepl("SMD", md))
  check("CONSORT cited in the footnote", grepl("CONSORT", md))
}

# -------------------------------------------------------- 4. dichotomize -----
cat("\n4. --dichotomize shows one level per binary variable\n")
r4 <- run("dichot", c("--data", shQuote(csv), "--strata", "trt2",
                      "--vars", "age,sex", "--dichotomize"))
check("runs without error", r4$ok, if (!r4$ok) utils::tail(strsplit(r4$log, "\n")[[1]], 5) else "")
if (r4$ok) {
  md <- read_lines_of(r4$dir, "table1_table1.md")
  lines <- strsplit(md, "\n")[[1]]
  check("dichotomized sex collapses to a single row (no separate 'm'/'f' level rows)",
        !any(grepl("^\\|   [mf] \\|", lines)))
  # M1/F-5 (major, audit-findings.md + acceptance.md): the shown level used to
  # be recorded NOWHERE in any artifact -- the footnote pointed at
  # test_log.csv's notes column, and that column's own note pointed back at
  # the footnote, a circular reference with the actual level string in
  # neither. It is now stated directly on the variable's own row label.
  check("dichotomized row label states which level is shown ('sex: m')",
        any(grepl("^\\| ?sex: m ?\\|", lines)))
  check("footnote states the level is on the row label, not a cross-reference to another file",
        grepl("stated in that variable's own row label", md))
  tl4 <- utils::read.csv(file.path(r4$dir, "table1_test_log.csv"))
  check("test_log notes also record which level was shown (belt-and-braces with the row label)",
        grepl("showing level 'm'", tl4$notes[tl4$variable == "sex"]))
}

# --------------------------------------------------------- 5. exact-vars -----
cat("\n5. --exact-vars forces Fisher regardless of expected-cell-count\n")
r5 <- run("exact", c("--data", shQuote(csv), "--strata", "trt2",
                     "--vars", "rare", "--exact-vars", "rare"))
check("runs without error", r5$ok, if (!r5$ok) utils::tail(strsplit(r5$log, "\n")[[1]], 5) else "")
if (r5$ok) {
  tl <- utils::read.csv(file.path(r5$dir, "table1_test_log.csv"))
  check("--exact-vars routes to fisher.test", tl$test_alias_used[tl$variable == "rare"] == "fisher.test")
}

# ------------------------------- 5b. r x c Fisher: Monte Carlo, never blank --
# B3 regression: a 6x3 table (n = 3000, one rare level) is routed to Fisher;
# exact FEXACT fails with a workspace error that gtsummary swallowed, so the P
# cell came out blank, the run exited 0 and BT-03 passed. Now a non-2x2 Fisher
# table gets a Monte Carlo P (B = 10000, fixed seed) and the footnote says so.
cat("\n5b. r x c Fisher table gets a Monte Carlo P, never a blank cell\n")
set.seed(42)
n63 <- 3000
x63 <- sample(c("A", "B", "C", "D", "E"), n63, replace = TRUE, prob = c(.3, .25, .2, .15, .1))
x63[sample(n63, 4)] <- "F"
d63 <- data.frame(cat6 = x63, grp = sample(c("g1", "g2", "g3"), n63, replace = TRUE),
                  age = stats::rnorm(n63, 50, 10), stringsAsFactors = FALSE)
csv63 <- file.path(tmp, "fisher_6x3.csv"); utils::write.csv(d63, csv63, row.names = FALSE)
tab63 <- table(d63$cat6, d63$grp)
exact_err63 <- inherits(tryCatch(stats::fisher.test(tab63), error = function(e) e), "error")
chisq_p63 <- suppressWarnings(stats::chisq.test(tab63))$p.value
set.seed(20250813)
mc_p63 <- stats::fisher.test(tab63, simulate.p.value = TRUE, B = 10000)$p.value
r5b <- run("fisher_rxc", c("--data", shQuote(csv63), "--strata", "grp",
                           "--vars", "cat6,age", "--factor-vars", "cat6"))
check("runs without error", r5b$ok, if (!r5b$ok) utils::tail(strsplit(r5b$log, "\n")[[1]], 5) else "")
if (r5b$ok) {
  tl5b <- utils::read.csv(file.path(r5b$dir, "table1_test_log.csv"), stringsAsFactors = FALSE)
  tidy5b <- utils::read.csv(file.path(r5b$dir, "table1_table1_data.csv"), stringsAsFactors = FALSE)
  p5b <- tidy5b$p_value[tidy5b$variable == "cat6" & tidy5b$row_type == "label"]
  check("the data really do break exact FEXACT (precondition of this regression)", exact_err63)
  check("6x3 sparse table is routed to fisher.test", identical(tl5b$test_alias_used[tl5b$variable == "cat6"], "fisher.test"))
  check("6x3 Fisher P is computed (not NA) and of the same magnitude as Pearson chi-square",
        length(p5b) == 1L && is.finite(p5b) && abs(p5b - chisq_p63) < 0.1,
        sprintf("Monte Carlo Fisher P = %s, Pearson chi-square P = %.4f", paste(p5b, collapse = ","), chisq_p63))
  check("6x3 Fisher P reproduces fisher.test(simulate.p.value = TRUE, B = 10000) under seed 20250813",
        length(p5b) == 1L && isTRUE(abs(p5b - mc_p63) < 1e-12),
        sprintf("%s vs %.6f", paste(p5b, collapse = ","), mc_p63))
  check("test_r_call records the Monte Carlo call",
        grepl("simulate.p.value = TRUE, B = 10000", tl5b$test_r_call[tl5b$variable == "cat6"], fixed = TRUE))
  md5b <- strsplit(read_lines_of(r5b$dir, "table1_table1.md"), "\n")[[1]]
  cat6_row <- grep("^\\| cat6 \\|", md5b, value = TRUE)
  cells5b <- trimws(strsplit(cat6_row, "\\|")[[1]])
  check("cat6 P cell in the rendered table is not blank",
        length(cat6_row) == 1L && nzchar(cells5b[length(cells5b)]) && cells5b[length(cells5b)] != "NC",
        cat6_row)
  fn5b <- read_lines_of(r5b$dir, "table1_footnote.md")
  check("footnote names Fisher's exact test with a Monte Carlo P",
        grepl("Fisher's exact test (Monte Carlo, B = 10000)", fn5b, fixed = TRUE), fn5b)
  q5b <- utils::read.csv(file.path(r5b$dir, "table1_qc.csv"), stringsAsFactors = FALSE)
  check("BT-03 does not trigger once the P value is computed",
        !isTRUE(q5b$triggered[q5b$id == "BT-03"]))
}

# ------------------------------------------------ 6. constant variable -------
cat("\n6. A constant column does not crash the run\n")
r6 <- run("konst", c("--data", shQuote(csv), "--strata", "trt2", "--vars", "age,konst"))
check("runs without error with a constant column present", r6$ok,
      if (!r6$ok) utils::tail(strsplit(r6$log, "\n")[[1]], 5) else "")
if (r6$ok) {
  tl <- utils::read.csv(file.path(r6$dir, "table1_test_log.csv"))
  check("constant var excluded from testing (no test_alias_used)", is.na(tl$test_alias_used[tl$variable == "konst"]))
}

# -------------------------------------------------------- 7. no strata -------
cat("\n7. No --strata: single Overall column, no P/SMD\n")
r7 <- run("overall", c("--data", shQuote(csv), "--vars", "age,sex,bili"))
check("runs without error", r7$ok, if (!r7$ok) utils::tail(strsplit(r7$log, "\n")[[1]], 5) else "")
if (r7$ok) {
  md <- read_lines_of(r7$dir, "table1_table1.md")
  check("Overall column present", grepl("Overall", md))
  check("no P-value column with no strata", !grepl("\\| ?P ?\\|", md))
}

# ------------------------------------------------------ 8. survey design -----
cat("\n8. Complex survey design: unweighted N in header, SMD, design audit\n")
r8 <- run("survey", c("--data", shQuote(csv_nh), "--strata", "RIAGENDR",
                      "--vars", "bmi_sim,race,HI_CHOL", "--factor-vars", "race,HI_CHOL",
                      "--weights", "WTMEC2YR", "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU",
                      "--smd", "--docx", "--design-audit", "--journal", "ama"))
check("runs without error", r8$ok, if (!r8$ok) utils::tail(strsplit(r8$log, "\n")[[1]], 5) else "")
if (r8$ok) {
  f <- files_in(r8$dir)
  check("produced design_audit.md", "table1_design_audit.md" %in% f)
  md <- read_lines_of(r8$dir, "table1_table1.md")
  check("header reports unweighted N (not the weighted population total)",
        grepl("unweighted N = 4,247", md) || grepl("unweighted N = 4247", md))
  # B1/F-1 (blocker, tests/audit-findings.md + acceptance.md): under
  # --weights, every categorical cell in the table BODY used to print the
  # WEIGHTED population total ({n} under tbl_svysummary()) while the table's
  # own auto-generated footnote claimed "unweighted n (weighted %)" -- a
  # factually false self-annotation. race level "1" x RIAGENDR "1" has a
  # ground-truth unweighted n of race_by_sex_tab["1","1"] (plain table(),
  # re-derived independently above, not copied from this module's own code);
  # the body cell must show that number, not a 7-8 digit weighted population
  # total (a prior run of this exact cell showed 21,381,884 / 41,633,252
  # depending on data version -- always in the millions, since WTMEC2YR
  # scales a ~9000-row NHANES subsample up to the US civilian population).
  n1_1_unwt <- as.integer(race_by_sex_tab["1", "1"])
  n1_1_fmt <- format(n1_1_unwt, big.mark = ",")
  check(sprintf("survey body cell for race=1/RIAGENDR=1 shows the unweighted n (%s), not a weighted population total", n1_1_fmt),
        grepl(n1_1_fmt, md, fixed = TRUE))
  check("no 7-plus-digit weighted population total leaks into the table body (B1 regression guard)",
        !grepl("[0-9]{1,3},[0-9]{3},[0-9]{3}", md))
  tl <- utils::read.csv(file.path(r8$dir, "table1_test_log.csv"))
  check("survey continuous var routed to svy.t.test", tl$test_alias_used[tl$variable == "bmi_sim"] == "svy.t.test")
  check("survey categorical var routed to svy.chisq.test", tl$test_alias_used[tl$variable == "race"] == "svy.chisq.test")
  # M6/F-6 (major, audit-findings.md + acceptance.md): test_r_call used to be
  # copied unconditionally from recommend_test()'s UNWEIGHTED suggestion
  # (e.g. "stats::chisq.test(tab)") even on the survey branch, where a
  # design-based function (survey::svychisq()) was the one actually
  # dispatched -- a false audit trail. The alias-keyed lookup must report the
  # design-based call for every survey-branch row.
  check("survey test_r_call reports the design-based call actually dispatched (not stats::*)",
        grepl("survey::svychisq", tl$test_r_call[tl$variable == "race"], fixed = TRUE) &&
        grepl("survey::svyttest", tl$test_r_call[tl$variable == "bmi_sim"], fixed = TRUE) &&
        !any(grepl("^stats::", tl$test_r_call[tl$var_type != "constant" & !is.na(tl$test_r_call)])))
  miss <- utils::read.csv(file.path(r8$dir, "table1_missing.csv"))
  check("weighted missing pct computed for bmi_sim", is.finite(miss$pct_missing_weighted[miss$variable == "bmi_sim"]))
  # B1/F-2 (blocker, audit-findings.md + acceptance.md): the survey table's
  # own "Missing" row used to show the WEIGHTED missing count
  # ("{N_miss}" under tbl_svysummary(), two orders of magnitude above the
  # table's own header N) and disagreed with <prefix>_missing.csv from the
  # SAME run, which was already unweighted. The two must now agree: the sum
  # of the Missing row's per-group unweighted counts (extracted from the
  # rendered table) equals missing.csv's unweighted n_missing for that var.
  lines8 <- strsplit(md, "\n")[[1]]
  miss_row_bmi <- grep("^\\|   Missing \\|", lines8, value = TRUE)
  check("bmi_sim Missing row present in the table body", length(miss_row_bmi) >= 1)
  if (length(miss_row_bmi) >= 1) {
    nums <- as.integer(gsub(",", "", regmatches(miss_row_bmi[1], gregexpr("[0-9,]+", miss_row_bmi[1]))[[1]]))
    check(sprintf("bmi_sim Missing row (unweighted, sums to %d) matches table1_missing.csv's n_missing (%d)",
                  sum(nums), miss$n_missing[miss$variable == "bmi_sim"]),
          sum(nums) == miss$n_missing[miss$variable == "bmi_sim"],
          sprintf("row sum=%d, missing.csv n_missing=%d", sum(nums), miss$n_missing[miss$variable == "bmi_sim"]))
  }
}

# -------------------------------------------- 9. survey, 3+ groups Wald fallback
cat("\n9. Survey + 3 groups: design-based Wald fallback for a continuous variable\n")
r9 <- run("survey3", c("--data", shQuote(csv_nh), "--strata", "race",
                       "--vars", "bmi_sim,HI_CHOL", "--factor-vars", "HI_CHOL",
                       "--weights", "WTMEC2YR", "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU"))
check("runs without error", r9$ok, if (!r9$ok) utils::tail(strsplit(r9$log, "\n")[[1]], 5) else "")
if (r9$ok) {
  tl <- utils::read.csv(file.path(r9$dir, "table1_test_log.csv"))
  check("3+ group survey continuous var uses the custom Wald fallback (no gtsummary alias exists)",
        tl$test_alias_used[tl$variable == "bmi_sim"] == "bt_svy_wald_test")
  # M6 (major, audit-findings.md): the Wald-fallback row used to inherit
  # recommend_test()'s UNWEIGHTED test_r_call ("stats::oneway.test(x ~
  # group)") even though bt_svy_wald_test() actually dispatches
  # survey::regTermTest(survey::svyglm(...)).
  check("Wald-fallback row's test_r_call reports regTermTest/svyglm, not stats::oneway.test",
        grepl("regTermTest", tl$test_r_call[tl$variable == "bmi_sim"], fixed = TRUE) &&
        grepl("svyglm", tl$test_r_call[tl$variable == "bmi_sim"], fixed = TRUE))
  # Methods draft must name this fallback in words too (F-3/M6 wording
  # regression guard, in the harder 3+-group survey path).
  methods9 <- read_lines_of(r9$dir, "table1_methods_snippet.md")
  check("Methods draft names the Wald fallback in words ('design-based Wald test'), not the raw function name",
        grepl("design-based Wald test", methods9) && !grepl("bt_svy_wald_test", methods9, fixed = TRUE))
}

# --------------------------------------------------- 10. guardrail checks ----
cat("\n10. Guardrails\n")
r10 <- run("bad_col", c("--data", shQuote(csv), "--strata", "trt2", "--vars", "not_a_column"))
check("unknown variable is rejected with a named error", !r10$ok && grepl("MS_MISSING_COLUMNS", r10$log))
r11 <- run("bad_weights", c("--data", shQuote(csv_nh), "--strata", "RIAGENDR", "--vars", "bmi_sim",
                            "--weights", "WTMEC2YR"))
check("--weights without --svy-strata/--svy-psu is rejected", !r11$ok && grepl("MS_INVALID_PARAMETER", r11$log))
r12 <- run("no_data", character(0))
check("missing --data is rejected with usage text", !r12$ok && grepl("MS_INVALID_PARAMETER", r12$log))

# ---------------------------------------- 11. survey design, NA in --strata --
cat("\n11. Survey design with NA in --strata: build design on full data, domain-restrict (no lonely-PSU crash)\n")
# B2 (blocker, tests/audit-findings.md): build_table1() used to drop
# NA-strata rows from the data.frame and only THEN call build_design() on
# what was left -- filter-then-svydesign(), the exact construction
# survey_design.R's safe_domain() exists to avoid, and the SKILL.md hard rule
# already named. On ordinary item-nonresponse data where the dropped rows
# happen to empty out one PSU of a stratum, svydesign() hard-crashes with an
# unnamed "Stratum (NN) has only one PSU at stage 1" error. This repro (grp
# NA'd out only for SDMVSTRA==75/SDMVPSU==1, built at the top of this file)
# reproduces exactly that condition -- confirmed above
# (n_psu_stratum75_naive) that the naive filter-first approach would strand
# stratum 75 with a single PSU.
check("repro precondition holds: naive filter-then-design would leave stratum 75 with 1 PSU",
      n_psu_stratum75_naive == 1,
      sprintf("stratum 75 has %d PSU(s) left after naive filtering (need exactly 1 for this repro to exercise the bug condition)", n_psu_stratum75_naive))
r_lonely <- run("lonely_psu", c("--data", shQuote(csv_lonely), "--strata", "grp",
                                "--vars", "bmi_sim,race", "--factor-vars", "race",
                                "--weights", "WTMEC2YR", "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU"))
check("runs without a lonely-PSU crash on NA-strata data (build design on full data, then safe_domain())",
      r_lonely$ok, if (!r_lonely$ok) utils::tail(strsplit(r_lonely$log, "\n")[[1]], 8) else "")
if (r_lonely$ok) {
  md_lonely <- read_lines_of(r_lonely$dir, "table1_table1.md")
  check(sprintf("reports dropping the %d rows with missing grp", n_lonely_dropped),
        grepl(sprintf("dropped %d row", n_lonely_dropped), r_lonely$log, fixed = TRUE))
  check("still produces a two-group table (A/B) despite the dropped stratum-75 rows",
        grepl("\\bA\\b", md_lonely) && grepl("\\bB\\b", md_lonely))
}

# --------------------------------------------------- 12. single-variable SMD -
cat("\n12. SMD with exactly one eligible variable does not silently vanish\n")
# M2 (major, tests/audit-findings.md): tableone::ExtractSmd() returns a
# 1-row matrix when exactly one variable is SMD-eligible, and a bare `sm[,
# col]` extraction drops the rowname on a single-row matrix (R's own `[`
# behaviour) -- so names(avg) came back NULL and every `tb$variable %in%
# names(smd_by_var)` lookup was all-FALSE downstream: the SMD silently
# disappeared from the rendered table AND the tidy CSV while
# <prefix>_smd.csv still had it.
r_smd1 <- run("smd_one_var", c("--data", shQuote(csv), "--strata", "trt2", "--vars", "age", "--smd"))
check("runs without error", r_smd1$ok, if (!r_smd1$ok) utils::tail(strsplit(r_smd1$log, "\n")[[1]], 5) else "")
if (r_smd1$ok) {
  smd_csv1 <- utils::read.csv(file.path(r_smd1$dir, "table1_smd.csv"))
  check("table1_smd.csv has the single variable's SMD", nrow(smd_csv1) == 1 && is.finite(smd_csv1[1, 2]))
  md_smd1 <- read_lines_of(r_smd1$dir, "table1_table1.md")
  lines_smd1 <- strsplit(md_smd1, "\n")[[1]]
  age_row <- grep("^\\| age \\|", lines_smd1, value = TRUE)
  check("single-variable SMD is NOT blank in the rendered table (age row has a numeric SMD cell)",
        length(age_row) == 1 && grepl("\\| 0\\.2[0-9] \\|", age_row))
  tidy1 <- utils::read.csv(file.path(r_smd1$dir, "table1_table1_data.csv"))
  check("single-variable SMD is NOT NA in the tidy CSV export",
        any(is.finite(tidy1$smd[tidy1$variable == "age"])))
}

# ------------------------------------------------- 13. --labels/--level-labels
cat("\n13. --labels/--level-labels give reader-facing row/level text\n")
# M3/F-4 (major, audit-findings.md + acceptance.md): there was no CLI path at
# all for a caller to supply a reader-facing row label -- raw column names
# went straight into the table title/rows/Methods text, and run_table1.R
# reads a plain CSV with no label attribute to carry one implicitly. Combined
# here with --dichotomize + --level-labels (M1/F-5's fix must keep working
# when the shown level itself has a supplied label, not just the raw value).
r13 <- run("labels", c("--data", shQuote(csv), "--strata", "trt2",
                       "--vars", "age,sex,bili", "--dichotomize",
                       "--labels", shQuote("age=Age, years;bili=Total bilirubin, mg/dL;sex=Sex"),
                       "--level-labels", shQuote("sex:m=Male,f=Female")))
check("runs without error", r13$ok, if (!r13$ok) utils::tail(strsplit(r13$log, "\n")[[1]], 5) else "")
if (r13$ok) {
  md13 <- read_lines_of(r13$dir, "table1_table1.md")
  lines13 <- strsplit(md13, "\n")[[1]]
  check("reader-facing labels replace raw column names in the table",
        grepl("Age, years", md13) && grepl("Total bilirubin, mg/dL", md13))
  check("dichotomized + relabeled level shows the SUPPLIED label ('Sex: Male'), not the raw code ('sex: m')",
        grepl("Sex: Male", md13))
  check("raw column names do not leak into the table when a label was supplied",
        !grepl("\\bbili\\b", md13) && !any(grepl("^\\| age \\|", lines13)))
}

# --------------------------------------- 14. table1_table1_data.csv schema ---
cat("\n14. table1_table1_data.csv matches baseline_table_schema()\n")
# M3 (major, tests/audit-findings.md): the tidy CSV used to write 7 of the 17
# (now 18) columns baseline_table_schema() documents, even though every
# missing value already existed in memory at write time. references/
# baseline-table-schema.md states the R function is authoritative over that
# document when the two disagree -- so the CSV must match the function.
if (r1$ok) {
  dat_csv1 <- utils::read.csv(file.path(r1$dir, "table1_table1_data.csv"))
  schema_cols <- baseline_table_schema()$column
  missing_cols <- setdiff(schema_cols, names(dat_csv1))
  check(sprintf("tidy CSV has every baseline_table_schema() column (missing: %s)",
                if (length(missing_cols)) paste(missing_cols, collapse = ", ") else "none"),
        length(missing_cols) == 0)
}

# ------------------------------- 15. QC guardrail family (BT-01 .. BT-23) ----
cat("\n15. QC guardrail family (BT-01..BT-23)\n")
# G1 (research/skillmd-craft/lens4-knowledge.md sec 2.3): baseline-table was
# one of the four W1 modules with no QC rule family at all. scripts/
# baseline_qc.R adds BT-01..BT-23; every rule's provenance is in
# references/qc-rules.md. Two kinds of coverage below:
#   (a) CLI-level, for rules a caller can actually trigger with real data;
#   (b) function-level (run_bt_qc() called directly on a doctored ctx), for
#       the invariant guards -- BT-01/02/03/07/10/13/23 exist precisely
#       because the engine should never let them fire, so the only honest
#       trigger case is one that breaks the invariant on purpose.
source(file.path(here, "..", "scripts", "baseline_qc.R"))

qc_of  <- function(dir) utils::read.csv(file.path(dir, "table1_qc.csv"), stringsAsFactors = FALSE)
trg    <- function(q, id) isTRUE(q$triggered[match(id, q$id)])
n_trg  <- function(q) sum(q$triggered)
trg_ids <- function(q) paste(q$id[q$triggered], collapse = ",")

# -- 15a. a genuinely clean run triggers NOTHING -------------------------------
# No strata (so no test and no SMD -> BT-17's independence caveat does not
# apply), reader-facing labels supplied for every row (BT-16), no missing
# values, no constant column, no survey-weight-shaped column, and a variable
# whose skewness routing is not contradicted by its own Shapiro P (BT-06).
r15a <- run("qc_clean", c("--data", shQuote(csv), "--vars", "sex,bili",
                          "--labels", shQuote("sex=Sex;bili=Total bilirubin, mg/dL")))
check("clean run: runs without error", r15a$ok, if (!r15a$ok) utils::tail(strsplit(r15a$log, "\n")[[1]], 5) else "")
if (r15a$ok) {
  f15 <- files_in(r15a$dir)
  check("QC report artifact table1_qc.md is written", "table1_qc.md" %in% f15)
  check("QC report artifact table1_qc.csv is written", "table1_qc.csv" %in% f15)
  q15a <- qc_of(r15a$dir)
  check("QC CSV has the sibling-engine schema (id, severity, triggered, blocking, message)",
        identical(names(q15a), c("id", "severity", "triggered", "blocking", "message")))
  check("QC CSV has exactly 23 rows, BT-01..BT-23 in canonical order",
        identical(q15a$id, sprintf("BT-%02d", 1:23)), paste(q15a$id, collapse = ","))
  check("every severity is one of high/medium/low",
        all(q15a$severity %in% c("high", "medium", "low")))
  check("no BT rule is blocking (baseline-table's blocking set is empty by design)",
        !any(q15a$blocking))
  check("every rule states a message (triggered or not)", all(nzchar(q15a$message)))
  check("CLEAN DATA: zero rules triggered", n_trg(q15a) == 0, trg_ids(q15a))
  md15a <- read_lines_of(r15a$dir, "table1_qc.md")
  check("QC markdown names the family and its zero-trigger count",
        grepl("BT-01 .. BT-23", md15a, fixed = TRUE) && grepl("Triggered: 0 of 23", md15a, fixed = TRUE))
  check("QC markdown states the report never withholds output",
        grepl("No rule in this family withholds output", md15a, fixed = TRUE))
}

# -- 15b. --rct + --no-smd + undeclared codes + constants + dichotomize --------
# One run, five triggers: BT-05 (stage as an undeclared 1-4 numeric code),
# BT-15 (--dichotomize's mechanically chosen level), BT-18 (allna is 100%
# missing), BT-19 (konst constant / allna all-missing), BT-22 (--rct silently
# overriding --no-smd, audit-findings.md m5, still open) -- and BT-01 must
# PASS, because --rct really did suppress the P column.
d15 <- d; d15$konst <- 1; d15$allna <- NA
csv15 <- file.path(tmp, "pbc_qc15.csv"); utils::write.csv(d15, csv15, row.names = FALSE)
r15b <- run("qc_flags", c("--data", shQuote(csv15), "--strata", "trt2",
                          "--vars", "age,sex,stage,konst,allna",
                          "--dichotomize", "--rct", "--no-smd"))
check("flags run: runs without error", r15b$ok, if (!r15b$ok) utils::tail(strsplit(r15b$log, "\n")[[1]], 5) else "")
if (r15b$ok) {
  q15b <- qc_of(r15b$dir)
  check("BT-05 triggers on an undeclared numeric-coded category (stage 1-4, no --factor-vars)", trg(q15b, "BT-05"))
  check("BT-15 triggers under --dichotomize and names the displayed level",
        trg(q15b, "BT-15") && grepl("->", q15b$message[match("BT-15", q15b$id)], fixed = TRUE))
  check("BT-18 triggers when a variable has missing values", trg(q15b, "BT-18"))
  check("BT-19 triggers on a constant and an all-missing column", trg(q15b, "BT-19"))
  check("BT-22 triggers when --rct silently overrides an explicit --no-smd", trg(q15b, "BT-22"))
  check("BT-01 PASSES under --rct (the P column really was suppressed)", !trg(q15b, "BT-01"))
  md15b <- read_lines_of(r15b$dir, "table1_table1.md")
  check("cross-check for BT-01: no P column in the rendered RCT table",
        !grepl("| P |", md15b, fixed = TRUE))
}

# -- 15c. 3+ groups without a multiplicity adjustment -> BT-09 ----------------
r15c <- run("qc_groups", c("--data", shQuote(csv), "--strata", "stage", "--vars", "age,sex"))
check("3-group run: runs without error", r15c$ok, if (!r15c$ok) utils::tail(strsplit(r15c$log, "\n")[[1]], 5) else "")
if (r15c$ok) {
  q15c <- qc_of(r15c$dir)
  check("BT-09 triggers on 3+ groups with no --p-adjust", trg(q15c, "BT-09"))
}
r15c2 <- run("qc_groups_adj", c("--data", shQuote(csv), "--strata", "stage", "--vars", "age,sex",
                                "--p-adjust", "BH"))
if (r15c2$ok) {
  check("BT-09 passes once --p-adjust is given", !trg(qc_of(r15c2$dir), "BT-09"))
}

# -- 15d. survey + sparse categorical + --overall -> BT-04, BT-21 -------------
# BT-04: no design-based exact test exists, so a table whose smallest
# UNWEIGHTED expected cell count is below 5 still gets the Rao-Scott F
# (SKILL.md "Complex survey data", closing paragraph).
# BT-21: audit-findings.md m3 / acceptance F-9, still open -- under a survey
# design the Overall header omits the "unweighted" qualifier the per-group
# headers carry.
nh15 <- nhanes
set.seed(7)
nh15$sparsecat <- "common"
nh15$sparsecat[sample(nrow(nh15), 3)] <- "rare_a"
nh15$sparsecat[sample(nrow(nh15), 3)] <- "rare_b"
csv15s <- file.path(tmp, "nhanes_qc15.csv"); utils::write.csv(nh15, csv15s, row.names = FALSE)
r15d <- run("qc_survey", c("--data", shQuote(csv15s), "--strata", "RIAGENDR",
                           "--vars", "bmi_sim,sparsecat", "--factor-vars", "sparsecat",
                           "--weights", "WTMEC2YR", "--svy-strata", "SDMVSTRA",
                           "--svy-psu", "SDMVPSU", "--overall"))
check("survey run: runs without error", r15d$ok, if (!r15d$ok) utils::tail(strsplit(r15d$log, "\n")[[1]], 5) else "")
if (r15d$ok) {
  q15d <- qc_of(r15d$dir)
  check("BT-04 triggers on a sparse contingency table under a survey design", trg(q15d, "BT-04"))
  check("BT-21 triggers on --overall under a survey design", trg(q15d, "BT-21"))
  check("BT-03 PASSES on the survey path (it is the unweighted-path rule)", !trg(q15d, "BT-03"))
  check("BT-10 PASSES: no weighted population total leaked into the survey body", !trg(q15d, "BT-10"))
}

# -- 15e. NHANES-shaped weight column present but --weights omitted -----------
# BT-12 (P0 sec 6 #8) plus BT-08 (P0 sec 6 #2: at large n, P < 0.001 next to
# a negligible SMD). `tiny` carries a deliberately sub-0.1-SMD group shift.
nh15b <- nhanes
set.seed(11)
# Built deterministically rather than as "noise + a shift": both group means
# are removed first and the shift re-added, so the realised SMD is 0.075 by
# construction (verified: SMD 0.0750, t-test P 5.1e-04) instead of depending
# on how far the particular random draw's own group imbalance happens to sit.
.x15 <- stats::rnorm(nrow(nh15b))
.g15 <- nh15b$RIAGENDR == 2
.x15[.g15] <- .x15[.g15] - mean(.x15[.g15])
.x15[!.g15] <- .x15[!.g15] - mean(.x15[!.g15])
.x15 <- .x15 / stats::sd(.x15)
.x15[.g15] <- .x15[.g15] + 0.075
nh15b$tiny <- .x15
csv15w <- file.path(tmp, "nhanes_qc15w.csv"); utils::write.csv(nh15b, csv15w, row.names = FALSE)
r15e <- run("qc_noweights", c("--data", shQuote(csv15w), "--strata", "RIAGENDR",
                              "--vars", "bmi_sim,tiny"))
check("unweighted-NHANES run: runs without error", r15e$ok, if (!r15e$ok) utils::tail(strsplit(r15e$log, "\n")[[1]], 5) else "")
if (r15e$ok) {
  q15e <- qc_of(r15e$dir)
  check("BT-12 triggers when a sampling-weight column exists but --weights was not given",
        trg(q15e, "BT-12") && grepl("WTMEC2YR", q15e$message[match("BT-12", q15e$id)], fixed = TRUE))
  check("BT-08 triggers on P < 0.001 with a negligible SMD at large n", trg(q15e, "BT-08"))
}
if (r15d$ok) {
  check("BT-12 PASSES once --weights is in use", !trg(qc_of(r15d$dir), "BT-12"))
}

# -- 15f. a strata level literally named "Overall" + --overall -> BT-20 -------
# audit-findings.md m2, still open: the two columns collide by name and the
# real Overall column is overwritten in the rendered table.
d15o <- d; d15o$grp_ovl <- ifelse(d15o$trt2 == "Placebo", "Overall", "Treated")
csv15o <- file.path(tmp, "pbc_qc15_ovl.csv"); utils::write.csv(d15o, csv15o, row.names = FALSE)
r15f <- run("qc_overall", c("--data", shQuote(csv15o), "--strata", "grp_ovl",
                            "--vars", "age,sex", "--overall"))
check("overall-collision run: runs without error", r15f$ok, if (!r15f$ok) utils::tail(strsplit(r15f$log, "\n")[[1]], 5) else "")
if (r15f$ok) {
  check("BT-20 triggers when a strata level is named 'Overall' and --overall is on",
        trg(qc_of(r15f$dir), "BT-20"))
}
if (r15a$ok) check("BT-20 PASSES when --overall was not given", !trg(qc_of(r15a$dir), "BT-20"))

# -- 15g. strata-NA exclusion -> BT-11 (reuses section 11's survey run) -------
if (exists("r_lonely") && r_lonely$ok) {
  q15g <- qc_of(r_lonely$dir)
  check("BT-11 triggers when rows were excluded for a missing strata value",
        trg(q15g, "BT-11") && grepl(as.character(n_lonely_dropped), q15g$message[match("BT-11", q15g$id)], fixed = TRUE))
  check("BT-11 message names the safe_domain() construction on the survey path",
        grepl("safe_domain", q15g$message[match("BT-11", q15g$id)], fixed = TRUE))
}
if (r15a$ok) check("BT-11 PASSES when no row was excluded", !trg(qc_of(r15a$dir), "BT-11"))

# -- 15h. invariant guards: break the invariant on purpose --------------------
# BT-01/02/03/07/10/13/23 are safety nets over behaviour the engine enforces,
# so the only honest trigger case calls run_bt_qc() on a ctx where the
# invariant has been broken by hand. The ctx is built from a REAL
# build_table1() result (not a hand-written stub) so the rules are exercised
# against the same object shapes run_table1.R passes them.
bt15 <- build_table1(d, vars = c("age", "sex", "bili", "stage"), strata = "trt2",
                     factor_vars = "stage", smd = TRUE)
disp15 <- table1_to_display(bt15, style = "generic")
fn15 <- c("Data are presented as mean (SD) for approximately normally distributed continuous variables, median (Q1, Q3) for skewed continuous variables, and n (%) for categorical variables.",
          "SMD = standardized mean difference; an absolute SMD < 0.1 is conventionally considered to indicate negligible between-group imbalance (Normand et al. 2001, PMID 11297888; Austin 2009, doi:10.1002/sim.3697).")
ctx15 <- list(bt = bt15, raw_data = d, display = disp15, footnote = fn15,
              factor_vars = "stage", var_labels = NULL, level_labels = NULL,
              weights_col = NULL, overall = FALSE, no_smd_flag = FALSE,
              p_adjust_method = NULL, prefix = "table1")
q_ok <- run_bt_qc(ctx15)
for (id in c("BT-01", "BT-02", "BT-03", "BT-07", "BT-10", "BT-13", "BT-23")) {
  check(sprintf("invariant guard %s passes on an intact run", id), !trg(q_ok, id),
        q_ok$message[match(id, q_ok$id)])
}
check("run_bt_qc() called directly returns all 23 rows in canonical order",
      identical(q_ok$id, sprintf("BT-%02d", 1:23)))

c01 <- ctx15; c01$bt$meta$rct <- TRUE
check("BT-01 triggers when --rct is set but a P column survived into the table",
      trg(run_bt_qc(c01), "BT-01"))

c02 <- ctx15
c02$bt$test_log$test_alias_used[c02$bt$test_log$variable == "age"] <- "wilcox.test"
check("BT-02 triggers when mean (SD) is paired with a rank-based test",
      trg(run_bt_qc(c02), "BT-02"))
c02b <- ctx15
c02b$bt$test_log$test_alias_used[c02b$bt$test_log$variable == "bili"] <- "t.test"
check("BT-02 triggers when median [Q1, Q3] is paired with a parametric test",
      trg(run_bt_qc(c02b), "BT-02"))

c03 <- ctx15
c03$bt$test_log$expected_min[c03$bt$test_log$variable == "stage"] <- 2
check("BT-03 triggers when a sparse table was tested with chi-squared on the unweighted path",
      trg(run_bt_qc(c03), "BT-03"))

# B3 regression: a tested variable whose test errored (NA P) must trigger
# BT-03 on either path and be marked in the P cell, never left blank.
c03f <- ctx15
c03f$bt$p_failed <- c(stage = "FEXACT error 6. LDKEY=603 is too small for this problem")
c03f$bt$table_body$p.value[c03f$bt$table_body$variable == "stage"] <- NA_real_
q03f <- run_bt_qc(c03f)
check("BT-03 triggers when a tested variable came back with no P value",
      trg(q03f, "BT-03") && grepl("FAILED for stage", q03f$message[match("BT-03", q03f$id)], fixed = TRUE))
c03s <- c03f; c03s$bt$meta$survey <- TRUE
check("BT-03 triggers on a failed test on the survey path too", trg(run_bt_qc(c03s), "BT-03"))
disp03f <- table1_to_display(c03f$bt, style = "generic")
stage_lab <- which(c03f$bt$table_body$variable == "stage" & c03f$bt$table_body$row_type == "label")
pcol03f <- p_label("generic")$header
check("a failed test's P cell carries an explicit marker, not a blank",
      length(stage_lab) == 1L && identical(disp03f[[pcol03f]][stage_lab], "NC"))

c07 <- ctx15
c07$bt$test_log$notes[1] <- paste(c07$bt$test_log$notes[1],
  "| no gtsummary alias for recommend_test() outcome 'cochran_armitage'; fell back to chi_square")
check("BT-07 triggers when an ordered-test fallback is recorded in the test log",
      trg(run_bt_qc(c07), "BT-07"))

c10 <- ctx15; c10$bt$meta$survey <- TRUE
c10$display[[2]][1] <- "21,381,884 (16%)"
check("BT-10 triggers when a weighted population total appears in a survey table body",
      trg(run_bt_qc(c10), "BT-10"))

c13 <- ctx15; c13$footnote <- fn15[1]
q13 <- run_bt_qc(c13)
check("BT-13 triggers when the SMD footnote omits the threshold and its provenance",
      trg(q13, "BT-13") && grepl("Normand", q13$message[match("BT-13", q13$id)], fixed = TRUE))

c23 <- ctx15; c23$display[["P"]][1] <- "0.000"
check("BT-23 triggers when a P value renders as an exact zero",
      trg(run_bt_qc(c23), "BT-23"))

c16 <- ctx15
c16$var_labels <- c(age = "Age, years", sex = "Sex", bili = "Total bilirubin, mg/dL",
                    stage = "Histologic stage", trt2 = "Treatment")
check("BT-16 passes once every reader-facing row has a --labels entry",
      !trg(run_bt_qc(c16), "BT-16"))
check("BT-16 triggers when rows are labelled with the raw column name",
      trg(q_ok, "BT-16"))
check("BT-14 triggers when the SMD column mixes multi-level and binary/continuous rows",
      trg(q_ok, "BT-14"))
check("BT-17 triggers whenever a test or an SMD is on the table", trg(q_ok, "BT-17"))

# ---------------- 24. WP-F3.2 .bt_pick_level() follows FACTOR order ---------
cat("\n24. .bt_pick_level(): last level in factor order, not alphabetical (WP-F3.2)\n")
check(".bt_pick_level(factor(c('Yes','No'), levels=c('Yes','No'))) is 'No' (factor order; old code sorted the labels and returned 'Yes')",
      identical(.bt_pick_level(factor(c("Yes", "No", "Yes"), levels = c("Yes", "No"))), "No"))
check(".bt_pick_level() on levels c('No','Yes') is 'Yes'",
      identical(.bt_pick_level(factor(c("Yes", "No"), levels = c("No", "Yes"))), "Yes"))
check(".bt_pick_level() ignores an unused trailing factor level",
      identical(.bt_pick_level(factor(c("a", "b"), levels = c("a", "b", "zz"))), "b"))
check(".bt_pick_level() character and 0/1 numeric keep the sorted-value rule",
      identical(.bt_pick_level(c("f", "m", "f")), "m") && identical(.bt_pick_level(c(0, 1, 1)), "1"))
r24 <- run("pick_level_order", c("--data", shQuote(csv), "--strata", "trt2", "--vars", "age,sex", "--dichotomize",
                                 "--level-labels", shQuote("sex:f=Zeta,m=Alpha")))
check("runs without error", r24$ok, if (!r24$ok) utils::tail(strsplit(r24$log, "\n")[[1]], 5) else "")
if (r24$ok) {
  md24 <- read_lines_of(r24$dir, "table1_table1.md")
  check("--dichotomize with --level-labels f=Zeta,m=Alpha shows the last level in factor order (Alpha = coded m), not the alphabetically last label (Zeta)",
        grepl("sex: Alpha", md24) && !grepl("sex: Zeta", md24), regmatches(md24, regexpr("sex: [A-Za-z]+", md24)))
}

# ------------------------------------------------------------------------------
# WP-N2: paired / pre-post route (section 25) and ordered-group trend (section 26)
# ------------------------------------------------------------------------------
# Every reference value below is re-derived in this file from the simulated data
# (t.test/wilcox.test/binom.test/mcnemar.test on hand-selected complete pairs, a
# hand-written Wald interval, a hand-written Bowker statistic, a hand-written
# Cochran-Armitage formula, a wilcox.test-based Jonckheere-Terpstra count, a
# permutation variance) so a defect in the engine and the same defect in this
# test cannot both hide.
tl_of  <- function(dir) utils::read.csv(file.path(dir, "table1_test_log.csv"), stringsAsFactors = FALSE)
has_err <- function(r, code) !r$ok && grepl(code, r$log, fixed = TRUE)
if (!have_new) check("WP-N2 scripts present (baseline_trend.R, baseline_paired.R)", FALSE)

cat("\n25. Paired / pre-post route (--paired-by/--time-var, --paired-wide)\n")
set.seed(20261004)
n25 <- 100
id25 <- sprintf("P%03d", seq_len(n25))
sbp_pre <- stats::rnorm(n25, 130, 15); sbp_post <- sbp_pre - 6 + stats::rnorm(n25, 0, 6)       # true mean change -6
crp_pre <- stats::rnorm(n25, 5, 2);    crp_post <- crp_pre + stats::rexp(n25, 1) - 0.5          # skewed differences
from_cells <- function(m) {                                  # m[i, j] = pairs with pre level i and post level j
  idx <- which(m > 0, arr.ind = TRUE); pre <- integer(0); post <- integer(0)
  for (r in seq_len(nrow(idx))) {
    cnt <- m[idx[r, 1], idx[r, 2]]
    pre <- c(pre, rep(idx[r, 1], cnt)); post <- c(post, rep(idx[r, 2], cnt))
  }
  o <- sample(length(pre)); list(pre = pre[o], post = post[o])
}
ca_ <- from_cells(matrix(c(45, 21, 4, 30), 2))               # discordant b = 4 (0 -> 1), c = 21 (1 -> 0)
cb_ <- from_cells(matrix(c(25, 40, 20, 15), 2))              # discordant b = 20, c = 40
cg_ <- from_cells(matrix(c(18, 8, 6, 5, 28, 2, 3, 4, 26), 3))
lv3 <- c("low", "mid", "high")
sbp_post[3] <- NA; crp_pre[5] <- NA
wide25 <- data.frame(id = id25, sbp_pre = sbp_pre, sbp_post = sbp_post, crp_pre = crp_pre, crp_post = crp_post,
                     sm_a_pre = ca_$pre - 1, sm_a_post = ca_$post - 1, sm_b_pre = cb_$pre - 1, sm_b_post = cb_$post - 1,
                     grade_pre = lv3[cg_$pre], grade_post = lv3[cg_$post], stringsAsFactors = FALSE)
long25 <- rbind(
  data.frame(id = id25, visit = "pre", sbp = sbp_pre, crp = crp_pre, sm_a = ca_$pre - 1, sm_b = cb_$pre - 1, grade = lv3[cg_$pre], stringsAsFactors = FALSE),
  data.frame(id = id25, visit = "post", sbp = sbp_post, crp = crp_post, sm_a = ca_$post - 1, sm_b = cb_$post - 1, grade = lv3[cg_$post], stringsAsFactors = FALSE))
long25 <- long25[!(long25$id == "P007" & long25$visit == "post"), ]       # one participant without a post row
wide25b <- wide25; wide25b[7, c("sbp_post", "crp_post", "sm_a_post", "sm_b_post", "grade_post")] <- NA
csv_pl <- file.path(tmp, "paired_long.csv"); utils::write.csv(long25, csv_pl, row.names = FALSE)
csv_pw <- file.path(tmp, "paired_wide.csv"); utils::write.csv(wide25b, csv_pw, row.names = FALSE)
ok25 <- function(pre, post) id25 != "P007" & !is.na(pre) & !is.na(post)

lab25 <- shQuote("sbp=Systolic BP, mmHg;crp=CRP, mg/L;sm_a=Smoker A;sm_b=Smoker B;grade=Grade")
r25 <- run("paired_long", c("--data", shQuote(csv_pl), "--paired-by", "id", "--time-var", "visit",
                            "--time-levels", "pre,post", "--time-labels", "Pre,Post",
                            "--vars", "sbp,crp,sm_a,sm_b,grade", "--factor-vars", "grade",
                            "--labels", lab25, "--journal", "ama", "--docx"))
check("long format: runs without error", r25$ok, if (!r25$ok) utils::tail(strsplit(r25$log, "\n")[[1]], 6) else "")
if (r25$ok) {
  f25 <- files_in(r25$dir)
  for (want in c("table1_table1.md", "table1_table1.docx", "table1_test_log.csv", "table1_methods_snippet.md",
                 "table1_footnote.md", "table1_qc.csv", "table1_qc.md", "session_info.txt")) {
    check(sprintf("paired run produced %s", want), want %in% f25)
  }
  md25 <- read_lines_of(r25$dir, "table1_table1.md"); l25 <- strsplit(md25, "\n")[[1]]
  check("table has the columns Characteristic | n pairs | Pre | Post | Difference (95% CI) | P | Test",
        any(grepl("^\\| Characteristic \\| n pairs \\| Pre \\| Post \\| Difference \\(95% CI\\) \\| \\*P\\* \\| Test \\|$", l25)),
        l25[3])
  tl25 <- tl_of(r25$dir); rw <- function(v) tl25[tl25$variable == v, ]
  # normal differences: paired t
  s <- ok25(sbp_pre, sbp_post); tt <- stats::t.test(sbp_post[s], sbp_pre[s], paired = TRUE)
  check("continuous, approximately normal differences -> paired t test (mean (SD) summary)",
        rw("sbp")$test == "paired_t" && rw("sbp")$summary_stat == "mean_sd" && isTRUE(rw("sbp")$normal_diff))
  check("paired t estimate, CI and P equal an independent t.test(paired = TRUE) on the complete pairs",
        abs(rw("sbp")$estimate - unname(tt$estimate)) < 1e-9 && abs(rw("sbp")$ci_low - tt$conf.int[1]) < 1e-9 &&
        abs(rw("sbp")$ci_high - tt$conf.int[2]) < 1e-9 && abs(rw("sbp")$p_value - tt$p.value) < 1e-12)
  check("true mean change of -6 is recovered (difference negative, CI excludes 0, P < 0.001)",
        rw("sbp")$estimate < -3 && rw("sbp")$ci_high < 0 && rw("sbp")$p_value < 0.001, sprintf("%.2f", rw("sbp")$estimate))
  check("n pairs counts only complete pairs (NA post + the unpaired participant dropped)",
        rw("sbp")$n_pairs == sum(s) && rw("sbp")$n_ids == n25 && rw("sbp")$n_dropped == n25 - sum(s),
        sprintf("%d of %d", rw("sbp")$n_pairs, rw("sbp")$n_ids))
  sbp_row <- grep("^\\| Systolic BP, mmHg \\|", l25, value = TRUE)
  check("Difference cell is the formatted mean difference with its 95% CI",
        length(sbp_row) == 1L && grepl(sprintf("%.1f (%.1f, %.1f)", tt$estimate, tt$conf.int[1], tt$conf.int[2]), sbp_row, fixed = TRUE), sbp_row)
  # skewed differences: signed-rank + Hodges-Lehmann
  s2 <- ok25(crp_pre, crp_post)
  wt <- suppressWarnings(stats::wilcox.test(crp_post[s2], crp_pre[s2], paired = TRUE, exact = FALSE, correct = TRUE, conf.int = TRUE))
  check("continuous, skewed differences -> Wilcoxon signed-rank (median (Q1, Q3) summary)",
        rw("crp")$test == "signed_rank" && rw("crp")$summary_stat == "median_iqr" && isFALSE(rw("crp")$normal_diff) &&
        rw("crp")$skewness_diff > 1, sprintf("skewness of differences %.2f", rw("crp")$skewness_diff))
  check("signed-rank: Hodges-Lehmann difference, CI and P equal an independent wilcox.test(conf.int = TRUE)",
        abs(rw("crp")$estimate - unname(wt$estimate)) < 1e-8 && abs(rw("crp")$ci_low - wt$conf.int[1]) < 1e-8 &&
        abs(rw("crp")$ci_high - wt$conf.int[2]) < 1e-8 && abs(rw("crp")$p_value - wt$p.value) < 1e-12)
  check("signed-rank test is named in words in the table", any(grepl("Wilcoxon signed-rank test", l25, fixed = TRUE)))
  # binary: McNemar, exact when a discordant count is < 10
  sa <- ok25(ca_$pre, ca_$post); ba <- sum(ca_$pre[sa] == 1 & ca_$post[sa] == 2); ca <- sum(ca_$pre[sa] == 2 & ca_$post[sa] == 1)
  na_ <- sum(sa); rd_a <- (ba - ca) / na_; se_a <- sqrt(ba + ca - (ba - ca)^2 / na_) / na_
  check("binary with a discordant count < 10 -> McNemar's exact test, P equals binom.test on the discordant pairs",
        rw("sm_a")$test == "mcnemar_exact" && abs(rw("sm_a")$p_value - stats::binom.test(ba, ba + ca, 0.5)$p.value) < 1e-12,
        sprintf("b = %d, c = %d", ba, ca))
  check("binary difference = (b - c)/n in percentage points with an independent Wald CI",
        abs(rw("sm_a")$estimate - 100 * rd_a) < 1e-9 && abs(rw("sm_a")$ci_low - 100 * (rd_a - stats::qnorm(.975) * se_a)) < 1e-9 &&
        abs(rw("sm_a")$ci_high - 100 * (rd_a + stats::qnorm(.975) * se_a)) < 1e-9)
  sb <- ok25(cb_$pre, cb_$post); bb <- sum(cb_$pre[sb] == 1 & cb_$post[sb] == 2); cb2 <- sum(cb_$pre[sb] == 2 & cb_$post[sb] == 1)
  mc_b <- stats::mcnemar.test(matrix(c(sum(cb_$pre[sb] == 1 & cb_$post[sb] == 1), cb2, bb, sum(cb_$pre[sb] == 2 & cb_$post[sb] == 2)), 2), correct = TRUE)
  check("binary with both discordant counts >= 10 -> continuity-corrected McNemar chi-square (P equals mcnemar.test)",
        rw("sm_b")$test == "mcnemar" && abs(rw("sm_b")$p_value - mc_b$p.value) < 1e-12 && abs(rw("sm_b")$statistic - unname(mc_b$statistic)) < 1e-9,
        sprintf("b = %d, c = %d", bb, cb2))
  check("binary row states the shown level and shows n (%) in Pre and Post",
        any(grepl("^\\| Smoker A: 1 \\|", l25)) && grepl("[0-9]+ \\([0-9.]+%\\)", grep("^\\| Smoker A: 1 \\|", l25, value = TRUE)))
  # >2 levels: Bowker
  sg <- ok25(cg_$pre, cg_$post); tg <- table(factor(cg_$pre[sg], levels = 1:3), factor(cg_$post[sg], levels = 1:3))
  bow <- 0; for (i in 1:2) for (j in (i + 1):3) if (tg[i, j] + tg[j, i] > 0) bow <- bow + (tg[i, j] - tg[j, i])^2 / (tg[i, j] + tg[j, i])
  check("categorical with 3 levels -> Bowker's test of symmetry, statistic and P equal an independent hand computation",
        rw("grade")$test == "bowker" && abs(rw("grade")$statistic - bow) < 1e-9 &&
        abs(rw("grade")$p_value - stats::pchisq(bow, 3, lower.tail = FALSE)) < 1e-12, sprintf("B = %.4f", bow))
  check("Bowker row lists n (%) per level in Pre and Post and has no single difference",
        sum(grepl("^\\|   (low|mid|high) \\|", l25)) == 3L && grepl("^\\| Grade \\| [0-9]+ \\| -- \\| -- \\| -- \\|", grep("^\\| Grade \\|", l25, value = TRUE)))
  # reader-facing prose
  mt25 <- read_lines_of(r25$dir, "table1_methods_snippet.md"); fn25 <- read_lines_of(r25$dir, "table1_footnote.md")
  check("Methods draft names every test in words and carries the numbers (n participants, pairs range)",
        grepl("the paired t test", mt25, fixed = TRUE) && grepl("Wilcoxon signed-rank test", mt25, fixed = TRUE) &&
        grepl("McNemar's test", mt25, fixed = TRUE) && grepl("Bowker's test of symmetry", mt25, fixed = TRUE) &&
        grepl(sprintf("among %d participants", n25), mt25, fixed = TRUE) && grepl("Hodges-Lehmann", mt25, fixed = TRUE))
  check("no R function name leaks into the reader-facing text",
        !grepl("t\\.test|wilcox\\.test|mcnemar\\.test|binom\\.test", paste(mt25, fn25, md25)))
  check("footnote states the direction (post minus pre) and the CI level", grepl("Difference = Post minus Pre", fn25, fixed = TRUE) && grepl("Confidence intervals are 95%", fn25, fixed = TRUE))
  # QC family
  q25 <- qc_of(r25$dir)
  check("paired QC CSV has exactly BT-24 and BT-25, neither triggered on clean pairs",
        identical(q25$id, c("BT-24", "BT-25")) && !any(q25$triggered), paste(q25$id, collapse = ","))
  check("BT-24 is the blocking rule, BT-25 is not", identical(q25$severity, c("high", "medium")) && grepl("BLOCKS", read_lines_of(r25$dir, "table1_qc.md")))
  d25 <- docx_text(file.path(r25$dir, "table1_table1.docx"))
  check("paired docx header carries the plain P (no literal markdown asterisks)", !grepl("*P*", d25, fixed = TRUE) && grepl("| P |", d25, fixed = TRUE))
}

# -- wide format reproduces the long-format numbers ----------------------------
r25w <- run("paired_wide", c("--data", shQuote(csv_pw), "--paired-wide",
                             shQuote("sbp_pre=sbp_post;crp_pre=crp_post;sm_a_pre=sm_a_post;sm_b_pre=sm_b_post;grade_pre=grade_post"),
                             "--factor-vars", "grade_pre"))
check("wide format: runs without error", r25w$ok, if (!r25w$ok) utils::tail(strsplit(r25w$log, "\n")[[1]], 6) else "")
if (r25w$ok && r25$ok) {
  tw <- tl_of(r25w$dir); tl_l <- tl_of(r25$dir)
  same <- function(vw, vl, col) isTRUE(all.equal(tw[[col]][tw$variable == vw], tl_l[[col]][tl_l$variable == vl], tolerance = 1e-10))
  check("wide and long formats give identical tests, estimates and P values for every variable",
        all(c(same("sbp_pre", "sbp", "p_value"), same("crp_pre", "crp", "p_value"), same("sm_a_pre", "sm_a", "p_value"),
              same("sm_b_pre", "sm_b", "p_value"), same("grade_pre", "grade", "p_value"),
              same("sbp_pre", "sbp", "estimate"), same("crp_pre", "crp", "estimate"),
              same("sm_a_pre", "sm_a", "test"), same("grade_pre", "grade", "test"), same("sbp_pre", "sbp", "n_pairs"))))
  mdw <- strsplit(read_lines_of(r25w$dir, "table1_table1.md"), "\n")[[1]]
  check("wide format uses the default Pre/Post headers and the pre column name as the row label",
        any(grepl("^\\| Characteristic \\| n pairs \\| Pre \\| Post \\|", mdw)) && any(grepl("^\\| sbp_pre \\|", mdw)))
}
r25w1 <- run("paired_wide1", c("--data", shQuote(csv_pw), "--paired-wide", "sbp_pre,sbp_post"))
check("a single pair may be written 'pre_col,post_col'", r25w1$ok && nrow(tl_of(r25w1$dir)) == 1L)

# -- BT-24 (blocking) and BT-25 (warning) --------------------------------------
set.seed(33)
tiny <- data.frame(id = 1:8, a_pre = stats::rnorm(8, 10), stringsAsFactors = FALSE); tiny$a_post <- tiny$a_pre + 1
csv_tiny <- file.path(tmp, "paired_tiny.csv"); utils::write.csv(tiny, csv_tiny, row.names = FALSE)
r24 <- run("paired_tiny", c("--data", shQuote(csv_tiny), "--paired-wide", "a_pre=a_post"))
check("BT-24: fewer than 10 complete pairs is refused with MS_QC_BLOCKED", has_err(r24, "MS_QC_BLOCKED"))
if (!r24$ok) {
  q24 <- qc_of(r24$dir)
  check("BT-24 refusal writes the QC report (triggered AND blocking) but no table, test log or Methods",
        isTRUE(q24$triggered[q24$id == "BT-24"]) && isTRUE(q24$blocking[q24$id == "BT-24"]) &&
        !any(c("table1_table1.md", "table1_test_log.csv", "table1_methods_snippet.md") %in% files_in(r24$dir)))
}
r24f <- run("paired_tiny_force", c("--data", shQuote(csv_tiny), "--paired-wide", "a_pre=a_post", "--force"))
check("--force overrides BT-24: the run completes and the QC report records the override",
      r24f$ok && "table1_table1.md" %in% files_in(r24f$dir) &&
      grepl("--force was given", read_lines_of(r24f$dir, "table1_qc.md"), fixed = TRUE))
set.seed(34)
w25 <- data.frame(id = 1:40, a_pre = stats::rnorm(40, 10), stringsAsFactors = FALSE); w25$a_post <- w25$a_pre + stats::rnorm(40, 1)
w25$a_post[1:6] <- NA                                                  # 15% of the participants lack a pair
csv_w25 <- file.path(tmp, "paired_drop.csv"); utils::write.csv(w25, csv_w25, row.names = FALSE)
r25d <- run("paired_drop", c("--data", shQuote(csv_w25), "--paired-wide", "a_pre=a_post"))
check("BT-25: more than 10% of participants dropped for lack of a pair is a warning, not a block",
      r25d$ok && isTRUE(qc_of(r25d$dir)$triggered[2]) && !isTRUE(qc_of(r25d$dir)$triggered[1]) && !isTRUE(qc_of(r25d$dir)$blocking[2]))
if (r25d$ok) check("BT-25 message gives the counts", grepl("6 of 40 dropped, 15.0%", qc_of(r25d$dir)$message[2], fixed = TRUE))

# -- refusals -------------------------------------------------------------------
r25s <- run("paired_survey", c("--data", shQuote(csv_pw), "--paired-wide", "sbp_pre=sbp_post",
                               "--weights", "id", "--svy-strata", "id", "--svy-psu", "id"))
check("survey design + paired route -> MS_NOT_IMPLEMENTED (never silently unweighted)", has_err(r25s, "MS_NOT_IMPLEMENTED"))
check("paired route + --strata -> MS_INVALID_PARAMETER",
      has_err(run("paired_strata", c("--data", shQuote(csv_pw), "--paired-wide", "sbp_pre=sbp_post", "--strata", "id")), "MS_INVALID_PARAMETER"))
check("--paired-by without --time-var -> MS_INVALID_PARAMETER",
      has_err(run("paired_notime", c("--data", shQuote(csv_pl), "--paired-by", "id")), "MS_INVALID_PARAMETER"))
check("--paired-by together with --paired-wide -> MS_INVALID_PARAMETER",
      has_err(run("paired_both", c("--data", shQuote(csv_pl), "--paired-by", "id", "--time-var", "visit", "--paired-wide", "sbp_pre=sbp_post")), "MS_INVALID_PARAMETER"))
dup25 <- rbind(long25, long25[1, ]); csv_dup <- file.path(tmp, "paired_dup.csv"); utils::write.csv(dup25, csv_dup, row.names = FALSE)
check("two rows for one participant at one time point -> MS_INVALID_PARAMETER",
      has_err(run("paired_dup", c("--data", shQuote(csv_dup), "--paired-by", "id", "--time-var", "visit", "--time-levels", "pre,post")), "MS_INVALID_PARAMETER"))
tri <- long25; tri$visit[1:5] <- "mid"; csv_tri <- file.path(tmp, "paired_tri.csv"); utils::write.csv(tri, csv_tri, row.names = FALSE)
check("three time points without --time-levels -> MS_INVALID_PARAMETER pointing at longitudinal-change",
      {r <- run("paired_tri", c("--data", shQuote(csv_tri), "--paired-by", "id", "--time-var", "visit")); has_err(r, "MS_INVALID_PARAMETER") && grepl("longitudinal-change", r$log, fixed = TRUE)})
check("missing --paired-wide column -> MS_MISSING_COLUMNS",
      has_err(run("paired_nocol", c("--data", shQuote(csv_pw), "--paired-wide", "sbp_pre=nope")), "MS_MISSING_COLUMNS"))

# -- unit level: Bowker, McNemar thresholds ------------------------------------
if (have_new) {
  tb3 <- matrix(c(20, 5, 3, 8, 30, 4, 6, 2, 25), 3, byrow = TRUE)
  bk <- bt_bowker_test(tb3); mn <- stats::mcnemar.test(tb3)
  check("bt_bowker_test equals base mcnemar.test on a k x k table when every symmetric pair is non-empty (Bowker IS that statistic)",
        abs(bk$stat - unname(mn$statistic)) < 1e-12 && bk$df == unname(mn$parameter) && abs(bk$p - mn$p.value) < 1e-12)
  tb0 <- matrix(c(20, 5, 3, 5, 30, 0, 3, 0, 25), 3, byrow = TRUE)
  check("with an empty symmetric pair mcnemar.test returns NaN but bt_bowker_test is finite on the reduced df",
        is.nan(suppressWarnings(stats::mcnemar.test(tb0)$statistic)) && is.finite(bt_bowker_test(tb0)$p) && bt_bowker_test(tb0)$df == 2L)
  check("McNemar exact threshold: min(b, c) = 9 -> exact, 10 -> chi-square",
        bt_mcnemar(9, 40, 100)$test == "mcnemar_exact" && bt_mcnemar(10, 40, 100)$test == "mcnemar" && bt_mcnemar(40, 9, 100)$test == "mcnemar_exact")
  check("McNemar with no discordant pair has P = 1 and a zero-width difference",
        identical(bt_mcnemar(0, 0, 50)$p, 1) && bt_mcnemar(0, 0, 50)$rd == 0)
}

cat("\n26. Ordered-group trend (--trend-test, --strata-order)\n")
set.seed(7)
n26 <- 480
lv26 <- c("low", "mid", "high", "very high")          # alphabetical order differs from the declared order
g26 <- sample(lv26, n26, TRUE); k26 <- match(g26, lv26)
d26 <- data.frame(grp = g26,
                  age = round(stats::rnorm(n26, 50 + 3 * k26, 10)),                          # monotone, integer (ties)
                  bili_u = exp(stats::rnorm(n26, c(0, .8, .8, 0)[k26], .6)),                 # U-shaped: not monotone
                  htn = stats::rbinom(n26, 1, c(.15, .25, .35, .45)[k26]),                  # monotone binary
                  dm_u = stats::rbinom(n26, 1, c(.40, .15, .15, .40)[k26]),                  # U-shaped binary
                  sex = sample(c("f", "m"), n26, TRUE), stringsAsFactors = FALSE)
d26$stage <- pmax(1, pmin(3, round(0.45 * k26 + stats::rnorm(n26, 0, 0.8))))
csv26 <- file.path(tmp, "trend26.csv"); utils::write.csv(d26, csv26, row.names = FALSE)

ca_hand <- function(y, s) {
  ni <- tapply(y, s, length); xi <- tapply(y, s, sum); sc <- as.numeric(names(ni)); N <- sum(ni); p <- sum(xi) / N
  chi <- (sum(sc * xi) - p * sum(sc * ni))^2 / (p * (1 - p) * (sum(ni * sc^2) - sum(ni * sc)^2 / N))
  stats::pchisq(chi, 1, lower.tail = FALSE)
}
jt_hand <- function(x, g) {                           # Mann-Whitney counts from wilcox.test, tie-free closed-form variance
  lv <- sort(unique(g)); JT <- 0
  for (i in seq_len(length(lv) - 1L)) for (j in (i + 1L):length(lv))
    JT <- JT + as.numeric(suppressWarnings(stats::wilcox.test(x[g == lv[j]], x[g == lv[i]], exact = FALSE)$statistic))
  N <- length(x); ni <- as.numeric(table(g))
  V <- (N * (N - 1) * (2 * N + 5) - sum(ni * (ni - 1) * (2 * ni + 5))) / 72
  z <- (JT - (N^2 - sum(ni^2)) / 4) / sqrt(V); c(JT = JT, z = z, p = 2 * stats::pnorm(-abs(z)))
}
if (have_new) {
  check("Cochran-Armitage (bt_ca_test) equals an independent hand formula and stats::prop.trend.test",
        abs(bt_ca_test(d26$htn == 1, k26)$p - ca_hand(d26$htn, k26)) < 1e-12 &&
        abs(bt_ca_test(d26$htn == 1, k26)$p - stats::prop.trend.test(tapply(d26$htn, k26, sum), as.numeric(table(k26)))$p.value) < 1e-12)
  if (requireNamespace("DescTools", quietly = TRUE)) {
    tb_ca <- as.table(cbind(tapply(d26$htn, k26, sum), as.numeric(table(k26)) - tapply(d26$htn, k26, sum)))
    check("Cochran-Armitage agrees with DescTools::CochranArmitageTest (cross-check; DescTools installed)",
          abs(bt_ca_test(d26$htn == 1, k26)$p - DescTools::CochranArmitageTest(tb_ca)$p.value) < 1e-10)
  } else check("DescTools not installed here: Cochran-Armitage cross-check skipped (engine is base R)", TRUE)
  x_nt <- stats::rnorm(n26) + 0.25 * k26
  jh <- jt_hand(x_nt, k26); jo <- bt_jt_test(x_nt, k26)
  check("Jonckheere-Terpstra (tie-free data): JT, z and P equal a wilcox.test-count reference",
        abs(jo$JT - jh[["JT"]]) < 1e-9 && abs(jo$stat - jh[["z"]]) < 1e-9 && abs(jo$p - jh[["p"]]) < 1e-12)
  if (requireNamespace("DescTools", quietly = TRUE)) {
    check("Jonckheere-Terpstra agrees with DescTools::JonckheereTerpstraTest (tie-free, asymptotic)",
          abs(jo$p - suppressWarnings(DescTools::JonckheereTerpstraTest(x_nt, k26, exact = FALSE)$p.value)) < 1e-10)
  } else if (requireNamespace("clinfun", quietly = TRUE)) {
    check("Jonckheere-Terpstra agrees with clinfun::jonckheere.test (tie-free, asymptotic)",
          abs(jo$p - suppressWarnings(clinfun::jonckheere.test(x_nt, k26)$p.value)) < 1e-10)
  } else check("neither DescTools nor clinfun installed here: Jonckheere-Terpstra cross-check skipped (engine is base R)", TRUE)
  # ties: the Hollander-Wolfe variance matches the permutation variance; the no-tie variance (what the packages use) does not
  set.seed(5)
  gt <- sample(1:4, 60, TRUE); xt <- round(stats::rnorm(60) + 0.3 * gt)
  perm_var <- stats::var(replicate(10000, bt_jt_test(xt, sample(gt))$JT))
  vt <- bt_jt_test(xt, gt)$var; vn <- bt_jt_test(xt, gt, tie_correct = FALSE)$var
  check("tie-corrected JT variance matches the permutation variance (within 5%) while the no-tie variance is > 5% off",
        abs(vt / perm_var - 1) < 0.05 && abs(vn / perm_var - 1) > 0.05, sprintf("perm %.0f, tie-corrected %.0f, no-tie %.0f", perm_var, vt, vn))
  st_ <- d26$stage; r_ <- stats::cor(k26, st_); M2 <- (n26 - 1) * r_^2
  check("linear-by-linear association (bt_lbl_test) equals (N - 1) r^2 on 1 df",
        abs(bt_lbl_test(st_, k26)$stat - M2) < 1e-9 && abs(bt_lbl_test(st_, k26)$p - stats::pchisq(M2, 1, lower.tail = FALSE)) < 1e-12)
  if (requireNamespace("coin", quietly = TRUE)) {
    check("linear-by-linear association agrees with coin::lbl_test (coin installed)",
          abs(bt_lbl_test(st_, k26)$p - as.numeric(coin::pvalue(coin::lbl_test(as.table(table(k26, st_)))))) < 1e-9)
  } else check("coin not installed here: linear-by-linear cross-check skipped (engine is base R)", TRUE)
}

r26 <- run("trend", c("--data", shQuote(csv26), "--strata", "grp", "--strata-order", shQuote("low,mid,high,very high"),
                      "--trend-test", "--vars", "age,bili_u,htn,dm_u,stage,sex", "--factor-vars", "stage",
                      "--journal", "ama", "--docx"))
check("trend run: runs without error", r26$ok, if (!r26$ok) utils::tail(strsplit(r26$log, "\n")[[1]], 6) else "")
if (r26$ok) {
  md26 <- read_lines_of(r26$dir, "table1_table1.md"); l26 <- strsplit(md26, "\n")[[1]]
  hdr <- l26[grep("^\\| Characteristic \\|", l26)]
  pos <- vapply(c("low (", "mid (", "high (", "very high ("), function(s) regexpr(s, hdr, fixed = TRUE)[1], numeric(1))
  check("table columns follow the declared --strata-order (low, mid, high, very high), not alphabetical order",
        all(pos > 0) && !is.unsorted(pos), hdr)
  check("'P for trend' is an EXTRA last column after the ordinary P (never replacing it)",
        grepl("\\| \\*P\\* \\| \\*P\\* for trend \\|$", hdr), hdr)
  tl26 <- tl_of(r26$dir); r6 <- function(v) tl26[tl26$variable == v, ]
  tidy26 <- utils::read.csv(file.path(r26$dir, "table1_table1_data.csv"), stringsAsFactors = FALSE)
  pt <- function(v) tidy26$p_trend[tidy26$variable == v & tidy26$row_type == "label"]
  po <- function(v) tidy26$p_value[tidy26$variable == v & tidy26$row_type == "label"]
  check("binary variable: trend P equals the independent Cochran-Armitage hand formula",
        abs(r6("htn")$trend_p - ca_hand(d26$htn, k26)) < 1e-12 && grepl("Cochran-Armitage", r6("htn")$trend_test))
  check("continuous variable: trend P equals bt_jt_test on the declared scores and is Jonckheere-Terpstra",
        abs(r6("age")$trend_p - bt_jt_test(d26$age, k26)$p) < 1e-12 && grepl("Jonckheere-Terpstra", r6("age")$trend_test))
  check("categorical variable (3 levels): trend P equals (N - 1) r^2 on 1 df and is linear-by-linear",
        abs(r6("stage")$trend_p - stats::pchisq((n26 - 1) * stats::cor(k26, d26$stage)^2, 1, lower.tail = FALSE)) < 1e-12 &&
        grepl("Linear-by-linear", r6("stage")$trend_test))
  check("monotone variables: P for trend < 0.001 and direction is increasing in the DECLARED order",
        r6("age")$trend_p < 0.001 && r6("htn")$trend_p < 0.001 && r6("age")$trend_direction == "increasing" && r6("htn")$trend_direction == "increasing")
  check("non-monotone variables: ordinary P < 0.001 but P for trend > 0.05",
        po("bili_u") < 0.001 && po("dm_u") < 0.001 && pt("bili_u") > 0.05 && pt("dm_u") > 0.05,
        sprintf("bili_u P=%.2g trend=%.2g; dm_u P=%.2g trend=%.2g", po("bili_u"), pt("bili_u"), po("dm_u"), pt("dm_u")))
  check("test log carries the trend columns (kind, test, statistic, P, direction, scores, cross-check)",
        all(c("trend_kind", "trend_test", "trend_stat", "trend_p", "trend_direction", "trend_n", "trend_scores", "trend_xcheck", "trend_xcheck_ok") %in% names(tl26)) &&
        grepl("1..4 (low < mid < high < very high)", r6("age")$trend_scores, fixed = TRUE))
  check("reference-package cross-check, where a package is installed, agrees (trend_xcheck_ok is TRUE or NA, never FALSE)",
        !any(tl26$trend_xcheck_ok %in% FALSE))
  check("tidy CSV has p_trend / trend_test and they equal the test log", all(c("p_trend", "trend_test") %in% names(tidy26)) &&
        abs(pt("age") - r6("age")$trend_p) < 1e-15)
  fn26 <- read_lines_of(r26$dir, "table1_footnote.md"); mt26 <- read_lines_of(r26$dir, "table1_methods_snippet.md")
  check("footnote names the test per variable type and the declared order",
        grepl("Cochran-Armitage", fn26, fixed = TRUE) && grepl("Jonckheere-Terpstra", fn26, fixed = TRUE) &&
        grepl("linear-by-linear", fn26, fixed = TRUE) && grepl("low < mid < high < very high", fn26, fixed = TRUE))
  check("Methods sentence added with the order and the scores", grepl("a P for trend across them (scores 1 to 4)", mt26, fixed = TRUE) && grepl("tie correction", mt26, fixed = TRUE))
  q26 <- qc_of(r26$dir)
  check("trend QC: BT-01..BT-23 plus BT-26 (24 rows), BT-26 triggered", identical(q26$id, c(sprintf("BT-%02d", 1:23), "BT-26")) && trg(q26, "BT-26"))
  check("BT-26 names the nominal categorical variable and the non-monotone variables",
        grepl("stage", q26$message[q26$id == "BT-26"], fixed = TRUE) && grepl("bili_u", q26$message[q26$id == "BT-26"], fixed = TRUE) &&
        grepl("not monotone", q26$message[q26$id == "BT-26"], fixed = TRUE))
  check("QC markdown title names the extended family", grepl("BT-01 .. BT-23 and BT-26", read_lines_of(r26$dir, "table1_qc.md"), fixed = TRUE))
  d26x <- docx_text(file.path(r26$dir, "table1_table1.docx"))
  check("trend docx header reads 'P for trend' without literal markdown asterisks", grepl("P for trend", d26x, fixed = TRUE) && !grepl("*P* for trend", d26x, fixed = TRUE))
}
if (r1$ok) {
  check("non-trend runs are unchanged: no p_trend column in the tidy CSV and no trend columns in the test log",
        !"p_trend" %in% names(utils::read.csv(file.path(r1$dir, "table1_table1_data.csv"))) &&
        !any(grepl("^trend_", names(utils::read.csv(file.path(r1$dir, "table1_test_log.csv"))))))
}
# -- refusals ---------------------------------------------------------------------
tr_args <- c("--data", shQuote(csv26), "--vars", "age,htn")
check("--trend-test without --strata-order -> MS_INVALID_PARAMETER (the order is mandatory)",
      has_err(run("trend_noorder", c(tr_args, "--strata", "grp", "--trend-test")), "MS_INVALID_PARAMETER"))
check("--trend-test without --strata -> MS_INVALID_PARAMETER",
      has_err(run("trend_nostrata", c(tr_args, "--trend-test", "--strata-order", "a,b,c")), "MS_INVALID_PARAMETER"))
check("--strata-order that omits an observed level -> MS_INVALID_PARAMETER naming it",
      {r <- run("trend_badorder", c(tr_args, "--strata", "grp", "--trend-test", "--strata-order", "low,mid,high")); has_err(r, "MS_INVALID_PARAMETER") && grepl("very high", r$log, fixed = TRUE)})
check("--strata-order without --trend-test -> MS_INVALID_PARAMETER",
      has_err(run("order_alone", c(tr_args, "--strata", "grp", "--strata-order", shQuote("low,mid,high,very high"))), "MS_INVALID_PARAMETER"))
check("--trend-test with only two groups -> MS_INVALID_PARAMETER",
      has_err(run("trend_two", c(tr_args, "--strata", "sex", "--trend-test", "--strata-order", "f,m")), "MS_INVALID_PARAMETER"))
check("--trend-test with --rct -> MS_INVALID_PARAMETER",
      has_err(run("trend_rct", c(tr_args, "--strata", "grp", "--rct", "--trend-test", "--strata-order", shQuote("low,mid,high,very high"))), "MS_INVALID_PARAMETER"))
check("--trend-test together with the paired route -> MS_INVALID_PARAMETER",
      has_err(run("trend_paired", c("--data", shQuote(csv_pw), "--paired-wide", "sbp_pre=sbp_post", "--trend-test")), "MS_INVALID_PARAMETER"))

# -- survey design: design-based Wald P for trend ---------------------------------
nh26 <- nhanes
nh26$ageg <- c("A1", "A2", "A3", "A4")[as.integer(nh26$agecat)]
nh26$bmi_sim <- nh26$bmi_sim + as.integer(nh26$agecat)
csv_nh26 <- file.path(tmp, "nhanes_trend.csv"); utils::write.csv(nh26, csv_nh26, row.names = FALSE)
r26s <- run("trend_survey", c("--data", shQuote(csv_nh26), "--strata", "ageg", "--strata-order", "A1,A2,A3,A4", "--trend-test",
                              "--vars", "bmi_sim,HI_CHOL", "--factor-vars", "HI_CHOL",
                              "--weights", "WTMEC2YR", "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU"))
check("survey trend run: runs without error", r26s$ok, if (!r26s$ok) utils::tail(strsplit(r26s$log, "\n")[[1]], 6) else "")
des_ref <- survey::svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTMEC2YR, nest = TRUE, data = transform(nh26, sc = match(ageg, c("A1", "A2", "A3", "A4"))))
if (r26s$ok) {
  tls <- tl_of(r26s$dir)
  p_bmi <- summary(survey::svyglm(bmi_sim ~ sc, des_ref))$coefficients["sc", "Pr(>|t|)"]
  p_chol <- summary(survey::svyglm(HI_CHOL ~ sc, des_ref, family = stats::quasibinomial()))$coefficients["sc", "Pr(>|t|)"]
  check("survey: continuous P for trend = Wald P of the group score in svyglm (independent design, design df)",
        abs(tls$trend_p[tls$variable == "bmi_sim"] - p_bmi) < 1e-9 * max(1, 1 / p_bmi) && abs(log10(tls$trend_p[tls$variable == "bmi_sim"]) - log10(p_bmi)) < 1e-6,
        sprintf("%.3g vs %.3g", tls$trend_p[tls$variable == "bmi_sim"], p_bmi))
  check("survey: binary P for trend = Wald P of the group score in a quasibinomial svyglm",
        abs(log10(tls$trend_p[tls$variable == "HI_CHOL"]) - log10(p_chol)) < 1e-6, sprintf("%.3g vs %.3g", tls$trend_p[tls$variable == "HI_CHOL"], p_chol))
  check("survey: the trend test is labelled design-based and the footnote says so",
        all(grepl("Design-based Wald", tls$trend_test)) && grepl("design-based Wald test of the group score", read_lines_of(r26s$dir, "table1_footnote.md"), fixed = TRUE))
  check("survey: no gtsummary-style weighted population total leaks while the trend column is present (BT-10 passes)", !trg(qc_of(r26s$dir), "BT-10"))
}
# NA in the ordered strata column: the design is built once on all rows, the domain reached by subset()
nh26b <- nh26; nh26b$ageg[lonely_idx] <- NA
csv_nh26b <- file.path(tmp, "nhanes_trend_na.csv"); utils::write.csv(nh26b, csv_nh26b, row.names = FALSE)
r26n <- run("trend_survey_na", c("--data", shQuote(csv_nh26b), "--strata", "ageg", "--strata-order", "A1,A2,A3,A4", "--trend-test",
                                 "--vars", "bmi_sim", "--weights", "WTMEC2YR", "--svy-strata", "SDMVSTRA", "--svy-psu", "SDMVPSU"))
check("survey trend with NA in the ordered strata: runs (no lonely-PSU crash)", r26n$ok, if (!r26n$ok) utils::tail(strsplit(r26n$log, "\n")[[1]], 6) else "")
if (r26n$ok) {
  des_na <- survey::svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTMEC2YR, nest = TRUE,
                              data = transform(nh26b, sc = match(ageg, c("A1", "A2", "A3", "A4"))))
  p_na <- summary(survey::svyglm(bmi_sim ~ sc, subset(des_na, !is.na(ageg))))$coefficients["sc", "Pr(>|t|)"]
  p_cli <- tl_of(r26n$dir)$trend_p[1]
  check("survey trend with NA strata equals the full-design + subset() reference", abs(log10(p_cli) - log10(p_na)) < 1e-6, sprintf("%.3g vs %.3g", p_cli, p_na))
}

# -- no figure device left behind (suite rule 8) ----------------------------------
check("no Rplots.pdf was left behind by this test", !file.exists("Rplots.pdf") && !file.exists(file.path(here, "Rplots.pdf")))
# ------------------------------------------------------------------ done -----
cat("\n")
cat(sprintf("PASS %d / FAIL %d\n", n_pass, length(fails)))
if (length(fails)) {
  cat(sprintf("FAILED %d check(s):\n  - %s\n", length(fails), paste(fails, collapse = "\n  - ")))
  quit(status = 1)
}
cat("All checks passed.\n")
cat(sprintf("Artefacts under %s\n", tmp))

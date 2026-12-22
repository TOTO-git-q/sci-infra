#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise run_mi.R end to end and check the invariants
# that must hold regardless of the data.
#
#   Rscript tests/run_smoke_test.R
#
# Uses survival::nafld1 (ships with R) plus deterministically derived
# synthetic covariates, weights, strata and PSUs, with missingness imposed by
# a fixed seed -- no network, no bundled data file, matching the convention in
# rcs-analysis/ and assoc-workflow/. Exits non-zero if any check fails.

suppressPackageStartupMessages({ library(survival) })

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
runner <- normalizePath(file.path(here, "..", "scripts", "run_mi.R"), mustWork = TRUE)
tmp <- file.path(tempdir(), "mi_smoke"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
fails <- character(0)
n_pass <- 0L
check <- function(label, ok, detail = "") {
  detail <- paste(detail, collapse = " | ")
  if (isTRUE(ok)) n_pass <<- n_pass + 1L
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}

# --------------------------------------------------------------- 0. ASCII ----
cat("0. Every shipped .R file is pure ASCII (CONVENTIONS.md rule 2)\n")
for (d in c("scripts", "tests")) {
  for (f in list.files(file.path(here, "..", d), pattern = "\\.R$", full.names = TRUE)) {
    b <- readBin(f, "raw", file.info(f)$size)
    check(sprintf("%s has no non-ASCII bytes", basename(f)), sum(b > as.raw(127)) == 0)
  }
}

# ------------------------------------------------------------------- data ----
d <- nafld1
d <- d[!is.na(d$bmi) & d$bmi > 12 & d$bmi < 65 & !is.na(d$futime) & d$futime > 0, ]
set.seed(20260814)
d <- d[sample(nrow(d), 1500), ]
dat <- data.frame(
  bmi = d$bmi, age = d$age, male = d$male,
  futime = pmax(0.02, d$futime / 365.25), status = d$status, stringsAsFactors = FALSE)
dat$sex <- ifelse(dat$male == 1, "Male", "Female")
dat$region <- sample(c("North", "South", "West"), nrow(dat), replace = TRUE)
dat$smoke <- sample(c("Never", "Former", "Current"), nrow(dat), replace = TRUE)
dat$pir <- pmax(0.1, 2.6 + 0.01 * (dat$age - 50) + stats::rnorm(nrow(dat), 0, 1))
dat$crp <- exp(stats::rnorm(nrow(dat), -0.3, 0.9))
dat$hdl <- 52 - 0.3 * (dat$bmi - 27) + stats::rnorm(nrow(dat), 0, 10)
dat$sbp <- 100 + 0.5 * dat$bmi + 0.4 * dat$age + 3 * (dat$sex == "Male") + stats::rnorm(nrow(dat), 0, 11)
dat$htn <- as.integer(dat$sbp > 135)
dat$w <- stats::runif(nrow(dat), 0.5, 3)
# 20 strata, not 8: with fewer strata than model parameters the design-based
# sandwich variance becomes genuinely rank-deficient (the same constraint
# assoc-workflow's smoke test documents), which is a statistical property of
# the design, not an engine bug.
dat$strat <- sample(1:20, nrow(dat), replace = TRUE)
dat$psu <- sample(1:2, nrow(dat), replace = TRUE)

# MAR missingness: probability depends on fully observed age, so complete-case
# and imputed analyses genuinely differ.
mar <- function(v, base, slope) {
  p <- stats::plogis(base + slope * as.numeric(scale(dat$age)))
  v[stats::runif(length(v)) < p] <- NA
  v
}
dat$bmi   <- mar(dat$bmi, -2.4, 0.5)
dat$pir   <- mar(dat$pir, -2.0, 0.6)
dat$crp   <- mar(dat$crp, -2.8, 0.4)
dat$smoke <- mar(dat$smoke, -3.2, 0.3)
dat$hdl   <- mar(dat$hdl, -2.6, 0.2)
dat$sbp[sample(nrow(dat), 45)] <- NA
dat$male <- NULL

# Extra columns used only by the regression checks in sections 11-14 below
# (audit F-02 / F-03 / F-04 / F-05). Every earlier section only ever names
# the columns it already used, so adding these cannot change sections 1-10's
# behaviour.
dat$sexcode <- ifelse(dat$sex == "Male", 2L, 1L)   # 1=Female, 2=Male: the NHANES RIAGENDR convention
dat$sexcode[sample(nrow(dat), 40)] <- NA
dat$allna <- NA_real_                              # 100% missing (audit F-03)
dat$compA <- stats::rnorm(nrow(dat), 50, 10)
dat$compB <- stats::rnorm(nrow(dat), 5, 2)
half <- seq_len(nrow(dat)) %% 2 == 0
dat$compA[half] <- NA
dat$compB[!half] <- NA                             # compA/compB are never jointly observed (audit F-03)

csv <- file.path(tmp, "smoke.csv")
utils::write.csv(dat, csv, row.names = FALSE)
cat(sprintf("Test data: n = %d, complete cases on the analysis set = %d, events = %d\n\n",
            nrow(dat),
            sum(stats::complete.cases(dat[, c("sbp", "bmi", "age", "sex", "region", "pir", "crp", "smoke")])),
            sum(dat$status)))

LABELS <- paste0("bmi=Body mass index;pir=Poverty-income ratio;crp=C-reactive protein;",
                 "smoke=Smoking status;sbp=Systolic blood pressure;age=Age;sex=Sex;",
                 "region=Region;hdl=HDL cholesterol;htn=Hypertension;",
                 "futime=Follow-up time;status=Death;sexcode=Sex")

run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  res <- suppressWarnings(system2("Rscript", c(shQuote(runner), args, "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  st <- attr(res, "status")
  list(ok = is.null(st) || st == 0, log = paste(res, collapse = "\n"), dir = out)
}
files_in <- function(dir) list.files(dir, recursive = TRUE)
jread <- function(dir) {
  f <- file.path(dir, "mi_results.json")
  if (!file.exists(f) || !requireNamespace("jsonlite", quietly = TRUE)) return(NULL)
  jsonlite::fromJSON(f)
}
text_of <- function(path) if (file.exists(path)) paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = " ") else ""

# ================================================ 1. weighted, full pipeline ==
cat("1. Complex survey design, continuous outcome, auxiliary variable, labels\n")
r1 <- run("svy", c("--data", shQuote(csv), "--vars", "bmi,pir,crp,smoke",
                   "--outcome", "sbp", "--outcome-type", "continuous", "--exposure", "bmi",
                   "--covars", "age,sex,region", "--aux", "hdl",
                   "--seed", "4321",
                   "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu",
                   "--labels", shQuote(LABELS), "--lang", "both"))
check("runs without error", r1$ok, if (!r1$ok) utils::tail(strsplit(r1$log, "\n")[[1]], 8) else "")

if (r1$ok) {
  f <- files_in(r1$dir)
  for (want in c("tables/missing_summary.csv", "tables/missing_summary.md",
                 "tables/missing_pattern.csv", "tables/missing_pattern.md",
                 "tables/missingness_predictors.csv", "tables/missingness_predictors.md",
                 "tables/cc_vs_mi.csv", "tables/cc_vs_mi.md",
                 "tables/cc_vs_mi_effect_table.csv",
                 "figures/missing_var.png", "figures/missing_var.pdf",
                 "figures/mi_convergence.png", "figures/mi_convergence.pdf",
                 "figures/cc_vs_mi_forest.png", "figures/cc_vs_mi_forest.pdf",
                 "qc/mi_diagnostics.csv", "qc/mi_diagnostics.md",
                 "qc/warnings.md", "qc/warnings.csv",
                 "draft/methods.md", "draft/results.md",
                 "objects/imputations.rds",
                 "provenance/spec_used.yaml", "provenance/session_info.txt",
                 "mi_results.json")) {
    check(sprintf("produced %s", want), want %in% f)
  }

  # -- numbers self-consistent -------------------------------------------------
  cmp <- utils::read.csv(file.path(r1$dir, "tables", "cc_vs_mi.csv"), stringsAsFactors = FALSE)
  ok_ci <- function(e, l, h) { i <- !is.na(e) & !is.na(l) & !is.na(h); all(l[i] - 1e-9 <= e[i] & e[i] <= h[i] + 1e-9) }
  check("complete-case CI never inverted", ok_ci(cmp$cc_estimate, cmp$cc_ci_low, cmp$cc_ci_high))
  check("imputed CI never inverted", ok_ci(cmp$mi_estimate, cmp$mi_ci_low, cmp$mi_ci_high))
  check("every P value is in [0,1]",
        all(is.na(c(cmp$cc_p_value, cmp$mi_p_value)) |
            (c(cmp$cc_p_value, cmp$mi_p_value) >= 0 & c(cmp$cc_p_value, cmp$mi_p_value) <= 1)))
  check("FMI is in [0,1] for every term",
        all(is.na(cmp$fmi) | (cmp$fmi >= 0 & cmp$fmi <= 1)), sprintf("max %.3f", max(cmp$fmi, na.rm = TRUE)))
  check("the imputed arm uses strictly more records than the complete-case arm",
        cmp$n_mi[1] > cmp$n_cc[1], sprintf("cc=%d mi=%d", cmp$n_cc[1], cmp$n_mi[1]))
  check("direction/significance agreement flags are computed for every term",
        !any(is.na(cmp$direction_consistent)) && !any(is.na(cmp$significance_consistent)))

  j <- jread(r1$dir)
  if (!is.null(j)) {
    check("json n_complete_case + incomplete = n_analysed",
          j$n_complete_case <= j$n_analysed && j$n_analysed <= j$n_total)
    # tolerance 1e-5: the json is written at 6 significant digits on purpose.
    check("json focal estimates match the comparison table",
          isTRUE(all.equal(j$cc_estimate, cmp$cc_estimate[match(j$focal_term, cmp$term)], tolerance = 1e-5)) &&
          isTRUE(all.equal(j$mi_estimate, cmp$mi_estimate[match(j$focal_term, cmp$term)], tolerance = 1e-5)))
    check("json records the design's complete-data df", is.numeric(j$df_complete) && j$df_complete > 0,
          sprintf("df_complete=%s", j$df_complete))
    check("json max_rhat is finite", is.finite(j$max_rhat), sprintf("%.3f", j$max_rhat))
  }

  # -- the effect table honours the shared schema ------------------------------
  et <- utils::read.csv(file.path(r1$dir, "tables", "cc_vs_mi_effect_table.csv"), stringsAsFactors = FALSE)
  for (col in c("term", "level", "analysis_id", "effect_type", "estimate", "ci_low", "ci_high",
                "ci_level", "p_value", "p_adjusted", "p_adj_method", "n_unweighted", "n_events",
                "design_df", "weighted", "stratum_var", "stratum", "test_name",
                "model_spec_hash", "notes")) {
    check(sprintf("effect table has the shared schema column '%s'", col), col %in% names(et))
  }
  check("effect table carries the fmi and n_imputations extension columns",
        all(c("fmi", "n_imputations") %in% names(et)))
  check("effect table has both arms", setequal(unique(et$analysis_id), c("cca", "mi")))
  check("effect table rows all share one model_spec_hash", length(unique(et$model_spec_hash)) == 1)
  check("effect table is flagged weighted for a survey run", all(et$weighted))
  check("p_adjusted stays NA (no multiplicity correction is applied here)", all(is.na(et$p_adjusted)))

  # -- QC ----------------------------------------------------------------------
  qc <- utils::read.csv(file.path(r1$dir, "qc", "warnings.csv"), stringsAsFactors = FALSE)
  check("all 16 guardrail rules are reported", nrow(qc) == 16, sprintf("%d rows", nrow(qc)))
  check("every rule carries a message whether or not it fired", all(nzchar(qc$message)))
  check("no blocking rule fired on a converged, well-specified run",
        !any(qc$triggered & qc$blocking), paste(qc$id[qc$triggered & qc$blocking], collapse = ","))
  check("MD-03 did not fire (survey results combined with a finite complete-data df)",
        !qc$triggered[qc$id == "MD-03"])
  check("MD-15 did not fire (every reader-facing variable was labelled)",
        !qc$triggered[qc$id == "MD-15"])
  check("MD-16 did not fire (no imputed numeric variable looks like an undeclared category)",
        !qc$triggered[qc$id == "MD-16"])
  qcmd <- text_of(file.path(r1$dir, "qc", "warnings.md"))
  check("the MD-03 note quantifies the trap it avoided", grepl("too narrow", qcmd))

  # -- drafts ------------------------------------------------------------------
  meth <- text_of(file.path(r1$dir, "draft", "methods.md"))
  resu <- text_of(file.path(r1$dir, "draft", "results.md"))
  check("Methods draft was written (not withheld)", !grepl("Draft withheld", meth))
  check("Methods states the number of imputations and iterations (the shipped defaults)",
        grepl("20 imputed datasets", meth) && grepl("20 iterations", meth))
  check("Methods states the outcome was a predictor in the imputation model",
        grepl("outcome was included as a predictor", meth))
  check("Methods states the design df used as the complete-data df",
        grepl("complete-data degrees of freedom", meth))
  check("Methods states the weighting scope unambiguously",
        grepl("incorporate the complex survey design", meth) && grepl("unweighted count", meth))
  check("Methods states a missing-data assumption (MD-12)", grepl("missing at random", meth))
  check("Methods never claims Little's test establishes MAR",
        !grepl("therefore (the data are|missing at random)", meth) &&
        grepl("cannot establish that data are missing at random", meth))
  check("Methods mentions the auxiliary variable and its exclusion from the analysis model",
        grepl("auxiliary variable", meth) && grepl("excluded from the analysis model", meth))
  check("Results quotes BOTH arms' numbers, not 'results were similar'",
        grepl("complete-case analysis \\(n = ", resu) && grepl("multiple-imputation analysis \\(n = ", resu))
  check("Results never says 'results were similar' with no numbers",
        !grepl("results were similar", resu, ignore.case = TRUE))
  check("Results reports the fraction of missing information", grepl("fraction of missing information", resu))
  # The Chinese summary is detected by the presence of multi-byte characters
  # rather than by matching them literally, because this test file is itself
  # required to be pure ASCII (check 0 above).
  rb <- readBin(file.path(r1$dir, "draft", "results.md"), "raw",
                file.info(file.path(r1$dir, "draft", "results.md"))$size)
  check("draft has a Chinese summary (--lang both)", any(rb > as.raw(127)) && grepl("FMI", resu))

  # -- no raw column names or R function names in reader-facing output ---------
  reader <- paste(meth, resu,
                  text_of(file.path(r1$dir, "tables", "cc_vs_mi.md")),
                  text_of(file.path(r1$dir, "tables", "missing_summary.md")))
  check("no raw column name leaks into labelled reader-facing output",
        !grepl("\\bsexMale\\b|\\bregionSouth\\b|\\bsmokeNever\\b|\\bpir\\b|\\bcrp\\b|\\bsbp\\b", reader))
  check("no R function name appears in the drafted prose",
        !grepl("svydesign\\(|svyglm\\(|mice\\(|MIcombine\\(|complete\\.cases\\(", paste(meth, resu)))
  check("no mice method code appears in reader-facing tables",
        !grepl("\\bpmm\\b|\\blogreg\\b|\\bpolyreg\\b", reader))

  # -- the downstream contract -------------------------------------------------
  obj <- readRDS(file.path(r1$dir, "objects", "imputations.rds"))
  for (fld in c("mids", "imputation_list", "m", "maxit", "seed", "method", "predictor_matrix",
                "imputed_vars", "analysis_vars", "outcome", "design_vars", "aux_vars",
                "cc_flag_col", "fmi", "df_complete", "rhat", "model_spec_hash", "contract_version")) {
    check(sprintf("imputation object carries '%s'", fld), fld %in% names(obj))
  }
  check("the shipped defaults really are m=20, maxit=20", obj$m == 20 && obj$maxit == 20)
  check("object seed matches the request and is stored inside the imputation",
        obj$seed == 4321 && obj$mids$seed == 4321)
  check("the imputation list has m datasets", length(obj$imputation_list$imputations) == 20)
  check("every imputed dataset has the same row count as the analysis file",
        length(unique(vapply(obj$imputation_list$imputations, nrow, integer(1)))) == 1)
  check("every imputed dataset carries the pre-imputation complete-case flag",
        all(vapply(obj$imputation_list$imputations, function(x) obj$cc_flag_col %in% names(x), logical(1))))
  cc_cols <- lapply(obj$imputation_list$imputations, function(x) x[[obj$cc_flag_col]])
  check("the complete-case flag is identical across imputations (computed before imputing)",
        all(vapply(cc_cols[-1], function(v) identical(v, cc_cols[[1]]), logical(1))))
  check("the complete-case flag is NOT all TRUE (it predates imputation)",
        !all(cc_cols[[1]]) && sum(cc_cols[[1]]) == cmp$n_cc[1],
        sprintf("flagged %d, table says %d", sum(cc_cols[[1]]), cmp$n_cc[1]))
  check("no imputed dataset has any missing value among the analysis variables",
        !any(vapply(obj$imputation_list$imputations,
                    function(x) anyNA(x[, obj$analysis_vars, drop = FALSE]), logical(1))))
  check("the object's model_spec_hash matches the effect table's",
        identical(obj$model_spec_hash, et$model_spec_hash[1]))
  check("the outcome is a predictor for every imputed variable in the stored predictor matrix",
        all(obj$predictor_matrix[obj$imputed_vars, obj$outcome] != 0))
  check("design variables are never imputation targets",
        all(obj$method[c("w", "strat", "psu")] == ""))
  check("categorical targets use categorical methods",
        obj$method[["smoke"]] %in% c("polyreg", "polr", "logreg"), obj$method[["smoke"]])

  # -- missingness tables ------------------------------------------------------
  ms <- utils::read.csv(file.path(r1$dir, "tables", "missing_summary.csv"), stringsAsFactors = FALSE)
  check("missing summary percentages are in [0,100]", all(ms$pct_missing >= 0 & ms$pct_missing <= 100))
  check("missing summary counts match the source data",
        ms$n_missing[ms$variable == "pir"] == sum(is.na(dat$pir[!is.na(dat$sbp)])),
        sprintf("table %d", ms$n_missing[ms$variable == "pir"]))
  check("the auxiliary variable is labelled as such", ms$role[ms$variable == "hdl"] == "auxiliary")
  pat <- utils::read.csv(file.path(r1$dir, "tables", "missing_pattern.csv"), stringsAsFactors = FALSE)
  check("missingness pattern record counts sum to the analysis N",
        sum(pat$n_records) == j$n_analysed, sprintf("%d vs %d", sum(pat$n_records), j$n_analysed))

  diag <- utils::read.csv(file.path(r1$dir, "qc", "mi_diagnostics.csv"), stringsAsFactors = FALSE)
  check("a convergence statistic exists for every imputed variable",
        all(obj$imputed_vars %in% diag$variable) && all(is.finite(diag$rhat)))
  check("no imputed variable's Rhat exceeds 1.05 at maxit=20",
        max(diag$rhat, na.rm = TRUE) <= 1.05, sprintf("max %.3f", max(diag$rhat, na.rm = TRUE)))
}

# ============================================== 2. reproducibility, same seed ==
cat("\n2. Same seed reproduces the run bit for bit; a different seed does not\n")
base_args <- c("--data", shQuote(csv), "--vars", "bmi,pir,crp",
               "--outcome", "sbp", "--outcome-type", "continuous", "--exposure", "bmi",
               "--covars", "age,sex", "--m", "5", "--maxit", "10", "--no-forest")
r2a <- run("seedA", c(base_args, "--seed", "99"))
r2b <- run("seedB", c(base_args, "--seed", "99"))
r2c <- run("seedC", c(base_args, "--seed", "100"))
check("all three runs completed", r2a$ok && r2b$ok && r2c$ok,
      if (!r2a$ok) utils::tail(strsplit(r2a$log, "\n")[[1]], 6) else "")
if (r2a$ok && r2b$ok && r2c$ok) {
  ea <- utils::read.csv(file.path(r2a$dir, "tables", "cc_vs_mi.csv"))
  eb <- utils::read.csv(file.path(r2b$dir, "tables", "cc_vs_mi.csv"))
  ec <- utils::read.csv(file.path(r2c$dir, "tables", "cc_vs_mi.csv"))
  check("same seed gives identical imputed estimates", isTRUE(all.equal(ea$mi_estimate, eb$mi_estimate)))
  check("same seed gives an identical specification fingerprint",
        identical(jread(r2a$dir)$model_spec_hash, jread(r2b$dir)$model_spec_hash))
  check("a different seed changes the imputed estimates (the imputation is stochastic)",
        !isTRUE(all.equal(ea$mi_estimate, ec$mi_estimate)))
  check("a different seed leaves the complete-case arm untouched",
        isTRUE(all.equal(ea$cc_estimate, ec$cc_estimate)))
}

# ================================================== 3. unweighted, binary ======
cat("\n3. Unweighted logistic outcome\n")
r3 <- run("bin", c("--data", shQuote(csv), "--vars", "bmi,pir,crp,smoke",
                   "--outcome", "htn", "--outcome-type", "binary", "--exposure", "bmi",
                   "--covars", "age,sex", "--m", "10", "--maxit", "20", "--seed", "17",
                   "--labels", shQuote(LABELS)))
check("runs without error", r3$ok, if (!r3$ok) utils::tail(strsplit(r3$log, "\n")[[1]], 8) else "")
if (r3$ok) {
  cmp3 <- utils::read.csv(file.path(r3$dir, "tables", "cc_vs_mi.csv"), stringsAsFactors = FALSE)
  et3 <- utils::read.csv(file.path(r3$dir, "tables", "cc_vs_mi_effect_table.csv"), stringsAsFactors = FALSE)
  check("odds ratios are reported on the ratio scale (all positive)",
        all(cmp3$cc_estimate > 0) && all(cmp3$mi_estimate > 0))
  check("effect type is OR", all(et3$effect_type == "OR"))
  check("nothing is flagged weighted in an unweighted run", !any(et3$weighted))
  check("design_df is NA in an unweighted run", all(is.na(et3$design_df)))
  check("n_events is recorded for a binary outcome", all(et3$n_events == sum(dat$htn, na.rm = TRUE)))
  meth3 <- text_of(file.path(r3$dir, "draft", "methods.md"))
  check("Methods says explicitly that the analysis is unweighted",
        grepl("No sampling weights were applied", meth3))
  check("Methods does not mention a survey design in an unweighted run",
        !grepl("complex survey design", meth3))
  qc3 <- utils::read.csv(file.path(r3$dir, "qc", "warnings.csv"), stringsAsFactors = FALSE)
  check("MD-03 reports itself as not applicable when unweighted", !qc3$triggered[qc3$id == "MD-03"])
  check("MD-05 reports itself as not applicable when unweighted", !qc3$triggered[qc3$id == "MD-05"])
}

# =========================================== 4. survival + domain + primary mi ==
cat("\n4. Survival outcome, survey design, population restriction, --primary mi\n")
r4 <- run("surv", c("--data", shQuote(csv), "--vars", "bmi,pir,crp,smoke",
                    "--outcome", "status", "--outcome-type", "survival",
                    "--survival-outcome", "futime,status", "--exposure", "bmi",
                    "--covars", "age,sex", "--m", "10", "--maxit", "20", "--seed", "23",
                    "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu",
                    "--domain", shQuote("age >= 50"),
                    "--domain-label", shQuote("participants aged 50 years and older"),
                    "--primary", "mi", "--labels", shQuote(LABELS), "--no-forest"))
check("runs without error", r4$ok, if (!r4$ok) utils::tail(strsplit(r4$log, "\n")[[1]], 8) else "")
if (r4$ok) {
  cmp4 <- utils::read.csv(file.path(r4$dir, "tables", "cc_vs_mi.csv"), stringsAsFactors = FALSE)
  et4 <- utils::read.csv(file.path(r4$dir, "tables", "cc_vs_mi_effect_table.csv"), stringsAsFactors = FALSE)
  j4 <- jread(r4$dir)
  check("effect type is HR", all(et4$effect_type == "HR"))
  check("hazard ratios are positive", all(cmp4$mi_estimate > 0))
  check("the domain really restricted the analysis (fewer records than the full file)",
        cmp4$n_mi[1] < j4$n_analysed, sprintf("domain n=%d, analysis file n=%d", cmp4$n_mi[1], j4$n_analysed))
  check("the restricted domain matches the data's own count",
        cmp4$n_mi[1] == sum(dat$age >= 50), sprintf("%d vs %d", cmp4$n_mi[1], sum(dat$age >= 50)))
  meth4 <- text_of(file.path(r4$dir, "draft", "methods.md"))
  check("Methods states the population restriction and its order",
        grepl("Imputation was carried out on the whole file", meth4) &&
        grepl("participants aged 50 years and older", meth4))
  check("Methods states the cumulative-hazard term for a survival outcome",
        grepl("Nelson-Aalen", meth4))
  check("--primary mi makes the imputed arm the primary analysis",
        grepl("The multiple-imputation results are reported as the primary analysis", meth4))
  obj4 <- readRDS(file.path(r4$dir, "objects", "imputations.rds"))
  check("the object records the domain expression", identical(obj4$domain_expr, "age >= 50"))
}

# ================================================= 5. MNAR delta sensitivity ===
cat("\n5. Pattern-mixture delta sensitivity analysis\n")
r5 <- run("mnar", c("--data", shQuote(csv), "--vars", "bmi,pir,sbp",
                    "--outcome", "sbp", "--outcome-type", "continuous", "--exposure", "bmi",
                    "--covars", "age,sex", "--m", "5", "--maxit", "10", "--seed", "31",
                    "--impute-outcome", "--mnar-delta", "-1,0,1",
                    "--labels", shQuote(LABELS), "--no-forest"))
check("runs without error", r5$ok, if (!r5$ok) utils::tail(strsplit(r5$log, "\n")[[1]], 8) else "")
if (r5$ok) {
  mn <- utils::read.csv(file.path(r5$dir, "tables", "mnar_delta.csv"), stringsAsFactors = FALSE)
  check("one row per requested delta", nrow(mn) == 3, sprintf("%d rows", nrow(mn)))
  check("delta 0 is the unshifted reference (zero relative change)",
        abs(mn$relative_change_pct[mn$delta_sd == 0]) < 1e-8)
  check("the raw shift equals delta times the observed SD",
        isTRUE(all.equal(mn$delta_raw, mn$delta_sd * stats::sd(dat$sbp, na.rm = TRUE), tolerance = 1e-6)))
  check("shifting imputed values upward raises the shifted variable's marginal mean",
        mn$marginal_mean[mn$delta_sd == 1] > mn$marginal_mean[mn$delta_sd == 0] &&
        mn$marginal_mean[mn$delta_sd == 0] > mn$marginal_mean[mn$delta_sd == -1],
        paste(sprintf("%.2f", mn$marginal_mean), collapse = " < "))
  check("delta CIs are never inverted", all(mn$ci_low <= mn$estimate & mn$estimate <= mn$ci_high))
  resu5 <- text_of(file.path(r5$dir, "draft", "results.md"))
  check("Results reports the delta analysis with its range", grepl("pattern-mixture", resu5))
  meth5 <- text_of(file.path(r5$dir, "draft", "methods.md"))
  check("Methods reports the delta analysis", grepl("delta-adjustment", meth5))
  check("a run without --mnar-delta does not mention it",
        r1$ok && !grepl("delta-adjustment", text_of(file.path(r1$dir, "draft", "methods.md"))))
}

# ================================================ 6. blocking + --force ========
cat("\n6. A blocking guardrail withholds the drafts; --force releases them\n")
short <- c("--data", shQuote(csv), "--vars", "bmi,pir,crp,smoke",
           "--outcome", "sbp", "--outcome-type", "continuous", "--exposure", "bmi",
           "--covars", "age,sex", "--m", "5", "--maxit", "2", "--seed", "5", "--no-forest")
r6 <- run("blocked", short)
check("a non-converged run still completes and writes its QC report", r6$ok)
if (r6$ok) {
  qc6 <- utils::read.csv(file.path(r6$dir, "qc", "warnings.csv"), stringsAsFactors = FALSE)
  blocked <- any(qc6$triggered & qc6$blocking)
  check("maxit=2 trips a blocking rule (MD-02, convergence)", blocked,
        paste(qc6$id[qc6$triggered & qc6$blocking], collapse = ","))
  if (blocked) {
    check("Methods draft is withheld", grepl("Draft withheld", text_of(file.path(r6$dir, "draft", "methods.md"))))
    check("Results draft is withheld", grepl("Draft withheld", text_of(file.path(r6$dir, "draft", "results.md"))))
    check("tables are still produced when the draft is withheld",
          file.exists(file.path(r6$dir, "tables", "cc_vs_mi.csv")))
    r6f <- run("forced", c(short, "--force"))
    check("--force releases the drafts", r6f$ok &&
            !grepl("Draft withheld", text_of(file.path(r6f$dir, "draft", "methods.md"))))
    check("--force is recorded in provenance",
          grepl("force_override_used: TRUE", text_of(file.path(r6f$dir, "provenance", "spec_used.yaml"))))
  }
}

# ==================================================== 7. input validation ======
cat("\n7. Bad input is refused with a typed error, not a wrong answer\n")
expect_fail <- function(label, args, code) {
  r <- run(paste0("err_", gsub("[^a-z]", "", tolower(label))), args)
  check(label, !r$ok && grepl(code, r$log, fixed = TRUE),
        if (r$ok) "run SUCCEEDED but should have failed" else utils::tail(strsplit(r$log, "\n")[[1]], 1))
}
base <- c("--data", shQuote(csv), "--outcome", "sbp", "--outcome-type", "continuous", "--seed", "1")
expect_fail("deterministic single-imputation method is refused",
            c(base, "--vars", "bmi", "--exposure", "bmi", "--method", "mean"), "MS_INVALID_PARAMETER")
expect_fail("a categorical imputation method cannot be forced on numeric targets",
            c(base, "--vars", "bmi", "--exposure", "bmi", "--method", "logreg"), "MS_INVALID_PARAMETER")
expect_fail("a partially declared survey design is refused",
            c(base, "--vars", "bmi", "--exposure", "bmi", "--weights", "w"), "MS_SURVEY_INCOMPLETE")
expect_fail("an incomplete covariate that is not on --vars is refused",
            c(base, "--vars", "bmi", "--exposure", "bmi", "--covars", "pir"), "MS_UNIMPUTED_MISSING")
expect_fail("an unknown column is refused",
            c(base, "--vars", "nope", "--exposure", "bmi"), "MS_MISSING_COLUMNS")
expect_fail("shifting an imputed covariate is refused",
            c(base, "--vars", "bmi,pir", "--exposure", "bmi", "--mnar-delta", "-1,0,1",
              "--mnar-target", "pir"), "MS_INVALID_PARAMETER")
expect_fail("--domain without a survey design is refused",
            c(base, "--vars", "bmi", "--exposure", "bmi", "--domain", shQuote("age >= 50")),
            "MS_INVALID_PARAMETER")
expect_fail("m below 2 is refused (Rubin's rules need between-imputation variance)",
            c(base, "--vars", "bmi", "--exposure", "bmi", "--m", "1"), "MS_INVALID_PARAMETER")
# audit F-03: an imputable variable with zero observed values, and two
# variables that are never jointly observed, both used to fall through to an
# untyped, deep-stack R error (lm.fit "0 (non-NA) cases") instead of being
# refused here with a named cause.
expect_fail("an imputable variable with zero observed values is refused by name, not by lm.fit()",
            c(base, "--vars", "bmi,allna", "--exposure", "bmi"), "MS_ALL_MISSING")
expect_fail("two variables that are never jointly observed (zero complete cases) are refused by name",
            c(base, "--vars", "compA,compB", "--exposure", "compA"), "MS_ZERO_COMPLETE_CASES")

r_noseed <- run("err_noseed", c("--data", shQuote(csv), "--vars", "bmi", "--outcome", "sbp",
                                "--outcome-type", "continuous"))
check("a missing --seed is refused", !r_noseed$ok && grepl("--seed", r_noseed$log))

r_help <- run("help", "--help")
check("--help exits 0 and lists the required options",
      r_help$ok && grepl("--vars", r_help$log) && grepl("--seed", r_help$log))

# ============================================================== 8. defaults ====
cat("\n8. The shipped defaults are the documented ones\n")
usage <- r_help$log
check("--m documents a default of 20", grepl("default 20", usage))
check("--maxit documents a default of 20", grepl("iterations per chain \\(default 20\\)", usage))
check("--primary documents a default of cc", grepl("default cc", usage))
check("--method documents a default of pmm", grepl("default pmm", usage))

# ============================================ 9. spec.yaml round trip =========
cat("
9. provenance/spec_used.yaml is valid --spec input and replays the run
")
spec_path <- file.path(tmp, "replay_spec.yaml")
writeLines(c(
  sprintf("data: '%s'", normalizePath(csv, winslash = "/")),
  "exposure: {var: 'bmi'}",
  "outcome: {var: 'sbp', type: 'linear'}",
  "models:",
  "  model3: {covars: ['age', 'sex']}",
  "survey: {weights: 'w', strata: 'strat', psu: 'psu', nest: true}",
  "output: {lang: 'en', seed: 606}"), spec_path)
r9a <- run("spec", c("--spec", shQuote(spec_path), "--vars", "bmi,pir,crp",
                     "--m", "5", "--maxit", "10", "--no-forest"))
check("a spec.yaml run completes", r9a$ok, if (!r9a$ok) utils::tail(strsplit(r9a$log, "
")[[1]], 6) else "")
if (r9a$ok) {
  prov <- file.path(r9a$dir, "provenance", "spec_used.yaml")
  r9b <- run("replay", c("--spec", shQuote(prov), "--vars", "bmi,pir,crp",
                         "--m", "5", "--maxit", "10", "--seed", "606", "--no-forest"))
  check("the written provenance file is accepted back as --spec input", r9b$ok,
        if (!r9b$ok) utils::tail(strsplit(r9b$log, "
")[[1]], 4) else "")
  if (r9b$ok) {
    a <- utils::read.csv(file.path(r9a$dir, "tables", "cc_vs_mi.csv"))
    b <- utils::read.csv(file.path(r9b$dir, "tables", "cc_vs_mi.csv"))
    check("the replay reproduces the imputed estimates exactly",
          isTRUE(all.equal(a$mi_estimate, b$mi_estimate)))
    check("the replay reproduces the specification fingerprint",
          identical(jread(r9a$dir)$model_spec_hash, jread(r9b$dir)$model_spec_hash))
    check("the spec's survey design was actually applied (results are weighted)",
          isTRUE(jread(r9a$dir)$survey_weighted))
  }
}

# ================================================ 10. no litter in the cwd ====
cat("
10. A run leaves no stray graphics file in the directory it was launched from
")
# forest_plot() measures text on a graphics device; without a null-device
# guard that makes R open a default device and write an empty Rplots.pdf into
# whatever directory the run started in. Cheap aggregate check across every
# run this whole test file has made so far, in whatever directory this test
# process itself was launched from -- kept for defense in depth, but it is
# NOT the load-bearing check any more (see the isolated version below): it
# reads as a false PASS if that starting directory happens not to be
# writable, and could read as a false FAIL if an unrelated leftover file
# already sat there before this run started.
check("no Rplots.pdf was left in the working directory", !file.exists("Rplots.pdf"))

# The load-bearing version: build a directory guaranteed to be empty and
# writable, actually chdir the test PROCESS into it (system2()'s child
# inherits the R session's real OS working directory, exactly like a user
# running `cd some/empty/dir && Rscript run_mi.R ...` would), run a real
# pipeline there, and assert the directory is empty afterwards. This is the
# orchestrator's own reproduction recipe turned into a self-proving check,
# and it is the one that actually answers "does this module litter the
# directory it was launched from", independent of the harness's own starting
# directory or its history (audit F-07: a full-tree scan found six stray
# Rplots.pdf files elsewhere in this repository, none of them under this
# module -- this check is what should keep it that way).
litter_dir <- file.path(tmp, "litter_check")
dir.create(litter_dir, showWarnings = FALSE, recursive = TRUE)
old_wd <- getwd()
setwd(litter_dir)
r10 <- tryCatch(
  run("litter", c("--data", shQuote(csv), "--vars", "bmi,pir,crp,smoke",
                  "--outcome", "sbp", "--outcome-type", "continuous", "--exposure", "bmi",
                  "--covars", "age,sex", "--m", "5", "--maxit", "10", "--seed", "9")),
  finally = setwd(old_wd))
check("the isolated run (launched with the process cwd set to an empty directory) completed",
      r10$ok, if (!r10$ok) utils::tail(strsplit(r10$log, "\n")[[1]], 8) else "")
litter <- list.files(litter_dir)
check("the launch directory is still completely empty afterwards (no Rplots.pdf, no other stray file)",
      length(litter) == 0, paste(litter, collapse = ", "))

# ============================================ 11. forest N-column fix =========
cat("
11. Forest N-column fix: the two arms get correctly-labelled, DIFFERENT N (audit F-01 / T1)
")
source(file.path(here, "..", "scripts", "mi_core.R"))
shared_scripts <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
source(file.path(shared_scripts, "forest.R"))

lbl_cc <- forest_panel_label("cca", 1605, 2340)
lbl_mi <- forest_panel_label("mi", 1605, 2340)
check("the complete-case panel label carries its own true N",
      grepl("1,605", lbl_cc, fixed = TRUE) && grepl("Complete case", lbl_cc, fixed = TRUE))
check("the multiple-imputation panel label carries its own true N",
      grepl("2,340", lbl_mi, fixed = TRUE) && grepl("Multiple imputation", lbl_mi, fixed = TRUE))
check("the two arms' panel labels are different (the bug folded both onto one shared number)",
      !identical(lbl_cc, lbl_mi))

et_test <- data.frame(
  term = c("x1", "x2", "x1", "x2"),
  estimate = c(1.10, 0.90, 1.05, 0.95),
  ci_low = c(0.90, 0.70, 0.90, 0.80),
  ci_high = c(1.30, 1.10, 1.20, 1.10),
  analysis_id = c("cca", "cca", "mi", "mi"), stringsAsFactors = FALSE)
et_test$panel <- vapply(et_test$analysis_id, forest_panel_label, character(1), n_cc = 1605, n_mi = 2340)
et_test$n_unweighted <- NA_integer_
fp_test <- tryCatch({
  grDevices::pdf(NULL); on.exit(grDevices::dev.off())
  forest_plot(et_test, preset = "multi-method", ratio = TRUE)
}, error = function(e) e)
check("forest_plot() runs on the fixed input", !inherits(fp_test, "error"),
      if (inherits(fp_test, "error")) conditionMessage(fp_test) else "")
if (!inherits(fp_test, "error")) {
  check("the shared built-in N column is blank rather than a wrong shared number",
        all(fp_test$data$N == ""))
  check("both arms' true sample sizes are visible in the plot, as the panel/column names",
        any(grepl("1,605", names(fp_test$data), fixed = TRUE)) &&
        any(grepl("2,340", names(fp_test$data), fixed = TRUE)))
}

# ======================================= 12. reader-facing factor levels ======
cat("
12. Reader-facing factor levels: --level-labels fixes the raw-code leak (audit F-02 / T2)
")
ll <- parse_level_labels("RIAGENDR=1:Male,2:Female;RIDRETH1=1:Mexican American,2:Other Hispanic")
check("parse_level_labels() parses more than one variable", setequal(names(ll), c("RIAGENDR", "RIDRETH1")))
check("parse_level_labels() parses code:label pairs for one variable",
      identical(unname(ll[["RIAGENDR"]][["1"]]), "Male") && identical(unname(ll[["RIAGENDR"]][["2"]]), "Female"))

fake_prep <- list(analysis_vars = "RIAGENDR", outcome_cols = character(0), aux_vars = character(0),
                  work = list(RIAGENDR = factor(c(1, 2))))
map_raw <- term_display_map(fake_prep, var_labels = c(RIAGENDR = "Sex"))
map_lbl <- term_display_map(fake_prep, var_labels = c(RIAGENDR = "Sex"), level_labels = ll)
check("term_display_map() without --level-labels falls back to the raw code (the pre-fix behaviour)",
      identical(unname(map_raw[["RIAGENDR2"]]), "Sex: 2"))
check("term_display_map() with --level-labels uses the mapped text, not the raw code",
      identical(unname(map_lbl[["RIAGENDR2"]]), "Sex: Female"))

r12a <- run("levelcode", c("--data", shQuote(csv), "--vars", "bmi,pir,crp,smoke,sexcode",
                           "--outcome", "sbp", "--outcome-type", "continuous", "--exposure", "bmi",
                           "--covars", "age,region", "--factor-vars", "sexcode",
                           "--m", "5", "--maxit", "20", "--seed", "41",
                           "--labels", shQuote(LABELS), "--no-forest"))
check("a declared-factor, numeric-coded variable still runs end to end", r12a$ok,
      if (!r12a$ok) utils::tail(strsplit(r12a$log, "\n")[[1]], 8) else "")
if (r12a$ok) {
  cmpmd_a <- text_of(file.path(r12a$dir, "tables", "cc_vs_mi.md"))
  check("without --level-labels, the raw numeric level code still leaks into the reader-facing table (the pre-fix defect, reproduced on demand)",
        grepl("Sex: 2", cmpmd_a, fixed = TRUE))
  qc12a <- utils::read.csv(file.path(r12a$dir, "qc", "warnings.csv"), stringsAsFactors = FALSE)
  check("MD-15 fires when a declared factor's levels are still raw numeric codes",
        qc12a$triggered[qc12a$id == "MD-15"])
  check("MD-15's message names the offending variable",
        grepl("sexcode", qc12a$message[qc12a$id == "MD-15"], fixed = TRUE))
}

r12b <- run("levelfix", c("--data", shQuote(csv), "--vars", "bmi,pir,crp,smoke,sexcode",
                          "--outcome", "sbp", "--outcome-type", "continuous", "--exposure", "bmi",
                          "--covars", "age,region", "--factor-vars", "sexcode",
                          "--m", "5", "--maxit", "20", "--seed", "41",
                          "--labels", shQuote(LABELS),
                          "--level-labels", shQuote("sexcode=1:Female,2:Male"), "--no-forest"))
check("the same run with --level-labels completes", r12b$ok,
      if (!r12b$ok) utils::tail(strsplit(r12b$log, "\n")[[1]], 8) else "")
if (r12b$ok) {
  cmpmd_b <- text_of(file.path(r12b$dir, "tables", "cc_vs_mi.md"))
  check("with --level-labels, the mapped level text replaces the raw code",
        grepl("Sex: Male", cmpmd_b, fixed = TRUE) &&
        !grepl("Sex: 2", cmpmd_b, fixed = TRUE) && !grepl("Sex: 1", cmpmd_b, fixed = TRUE))
  qc12b <- utils::read.csv(file.path(r12b$dir, "qc", "warnings.csv"), stringsAsFactors = FALSE)
  check("MD-15 does not fire once --level-labels covers every declared factor's levels",
        !qc12b$triggered[qc12b$id == "MD-15"])
}

# =========================== 13. undeclared numeric-coded categorical =========
cat("
13. An undeclared numeric-coded categorical is imputed as continuous, and MD-16 says so (audit F-04)
")
r13 <- run("undeclared", c("--data", shQuote(csv), "--vars", "bmi,pir,crp,smoke,sexcode",
                           "--outcome", "sbp", "--outcome-type", "continuous", "--exposure", "bmi",
                           "--covars", "age,region",
                           "--m", "5", "--maxit", "20", "--seed", "43",
                           "--labels", shQuote(LABELS), "--no-forest"))
check("an undeclared numeric-coded categorical variable still completes (the engine never guesses the type -- var_typing.R's rule)",
      r13$ok, if (!r13$ok) utils::tail(strsplit(r13$log, "\n")[[1]], 8) else "")
if (r13$ok) {
  obj13 <- readRDS(file.path(r13$dir, "objects", "imputations.rds"))
  check("sexcode really was routed to a continuous imputation method, left undeclared",
        obj13$method[["sexcode"]] %in% CONTINUOUS_METHODS, obj13$method[["sexcode"]])
  qc13 <- utils::read.csv(file.path(r13$dir, "qc", "warnings.csv"), stringsAsFactors = FALSE)
  check("MD-16 fires for the undeclared low-cardinality numeric variable",
        qc13$triggered[qc13$id == "MD-16"])
  check("MD-16 names the offending variable and points at --factor-vars",
        grepl("sexcode", qc13$message[qc13$id == "MD-16"], fixed = TRUE) &&
        grepl("--factor-vars", qc13$message[qc13$id == "MD-16"], fixed = TRUE))
  check("MD-16 is advisory only, never blocking", !qc13$blocking[qc13$id == "MD-16"])
  check("MD-04 still does not fire for an undeclared variable (it is structurally blind to this case)",
        !qc13$triggered[qc13$id == "MD-04"])
  check("MD-04's non-trigger message states its real scope, not a guarantee it cannot make",
        grepl("DECLARED categorical", qc13$message[qc13$id == "MD-04"], fixed = TRUE))
  check("the run still completed and the drafts were written (MD-16 never blocks)",
        !grepl("Draft withheld", text_of(file.path(r13$dir, "draft", "methods.md"))))
}

# ==================================== 14. survey design with a lonely PSU =====
cat("
14. A complex survey design with a genuine lonely PSU does not crash (audit F-05)
")
set.seed(20260814)
n_lp <- 200
lp <- data.frame(
  age = round(stats::runif(n_lp, 20, 80)),
  sex = sample(c("Male", "Female"), n_lp, replace = TRUE),
  bmi = stats::rnorm(n_lp, 27, 5),
  pir = pmax(0.1, stats::rnorm(n_lp, 2.5, 1)),
  sbp = stats::rnorm(n_lp, 122, 15),
  w = stats::runif(n_lp, 0.5, 3), stringsAsFactors = FALSE)
lp$strat <- sample(1:8, n_lp, replace = TRUE)
lp$psu <- sample(1:2, n_lp, replace = TRUE)
# Force stratum 1 down to a single represented PSU -- the exact scenario that
# previously crashed survey::onestrat() with no MS_* error and no way out.
lp$psu[lp$strat == 1] <- 1L
lp$bmi[sample(n_lp, 20)] <- NA
lp$pir[sample(n_lp, 20)] <- NA
csv_lp <- file.path(tmp, "lonely_psu.csv")
utils::write.csv(lp, csv_lp, row.names = FALSE)

r14 <- run("lonely_psu", c("--data", shQuote(csv_lp), "--vars", "bmi,pir",
                           "--outcome", "sbp", "--outcome-type", "continuous", "--exposure", "bmi",
                           "--covars", "age,sex", "--m", "5", "--maxit", "10", "--seed", "77",
                           "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu", "--no-forest"))
check("a design with a genuine lonely PSU completes instead of crashing in survey::onestrat()",
      r14$ok, if (!r14$ok) utils::tail(strsplit(r14$log, "\n")[[1]], 8) else "")
if (r14$ok) {
  diagmd14 <- text_of(file.path(r14$dir, "qc", "mi_diagnostics.md"))
  check("the survey design audit records the lonely PSU rather than papering over it",
        grepl("lonely_psu_count", diagmd14, fixed = TRUE) && grepl("only one PSU", diagmd14, fixed = TRUE))
}

# ====== 15. Methods method sentence, FMI-not-estimable, Wald term match =======
cat("
15. Methods names the imputation method actually used; NA FMI is not printed as 0%; Wald term index is exact (audit B8 / B11b)
")
# B8: the default run (pmm) still says predictive mean matching ...
if (r1$ok) {
  check("B8: a default (pmm) run's Methods says predictive mean matching and keeps the range clause",
        grepl("predictive mean matching", meth) && grepl("out-of-range", meth))
}
# ... but a --method norm run must not claim it.
r15 <- run("method_norm", c("--data", shQuote(csv), "--vars", "bmi,pir,smoke",
                            "--outcome", "sbp", "--outcome-type", "continuous", "--exposure", "bmi",
                            "--covars", "age,sex", "--method", "norm", "--m", "5", "--maxit", "20",
                            "--seed", "5", "--no-forest", "--force"))
check("B8: --method norm run completes", r15$ok, if (!r15$ok) utils::tail(strsplit(r15$log, "\n")[[1]], 8) else "")
if (r15$ok) {
  meth15 <- text_of(file.path(r15$dir, "draft", "methods.md"))
  check("B8: Methods of a --method norm run names Bayesian linear regression, not predictive mean matching",
        grepl("Bayesian linear regression", meth15) && !grepl("predictive mean matching", meth15))
  check("B8: the observed-values-only (out-of-range) clause is absent when norm was used",
        !grepl("out-of-range", meth15))
  check("B8: the categorical variable's real method (polytomous regression) is named",
        grepl("polytomous regression", meth15))
}
# B8: survey Methods with a non-estimable FMI must not print 0%. Source the
# real report code and feed it a minimal state with fmi = NA.
sh15 <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
env15 <- new.env(parent = globalenv())
ok15 <- tryCatch({
  suppressWarnings(suppressPackageStartupMessages({
    for (f in c("run_record.R", "spec.R", "survey_design.R", "effect_table.R", "forest.R", "render_md.R", "report_engine.R"))
      sys.source(file.path(sh15, f), envir = env15)
    sys.source(file.path(here, "..", "scripts", "mi_core.R"), envir = env15)
    sys.source(file.path(here, "..", "scripts", "mi_report.R"), envir = env15)
  }))
  TRUE }, error = function(e) { cat("  could not source report code: ", conditionMessage(e), "\n"); FALSE })
check("B8: report code can be sourced for a direct methods_en() call", ok15)
if (ok15) {
  mk15 <- function(fmi) {
    w <- data.frame(x = c(1, 2, NA), g = factor(c("a", "b", NA)))
    list(prep = list(n_total = 100L, n_analysis = 100L, n_dropped_outcome = 0L, n_cc = 80L,
                     impute_vars = c("x", "g"), aux_vars = character(0), used_nelson_aalen = FALSE,
                     bounded_vars = character(0), aux_imputed = character(0),
                     method = c(x = "pmm", g = "logreg"), work = w),
         missing_summary = data.frame(variable = c("x", "g"), n_missing = c(5L, 3L), pct_missing = c(5, 3)),
         m = 5L, maxit = 5L, survey = TRUE, domain_expr = NULL,
         rhat = data.frame(variable = "x", rhat = 1.01),
         mi = list(pooled = data.frame(term = "x", fmi = fmi)),
         focal_term = "x", focal_display = "x", df_complete = 17,
         wald = NULL, mechanism = list(mcar = list(p_value = NA_real_)),
         cc_vs_mi = data.frame(term = "x", cc_estimate = 1, cc_ci_low = 0.5, cc_ci_high = 1.5,
                               mi_estimate = 1, mi_ci_low = 0.5, mi_ci_high = 1.5,
                               relative_change_pct = 0, direction_consistent = TRUE, significance_consistent = TRUE),
         primary = "mi", mnar = NULL, alpha = 0.05, effect_type = "beta", ci_pct = "95%",
         var_labels = NULL)
  }
  m_na <- tryCatch(env15$methods_en(mk15(NA_real_)), error = function(e) paste("ERROR:", conditionMessage(e)))
  m_ok <- tryCatch(env15$methods_en(mk15(0.123)), error = function(e) paste("ERROR:", conditionMessage(e)))
  check("B8: survey Methods says 'not estimable' when the FMI is NA", grepl("not estimable", m_na, fixed = TRUE), substr(m_na, 1, 80))
  check("B8: survey Methods never prints a 0.0% FMI for an NA fraction", !grepl("information for x was 0\\.0%", m_na))
  check("B8: survey Methods still prints the FMI when it is finite", grepl("12.3%", m_ok, fixed = TRUE))
}
# B11b: the multi-level Wald index must not pull in a prefix-sharing covariate.
src_run <- paste(readLines(runner, warn = FALSE), collapse = "\n")
check("B11b: run_mi.R no longer selects Wald terms with a prefix grep",
      !grepl("grep(sprintf(\"^%s\", v), mi_fit$link$term)", src_run, fixed = TRUE))
sel15 <- function(v, lv, terms) which(terms %in% paste0(v, lv))
check("B11b: exact-level matching excludes edu_years when selecting the edu terms",
      identical(sel15("edu", c("B", "C"), c("(Intercept)", "eduB", "eduC", "edu_years")), c(2L, 3L)))
# End to end: a 3-level factor sharing a prefix with a numeric covariate.
dat15 <- dat
dat15$edu <- sample(c("Low", "Mid", "High"), nrow(dat15), replace = TRUE)
dat15$edu_years <- stats::rnorm(nrow(dat15), 12, 3)
csv15 <- file.path(tmp, "wald_prefix.csv"); utils::write.csv(dat15, csv15, row.names = FALSE)
r15b <- run("wald_prefix", c("--data", shQuote(csv15), "--vars", "bmi,pir",
                             "--outcome", "sbp", "--outcome-type", "continuous", "--exposure", "bmi",
                             "--covars", "age,edu,edu_years", "--factor-vars", "edu",
                             "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu",
                             "--m", "5", "--maxit", "10", "--seed", "9", "--no-forest"))
check("B11b: prefix-sharing covariate run completes", r15b$ok, if (!r15b$ok) utils::tail(strsplit(r15b$log, "\n")[[1]], 8) else "")
if (r15b$ok) {
  # The overall Wald table lives in qc/mi_diagnostics.md: Variable | F | df (numerator) | ...
  dg15 <- readLines(file.path(r15b$dir, "qc", "mi_diagnostics.md"), warn = FALSE)
  row15 <- dg15[grepl("^\\|\\s*edu\\s*\\|", dg15)]
  check("B11b: a Wald row was written for the 3-level factor edu", length(row15) == 1, paste(row15, collapse = " / "))
  if (length(row15) == 1) {
    cells15 <- trimws(strsplit(row15, "|", fixed = TRUE)[[1]])
    cells15 <- cells15[nzchar(cells15)]
    check("B11b: the Wald test for edu has numerator df = 2 (levels - 1), not 3", identical(cells15[3], "2"), paste(cells15, collapse = ","))
  }
}

# ============ 16. WP-F3.4 complete-case arm: Wald z (non-linear), t (linear) ==
cat("\n16. fit_cc(): Wald z for logistic / Poisson / Cox, t(df.residual) for linear (WP-F3.4)\n")
set.seed(3)
n16 <- 60
d16 <- data.frame(x = stats::rnorm(n16), z = stats::rnorm(n16))
d16$yb <- stats::rbinom(n16, 1, stats::plogis(0.4 * d16$x))
d16$yc <- stats::rpois(n16, exp(0.2 + 0.3 * d16$x))
d16$yl <- 1 + 0.5 * d16$x + stats::rnorm(n16)
d16$tt <- stats::rexp(n16, exp(0.3 * d16$x)); d16$st <- stats::rbinom(n16, 1, 0.7)
mk16 <- function(type, outcome = "yb") list(analysis_vars = c("x", "z"), outcome_type = type, outcome = outcome,
                                           time_var = "tt", status_var = "st", data_used = d16, cc_flag = rep(TRUE, n16))
zc <- stats::qnorm(0.975)
chk16 <- function(label, type, outcome, fit_ref, use_z) {
  r <- fit_cc(mk16(type, outcome))
  est <- stats::coef(fit_ref)[["x"]]; se <- sqrt(diag(as.matrix(stats::vcov(fit_ref))))[["x"]]
  crit <- if (use_z) zc else stats::qt(0.975, stats::df.residual(fit_ref))
  p_ref <- if (use_z) 2 * stats::pnorm(-abs(est / se)) else 2 * stats::pt(-abs(est / se), stats::df.residual(fit_ref))
  lk <- r$link[r$link$term == "x", ]
  check(sprintf("%s: CI uses the %s reference (matches an independent Wald computation)", label, if (use_z) "normal" else "t(df.residual)"),
        abs(lk$ci_low - (est - crit * se)) < 1e-9 && abs(lk$ci_high - (est + crit * se)) < 1e-9,
        sprintf("%.5f vs %.5f", lk$ci_low, est - crit * se))
  check(sprintf("%s: P value uses the same reference", label), abs(lk$p_value - p_ref) < 1e-9, sprintf("%.5f vs %.5f", lk$p_value, p_ref))
}
chk16("logistic", "binary", "yb", stats::glm(yb ~ x + z, data = d16, family = stats::binomial()), TRUE)
chk16("count (quasi-Poisson)", "count", "yc", stats::glm(yc ~ x + z, data = d16, family = stats::quasipoisson()), TRUE)
chk16("Cox", "survival", "tt", survival::coxph(survival::Surv(tt, st) ~ x + z, data = d16), TRUE)
chk16("linear", "continuous", "yl", stats::lm(yl ~ x + z, data = d16), FALSE)
# the logistic CI is strictly NARROWER than the old t(57) interval (the old code would have FAILED the two checks above)
lg16 <- fit_cc(mk16("binary", "yb"))
check("logistic complete-case df is Inf (old code: n - p = 57); old 95% CI 0.7114-2.3523 -> new 0.7205-2.3226 on this fixture",
      is.infinite(lg16$link$df[1]) && abs(lg16$pooled$ci_low[lg16$pooled$term == "x"] - 0.7205) < 5e-4)

# ==== 17. WP-D2: a record with a missing outcome leaves the DOMAIN, not the DESIGN ====
cat("\n17. Survey subpopulation: outcome-missing records stay in the design (WP-D2)\n")
# Fixture: 6 strata x 3 PSUs, sampling weights, and an outcome that is missing for
# EVERY record of one PSU in stratum 2 and one PSU in stratum 5 (both strata keep
# other PSUs). Deleting those records before svydesign() removes two PSUs from the
# variance (and the old code did exactly that); the reference below is written by
# hand with svydesign() on all rows + subset(), independent of the module code.
sh17 <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
suppressWarnings(suppressPackageStartupMessages({
  source(file.path(sh17, "survey_design.R"))
  source(file.path(here, "..", "scripts", "mi_core.R"))
}))
have17 <- all(vapply(c("survey", "mice", "mitools"), requireNamespace, logical(1), quietly = TRUE))
check("survey, mice and mitools are available for the WP-D2 regression block", have17)
if (have17) {
  set.seed(11)
  n17 <- 900
  fx17 <- data.frame(strat = rep(1:6, each = 150), psu = rep(rep(1:3, each = 50), 6))
  fx17$w <- exp(stats::rnorm(n17, 0, 0.5)) * (1 + fx17$strat / 3)
  fx17$age <- round(stats::runif(n17, 20, 80)); fx17$z <- stats::rnorm(n17)
  fx17$x <- 0.02 * fx17$age + 0.5 * fx17$z + 0.3 * fx17$psu + stats::rnorm(n17)
  fx17$y <- 1 + 0.6 * fx17$x + 0.4 * fx17$z + 0.8 * fx17$psu + 0.5 * fx17$strat + stats::rnorm(n17, 0, 2)
  fx17$tt <- stats::rexp(n17, exp(0.3 * fx17$x - 0.5)); fx17$st <- stats::rbinom(n17, 1, 0.7)
  fx17$x[stats::runif(n17) < stats::plogis(-2 + 0.02 * (fx17$age - 50))] <- NA
  empty17 <- (fx17$strat == 2 & fx17$psu == 3) | (fx17$strat == 5 & fx17$psu == 2)
  fx17$y[empty17] <- NA; fx17$tt[empty17] <- NA; fx17$st[empty17] <- NA
  fx17$y[sample(n17, 20)] <- NA
  fx17$clu <- paste0("c", fx17$psu)                 # a character PSU column must work too
  csv17 <- file.path(tmp, "wpd2.csv")
  utils::write.csv(fx17, csv17, row.names = FALSE)
  fx17 <- utils::read.csv(csv17, stringsAsFactors = FALSE)   # the CSV round trip is what the runner sees
  lonely17 <- getOption("survey.lonely.psu")
  des17 <- function(d) survey::svydesign(ids = ~clu, strata = ~strat, weights = ~w, nest = TRUE, data = d)
  rel17 <- function(a, b) abs(a - b) / max(abs(b), 1e-12)

  # ---- 17.1 core functions, continuous outcome ----------------------------------
  prep17 <- prep_mi_inputs(fx17, outcome = "y", outcome_type = "continuous", exposure = "x", impute_vars = "x",
                           covars = c("z", "age"), weights = "w", svy_strata = "strat", svy_psu = "clu")
  imp17 <- run_mice(prep17, m = 8, maxit = 10, seed = 5)
  cmp17 <- completed_datasets(imp17, prep17)
  check("17.1 the records dropped for a missing outcome are kept aside as design-only rows",
        nrow(prep17$design_only_rows) == sum(is.na(fx17$y)) && prep17$n_dropped_outcome == sum(is.na(fx17$y)),
        sprintf("%d design-only rows", nrow(prep17$design_only_rows)))
  ana17 <- !is.na(fx17$y)
  cc17 <- stats::complete.cases(fx17[, c("y", "x", "z", "age")])
  options(survey.lonely.psu = "adjust")
  d_full <- des17(fx17)
  ref_cc <- survey::svyglm(y ~ x + z + age, subset(d_full, cc17))
  ref_fits <- lapply(cmp17, function(cd) {
    f2 <- fx17; f2$x[ana17] <- cd$x
    survey::svyglm(y ~ x + z + age, subset(des17(f2), ana17))
  })
  ref_dfc <- survey::degf(subset(d_full, ana17))
  ref_mi <- mitools::MIcombine(ref_fits, df.complete = ref_dfc)
  options(survey.lonely.psu = lonely17)
  ref_cc_se <- unname(survey::SE(ref_cc)["x"]); ref_mi_se <- unname(sqrt(diag(stats::vcov(ref_mi)))["x"])

  # the pre-fix construction (filter first, svydesign() second), reproduced here
  old_full <- build_design(cbind(prep17$data_used, stats::setNames(data.frame(prep17$cc_flag), MS_CC_COL)),
                           weights = "w", svy_strata = "strat", svy_psu = "clu")
  old_cc <- fit_cc(prep17, cc_design = safe_domain(old_full, expr = MS_CC_COL))
  old_mi <- fit_mi(imp17, prep17, designs = build_design(mitools::imputationList(cmp17), weights = "w", svy_strata = "strat", svy_psu = "clu"))
  new_des <- build_mi_designs(cmp17, prep17, "w", "strat", "clu")
  new_cc <- fit_cc(prep17, cc_design = build_cc_design(prep17, "w", "strat", "clu"))
  new_mi <- fit_mi(imp17, prep17, designs = new_des)
  i_cc <- match("x", new_cc$link$term); i_mi <- match("x", new_mi$link$term)
  check("17.1 the pre-fix construction is reproduced: its complete-case SE differs from the by-hand reference",
        rel17(old_cc$link$se[match("x", old_cc$link$term)], ref_cc_se) > 5e-3,
        sprintf("old %.6f vs reference %.6f", old_cc$link$se[match("x", old_cc$link$term)], ref_cc_se))
  check("17.1 the pre-fix construction is reproduced: its pooled multiple-imputation SE differs from the reference",
        rel17(old_mi$link$se[match("x", old_mi$link$term)], ref_mi_se) > 5e-3,
        sprintf("old %.6f vs reference %.6f", old_mi$link$se[match("x", old_mi$link$term)], ref_mi_se))
  check("17.1 complete-case arm: estimate and SE equal the full-design + subset() reference",
        rel17(new_cc$link$estimate[i_cc], unname(stats::coef(ref_cc)["x"])) < 1e-9 && rel17(new_cc$link$se[i_cc], ref_cc_se) < 1e-9,
        sprintf("SE new %.6f, reference %.6f", new_cc$link$se[i_cc], ref_cc_se))
  check("17.1 multiple-imputation arm: pooled estimate, SE and Barnard-Rubin df equal the reference",
        rel17(new_mi$link$estimate[i_mi], unname(stats::coef(ref_mi)["x"])) < 1e-9 && rel17(new_mi$link$se[i_mi], ref_mi_se) < 1e-9 &&
          rel17(new_mi$link$df[i_mi], unname(ref_mi$df["x"])) < 1e-9,
        sprintf("SE new %.6f, reference %.6f; df %.4f vs %.4f", new_mi$link$se[i_mi], ref_mi_se, new_mi$link$df[i_mi], unname(ref_mi$df["x"])))
  check("17.1 the analysis domain is still only the outcome-observed records (n unchanged by the fix)",
        attr(new_mi$link, "n_unweighted") == sum(ana17) && attr(new_cc$pooled, "n_unweighted") == sum(cc17) &&
          attr(new_mi$link, "n_unweighted") == attr(old_mi$link, "n_unweighted"))
  check("17.1 the point estimates are identical to the pre-fix code (out-of-domain records carry zero weight in the estimating equations)",
        rel17(new_mi$link$estimate[i_mi], old_mi$link$estimate[match("x", old_mi$link$term)]) < 1e-9 &&
          rel17(new_cc$link$estimate[i_cc], old_cc$link$estimate[match("x", old_cc$link$term)]) < 1e-9)

  # ---- 17.2 MNAR delta path (the design builder run_mi.R hands to mnar_delta_analysis) ----
  mn17 <- mnar_delta_analysis(prep17, "x", 0, m = 5, maxit = 5, seed = 7, focal_term = "x",
                              designs_builder = function(imp_d, prep_d) build_mi_designs(completed_datasets(imp_d, prep_d), prep_d, "w", "strat", "clu"))
  prep_d17 <- prep17; prep_d17$post[["x"]] <- sprintf("imp[[j]][, i] <- imp[[j]][, i] + (%.10g)", 0)
  imp_d17 <- run_mice(prep_d17, m = 5, maxit = 5, seed = 7)
  options(survey.lonely.psu = "adjust")
  fits_d <- lapply(completed_datasets(imp_d17, prep_d17), function(cd) {
    f2 <- fx17; f2$x[ana17] <- cd$x
    survey::svyglm(y ~ x + z + age, subset(des17(f2), ana17))
  })
  ref_d <- mitools::MIcombine(fits_d, df.complete = ref_dfc)
  options(survey.lonely.psu = lonely17)
  tq <- stats::qt(0.975, ref_d$df["x"]); est_d <- unname(stats::coef(ref_d)["x"]); se_d <- unname(sqrt(diag(stats::vcov(ref_d)))["x"])
  check("17.2 the MNAR delta analysis interval equals the full-design + subset() reference",
        rel17(mn17$ci_low, est_d - tq * se_d) < 1e-8 && rel17(mn17$ci_high, est_d + tq * se_d) < 1e-8,
        sprintf("%.6f-%.6f vs %.6f-%.6f", mn17$ci_low, mn17$ci_high, est_d - tq * se_d, est_d + tq * se_d))

  # ---- 17.3 end to end through run_mi.R, continuous outcome, character PSU ------
  svy17 <- c("--weights", "w", "--svy-strata", "strat", "--svy-psu", "clu")
  base17 <- c("--data", shQuote(csv17), "--vars", "x", "--exposure", "x", "--covars", "z,age",
              "--m", "8", "--maxit", "10", "--seed", "5", svy17, "--no-forest", "--force")
  r17 <- run("wpd2_cont", c(base17, "--outcome", "y", "--outcome-type", "continuous"))
  check("17.3 the runner completes on the lonely-risk fixture", r17$ok, if (!r17$ok) utils::tail(strsplit(r17$log, "\n")[[1]], 8) else "")
  if (r17$ok) {
    ct17 <- utils::read.csv(file.path(r17$dir, "tables", "cc_vs_mi.csv"), stringsAsFactors = FALSE)
    rx <- ct17[ct17$term == "x", ]
    ref_ci_cc <- unname(stats::coef(ref_cc)["x"]) + c(-1, 1) * stats::qt(0.975, survey::degf(subset(d_full, cc17))) * ref_cc_se
    ref_ci_mi <- unname(stats::coef(ref_mi)["x"]) + c(-1, 1) * stats::qt(0.975, ref_mi$df["x"]) * ref_mi_se
    check("17.3 runner: complete-case 95% CI equals the by-hand reference",
          rel17(rx$cc_ci_low, ref_ci_cc[1]) < 1e-6 && rel17(rx$cc_ci_high, ref_ci_cc[2]) < 1e-6,
          sprintf("%.5f-%.5f vs %.5f-%.5f", rx$cc_ci_low, rx$cc_ci_high, ref_ci_cc[1], ref_ci_cc[2]))
    check("17.3 runner: multiple-imputation 95% CI equals the by-hand reference",
          rel17(rx$mi_ci_low, ref_ci_mi[1]) < 1e-6 && rel17(rx$mi_ci_high, ref_ci_mi[2]) < 1e-6,
          sprintf("%.5f-%.5f vs %.5f-%.5f", rx$mi_ci_low, rx$mi_ci_high, ref_ci_mi[1], ref_ci_mi[2]))
    check("17.3 runner: sample sizes are the unweighted analysed counts (design-only rows are not counted)",
          rx$n_cc == sum(cc17) && rx$n_mi == sum(ana17), sprintf("n_cc %d, n_mi %d", rx$n_cc, rx$n_mi))
    meth17 <- text_of(file.path(r17$dir, "draft", "methods.md"))
    check("17.3 Methods says the outcome-missing records stayed in the survey design as records outside the domain",
          grepl("stayed in the design as records outside the analysis domain", meth17, fixed = TRUE))
    meth_unw <- text_of(file.path(r3$dir, "draft", "methods.md"))
    check("17.3 an unweighted run's Methods does not carry that sentence",
          !grepl("stayed in the design", meth_unw, fixed = TRUE))
  }

  # ---- 17.4 end to end with --domain ---------------------------------------------
  r17d <- run("wpd2_dom", c(base17, "--outcome", "y", "--outcome-type", "continuous", "--domain", shQuote("age >= 40")))
  check("17.4 the runner completes with --domain on the same fixture", r17d$ok, if (!r17d$ok) utils::tail(strsplit(r17d$log, "\n")[[1]], 8) else "")
  if (r17d$ok) {
    ctd <- utils::read.csv(file.path(r17d$dir, "tables", "cc_vs_mi.csv"), stringsAsFactors = FALSE)
    rxd <- ctd[ctd$term == "x", ]
    domc <- fx17$age >= 40
    options(survey.lonely.psu = "adjust")
    ref_ccd <- survey::svyglm(y ~ x + z + age, subset(d_full, cc17 & domc))
    ref_fd <- lapply(cmp17, function(cd) {
      f2 <- fx17; f2$x[ana17] <- cd$x
      survey::svyglm(y ~ x + z + age, subset(des17(f2), ana17 & domc))
    })
    ref_dd <- survey::degf(subset(d_full, ana17 & domc))
    ref_md <- mitools::MIcombine(ref_fd, df.complete = ref_dd)
    options(survey.lonely.psu = lonely17)
    ci_cd <- unname(stats::coef(ref_ccd)["x"]) + c(-1, 1) * stats::qt(0.975, survey::degf(subset(d_full, cc17 & domc))) * unname(survey::SE(ref_ccd)["x"])
    ci_md <- unname(stats::coef(ref_md)["x"]) + c(-1, 1) * stats::qt(0.975, ref_md$df["x"]) * unname(sqrt(diag(stats::vcov(ref_md)))["x"])
    check("17.4 --domain: complete-case and imputed CIs equal the full-design + subset() reference",
          rel17(rxd$cc_ci_low, ci_cd[1]) < 1e-6 && rel17(rxd$cc_ci_high, ci_cd[2]) < 1e-6 &&
            rel17(rxd$mi_ci_low, ci_md[1]) < 1e-6 && rel17(rxd$mi_ci_high, ci_md[2]) < 1e-6,
          sprintf("MI %.5f-%.5f vs %.5f-%.5f", rxd$mi_ci_low, rxd$mi_ci_high, ci_md[1], ci_md[2]))
    check("17.4 --domain: n is the outcome-observed records inside the domain",
          rxd$n_mi == sum(ana17 & domc) && rxd$n_cc == sum(cc17 & domc), sprintf("n_mi %d vs %d", rxd$n_mi, sum(ana17 & domc)))
  }

  # ---- 17.5 survival outcome (svycoxph on the domain) ------------------------------
  ana_s <- !is.na(fx17$tt) & !is.na(fx17$st)
  prep_s <- prep_mi_inputs(fx17, outcome = "st", outcome_type = "survival", exposure = "x", impute_vars = "x",
                           covars = c("z", "age"), time_var = "tt", status_var = "st",
                           weights = "w", svy_strata = "strat", svy_psu = "clu")
  imp_s <- run_mice(prep_s, m = 8, maxit = 10, seed = 5)
  cmp_s <- completed_datasets(imp_s, prep_s)
  cc_s <- stats::complete.cases(fx17[, c("tt", "st", "x", "z", "age")])
  options(survey.lonely.psu = "adjust")
  ref_cs <- survey::svycoxph(survival::Surv(tt, st) ~ x + z + age, subset(d_full, cc_s))
  ref_fs <- lapply(cmp_s, function(cd) {
    f2 <- fx17; f2$x[ana_s] <- cd$x
    survey::svycoxph(survival::Surv(tt, st) ~ x + z + age, subset(des17(f2), ana_s))
  })
  ref_ms <- mitools::MIcombine(ref_fs, df.complete = survey::degf(subset(d_full, ana_s)))
  options(survey.lonely.psu = lonely17)
  new_cs <- fit_cc(prep_s, cc_design = build_cc_design(prep_s, "w", "strat", "clu"))
  new_ms <- fit_mi(imp_s, prep_s, designs = build_mi_designs(cmp_s, prep_s, "w", "strat", "clu"))
  old_cs <- fit_cc(prep_s, cc_design = safe_domain(build_design(cbind(prep_s$data_used, stats::setNames(data.frame(prep_s$cc_flag), MS_CC_COL)),
                                                               weights = "w", svy_strata = "strat", svy_psu = "clu"), expr = MS_CC_COL))
  js <- match("x", new_cs$link$term)
  check("17.5 survival: the pre-fix complete-case Cox SE differs from the by-hand reference",
        rel17(old_cs$link$se[js], unname(survey::SE(ref_cs)["x"])) > 5e-3,
        sprintf("old %.6f vs reference %.6f", old_cs$link$se[js], unname(survey::SE(ref_cs)["x"])))
  check("17.5 survival: complete-case svycoxph SE equals the full-design + subset() reference",
        rel17(new_cs$link$se[js], unname(survey::SE(ref_cs)["x"])) < 1e-8 && rel17(new_cs$link$estimate[js], unname(stats::coef(ref_cs)["x"])) < 1e-9,
        sprintf("new %.6f vs reference %.6f", new_cs$link$se[js], unname(survey::SE(ref_cs)["x"])))
  check("17.5 survival: pooled multiple-imputation SE and df equal the reference",
        rel17(new_ms$link$se[match("x", new_ms$link$term)], unname(sqrt(diag(stats::vcov(ref_ms)))["x"])) < 1e-8 &&
          rel17(new_ms$link$df[match("x", new_ms$link$term)], unname(ref_ms$df["x"])) < 1e-8)

  # ---- 17.6 nothing changes where nothing was dropped ---------------------------------
  fx_nm <- fx17; fx_nm$y[is.na(fx_nm$y)] <- 0; fx_nm$x[is.na(fx_nm$x)] <- mean(fx_nm$x, na.rm = TRUE)
  prep_nm <- prep_mi_inputs(fx_nm, outcome = "y", outcome_type = "continuous", exposure = "x", impute_vars = "x",
                            covars = c("z", "age"), weights = "w", svy_strata = "strat", svy_psu = "clu")
  check("17.6 no record dropped for the outcome -> no design-only rows (that path is byte-identical to before)",
        is.null(prep_nm$design_only_rows) && identical(ms_design_frame(prep_nm$data_used, prep_nm), prep_nm$data_used))
  prep_unw <- prep_mi_inputs(fx17, outcome = "y", outcome_type = "continuous", exposure = "x", impute_vars = "x", covars = c("z", "age"))
  check("17.6 an unweighted run never builds design-only rows", is.null(prep_unw$design_only_rows) && prep_unw$n_dropped_outcome == sum(is.na(fx17$y)))
  # --impute-outcome keeps the outcome-missing records in the analysis file, so nothing is design-only
  prep_io <- prep_mi_inputs(fx17, outcome = "y", outcome_type = "continuous", exposure = "x", impute_vars = c("x", "y"),
                            covars = c("z", "age"), weights = "w", svy_strata = "strat", svy_psu = "clu", impute_outcome = TRUE)
  check("17.6 --impute-outcome keeps those records in the analysis file, so none is design-only", is.null(prep_io$design_only_rows))
  # an outcome-missing record that has no usable design columns cannot be placed in a design
  fx_bad <- fx17; fx_bad$w[which(is.na(fx_bad$y))[1:2]] <- NA
  prep_bad <- prep_mi_inputs(fx_bad, outcome = "y", outcome_type = "continuous", exposure = "x", impute_vars = "x",
                             covars = c("z", "age"), weights = "w", svy_strata = "strat", svy_psu = "clu")
  check("17.6 outcome-missing records with a missing weight are counted, not silently lost",
        prep_bad$n_design_only_unplaceable == 2L && nrow(prep_bad$design_only_rows) == sum(is.na(fx17$y)) - 2L)
}

# ------------------------------------------------------------------ verdict ---
cat("\n")
check("no Rplots.pdf was left in the working directory at the end of the run", !file.exists("Rplots.pdf"))
cat(sprintf("PASS %d / FAIL %d\n", n_pass, length(fails)))
if (length(fails)) {
  cat(sprintf("FAILED: %d check(s)\n", length(fails)))
  for (f in fails) cat("  - ", f, "\n", sep = "")
  quit(status = 1)
}
cat("All checks passed.\n")
quit(status = 0)

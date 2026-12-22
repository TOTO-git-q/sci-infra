#!/usr/bin/env Rscript
# test_var_typing.R -- exercises classify_variable()/recommend_test() and
# checks the invariants that must hold regardless of the data, including the
# large-n-Shapiro-fails and small-n-underpowered boundary cases the routing
# rule exists to handle. Uses survival::pbc and survival::nafld1, which ship
# with R, so this needs no network and no bundled data file. Exits non-zero
# if any check fails.
#
#   Rscript tests/test_var_typing.R

suppressPackageStartupMessages({ library(survival) })

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(here, "..", "scripts", "var_typing.R"))

fails <- character(0)
check <- function(label, ok, detail = "") {
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}
approx_eq <- function(a, b, tol = 1e-6) is.finite(a) && is.finite(b) && abs(a - b) < tol

# --------------------------------------------------- 1. continuous, normal --
cat("1. continuous, approximately normal (pbc$age)\n")
r <- classify_variable(pbc$age, "age")
check("type == continuous", r$type == "continuous")
check("normal == TRUE", isTRUE(r$normal))
check("summary_stat == mean_sd", identical(r$summary_stat, "mean_sd"))
check("skewness within reported range (~0.087)", approx_eq(r$skewness, 0.0865, tol = 0.01), sprintf("got %.4f", r$skewness))
check("shapiro_p still computed (reference only)", is.finite(r$shapiro_p))
check("filliben_r close to 1", r$filliben_r > 0.99)

# ------------------------------------------------ 2. continuous, skewed -----
cat("2. continuous, skewed (pbc$bili)\n")
r <- classify_variable(pbc$bili, "bili")
check("type == continuous", r$type == "continuous")
check("normal == FALSE", isFALSE(r$normal))
check("summary_stat == median_iqr", identical(r$summary_stat, "median_iqr"))
check("skewness > 1 (right-skewed)", r$skewness > 1, sprintf("got %.3f", r$skewness))

# ------------------------------------- 3. n<20: Shapiro underpowered --------
cat("3. small n (<20): defaults to non-normal regardless of Shapiro\n")
set.seed(42)
small_normal <- rnorm(15, mean = 50, sd = 5)   # genuinely drawn from a normal
r <- classify_variable(small_normal)
check("n < 20 defaults normal=FALSE", isFALSE(r$normal))
check("notes mention the n<20 default", any(grepl("<20", r$notes, fixed = TRUE)))
check("skewness/shapiro still reported for a small sample", is.finite(r$skewness))

# ------------------------------- 4. large n: Shapiro rejects near-normal ----
cat("4. large n (nafld1$age, n=17549): Shapiro rejects but skewness routes to normal\n")
r <- classify_variable(nafld1$age, "nafld_age")
check("n matches nafld1", r$n == nrow(nafld1))
check("|skewness| <= 1 (near-normal in substance)", abs(r$skewness) <= 1, sprintf("skew=%.3f", r$skewness))
check("shapiro_p is significant despite near-normal skewness (the failure mode this routing avoids)",
      is.finite(r$shapiro_p) && r$shapiro_p < 0.05, sprintf("shapiro_p=%.3g", r$shapiro_p))
check("routing still calls it normal (skewness overrides Shapiro)", isTRUE(r$normal))
check("summary_stat == mean_sd despite significant Shapiro", identical(r$summary_stat, "mean_sd"))
check("notes explain the Shapiro/skewness disagreement", any(grepl("Shapiro-Wilk", r$notes)))

# ------------------------------------------------------- 5. binary types ----
cat("5. binary variables (numeric 0/1, logical, 2-level factor)\n")
r <- classify_variable(c(0, 1, 0, 1, 1, NA))
check("numeric 0/1 -> binary", r$type == "binary")
check("normal is NA for binary", is.na(r$normal))
check("missing counted correctly", r$n_missing == 1L && approx_eq(r$pct_missing, 100 / 6))

r <- classify_variable(c(TRUE, FALSE, TRUE, TRUE))
check("logical -> binary", r$type == "binary")

r <- classify_variable(factor(c("a", "b", "a", "b", "a")))
check("2-level factor -> binary", r$type == "binary")

r <- classify_variable(factor(c("low", "mid", "high", "low"), levels = c("low", "mid", "high"), ordered = TRUE))
check("ordered 3-level factor -> ordinal", r$type == "ordinal")

r <- classify_variable(factor(c("A", "B", "C", "A")))
check("unordered 3-level factor -> categorical", r$type == "categorical")

# ------------------------------------------------------ 6. constant --------
cat("6. degenerate / constant vectors\n")
r <- classify_variable(rep(7, 10))
check("all-identical numeric -> constant", r$type == "constant")
check("constant carries an explanatory note", length(r$notes) > 0)

r <- classify_variable(rep(NA_real_, 5))
check("all-NA vector -> constant, all missing", r$type == "constant" && r$n_missing == 5L)

# ------------------------------------ 7. force_type / NEVER-heuristic -------
cat("7. force_type overrides and the unique_count<=5 heuristic is NOT used\n")
smallset <- rep(c(1, 2, 3), 20)  # 3 distinct values, 60 observations -- a low unique count
r <- classify_variable(smallset)
check("3-distinct-value numeric defaults to continuous (no low-unique-count guess)", r$type == "continuous")
r2 <- classify_variable(smallset, force_type = "categorical")
check("force_type='categorical' overrides auto-detect", r2$type == "categorical")
check("forced categorical carries no normality stats", is.na(r2$normal) && is.na(r2$skewness))

bad_force <- tryCatch({ classify_variable(1:5, force_type = "not_a_type"); "no error" },
                      error = function(e) "error")
check("invalid force_type raises an error", bad_force == "error")

# ---------------------------------------------- 8. recommend_test mapping ---
cat("8. recommend_test(): descriptive stat + test routing\n")

t1 <- recommend_test("continuous", n_groups = 2, paired = FALSE, normal = TRUE)
check("2-group normal -> independent_t", t1$test_name == "independent_t" && t1$descriptive_stat == "mean_sd")

t2 <- recommend_test("continuous", n_groups = 2, paired = FALSE, normal = FALSE)
check("2-group skewed -> mann_whitney_u", t2$test_name == "mann_whitney_u" && t2$descriptive_stat == "median_iqr")

t3 <- recommend_test("continuous", n_groups = 2, paired = TRUE, normal = TRUE)
check("2-group paired normal -> paired_t", t3$test_name == "paired_t")

t4 <- recommend_test("continuous", n_groups = 2, paired = TRUE, normal = FALSE)
check("2-group paired skewed -> wilcoxon_signed_rank", t4$test_name == "wilcoxon_signed_rank")

t5 <- recommend_test("continuous", n_groups = 4, normal = TRUE)
check("3+ group normal -> anova", t5$test_name == "anova")

t6 <- recommend_test("continuous", n_groups = 4, normal = FALSE)
check("3+ group skewed -> kruskal_wallis", t6$test_name == "kruskal_wallis")

t7 <- recommend_test("continuous", n_groups = 4, paired = TRUE, normal = TRUE)
check("3+ group repeated-measures normal -> rm_anova", t7$test_name == "rm_anova")

t8 <- recommend_test("continuous", n_groups = 4, paired = TRUE, normal = FALSE)
check("3+ group repeated-measures skewed -> friedman", t8$test_name == "friedman")

t9 <- recommend_test("binary", n_groups = 2, expected_min = 3)
check("2x2, expected<5 -> fisher_exact", t9$test_name == "fisher_exact")

t10 <- recommend_test("binary", n_groups = 2, expected_min = 20)
check("2x2, expected>=5 -> chi_square", t10$test_name == "chi_square")

t11 <- recommend_test("categorical", n_groups = 4, expected_min = 3)
check("non-2x2, expected<5 -> fisher_exact with a caveat note", t11$test_name == "fisher_exact" && length(t11$notes) > 0)
# B3 regression: beyond 2x2 the exact FEXACT call can fail outright, so the
# recommended call is the Monte Carlo form; a 2x2 table keeps the exact test.
check("non-2x2 Fisher recommends the Monte Carlo call (simulate.p.value, B = 10000)",
      grepl("simulate.p.value = TRUE, B = 10000", t11$test_r_call, fixed = TRUE))
check("2x2 Fisher keeps the exact call", identical(t9$test_r_call, "stats::fisher.test(tab)"))

t12 <- recommend_test("binary", n_groups = 2, paired = TRUE)
check("2-group paired categorical -> mcnemar", t12$test_name == "mcnemar")

t13 <- recommend_test("categorical", n_groups = 3, paired = TRUE)
check("3+ group paired categorical -> cochrans_q", t13$test_name == "cochrans_q")

t14 <- recommend_test("ordinal", n_groups = 3)
check("ordinal row variable -> cochran_armitage_trend", t14$test_name == "cochran_armitage_trend")

t15 <- recommend_test("binary", n_groups = 3, trend = TRUE, expected_min = 50)
check("trend=TRUE overrides chi-square routing -> cochran_armitage_trend", t15$test_name == "cochran_armitage_trend")

t16 <- recommend_test("binary", n_groups = 1)
check("1-group binary -> binomial_or_z_test", t16$test_name == "binomial_or_z_test")

t17 <- recommend_test("continuous", n_groups = 1, normal = TRUE)
check("1-group continuous normal -> one_sample_t", t17$test_name == "one_sample_t")

# ---------------------------------------------- 9. expected_cell_min() ------
cat("9. expected_cell_min() matches chisq.test()$expected\n")
tab <- matrix(c(8, 2, 1, 9), 2, 2)
mine <- expected_cell_min(tab)
theirs <- suppressWarnings(min(chisq.test(tab)$expected))
check("expected_cell_min matches chisq.test internals", approx_eq(mine, theirs), sprintf("mine=%.4f theirs=%.4f", mine, theirs))

# ---------------------------- 10. regression: force_type on a factor --------
cat("10. classify_variable(force_type='continuous') on a factor (audit:statistics regression)\n")
# Previously as.numeric(factor(...)) silently read the LEVEL CODES (1,2,3,...
# in level order), not the label text -- a --continuous-vars CLI override
# that hands classify_variable() a factor column (very common: read.csv()
# does not produce factors by default, but an upstream data-prep step or an
# explicit stringsAsFactors=TRUE does) analyzed the wrong numbers with no
# error or warning.
lvls10 <- c("1", "2", "3", "10", "100", "1000", "2", "3", "4", "5", "5", "5")
r_char10 <- classify_variable(as.numeric(lvls10), force_type = "continuous")
r_fac10 <- classify_variable(factor(lvls10), force_type = "continuous")
check("factor forced to continuous now gives the SAME skewness as the equivalent numeric vector",
      isTRUE(all.equal(r_char10$skewness, r_fac10$skewness)),
      sprintf("numeric=%.6f factor=%.6f", r_char10$skewness, r_fac10$skewness))
check("factor forced to continuous: skewness reflects the numeric LABELS (right-skewed, >2), not the level-rank codes",
      r_fac10$skewness > 2, sprintf("got %.4f", r_fac10$skewness))
check("factor forced to continuous: normal is FALSE, matching the label-value distribution",
      isFALSE(r_fac10$normal))
check("factor forced to continuous: summary_stat is median_iqr, matching the numeric-vector path",
      identical(r_fac10$summary_stat, r_char10$summary_stat))
bad_fac10 <- tryCatch({ classify_variable(factor(c("a", "b", "c")), force_type = "continuous"); "no error" },
                      error = function(e) "error")
check("a genuinely non-numeric factor forced to continuous still errors (guard still works after as.character())",
      bad_fac10 == "error")

# ------------------------- 11. regression: recommend_test('constant') -------
cat("11. recommend_test('constant') no longer errors (audit:statistics regression)\n")
rt11 <- tryCatch(recommend_test("constant"), error = function(e) e)
check("recommend_test('constant') does not raise 'arg should be one of...'", !inherits(rt11, "error"),
      if (inherits(rt11, "error")) conditionMessage(rt11) else "")
if (!inherits(rt11, "error")) {
  check("recommend_test('constant') recommends n_pct as the descriptive stat", identical(rt11$descriptive_stat, "n_pct"))
  check("recommend_test('constant') has no test to run (test_name is NA)", is.na(rt11$test_name))
}
# The realistic caller shape: classify_variable() on a degenerate column
# feeding straight into recommend_test() without an intermediate check.
const_classified <- classify_variable(rep(7, 10))
rt11b <- tryCatch(recommend_test(const_classified$type), error = function(e) e)
check("classify_variable(rep(7,10))$type feeds recommend_test() without crashing (the realistic baseline-table loop shape)",
      !inherits(rt11b, "error"))

# ---------------------------------------------- 12. null-na-v1 CSV contract --
cat("12. null-na-v1 analysis CSV (invented fixture only)\n")
csv12 <- utils::read.csv(file.path(here, "fixtures", "csv_contract_v1.csv"),
                        stringsAsFactors = FALSE, check.names = FALSE,
                        na.strings = c("NA", ""), fileEncoding = "UTF-8")
check("CSV preserves exact ASCII column bindings", identical(names(csv12),
      c("age", "exposure", "exposure__scaled", "event", "group")))
check("CSV has no source key or repeated unit columns", !any(grepl("(^row_key$|^person_key$|_unit$)", names(csv12))))
check("numeric NA stays missing, never zero", is.na(csv12$exposure[5]) && sum(is.na(csv12$exposure)) == 1L)
check("character NA and empty field both stay missing", all(is.na(csv12$group[c(5,6)])))
check("quoted comma and UTF-8 category survive CSV", csv12$group[1] == "A, alpha" &&
      length(unique(stats::na.omit(csv12$group))) == 3L && !is.na(iconv(csv12$group[3], from="UTF-8", to="UTF-8")))
check("continuous values are not inferred as codes", classify_variable(csv12$exposure)$type == "continuous")
check("binary 0/1 coding retained", classify_variable(csv12$event)$type == "binary")
check("character categories remain categorical", classify_variable(csv12$group)$type == "categorical")
check("declared scale10 applied exactly once", all(csv12$exposure__scaled == csv12$exposure / 10, na.rm=TRUE) &&
      identical(is.na(csv12$exposure__scaled), is.na(csv12$exposure)))

# ----------------------------------------------------------- summary -------
cat("\n")
if (length(fails)) {
  cat(sprintf("FAILED: %d check(s) failed:\n", length(fails)))
  for (f in fails) cat("  -", f, "\n")
  quit(status = 1)
} else {
  cat("All checks passed.\n")
  quit(status = 0)
}

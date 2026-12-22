#!/usr/bin/env Rscript
# run_smoke_test.R -- end-to-end smoke test for the medstat `corr-structure` module.
#
# Runs from ANY working directory, builds every fixture inside a fresh temporary
# directory outside the repository, drives the real command-line engine and
# asserts on READER-FACING artifacts (tables, drafted prose, the QC report, the
# effect table). A block of engine-level checks sources the core file directly
# and compares it against independent implementations (psych::alpha, cor.test,
# psych::partial.r, stats::cov.wt, survey::svyvar).
#
# Platform-aware: psych, GPArotation, ggplot2 and survey are present on both
# supported platforms today; the typed MS_MISSING_PACKAGE paths are exercised on
# both through MEDSTAT_CORRSTRUCT_SIMULATE_MISSING.
#
# Set MEDSTAT_CORRSTRUCT_SMOKE_ONLY to a comma-separated list of section letters
# (for example "A,B") to run part of the test while developing. Unset = all.
#
# ASCII only on purpose.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}, error = function(e) getwd())
SCRIPTS <- normalizePath(file.path(here, "..", "scripts"), winslash = "/", mustWork = TRUE)
SHARED <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), winslash = "/", mustWork = TRUE)
ENGINE <- file.path(SCRIPTS, "run_corrstruct.R")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
if (.Platform$OS.type == "windows") RSCRIPT <- paste0(RSCRIPT, ".exe")
START_WD <- getwd()
ONLY <- trimws(unlist(strsplit(Sys.getenv("MEDSTAT_CORRSTRUCT_SMOKE_ONLY", ""), ",", fixed = TRUE)))
want <- function(x) !length(ONLY) || x %in% ONLY

PASS <- 0L; FAIL <- 0L; FAILURES <- character(0)
ok <- function(cond, what) {
  if (isTRUE(cond)) { PASS <<- PASS + 1L; cat(sprintf("  ok   %s\n", what)) }
  else { FAIL <<- FAIL + 1L; FAILURES <<- c(FAILURES, what); cat(sprintf("  FAIL %s\n", what)) }
}
section <- function(x) cat(sprintf("\n== %s\n", x))

WS <- file.path(tempdir(), sprintf("corrstruct_smoke_%d", Sys.getpid()))
if (dir.exists(WS)) unlink(WS, recursive = TRUE)
dir.create(WS, recursive = TRUE)
on.exit(unlink(WS, recursive = TRUE), add = TRUE)
p <- function(...) file.path(WS, ...)

run_engine <- function(args, sim_missing = NULL) {
  if (!is.null(sim_missing)) {
    prev <- Sys.getenv("MEDSTAT_CORRSTRUCT_SIMULATE_MISSING", unset = NA)
    Sys.setenv(MEDSTAT_CORRSTRUCT_SIMULATE_MISSING = sim_missing)
    on.exit({
      if (is.na(prev)) Sys.unsetenv("MEDSTAT_CORRSTRUCT_SIMULATE_MISSING")
      else Sys.setenv(MEDSTAT_CORRSTRUCT_SIMULATE_MISSING = prev)
    }, add = TRUE)
  }
  old <- setwd(WS); on.exit(setwd(old), add = TRUE)
  out <- suppressWarnings(system2(RSCRIPT, args = c(shQuote(ENGINE), vapply(args, shQuote, character(1))),
                                  stdout = TRUE, stderr = TRUE))
  list(status = as.integer(attr(out, "status") %||% 0L), text = paste(out, collapse = "\n"))
}
slurp <- function(path) if (file.exists(path)) paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n") else ""
has <- function(path, pattern, fixed = TRUE) grepl(pattern, slurp(path), fixed = fixed)
rd <- function(path) utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
no_science <- function(outdir) {
  !any(file.exists(file.path(outdir, "tables", c("t_reliability.csv", "t_correlation_matrix.csv", "t_effect_table.csv")))) &&
    length(list.files(file.path(outdir, "draft"))) == 0
}
tb <- function(out, f) file.path(p(out), "tables", paste0("t_", f))
dr <- function(out, f) file.path(p(out), "draft", paste0("t_", f))
fg <- function(out, f) file.path(p(out), "figures", paste0("t_", f))
qcf <- function(out) rd(file.path(p(out), "qc", "t_qc.csv"))
qc_trig <- function(out, code) { q <- qcf(out); isTRUE(q$triggered[q$code == code]) }
diag_val <- function(out, item) { d <- rd(file.path(p(out), "qc", "t_diagnostics.csv")); d$value[d$item == item] }
et_get <- function(out, term, level = NA) {
  e <- rd(tb(out, "effect_table.csv")); e <- e[e$term == term, , drop = FALSE]
  if (!is.na(level)) e <- e[e$level == level, , drop = FALSE]
  e
}
rel_row <- function(out, label) { r <- rd(tb(out, "reliability.csv")); r[r$coefficient == label, , drop = FALSE] }
png_ok <- function(path) file.exists(path) && file.size(path) > 5000

pkg_ok <- function(pkg) requireNamespace(pkg, quietly = TRUE)
cat(sprintf("engine   : %s\nRscript  : %s\nworkspace: %s\n", ENGINE, RSCRIPT, WS))
cat(sprintf("packages : psych=%s GPArotation=%s ggplot2=%s survey=%s corpcor=%s igraph=%s\n", pkg_ok("psych"),
            pkg_ok("GPArotation"), pkg_ok("ggplot2"), pkg_ok("survey"), pkg_ok("corpcor"), pkg_ok("igraph")))
if (!pkg_ok("psych")) {
  # a platform without psych must refuse typed and write nothing scientific
  r <- run_engine(c("--data", "none.csv", "--items", "a,b,c", "--outdir", p("nopsych"), "--prefix", "t"))
  ok(r$status != 0 && grepl("MS_MISSING_PACKAGE", r$text, fixed = TRUE), "psych missing on this platform: typed MS_MISSING_PACKAGE refusal")
  cat(sprintf("\nPASS %d / FAIL %d\n", PASS, FAIL)); quit(status = if (FAIL > 0) 1 else 0)
}

# ------------------------------------------------------------- fixtures ------
set.seed(20261004); n <- 300
lam <- sqrt(0.85 / (10 - 9 * 0.85))                 # alpha 0.85 by construction (10 items)
f1 <- rnorm(n)
Z <- sapply(1:10, function(j) lam * f1 + sqrt(1 - lam^2) * rnorm(n))
scale_df <- as.data.frame(round(Z * 1.2 + 3, 3)); names(scale_df) <- paste0("q", 1:10)
utils::write.csv(scale_df, p("scale.csv"), row.names = FALSE)
# a two-domain biomarker panel: 5 + 5, within r = 0.6, between r = 0.1
Rt <- matrix(0.1, 10, 10); Rt[1:5, 1:5] <- 0.6; Rt[6:10, 6:10] <- 0.6; diag(Rt) <- 1
panel_df <- as.data.frame(MASS::mvrnorm(n, rep(0, 10), Rt))
names(panel_df) <- c(paste0("liver", 1:5), paste0("renal", 1:5))
utils::write.csv(panel_df, p("panel.csv"), row.names = FALSE)
# Likert fixture (1..7) with two reverse-keyed items (q3, q7 flipped as 8 - x)
lik <- as.data.frame(lapply(as.data.frame(Z), function(z) as.integer(pmin(7, pmax(1, round(4 + 1.3 * z))))))
names(lik) <- paste0("q", 1:10)
for (j in seq_along(lik)) { lik[1, j] <- 1L; lik[2, j] <- 7L }  # both scale ends observed in every item
lik_flip <- lik; lik_flip$q3 <- 8L - lik$q3; lik_flip$q7 <- 8L - lik$q7
utils::write.csv(lik, p("likert.csv"), row.names = FALSE)
utils::write.csv(lik_flip, p("likert_flipped.csv"), row.names = FALSE)
# panel with 5% of the cells missing at random (about 40% of the rows incomplete)
panel_na <- panel_df
for (j in seq_along(panel_na)) panel_na[sample(n, 15), j] <- NA
utils::write.csv(panel_na, p("panel_na.csv"), row.names = FALSE)
# KMO well below 0.5: e = a + b and f = c + d with four independent variables
set.seed(1); xx <- matrix(rnorm(120 * 4), 120)
kmo_df <- data.frame(a = xx[, 1], b = xx[, 2], c = xx[, 3], d = xx[, 4])
kmo_df$e <- kmo_df$a + kmo_df$b + rnorm(120, sd = 0.3); kmo_df$f <- kmo_df$c + kmo_df$d + rnorm(120, sd = 0.3)
utils::write.csv(kmo_df, p("kmo.csv"), row.names = FALSE)
# complex survey design on the scale fixture
set.seed(77)
svy_df <- scale_df; svy_df$w <- runif(n, 0.5, 3); svy_df$strat <- rep(1:3, length.out = n); svy_df$psu <- sample(1:4, n, TRUE)
utils::write.csv(svy_df, p("survey.csv"), row.names = FALSE)
# redundant items: r = 0.8 among ten items plus a near-duplicate of q1
set.seed(78); fr <- rnorm(n)
red <- as.data.frame(sapply(1:10, function(j) sqrt(0.8) * fr + sqrt(0.2) * rnorm(n))); names(red) <- paste0("q", 1:10)
red$q11 <- red$q1 + rnorm(n, sd = 0.01)
utils::write.csv(red, p("redundant.csv"), row.names = FALSE)
# small ordinal fixture: four-category items plus a pure-noise item, n = 60
set.seed(79); n6 <- 60; fo <- rnorm(n6)
ord <- as.data.frame(sapply(1:8, function(j) as.integer(cut(0.8 * fo + 0.6 * rnorm(n6), c(-Inf, -0.6, 0, 0.6, Inf))))); names(ord) <- paste0("o", 1:8)
ord$noise <- as.integer(sample(1:4, n6, TRUE))
utils::write.csv(ord, p("ordinal.csv"), row.names = FALSE)
# edge fixtures for the argument layer
edge <- scale_df; edge$const <- 5; edge$txt <- sample(c("high", "low"), n, TRUE)
utils::write.csv(edge, p("edge.csv"), row.names = FALSE)

LAB10 <- paste(sprintf("q%d=Item %d", 1:10, 1:10), collapse = ";")
LABP <- "liver1=ALT;liver2=AST;liver3=GGT;liver4=ALP;liver5=Bilirubin;renal1=Creatinine;renal2=Urea;renal3=Cystatin C;renal4=eGFR;renal5=Uric acid"
ITEMS10 <- paste0("q", 1:10, collapse = ",")
base <- function(data, out, items, extra = NULL) c("--data", p(data), "--items", items, "--outdir", p(out), "--prefix", "t", extra)

# ============================================== (E) engine-level checks ======
suppressWarnings(suppressPackageStartupMessages({
  source(file.path(SHARED, "var_typing.R")); source(file.path(SHARED, "survey_design.R"))
  source(file.path(SCRIPTS, "corrstruct_core.R"))
}))
# design-based reference objects shared by sections E and G
Ps <- cs_prepare(svy_df, list(items = names(scale_df), reverse = character(0), scale_range = NULL, weights = "w", svy_strata = "strat", svy_psu = "psu"))
dw <- build_design(Ps$data, weights = "w", svy_strata = "strat", svy_psu = "psu", svy_nest = TRUE); domw <- safe_domain(dw, complete_vars = Ps$ids)
mw <- cs_mat_weighted(domw, Ps$ids, Ps$items, "w")
cw <- stats::cov.wt(as.matrix(scale_df), wt = svy_df$w, cor = TRUE)
if (want("E")) {
  section("engine-level checks (core sourced directly)")
  P <- cs_prepare(scale_df, list(items = names(scale_df), reverse = character(0), scale_range = NULL))
  mat <- cs_mat_unweighted(P$X)
  rel <- cs_reliability(mat, P$X, P$items, 0.05, mat$n_fit, g = 1, boot = 0, seed = 1)
  ps <- suppressMessages(suppressWarnings(psych::alpha(scale_df, check.keys = FALSE)))
  ok(abs(rel$alpha$raw - ps$total$raw_alpha) < 1e-12, "engine: raw alpha equals psych::alpha")
  ok(abs(rel$alpha$raw - 0.85) <= 0.05, sprintf("engine: simulated one-factor scale gives alpha %.3f within 0.85 +/- 0.05", rel$alpha$raw))
  ok(rel$engine_diff < 1e-10, sprintf("engine: psych::alpha and the covariance formulas agree (%.1e)", rel$engine_diff))
  own <- cs_alpha_cov(mat$S)
  ok(max(abs(own$r_drop - ps$item.stats$r.drop)) < 1e-10 && max(abs(own$alpha_drop_raw - ps$alpha.drop$raw_alpha)) < 1e-10,
     "engine: item-total correlations and alpha-if-deleted agree with psych::alpha")
  fe <- cs_feldt(rel$alpha$raw, n, 10, 0.05); pc <- psych::alpha.ci(rel$alpha$raw, n, 10, p.val = 0.05)
  ok(abs(fe[["low"]] - pc$lower.ci) < 1e-6 && abs(fe[["high"]] - pc$upper.ci) < 1e-6, "engine: Feldt interval equals psych::alpha.ci")
  ok(abs(rel$omega$total - rel$alpha$raw) < 0.03 && is.na(rel$omega$hier), "engine: tau-equivalent data give omega near alpha, and no omega_h with one group factor")
  ok(isTRUE(rel$split$ok) && abs(rel$split$mean - rel$alpha$std) < 0.01 && rel$split$min < rel$split$mean && rel$split$max > rel$split$mean,
     "engine: split-half mean sits between its worst and best split and near alpha")
  pt <- cs_pair_table(mat, P$items, 0.05)
  ct <- stats::cor.test(scale_df$q1, scale_df$q2)
  r12 <- pt[pt$item1 == "q1" & pt$item2 == "q2", ]
  ok(abs(r12$r - unname(ct$estimate)) < 1e-12 && abs(r12$ci_low - ct$conf.int[1]) < 1e-10 && abs(r12$ci_high - ct$conf.int[2]) < 1e-10,
     "engine: Fisher interval for a pair equals cor.test")
  ok(nrow(pt) == 45 && all(pt$ci_low_bonferroni <= pt$ci_low) && all(pt$p_bonferroni >= pt$p_value), "engine: Bonferroni interval is wider than the plain one for all 45 pairs")
  pr <- cs_partial(mat$R, mat$n_fit, P$items, 0.05)
  pp_ref <- psych::partial.r(scale_df)
  ok(max(abs(pr$matrix - pp_ref)) < 1e-9, "engine: partial correlations equal psych::partial.r")
  pa1 <- cs_parallel(mat$R, mat$n_fit, iter = 50, seed = 5)
  ok(pa1$ok && pa1$k_raw == 1, "engine: parallel analysis returns 1 component for the one-factor scale")
  mp <- cs_mat_unweighted(as.matrix(panel_df)); pa2 <- cs_parallel(mp$R, mp$n_fit, iter = 50, seed = 5)
  ok(pa2$ok && pa2$k_raw == 2, "engine: parallel analysis returns 2 components for the 5 + 5 biomarker panel")
  ok(abs(sum(pa2$obs) - 10) < 1e-8, "engine: eigenvalues of a correlation matrix sum to the number of variables")
  ca1 <- cs_common_axis(cs_pd(mat$R)$R, mat$n_fit, pa1$k, fm = "ml", items = P$items)
  ca2 <- cs_common_axis(cs_pd(mp$R)$R, mp$n_fit, pa2$k, fm = "ml", items = colnames(mp$R))
  ok(identical(ca1$verdict, "single_axis") && identical(ca2$verdict, "multiple_domains"), "engine: common-axis verdicts single_axis (scale) and multiple_domains (panel)")
  ok(ca2$bic_diff > 100 && ca1$bic_diff < 0, "engine: BIC difference favours two factors for the panel and one factor for the scale")
  fa_a <- cs_factorability(mat$R, mat$n_fit, P$items); fa_k <- cs_factorability(stats::cor(kmo_df), 120, names(kmo_df))
  ok(fa_a$kmo > 0.8 && fa_a$bartlett_p < 0.001 && fa_k$kmo < 0.5, "engine: KMO is high for the scale and below 0.5 for the constructed sparse matrix")
  # reversal
  Pr <- cs_prepare(lik_flip, list(items = names(lik_flip), reverse = c("q3", "q7"), scale_range = c(1, 7)))
  ok(all(Pr$X[, "q3"] == lik$q3) && all(Pr$X[, "q7"] == lik$q7), "engine: reversal with --scale-range 1,7 restores the original 1..7 coding exactly ((max + min) - x)")
  Po <- cs_prepare(lik_flip, list(items = names(lik_flip), reverse = c("q3"), scale_range = NULL))
  ok(all(Po$X[, "q3"] == lik$q3) && identical(Po$reverse_table$source, "observed range of the item"), "engine: observed-range reversal is recorded as such")
  # survey: unit weights reproduce the unweighted matrices; weights reproduce cov.wt
  Ps$data$one <- 1
  d1 <- build_design(Ps$data, weights = "one"); dom1 <- safe_domain(d1, complete_vars = Ps$ids)
  m1 <- cs_mat_weighted(dom1, Ps$ids, Ps$items, "one")
  ok(max(abs(m1$R - mat$R)) < 1e-10 && max(abs(m1$S - mat$S)) < 1e-10, "engine: unit design weights reproduce the unweighted covariance and correlation")
  ok(max(abs(mw$R - cw$cor)) < 1e-10, "engine: design-based correlation equals stats::cov.wt with the sampling weights")
  ok(mw$n_eff < n && mw$n_eff > 0.5 * n && abs(mw$n_eff - sum(svy_df$w)^2 / sum(svy_df$w^2)) < 1e-9, "engine: Kish effective sample size is below n for unequal weights")
  rw <- cs_reliability(mw, NULL, Ps$items, 0.05, mw$n_fit, g = 1, boot = 0, seed = 1)
  ok(is.finite(rw$alpha$raw) && identical(rw$engine, "own covariance formulas (design-based covariance)") && abs(rw$alpha$raw - rel$alpha$raw) < 0.05,
     "engine: weighted alpha comes from the design-based covariance matrix and is close to the unweighted one")
  ok(!any(vapply(list.files(SCRIPTS, pattern = "[.]R$", full.names = TRUE), function(f) any(grepl("[^\x01-\x7F]", readLines(f, warn = FALSE))), logical(1))),
     "engine: every .R file in scripts/ is ASCII only")
}

# ================================================ (A) one-factor scale ========
if (want("A")) {
  section("(A) one-factor scale: reliability and structure, EFA, bootstrap")
  ra <- run_engine(base("scale.csv", "a", ITEMS10, c("--labels", LAB10, "--efa", "--boot", "40")))
  ok(ra$status == 0, "(A) exits 0")
  al <- rel_row("a", "Cronbach's alpha (raw)")
  ok(nrow(al) == 1 && abs(al$estimate - 0.85) <= 0.05, sprintf("(A) alpha %.3f recovered within 0.85 +/- 0.05 by construction", al$estimate))
  ok(al$ci_low < al$estimate && al$estimate < al$ci_high && al$ci_method == "Feldt (F distribution)", "(A) alpha carries a Feldt interval around the estimate")
  ok(is.finite(al$ci_low_bootstrap) && al$ci_low_bootstrap < al$estimate && al$estimate < al$ci_high_bootstrap, "(A) the bootstrap interval is reported alongside")
  om <- rel_row("a", "McDonald's omega (total)")
  ok(nrow(om) == 1 && is.finite(om$ci_low) && abs(om$estimate - al$estimate) < 0.03, "(A) omega total with a bootstrap interval, close to alpha for tau-equivalent items")
  ok(nrow(rel_row("a", "McDonald's omega (hierarchical)")) == 0, "(A) one dimension: no separate hierarchical omega row")
  ok(abs(rel_row("a", "Split-half reliability (mean of all splits)")$estimate - al$estimate) < 0.01, "(A) split-half mean close to alpha")
  its <- rd(tb("a", "item_stats.csv"))
  ok(nrow(its) == 10 && all(its$r_drop >= 0.30) && !any(its$below_030) && all(c("alpha_if_deleted_raw", "alpha_if_deleted_std") %in% names(its)),
     "(A) item statistics: 10 items, all corrected item-total r >= 0.30, alpha-if-deleted columns present")
  ok(has(tb("a", "item_stats.md"), "Item 3") && !grepl("\\bq[0-9]+\\b", slurp(tb("a", "item_stats.md"))), "(A) item table uses labels, never the raw column names")
  cm <- slurp(tb("a", "correlation_matrix.md"))
  ok(grepl("0\\.[0-9]{2}\\*", cm) && grepl("Bonferroni", cm, fixed = TRUE), "(A) correlation matrix markdown: two decimals, significance markers, Bonferroni footnote")
  pairs <- rd(tb("a", "correlation_pairs.csv"))
  ok(nrow(pairs) == 45 && all(pairs$ci_low < pairs$r & pairs$r < pairs$ci_high) && all(abs(pairs$r) < 1), "(A) 45 pairwise correlations with Fisher intervals")
  eg <- rd(tb("a", "eigenvalues.csv"))
  ok(nrow(eg) == 10 && abs(sum(eg$eigenvalue) - 10) < 1e-6 && isTRUE(eg$retained[1]) && !isTRUE(eg$retained[2]) && sum(eg$retained) == 1,
     "(A) eigenvalue table: sums to 10, parallel analysis retains exactly the first component")
  ok(all(eg$parallel_95th_percentile > 0.5), "(A) the parallel-analysis threshold is reported for every component")
  fb <- rd(tb("a", "factorability.csv"))
  ok(fb$value[fb$measure == "Overall KMO"] > 0.8 && fb$p_value[fb$measure == "Bartlett chi-square"] < 0.001, "(A) KMO above 0.8 and Bartlett's test significant")
  fit <- rd(tb("a", "fit_comparison.csv"))
  ok(nrow(fit) == 2 && identical(fit$model, c("1-factor", "2-factor")) && fit$bic[1] < fit$bic[2], "(A) fit comparison: BIC prefers the one-factor model for one-factor data")
  ok(fit$rmsea[1] <= 0.05 && fit$tli[1] >= 0.95, "(A) the one-factor model fits well (RMSEA <= 0.05, TLI >= 0.95)")
  ok(diag_val("a", "common_axis_verdict") == "single_axis" && has(dr("a", "results.md"), "One common axis is supported."), "(A) verdict single_axis, stated in Results")
  res_a <- slurp(dr("a", "results.md"))
  ok(grepl("- Direction:", res_a, fixed = TRUE) && grepl("- Strength:", res_a, fixed = TRUE) && grepl("- Caveat:", res_a, fixed = TRUE),
     "(A) the conclusion is written in three parts: direction, strength, caveat")
  ok(grepl("does not show that a single underlying process causes", res_a, fixed = TRUE), "(A) the caveat refuses a causal reading of the common axis")
  ef <- rd(tb("a", "efa_loadings.csv"))
  ok(nrow(ef) == 10 && all(ef$F1 > 0.3) && all(abs(ef$communality + ef$uniqueness - 1) < 1e-6), "(A) one-factor EFA: ten loadings above 0.3, communality + uniqueness = 1")
  ok(png_ok(fg("a", "heatmap.png")) && png_ok(fg("a", "network.png")) && png_ok(fg("a", "scree.png")), "(A) heatmap, network and scree figures written")
  et <- rd(tb("a", "effect_table.csv"))
  ok(all(c("term", "analysis_id", "estimate", "ci_low", "ci_high", "n_unweighted", "design_df") %in% names(et)) && all(et$effect_type == "other") && all(et$n_unweighted == 300),
     "(A) effect table: canonical columns, effect_type other, N = 300")
  ok(all(c("alpha_raw", "alpha_std", "omega_total") %in% et$term) && !any(et$term %in% c("split_half_mean", "guttman_lambda6", "mean_inter_item_r")) &&
       sum(et$term == "pc_eigenvalue") == 10 && sum(et$term == "factor_ss_loadings") == 1,
     "(A) effect table: alpha and omega rows (those with intervals), one row per eigenvalue and per factor")
  ok(all(is.finite(et$ci_low[et$term %in% c("alpha_raw", "alpha_std", "omega_total")])), "(A) every reliability row in the effect table carries a finite interval")
  ok(abs(et$estimate[et$term == "alpha_raw"] - al$estimate) < 1e-10 && et$ci_low[et$term == "alpha_raw"] == al$ci_low, "(A) the effect-table alpha row equals the reliability table")
  val <- system2(RSCRIPT, c(shQuote(file.path(SHARED, "validate_effect_table_cli.R")), shQuote(tb("a", "effect_table.csv"))), stdout = TRUE, stderr = TRUE)
  ok(any(grepl('"ok":true', paste(val, collapse = ""), fixed = TRUE)), "(A) the shared effect-table validator accepts the table")
  q <- qcf("a")
  ok(nrow(q) == 17 && all(sprintf("CS-%02d", 1:17) %in% q$code) && all(nzchar(q$source)), "(A) QC report lists CS-01..CS-17, each with a source")
  ok(!any(q$triggered[q$code %in% c("CS-01", "CS-02", "CS-03", "CS-05", "CS-06", "CS-07", "CS-12", "CS-13", "CS-10")]), "(A) the scale-quality rules stay quiet on a clean one-factor scale")
  ok(!qc_trig("a", "CS-15"), "(A) CS-15 quiet when every item is labelled")
  m_a <- slurp(dr("a", "methods.md"))
  ok(grepl("tau-equivalence", m_a, fixed = TRUE) && grepl("psych::omega", m_a, fixed = TRUE) && grepl("Feldt", m_a, fixed = TRUE) && grepl("parallel analysis (Horn 1965)", m_a, fixed = TRUE),
     "(A) Methods names alpha's tau-equivalence assumption, omega, the Feldt interval and parallel analysis")
  ok(grepl("preferred coefficient when the items are not tau-equivalent", m_a, fixed = TRUE), "(A) Methods states that omega is preferred when items are not tau-equivalent")
  ok(grepl("40 resamples", m_a, fixed = TRUE) && grepl("Bonferroni-adjusted 95% interval over the 45 pairs", m_a, fixed = TRUE), "(A) Methods states the bootstrap size and the Bonferroni rule with the pair count")
  ok(grepl(sprintf("Cronbach's alpha was %.2f (95%% CI %.2f to %.2f", al$estimate, al$ci_low, al$ci_high), res_a, fixed = TRUE),
     "(A) Results quotes the fitted alpha and interval exactly as in the table")
  ok(!grepl("\\bq[0-9]+\\b", paste(m_a, res_a)) && !grepl("[A-Za-z]_[A-Za-z]", paste(m_a, res_a)), "(A) no raw column name or snake_case identifier in the drafts")
  ok(file.exists(file.path(p("a"), "provenance", "t_session_info.txt")) && file.exists(file.path(p("a"), "provenance", "t_resolved_spec.yml")) &&
       file.exists(file.path(p("a"), "provenance", "t_results.json")), "(A) provenance: session info, replayable spec, results JSON")
}

# ================================================ (B) two-domain panel ========
if (want("B")) {
  section("(B) two-domain biomarker panel: parallel analysis must return 2")
  rb <- run_engine(base("panel.csv", "b", "all-numeric", c("--labels", LABP, "--efa", "--boot", "0")))
  ok(rb$status == 0, "(B) --items all-numeric and exit 0")
  eb <- rd(tb("b", "eigenvalues.csv"))
  ok(sum(eb$retained) == 2 && isTRUE(eb$retained[2]) && !isTRUE(eb$retained[3]), "(B) parallel analysis retains exactly 2 components")
  ok(eb$eigenvalue[1] > 3.5 && eb$eigenvalue[2] > 2.5 && eb$eigenvalue[3] < 1, "(B) eigenvalues near the population values 3.9, 2.9, then below 1")
  ok(diag_val("b", "common_axis_verdict") == "multiple_domains" && has(dr("b", "results.md"), "Several distinct domains are supported."), "(B) verdict multiple_domains, stated in Results")
  fb2 <- rd(tb("b", "fit_comparison.csv"))
  ok(fb2$bic[2] < fb2$bic[1] - 10 && fb2$rmsea[1] > 0.1 && fb2$rmsea[2] < 0.05, "(B) the 2-factor model beats the one-factor model by more than 10 BIC points; one factor fits badly")
  pl <- rd(tb("b", "pca_loadings.csv"))
  ok(length(unique(pl$domain[1:5])) == 1 && length(unique(pl$domain[6:10])) == 1 && pl$domain[1] != pl$domain[6], "(B) varimax-rotated components recover the 5 + 5 domains")
  ok(all(c("PC1", "PC2", "RC1", "RC2") %in% names(pl)), "(B) PCA table carries unrotated and varimax-rotated loadings")
  ef <- rd(tb("b", "efa_loadings.csv"))
  big <- apply(abs(as.matrix(ef[, c("F1", "F2")])), 1, which.max)
  ok(length(unique(big[1:5])) == 1 && length(unique(big[6:10])) == 1 && big[1] != big[6], "(B) oblimin EFA assigns each item to the correct domain factor")
  phi <- rd(tb("b", "efa_factor_correlations.csv"))
  ok(nrow(phi) == 2 && abs(phi$F2[1]) < 0.5, "(B) oblique factors are only weakly correlated, as simulated")
  om <- rel_row("b", "McDonald's omega (hierarchical)")
  ok(nrow(om) == 1 && om$estimate < 0.5 && rel_row("b", "McDonald's omega (total)")$estimate > rel_row("b", "Cronbach's alpha (raw)")$estimate + 0.03,
     "(B) hierarchical omega is low and omega total exceeds alpha for a multidimensional set")
  ok(qc_trig("b", "CS-12") && has(dr("b", "results.md"), "do not form a single scale"), "(B) CS-12 flags that a single alpha mixes domains, and Results says so")
  ok(is.na(rd(tb("b", "reliability.csv"))$ci_low[rd(tb("b", "reliability.csv"))$coefficient == "McDonald's omega (total)"]), "(B) --boot 0: no omega interval is invented")
  cmb <- rd(tb("b", "correlation_matrix.csv"))
  ok(length(unique(substr(cmb$item[1:5], 1, 5))) == 1 && length(unique(substr(cmb$item[6:10], 1, 5))) == 1, "(B) heatmap order (hierarchical clustering) groups the two domains together")
  pp <- rd(tb("b", "partial_pairs.csv"))
  within <- substr(pp$item1, 1, 5) == substr(pp$item2, 1, 5)
  ok(stats::median(abs(pp$partial_r[within])) > 2 * stats::median(abs(pp$partial_r[!within])), "(B) partial correlations are stronger within than between domains")
  ok(has(dr("b", "results.md"), "Variables in different domains were weakly related") && has(dr("b", "results.md"), "- Caveat: The domains are defined by the largest loading"),
     "(B) Results gives the within/between contrast and the domain caveat")
  ok(grepl("ALT", slurp(tb("b", "correlation_matrix.md")), fixed = TRUE) && !grepl("liver1", slurp(dr("b", "results.md")), fixed = TRUE), "(B) labels (ALT, ...) reach the tables and drafts, raw names do not")
  ok(png_ok(fg("b", "network.png")), "(B) network figure written")
}

# ============================== (C) Spearman, given order, structure only =====
if (want("C")) {
  section("(C) Spearman correlations, --order given, structure route only")
  rc <- run_engine(base("panel.csv", "c", "all-numeric", c("--labels", LABP, "--mode", "structure", "--method", "spearman", "--order", "given", "--pa-iter", "30")))
  ok(rc$status == 0, "(C) exits 0")
  ok(has(tb("c", "correlation_matrix.md"), "Spearman correlation matrix") && has(dr("c", "methods.md"), "Spearman rank correlations"), "(C) tables and Methods say Spearman")
  cmc <- rd(tb("c", "correlation_matrix.csv"))
  ok(identical(cmc$item, names(panel_df)), "(C) --order given keeps the supplied item order")
  ok(!file.exists(tb("c", "reliability.csv")) && !file.exists(tb("c", "item_stats.csv")), "(C) structure mode writes no reliability tables")
  sp <- stats::cor(panel_df$liver1, panel_df$liver2, method = "spearman")
  pc_ <- rd(tb("c", "correlation_pairs.csv")); r12 <- pc_$r[pc_$item1 == "liver1" & pc_$item2 == "liver2"]
  ok(abs(r12 - sp) < 1e-10, "(C) the Spearman coefficient equals stats::cor(method = 'spearman')")
  ok(!any(et_get("c", "alpha_raw")$term == "alpha_raw") && sum(rd(tb("c", "effect_table.csv"))$term == "pc_eigenvalue") == 10, "(C) effect table: eigenvalue rows only")
}

# ============================== (D) missing data: listwise versus pairwise ====
if (want("D")) {
  section("(D) missing data: listwise (CS-04) versus pairwise")
  rd1 <- run_engine(base("panel_na.csv", "d1", "all-numeric", c("--labels", LABP, "--mode", "structure", "--pa-iter", "30")))
  ok(rd1$status == 0 && qc_trig("d1", "CS-04"), "(D) listwise: more than 10% of the rows dropped triggers CS-04")
  n_cc <- sum(stats::complete.cases(panel_na))
  ok(has(dr("d1", "methods.md"), "complete-case approach") && has(dr("d1", "methods.md"), sprintf("of %d participants excluded", n)), "(D) Methods states the listwise exclusion count")
  ok(as.integer(diag_val("d1", "n_used")) == n_cc, sprintf("(D) the analysed N (%d) equals the number of complete rows", n_cc))
  rd2 <- run_engine(base("panel_na.csv", "d2", "all-numeric", c("--labels", LABP, "--mode", "structure", "--missing", "pairwise", "--pa-iter", "30")))
  ok(rd2$status == 0 && !qc_trig("d2", "CS-04"), "(D) pairwise: exits 0 and CS-04 stays quiet")
  pw <- rd(tb("d2", "correlation_pairs.csv"))
  ok(min(pw$n) < max(pw$n) && min(pw$n) > n_cc && all(pw$n <= n), "(D) pairwise: the number of observations varies by pair and exceeds the complete-case count")
  ok(has(dr("d2", "methods.md"), "pairwise deletion"), "(D) Methods names pairwise deletion")
  r12 <- pw$r[pw$item1 == "liver1" & pw$item2 == "liver2"]
  ok(abs(r12 - stats::cor(panel_na$liver1, panel_na$liver2, use = "pairwise.complete.obs")) < 1e-10, "(D) pairwise correlation equals stats::cor(use = 'pairwise.complete.obs')")
}

# ====================================== (R) reverse-scored items ==============
if (want("R")) {
  section("(R) reversed items: never automatic, rule disclosed")
  rr0 <- run_engine(base("likert_flipped.csv", "r0", ITEMS10, c("--mode", "reliability", "--boot", "0")))
  ok(rr0$status == 0 && qc_trig("r0", "CS-05"), "(R) unreversed keying: CS-05 fires")
  m5 <- qcf("r0")$message[qcf("r0")$code == "CS-05"]
  ok(grepl("Q3", m5, fixed = TRUE) && grepl("Q7", m5, fixed = TRUE) && !grepl("Q1,", m5, fixed = TRUE), "(R) CS-05 names exactly the two flipped items")
  a_bad <- rel_row("r0", "Cronbach's alpha (raw)")$estimate
  rr1 <- run_engine(base("likert_flipped.csv", "r1", ITEMS10, c("--mode", "reliability", "--boot", "0", "--reverse-items", "q3,q7", "--scale-range", "1,7")))
  a_fix <- rel_row("r1", "Cronbach's alpha (raw)")$estimate
  a_orig <- suppressMessages(suppressWarnings(psych::alpha(lik, check.keys = FALSE)))$total$raw_alpha
  ok(rr1$status == 0 && a_bad < a_orig - 0.1, sprintf("(R) the flipped data without --reverse-items depress alpha (%.2f versus %.2f)", a_bad, a_orig))
  ok(abs(a_fix - a_orig) < 1e-10, "(R) reversing q3 and q7 with --scale-range 1,7 reproduces the original alpha exactly")
  it1 <- rd(tb("r1", "item_stats.csv"))
  ok(identical(it1$reversed, c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE)) && abs(it1$mean[3] - mean(lik$q3)) < 1e-9 && abs(it1$mean[7] - mean(lik$q7)) < 1e-9,
     "(R) item table flags exactly the reversed items and their means return to the original coding")
  ok(!qc_trig("r1", "CS-05") && qc_trig("r1", "CS-16") && grepl("declared with --scale-range", qcf("r1")$message[qcf("r1")$code == "CS-16"], fixed = TRUE), "(R) CS-16 discloses the declared-range reversal; CS-05 is quiet")
  ok(has(dr("r1", "methods.md"), "(maximum + minimum) minus the observed value") && has(dr("r1", "methods.md"), "declared scale range (1 to 7)"), "(R) Methods states the (max + min) - x rule and the declared range")
  rr2 <- run_engine(base("likert_flipped.csv", "r2", ITEMS10, c("--mode", "reliability", "--boot", "0", "--reverse-items", "q3,q7")))
  ok(rr2$status == 0 && grepl("observed range", qcf("r2")$message[qcf("r2")$code == "CS-16"], fixed = TRUE) && has(dr("r2", "methods.md"), "observed range of each item"),
     "(R) without --scale-range the observed range is used and both CS-16 and Methods say so")
  ok(abs(rel_row("r2", "Cronbach's alpha (raw)")$estimate - a_orig) < 1e-10, "(R) the observed-range rule reproduces alpha too (a constant shift does not change alpha)")
  ok(qc_trig("r0", "CS-15") && has(tb("r0", "item_stats.md"), "Q3"), "(R) no --labels: CS-15 warns and the fallback label is a tidied name")
}

# ================================================= (F) KMO gate ===============
if (want("F")) {
  section("(F) CS-03: KMO below 0.5 blocks an EFA")
  rf1 <- run_engine(base("kmo.csv", "f1", "all-numeric", c("--mode", "structure", "--efa", "--pa-iter", "30")))
  ok(rf1$status != 0 && grepl("MS_QC_BLOCKED", rf1$text, fixed = TRUE) && grepl("CS-03", rf1$text, fixed = TRUE), "(F) --efa with KMO < 0.5: refused MS_QC_BLOCKED naming CS-03")
  ok(no_science(p("f1")) && file.exists(file.path(p("f1"), "qc", "t_qc.csv")) && isTRUE(qc_trig("f1", "CS-03")), "(F) refusal writes only the QC record, no tables or drafts")
  rf2 <- run_engine(base("kmo.csv", "f2", "all-numeric", c("--mode", "structure", "--efa", "--force", "--pa-iter", "30")))
  ok(rf2$status == 0 && qc_trig("f2", "CS-03") && file.exists(tb("f2", "efa_loadings.csv")), "(F) --force runs the EFA and records CS-03 as a warning")
  ok(has(file.path(p("f2"), "qc", "t_qc.md"), "run was forced"), "(F) the QC record states that the run was forced")
  rf3 <- run_engine(base("kmo.csv", "f3", "all-numeric", c("--mode", "structure", "--pa-iter", "30")))
  ok(rf3$status == 0 && qc_trig("f3", "CS-03") && !file.exists(tb("f3", "efa_loadings.csv")), "(F) without --efa a low KMO only warns")
}

# ============================================= (G) survey-weighted ============
if (want("G")) {
  section("(G) complex survey design: design-based point estimates")
  rg <- run_engine(base("survey.csv", "g", ITEMS10, c("--labels", LAB10, "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu", "--boot", "0", "--pa-iter", "30")))
  ok(rg$status == 0, "(G) exits 0")
  eg <- rd(tb("g", "effect_table.csv"))
  ok(all(eg$weighted == TRUE), "(G) every effect-table row is flagged weighted")
  ag <- rel_row("g", "Cronbach's alpha (raw)")
  Sw <- as.matrix(survey::svyvar(~q1 + q2 + q3 + q4 + q5 + q6 + q7 + q8 + q9 + q10, dw)); Sw <- (Sw + t(Sw)) / 2
  a_ref <- 10 / 9 * (1 - sum(diag(Sw)) / sum(Sw))
  ok(abs(ag$estimate - a_ref) < 1e-8, "(G) alpha equals the formula applied to survey::svyvar() of the same design")
  cg <- rd(tb("g", "correlation_pairs.csv")); r12 <- cg$r[cg$item1 == "q1" & cg$item2 == "q2"]
  ok(abs(r12 - cw$cor[1, 2]) < 1e-8, "(G) the correlation equals the weighted cov.wt correlation")
  ok(all(cg$n < n + 1) && abs(cg$n[1] - mw$n_eff) < 1e-6, "(G) interval widths use the Kish effective sample size, not N")
  ok(qc_trig("g", "CS-11") && grepl("not design-based", qcf("g")$message[qcf("g")$code == "CS-11"], fixed = TRUE), "(G) CS-11 states that the intervals are not design-based")
  ok(has(dr("g", "methods.md"), "complex survey design") && has(dr("g", "methods.md"), "only the point estimates are design-based"), "(G) Methods carries the survey statement and the interval caveat")
  ok(has(dr("g", "results.md"), "approximate and not design-based"), "(G) Results repeats the caveat")
  ok(!qc_trig("g", "CS-14") && grepl("cannot take design weights", qcf("g")$message[qcf("g")$code == "CS-14"], fixed = TRUE), "(G) the second alpha engine is declared unavailable under weights, not flagged as a disagreement")
  ok(is.na(rel_row("g", "McDonald's omega (total)")$ci_low), "(G) no bootstrap interval is invented under a design")
  ok(diag_val("g", "n_for_fit") == as.character(round(mw$n_eff)), "(G) the factor routines use the effective sample size")
  rg1 <- run_engine(base("survey.csv", "g1", ITEMS10, c("--weights", "w", "--svy-strata", "strat", "--method", "spearman")))
  ok(rg1$status != 0 && grepl("MS_SURVEY_INCOMPLETE", rg1$text, fixed = TRUE), "(G) two of three survey flags: MS_SURVEY_INCOMPLETE")
  rg2 <- run_engine(base("survey.csv", "g2", ITEMS10, c("--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu", "--method", "spearman")))
  ok(rg2$status != 0 && grepl("MS_NOT_IMPLEMENTED", rg2$text, fixed = TRUE) && no_science(p("g2")), "(G) Spearman under a design: MS_NOT_IMPLEMENTED, no scientific artifact")
  rg3 <- run_engine(base("survey.csv", "g3", ITEMS10, c("--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu", "--missing", "pairwise")))
  ok(rg3$status != 0 && grepl("MS_NOT_IMPLEMENTED", rg3$text, fixed = TRUE), "(G) pairwise deletion under a design: MS_NOT_IMPLEMENTED")
}

# ======================================= (I) item-quality rules ===============
if (want("I")) {
  section("(I) item-quality rules: CS-01, CS-02, CS-08, CS-09, CS-13")
  ri1 <- run_engine(base("redundant.csv", "i1", "all-numeric", c("--mode", "reliability", "--boot", "0")))
  ok(ri1$status == 0 && qc_trig("i1", "CS-02") && qc_trig("i1", "CS-13"), "(I) very high alpha triggers CS-02 and a near-duplicate pair triggers CS-13")
  ok(grepl("Q1 / Q11", qcf("i1")$message[qcf("i1")$code == "CS-13"], fixed = TRUE), "(I) CS-13 names the duplicated pair")
  ok(has(dr("i1", "results.md"), "Alpha above 0.95 suggests that some items repeat one another."), "(I) Results carries the redundancy sentence")
  ok(nrow(rd(tb("i1", "item_stats.csv"))) == 11, "(I) no item was dropped automatically (11 items reported)")
  ri2 <- run_engine(base("ordinal.csv", "i2", "all-numeric", c("--mode", "reliability", "--boot", "0")))
  ok(ri2$status == 0 && qc_trig("i2", "CS-01") && qc_trig("i2", "CS-08") && qc_trig("i2", "CS-09"), "(I) a noise item, four-category items and n = 60 trigger CS-01, CS-08 and CS-09")
  ok(grepl("Noise", qcf("i2")$message[qcf("i2")$code == "CS-01"], fixed = TRUE), "(I) CS-01 names the weak item")
  it <- rd(tb("i2", "item_stats.csv"))
  ok(nrow(it) == 9 && it$below_030[it$item == "noise"], "(I) the weak item stays in the table, flagged, never dropped")
  ok(has(dr("i2", "results.md"), "no item was removed"), "(I) Results says that no item was removed")
}

# ================================================ (S) reproducibility =========
if (want("S")) {
  section("(S) seeds and replay")
  s1 <- run_engine(base("scale.csv", "s1", ITEMS10, c("--mode", "reliability", "--boot", "30", "--seed", "7", "--labels", LAB10)))
  s2 <- run_engine(base("scale.csv", "s2", ITEMS10, c("--mode", "reliability", "--boot", "30", "--seed", "7", "--labels", LAB10)))
  s3 <- run_engine(base("scale.csv", "s3", ITEMS10, c("--mode", "reliability", "--boot", "30", "--seed", "8", "--alpha-ci", "bootstrap", "--labels", LAB10)))
  b1 <- rel_row("s1", "McDonald's omega (total)"); b2 <- rel_row("s2", "McDonald's omega (total)"); b3 <- rel_row("s3", "McDonald's omega (total)")
  ok(s1$status == 0 && s2$status == 0 && identical(b1$ci_low, b2$ci_low) && identical(b1$ci_high, b2$ci_high), "(S) bootstrap intervals reproduce under the same --seed")
  ok(b1$ci_low != b3$ci_low, "(S) a different --seed gives a different bootstrap interval")
  ok(identical(rel_row("s1", "Cronbach's alpha (raw)")$estimate, rel_row("s3", "Cronbach's alpha (raw)")$estimate), "(S) point estimates do not depend on the seed")
  r4 <- rel_row("s3", "Cronbach's alpha (raw)")
  ok(s3$status == 0 && r4$ci_low == r4$ci_low_bootstrap && grepl("percentile bootstrap", r4$ci_method, fixed = TRUE), "(S) --alpha-ci bootstrap puts the bootstrap interval behind the headline alpha")
  rp <- run_engine(c("--spec", file.path(p("a"), "provenance", "t_resolved_spec.yml"), "--outdir", p("a_replay")))
  ok(rp$status == 0, "(S) --spec replay of the resolved spec exits 0")
  e1 <- rd(tb("a", "effect_table.csv")); e2 <- rd(file.path(p("a_replay"), "tables", "t_effect_table.csv"))
  ok(nrow(e1) == nrow(e2) && isTRUE(all.equal(e1$estimate, e2$estimate, tolerance = 1e-10)) && isTRUE(all.equal(e1$ci_low, e2$ci_low, tolerance = 1e-10)),
     "(S) replay reproduces every estimate and interval")
}

# ====================================== (N) overrides: groups and factors =====
if (want("N")) {
  section("(N) --omega-groups and --n-factors overrides")
  rn1 <- run_engine(base("scale.csv", "n1", ITEMS10, c("--mode", "reliability", "--boot", "0", "--omega-groups", "2", "--labels", LAB10)))
  ok(rn1$status == 0 && nrow(rel_row("n1", "McDonald's omega (hierarchical)")) == 1, "(N) --omega-groups 2 yields a hierarchical omega row on a one-factor scale")
  ok(has(dr("n1", "methods.md"), "2 group factors") && has(dr("n1", "methods.md"), "set by the investigators"), "(N) Methods states the group-factor count and that the investigators set it")
  rn2 <- run_engine(base("panel.csv", "n2", "all-numeric", c("--mode", "structure", "--n-factors", "3", "--efa", "--rotation", "varimax", "--pa-iter", "30", "--labels", LABP)))
  ok(rn2$status == 0 && sum(rd(tb("n2", "eigenvalues.csv"))$retained) == 2, "(N) --n-factors 3: parallel analysis still reports its own 2 retained components")
  ef3 <- rd(tb("n2", "efa_loadings.csv"))
  ok(all(c("F1", "F2", "F3") %in% names(ef3)) && sum(et_get("n2", "factor_ss_loadings")$term == "factor_ss_loadings") == 3, "(N) the EFA and the effect table carry three factors")
  ok(has(dr("n2", "methods.md"), "fixed at 3 by the investigators") && has(dr("n2", "methods.md"), "with 3 factors"), "(N) Methods states that the investigators fixed the factor count")
  ok(!grepl("--", slurp(dr("n2", "methods.md")), fixed = TRUE) && !grepl("--", slurp(dr("n1", "methods.md")), fixed = TRUE), "(N) no command-line flag leaks into the drafted Methods")
  rn3 <- run_engine(base("scale.csv", "n3", ITEMS10, c("--n-factors", "10")))
  ok(rn3$status != 0 && grepl("MS_INVALID_PARAMETER", rn3$text, fixed = TRUE) && no_science(p("n3")), "(N) --n-factors not smaller than the item count is refused")
}

# ================================================ refusals ====================
if (want("H")) {
  section("refusals and typed dependency paths")
  h1 <- run_engine(base("scale.csv", "h1", "q1,q2"))
  ok(h1$status != 0 && grepl("MS_INVALID_PARAMETER", h1$text, fixed = TRUE) && grepl("three", h1$text, fixed = TRUE) && no_science(p("h1")), "fewer than three items: MS_INVALID_PARAMETER, no artifact")
  h2 <- run_engine(base("scale.csv", "h2", "q1,q2,nope"))
  ok(h2$status != 0 && grepl("MS_MISSING_COLUMNS", h2$text, fixed = TRUE) && grepl("nope", h2$text, fixed = TRUE), "an unknown item column: MS_MISSING_COLUMNS naming it")
  h3 <- run_engine(base("edge.csv", "h3", "q1,q2,const"))
  ok(h3$status != 0 && grepl("single distinct value", h3$text, fixed = TRUE), "a constant item is refused by name")
  h4 <- run_engine(base("edge.csv", "h4", "q1,q2,txt"))
  ok(h4$status != 0 && grepl("non-numeric", h4$text, fixed = TRUE), "a non-numeric item is refused by name")
  h5 <- run_engine(base("scale.csv", "h5", ITEMS10, c("--bogus", "1")))
  ok(h5$status != 0 && grepl("unknown flag", h5$text, fixed = TRUE), "an unknown flag is refused")
  h6 <- run_engine(base("scale.csv", "h6", ITEMS10, c("--mode", "both", "--mode", "structure")))
  ok(h6$status != 0 && grepl("more than once", h6$text, fixed = TRUE), "a repeated flag is a typed parse refusal")
  h7 <- run_engine(base("scale.csv", "h7", ITEMS10, c("--mode", "reliability", "--efa")))
  ok(h7$status != 0 && grepl("MS_INVALID_PARAMETER", h7$text, fixed = TRUE) && grepl("structure", h7$text, fixed = TRUE), "--efa with --mode reliability is refused")
  h8 <- run_engine(base("scale.csv", "h8", ITEMS10, c("--reverse-items", "q99")))
  ok(h8$status != 0 && grepl("q99", h8$text, fixed = TRUE), "--reverse-items naming a column outside --items is refused")
  h9 <- run_engine(base("scale.csv", "h9", ITEMS10, c("--alpha-ci", "bootstrap", "--boot", "0")))
  ok(h9$status != 0 && grepl("--boot", h9$text, fixed = TRUE), "--alpha-ci bootstrap with --boot 0 is refused")
  h10 <- run_engine(base("scale.csv", "h10", ITEMS10), sim_missing = "psych")
  ok(h10$status != 0 && grepl("MS_MISSING_PACKAGE", h10$text, fixed = TRUE) && no_science(p("h10")) && !dir.exists(file.path(p("h10"), "tables")),
     "psych missing: typed MS_MISSING_PACKAGE refusal and no scientific artifact")
  h11 <- run_engine(base("panel.csv", "h11", "all-numeric", c("--mode", "structure", "--efa")), sim_missing = "GPArotation")
  ok(h11$status != 0 && grepl("MS_MISSING_PACKAGE", h11$text, fixed = TRUE) && grepl("GPArotation", h11$text, fixed = TRUE) && no_science(p("h11")),
     "GPArotation missing + oblimin EFA: typed MS_MISSING_PACKAGE refusal")
  h12 <- run_engine(base("panel.csv", "h12", "all-numeric", c("--mode", "structure", "--efa", "--rotation", "varimax", "--pa-iter", "30")), sim_missing = "GPArotation")
  ok(h12$status == 0 && file.exists(tb("h12", "efa_loadings.csv")), "GPArotation missing + varimax EFA still runs (the oblique package is not needed)")
  hh <- run_engine(c("--help"))
  ok(hh$status == 0 && grepl("--reverse-items", hh$text, fixed = TRUE) && grepl("--fa-method", hh$text, fixed = TRUE) && grepl("--order", hh$text, fixed = TRUE) &&
       grepl("--svy-psu", hh$text, fixed = TRUE), "--help exits 0 and documents the flags")
}

# ---------------------------------------------------------------- Rplots -----
section("graphics device hygiene")
ok(!file.exists("Rplots.pdf") && !file.exists(file.path(START_WD, "Rplots.pdf")) && !file.exists(file.path(WS, "Rplots.pdf")),
   "no Rplots.pdf was left behind")

cat(sprintf("\nPASS %d / FAIL %d\n", PASS, FAIL))
if (FAIL > 0) { cat("Failures:\n"); cat(paste0("  - ", FAILURES, collapse = "\n"), "\n"); quit(status = 1) }
quit(status = 0)

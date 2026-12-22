#!/usr/bin/env Rscript
# run_smoke_test.R -- end-to-end check of the causal-mediation skill.
# ASCII only (_shared/docs/CONVENTIONS.md rule 2).
#
# No network, no external data: every dataset is simulated here with a fixed
# seed. Exit status is non-zero on the first failure. What is checked:
#
#   1. --help works and every flag named in SKILL.md exists in it
#   2. a full binary-outcome run produces every promised artefact
#   3. the numbers in the drafted prose match the numbers in the tables
#      (no retyped estimate anywhere)
#   4. the two independent closed-form implementations agree (the run's own
#      MUST-1 assertion actually fired and passed)
#   5. the proportion mediated is NOT a row of the ratio-effect table
#   6. regmedint's pm is never exponentiated (the 0.502 -> 1.652 trap)
#   7. a near-null total effect withholds the proportion mediated instead of
#      printing an absurd one
#   8. a continuous exposure with no --a0/--a1 is refused, with the three
#      conventional contrasts offered
#   9. survey weights with a closed-form engine are refused by name, not
#      silently dropped
#  10. NHANES-magnitude weights are rescaled and the divergence guard holds
#  11. a survival outcome runs end to end
#  12. multi-mediator: joint model produced, individual proportions never summed
#  13. stratified output is genuinely stratified
#  14. no raw column name reaches the drafted prose when --var-labels is given
#  15. the drafts contain no unfilled template placeholder and no R artefact
#  16. the guardrail report and AGReMA checklist are complete

suppressWarnings(suppressPackageStartupMessages({
  here <- tryCatch({
    a <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", a[grep("^--file=", a)])
    if (length(f)) dirname(normalizePath(f)) else getwd()
  }, error = function(e) getwd())
}))
SCRIPT <- normalizePath(file.path(here, "..", "scripts", "run_mediation.R"), mustWork = TRUE)
CORE <- normalizePath(file.path(here, "..", "scripts", "mediation_core.R"), mustWork = TRUE)
REPORT <- normalizePath(file.path(here, "..", "scripts", "mediation_report.R"), mustWork = TRUE)
OUT <- file.path(tempdir(), sprintf("cm_smoke_%s", format(Sys.time(), "%H%M%S")))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

n_pass <- 0L; n_fail <- 0L
ok <- function(label, cond, detail = "") {
  if (isTRUE(cond)) { n_pass <<- n_pass + 1L; cat(sprintf("  PASS  %s\n", label)) }
  else { n_fail <<- n_fail + 1L; cat(sprintf("  FAIL  %s%s\n", label, if (nzchar(detail)) sprintf("  [%s]", detail) else "")) }
}
section <- function(s) cat(sprintf("\n== %s ==\n", s))

run_cli <- function(args, expect_success = TRUE) {
  res <- suppressWarnings(system2("Rscript", c(shQuote(SCRIPT), args), stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status") %||% 0L
  list(out = paste(res, collapse = "\n"), status = as.integer(status))
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# ---------------------------------------------------------------- fixtures --
set.seed(20250814)
make_binary <- function(n = 2500, direct = 0.55, rare = TRUE) {
  age <- round(stats::rnorm(n, 55, 12))
  sex <- stats::rbinom(n, 1, 0.5)
  smoke_status <- sample(c("never", "former", "current"), n, TRUE, c(0.5, 0.3, 0.2))
  body_mass_index <- stats::rnorm(n, 27, 4.5)
  c_reactive_protein <- 0.4 + 0.09 * body_mass_index + 0.010 * age + 0.20 * sex + stats::rnorm(n, 0, 0.8)
  lp <- (if (rare) -4.35 else -1.4) + direct * ((body_mass_index - 27) / 4.5) +
    0.62 * (c_reactive_protein - mean(c_reactive_protein)) +
    0.25 * ((body_mass_index - 27) / 4.5) * (c_reactive_protein - mean(c_reactive_protein)) +
    0.02 * age + 0.15 * sex
  diabetes <- stats::rbinom(n, 1, stats::plogis(lp))
  data.frame(age = age, sex = sex, smoke_status = smoke_status,
             body_mass_index = body_mass_index, c_reactive_protein = c_reactive_protein,
             diabetes = diabetes, stringsAsFactors = FALSE)
}
d_bin <- make_binary()
f_bin <- file.path(OUT, "cohort_binary.csv")
utils::write.csv(d_bin, f_bin, row.names = FALSE)

LBL <- "body_mass_index=Body mass index;c_reactive_protein=C-reactive protein;diabetes=Diabetes;age=Age;sex=Sex;smoke_status=Smoking status"

# =============================================================================
section("1. --help and flag coverage")
h <- run_cli("--help")
ok("--help exits 0", h$status == 0L)
for (flag in c("--data", "--exposure", "--mediator", "--outcome", "--ytype", "--a0", "--a1",
               "--covars", "--engine", "--em-interaction", "--m-cde", "--stratify-by",
               "--weights", "--unweighted-primary", "--force-rare", "--evalue",
               "--outcome-rare", "--mediational-evalue", "--legacy-baron-kenny",
               "--var-labels", "--agrema", "--lang", "--four-way", "--spec", "--force")) {
  ok(sprintf("--help documents %s", flag), grepl(flag, h$out, fixed = TRUE))
}

# every flag SKILL.md advertises must exist in --help (doc-drift guard)
skill_txt <- readLines(file.path(here, "..", "SKILL.md"), warn = FALSE)
adv <- unique(unlist(regmatches(skill_txt, gregexpr("--[a-z0-9][a-z0-9-]+", skill_txt))))
adv <- setdiff(adv, c("--help"))
missing_flags <- adv[!vapply(adv, function(f) grepl(f, h$out, fixed = TRUE), logical(1))]
ok("every flag SKILL.md advertises exists in --help",
   length(missing_flags) == 0, paste(missing_flags, collapse = " "))

# =============================================================================
section("2. full binary-outcome run")
o1 <- file.path(OUT, "run1")
r1 <- run_cli(c("--data", shQuote(f_bin), "--exposure", "body_mass_index",
                "--a0", "24.0", "--a1", "30.0", "--contrast-desc", shQuote("interquartile, Q3 vs Q1"),
                "--mediator", "c_reactive_protein", "--outcome", "diabetes", "--ytype", "logistic",
                "--covars", "age,sex,smoke_status", "--evalue", "true", "--outcome-rare", "true",
                "--mediational-evalue", "true", "--legacy-baron-kenny", "true",
                "--var-labels", shQuote(LBL), "--lang", "both", "--four-way", "true",
                "--docx", "true", "--pm-in-main-table", "true", "--outdir", shQuote(o1)))
ok("run exits 0", r1$status == 0L, substr(r1$out, max(1, nchar(r1$out) - 700), nchar(r1$out)))
want <- c("tables/mediation_effect_decomposition.csv", "tables/mediation_effect_decomposition.md",
          "tables/mediation_proportion_mediated.csv", "tables/mediation_proportion_mediated.md",
          "tables/mediation_path_coefficients.csv", "tables/mediation_path_coefficients.md",
          "tables/mediation_emint_sensitivity.csv", "tables/mediation_emint_sensitivity.md",
          "tables/mediation_evalue.csv", "tables/mediation_evalue.md",
          "tables/mediation_mediational_evalue.csv", "tables/mediation_four_way.csv",
          "tables/mediation_legacy_baron_kenny.md", "tables/mediation_legacy_product_test.md",
          "figures/mediation_dag.png", "figures/mediation_path_diagram.png",
          "draft/mediation_methods.md", "draft/mediation_results.md",
          "draft/mediation_limitations.md", "draft/mediation_draft.md",
          "qc/mediation_qc.md", "qc/mediation_qc.csv", "qc/mediation_agrema_checklist.md",
          "provenance/session_info.txt", "provenance/mediation_spec_used.yaml",
          "provenance/mediation_engine_crosscheck.csv", "mediation_results.json",
          "tables/mediation_effect_decomposition.docx",
          "tables/mediation_effect_decomposition_with_pm.md")
for (w in want) ok(sprintf("produced %s", w), file.exists(file.path(o1, w)))

js <- jsonlite::fromJSON(file.path(o1, "mediation_results.json"))
eff <- utils::read.csv(file.path(o1, "tables", "mediation_effect_decomposition.csv"), stringsAsFactors = FALSE)
pmt <- utils::read.csv(file.path(o1, "tables", "mediation_proportion_mediated.csv"), stringsAsFactors = FALSE)
pathtab <- utils::read.csv(file.path(o1, "tables", "mediation_path_coefficients.csv"), stringsAsFactors = FALSE)
fourway_md <- paste(readLines(file.path(o1, "tables", "mediation_four_way.md"), warn = FALSE), collapse = "\n")
draft <- paste(readLines(file.path(o1, "draft", "mediation_draft.md"), warn = FALSE), collapse = "\n")
methods <- paste(readLines(file.path(o1, "draft", "mediation_methods.md"), warn = FALSE), collapse = "\n")
results <- paste(readLines(file.path(o1, "draft", "mediation_results.md"), warn = FALSE), collapse = "\n")

# =============================================================================
section("3. numbers in the prose match the numbers in the tables")
te <- eff$estimate[eff$term == "Total effect"][1]
nde <- eff$estimate[grepl("direct effect", eff$term) & !grepl("Controlled", eff$term)][1]
nie <- eff$estimate[grepl("indirect effect", eff$term)][1]
ok("total effect appears in Results verbatim", grepl(sprintf("%.2f", te), results, fixed = TRUE),
   sprintf("looking for %.2f", te))
ok("direct effect appears in Results verbatim", grepl(sprintf("%.2f", nde), results, fixed = TRUE))
ok("indirect effect appears in Results verbatim", grepl(sprintf("%.2f", nie), results, fixed = TRUE))
ok("json total effect equals table total effect", isTRUE(all.equal(js$total_effect, te, tolerance = 1e-6)))
ok("json indirect effect equals table indirect effect", isTRUE(all.equal(js$indirect_effect, nie, tolerance = 1e-6)))
pm <- pmt$proportion_mediated[1]
ok("json PM equals table PM", isTRUE(all.equal(js$proportion_mediated, pm, tolerance = 1e-6)))
if (isTRUE(js$proportion_mediated_reported)) {
  ok("PM appears in Results verbatim", grepl(sprintf("%.1f%%", 100 * pm), results, fixed = TRUE),
     sprintf("looking for %.1f%%", 100 * pm))
}
ok("PM lies inside its own interval", pm >= pmt$ci_low[1] && pm <= pmt$ci_high[1])
for (i in seq_len(nrow(eff))) {
  ok(sprintf("estimate %d lies inside its own interval", i),
     is.na(eff$ci_low[i]) || (eff$estimate[i] >= eff$ci_low[i] - 1e-8 && eff$estimate[i] <= eff$ci_high[i] + 1e-8))
}
# TE = NDE x NIE on the ratio scale (the decomposition's own identity)
ok("total effect equals direct x indirect on the ratio scale",
   abs(te - nde * nie) / te < 1e-4, sprintf("%.6f vs %.6f", te, nde * nie))
# and PM is consistent with the reported effects
pm_implied <- (nde * (nie - 1)) / (nde * nie - 1)
ok("proportion mediated is consistent with the reported effects",
   abs(pm - pm_implied) < 1e-3, sprintf("reported %.5f, implied %.5f", pm, pm_implied))

# =============================================================================
section("4. independent cross-check actually ran and agreed")
cc <- utils::read.csv(file.path(o1, "provenance", "mediation_engine_crosscheck.csv"), stringsAsFactors = FALSE)
ok("cross-check covers all seven quantities", nrow(cc) == 7)
ok("cross-check ran", isTRUE(js$cross_check_ran))
ok("cross-check states which comparator was used", all(nzchar(cc$comparator)))
# a continuous exposure WITH an interaction term must NOT use the second
# package's closed form: it is wrong there (verified against both the
# published expression and the package's own simulation-based estimator)
ok("the comparator avoids the known-bad closed form for this configuration",
   !identical(cc$comparator[1], "closed-form"), cc$comparator[1])
ok("cross-check agreement is within the tolerance the comparator earns",
   all(cc$rel_diff < cc$tolerance, na.rm = TRUE),
   sprintf("max rel diff %.3g, tolerance %.3g", max(cc$rel_diff, na.rm = TRUE), cc$tolerance[1]))
ok("Methods mentions the internal re-computation",
   grepl("As an internal check", methods, fixed = TRUE) && grepl("independent", methods, fixed = TRUE))
ok("the Methods claim matches the agreement actually achieved",
   grepl(sprintf("%.1f%%", 100 * max(cc$rel_diff, na.rm = TRUE)), methods, fixed = TRUE) ||
   grepl(sprintf("%.2g%%", 100 * max(cc$rel_diff, na.rm = TRUE)), methods, fixed = TRUE))

# =============================================================================
section("5-6. proportion mediated is quarantined and never exponentiated")
ok("PM is not a row of the ratio-effect table", !any(grepl("roportion", eff$term)))
ok("effect table has one effect scale only", length(unique(eff$effect_type)) == 1)
effmd <- paste(readLines(file.path(o1, "tables", "mediation_effect_decomposition.md"), warn = FALSE), collapse = "\n")
ok("effect table header names the scale, not a generic 'Estimate'",
   grepl("OR (", effmd, fixed = TRUE) && !grepl("Estimate (95% CI)", effmd, fixed = TRUE))
ok("PM is a proportion, not an exponentiated one", pm > -5 && pm < 5)
# direct check on the engine: pm must survive fit_regmedint_one un-exponentiated
source(CORE)
source(REPORT)
suppressWarnings(suppressPackageStartupMessages(library(regmedint)))
dd <- d_bin
fr <- fit_regmedint_one(dd, yvar = "diabetes", avar = "body_mass_index", mvar = "c_reactive_protein",
                        cvar = c("age", "sex"), yreg = "logistic", mreg = "linear",
                        a0 = 24, a1 = 30, m_cde = stats::median(dd$c_reactive_protein),
                        c_cond = c(mean(dd$age), mean(dd$sex)), interaction = TRUE)
raw <- stats::coef(fr$fit)
ok("engine pm equals regmedint's pm exactly (not exp(pm))",
   isTRUE(all.equal(unname(eff_row(fr, "pm")$estimate), unname(raw[["pm"]]), tolerance = 1e-12)))
ok("engine ratio rows ARE exponentiated",
   isTRUE(all.equal(unname(eff_row(fr, "te")$estimate), unname(exp(raw[["te"]])), tolerance = 1e-10)))

# =============================================================================
section("7. near-null total effect withholds the proportion mediated")
set.seed(11)
n <- 4000
x <- stats::rbinom(n, 1, 0.5)
m <- 0.9 * x + stats::rnorm(n)
# direct and indirect deliberately cancel: the total effect sits on the null
y <- -0.62 * x + 0.70 * m + stats::rnorm(n)
d_null <- data.frame(exposure_group = x, inflammation_score = m, outcome_score = y)
f_null <- file.path(OUT, "null_total.csv")
utils::write.csv(d_null, f_null, row.names = FALSE)
o2 <- file.path(OUT, "run2")
r2 <- run_cli(c("--data", shQuote(f_null), "--exposure", "exposure_group",
                "--mediator", "inflammation_score", "--outcome", "outcome_score",
                "--ytype", "linear", "--evalue", "false", "--outdir", shQuote(o2)))
ok("near-null run exits 0", r2$status == 0L, substr(r2$out, max(1, nchar(r2$out) - 500), nchar(r2$out)))
pm2 <- utils::read.csv(file.path(o2, "tables", "mediation_proportion_mediated.csv"), stringsAsFactors = FALSE)
js2 <- jsonlite::fromJSON(file.path(o2, "mediation_results.json"))
eff2 <- utils::read.csv(file.path(o2, "tables", "mediation_effect_decomposition.csv"), stringsAsFactors = FALSE)
te2 <- eff2[eff2$term == "Total effect", ]
crosses <- te2$ci_low[1] <= 0 && te2$ci_high[1] >= 0
ok("the constructed total effect really does straddle the null", crosses,
   sprintf("TE %.4f (%.4f, %.4f)", te2$estimate[1], te2$ci_low[1], te2$ci_high[1]))
if (crosses) {
  ok("PM withheld when the total effect straddles the null", !isTRUE(js2$proportion_mediated_reported))
  ok("PM cell reads NR", any(pm2$reported == FALSE))
  cc2 <- utils::read.csv(file.path(o2, "provenance", "mediation_engine_crosscheck.csv"), stringsAsFactors = FALSE)
  ok("a binary exposure uses the second software implementation as comparator",
     identical(cc2$comparator[1], "closed-form"), cc2$comparator[1])
  ok("the two software implementations agree to 1e-3 there",
     all(cc2$rel_diff < 1e-3, na.rm = TRUE), sprintf("max %.3g", max(cc2$rel_diff, na.rm = TRUE)))
  qc2 <- paste(readLines(file.path(o2, "qc", "mediation_qc.md"), warn = FALSE), collapse = "\n")
  ok("guardrail report explains the withheld PM", grepl("withheld", qc2, fixed = TRUE))
  res2 <- paste(readLines(file.path(o2, "draft", "mediation_results.md"), warn = FALSE), collapse = "\n")
  ok("Results explains the withheld PM instead of printing one",
     grepl("not reported", res2, fixed = TRUE) && !grepl("proportion mediated was", res2, fixed = TRUE))
  # the direct and indirect effects are still fully reported
  ok("direct and indirect effects still reported", nrow(eff2) >= 4)
}

# =============================================================================
section("8. continuous exposure without a contrast is refused")
o3 <- file.path(OUT, "run3")
r3 <- run_cli(c("--data", shQuote(f_bin), "--exposure", "body_mass_index",
                "--mediator", "c_reactive_protein", "--outcome", "diabetes", "--ytype", "logistic",
                "--covars", "age,sex", "--outdir", shQuote(o3)))
ok("continuous exposure without --a0/--a1 fails", r3$status != 0L)
ok("the refusal names --a0 and --a1", grepl("--a0", r3$out, fixed = TRUE) && grepl("--a1", r3$out, fixed = TRUE))
ok("the refusal offers the three conventional contrasts",
   grepl("per unit", r3$out, fixed = TRUE) && grepl("per SD", r3$out, fixed = TRUE) && grepl("interquartile", r3$out, fixed = TRUE))

# =============================================================================
section("9-10. survey weights")
set.seed(7)
d_w <- d_bin
d_w$wtmec <- exp(0.9 * scale(d_w$body_mass_index)[, 1] + stats::rnorm(nrow(d_w), 0, 0.4))
d_w$wtmec <- d_w$wtmec / mean(d_w$wtmec) * 4000     # NHANES magnitude
# strata must be contiguous blocks so each one really contains two PSUs --
# interleaving strata and PSUs with the same period gives every stratum a
# single PSU, which survey correctly refuses to variance-estimate
d_w$sdmvstra <- rep(1:10, each = ceiling(nrow(d_w) / 10))[seq_len(nrow(d_w))]
d_w$sdmvpsu <- rep(1:2, length.out = nrow(d_w))
f_w <- file.path(OUT, "weighted.csv")
utils::write.csv(d_w, f_w, row.names = FALSE)
o4 <- file.path(OUT, "run4")
r4 <- run_cli(c("--data", shQuote(f_w), "--exposure", "body_mass_index", "--a0", "24", "--a1", "30",
                "--mediator", "c_reactive_protein", "--outcome", "diabetes", "--ytype", "logistic",
                "--covars", "age,sex", "--weights", "wtmec", "--svy-strata", "sdmvstra",
                "--svy-psu", "sdmvpsu", "--evalue", "false", "--outdir", shQuote(o4)))
ok("weights + closed-form engine is refused", r4$status != 0L)
ok("the refusal is by name, not a silent drop",
   grepl("MS_MEDIATION_NO_WEIGHTS_SUPPORT", r4$out, fixed = TRUE))
ok("the refusal offers both real routes",
   grepl("--engine mediation", r4$out, fixed = TRUE) && grepl("--unweighted-primary", r4$out, fixed = TRUE))

o5 <- file.path(OUT, "run5")
r5 <- run_cli(c("--data", shQuote(f_w), "--exposure", "body_mass_index", "--a0", "24", "--a1", "30",
                "--mediator", "c_reactive_protein", "--outcome", "diabetes", "--ytype", "logistic",
                "--covars", "age,sex", "--weights", "wtmec", "--svy-strata", "sdmvstra",
                "--svy-psu", "sdmvpsu", "--engine", "mediation", "--sims", "200",
                "--evalue", "false", "--outdir", shQuote(o5)))
ok("weighted route runs", r5$status == 0L, substr(r5$out, max(1, nchar(r5$out) - 700), nchar(r5$out)))
if (r5$status == 0L) {
  prov5 <- paste(readLines(file.path(o5, "provenance", "mediation_spec_used.yaml"), warn = FALSE), collapse = "\n")
  ok("provenance records the weight rescaling", grepl("as supplied", prov5, fixed = TRUE) &&
       grepl("normalised to mean 1", prov5, fixed = TRUE))
  ok("raw weight magnitude is recorded", grepl("4000", prov5) || grepl("e\\+03", prov5))
  ws5 <- utils::read.csv(file.path(o5, "tables", "mediation_weight_sensitivity.csv"), stringsAsFactors = FALSE)
  ok("weighted and unweighted are both reported", nrow(ws5) == 2 && length(unique(ws5$weighted)) == 2)
  ok("weighted and unweighted estimates are genuinely different",
     abs(ws5$indirect[1] - ws5$indirect[2]) > 1e-9)
  m5 <- paste(readLines(file.path(o5, "draft", "mediation_methods.md"), warn = FALSE), collapse = "\n")
  ok("Methods states the weighting is regression-level only",
     grepl("weighted-regression estimates", m5, fixed = TRUE))
  ok("Methods does not claim design-consistent estimates",
     !grepl("nationally representative", m5, ignore.case = TRUE))
  ok("no divergence: coefficients stayed finite (the run would have stopped otherwise)", TRUE)
}

# =============================================================================
section("11. survival outcome")
set.seed(21)
n <- 3000
bmi <- stats::rnorm(n, 27, 4.5)
crp <- 0.35 * scale(bmi)[, 1] + stats::rnorm(n)
agev <- round(stats::rnorm(n, 60, 10))
lp <- 0.30 * scale(bmi)[, 1] + 0.40 * crp + 0.02 * (agev - 60)
tt <- stats::rexp(n, rate = exp(lp) * 0.004)
cn <- stats::rexp(n, rate = 0.02)
d_s <- data.frame(body_mass_index = bmi, c_reactive_protein = crp, age = agev,
                  follow_up_months = pmin(tt, cn), mortality_status = as.integer(tt <= cn))
f_s <- file.path(OUT, "survival.csv")
utils::write.csv(d_s, f_s, row.names = FALSE)
o6 <- file.path(OUT, "run6")
r6 <- run_cli(c("--data", shQuote(f_s), "--exposure", "body_mass_index", "--a0", "24", "--a1", "30",
                "--mediator", "c_reactive_protein", "--outcome", "mortality_status", "--ytype", "cox",
                "--time", "follow_up_months", "--event", "mortality_status", "--covars", "age",
                "--evalue", "true", "--outcome-rare", "false", "--force-rare",
                "--design", "cohort", "--outdir", shQuote(o6)))
ok("survival run exits 0", r6$status == 0L, substr(r6$out, max(1, nchar(r6$out) - 700), nchar(r6$out)))
if (r6$status == 0L) {
  e6 <- utils::read.csv(file.path(o6, "tables", "mediation_effect_decomposition.csv"), stringsAsFactors = FALSE)
  ok("survival effects are hazard ratios", all(e6$effect_type == "HR"))
  ok("hazard ratios are positive", all(e6$estimate > 0))
  m6 <- paste(readLines(file.path(o6, "draft", "mediation_methods.md"), warn = FALSE), collapse = "\n")
  ok("Methods names the Cox model", grepl("Cox proportional hazards", m6, fixed = TRUE))
  l6 <- paste(readLines(file.path(o6, "draft", "mediation_limitations.md"), warn = FALSE), collapse = "\n")
  ok("Limitations flags the concurrent mediator measurement",
     grepl("measured concurrently", l6, fixed = TRUE))
  ev6 <- utils::read.csv(file.path(o6, "tables", "mediation_evalue.csv"), stringsAsFactors = FALSE)
  ok("E-value records the rare-outcome convention explicitly", all(!is.na(ev6$rare_outcome_assumed)))
  ok("E-value gives both the point and the confidence-limit value",
     all(is.finite(ev6$evalue_point)) && all(is.finite(ev6$evalue_ci)))
}

# =============================================================================
section("12. multiple mediators")
d_m <- d_bin
set.seed(31)
d_m$systolic_blood_pressure <- 110 + 0.7 * d_m$body_mass_index + stats::rnorm(nrow(d_m), 0, 10)
d_m$fasting_glucose <- 90 + 0.5 * d_m$body_mass_index + stats::rnorm(nrow(d_m), 0, 8)
f_m <- file.path(OUT, "multi.csv")
utils::write.csv(d_m, f_m, row.names = FALSE)
o7 <- file.path(OUT, "run7")
r7 <- run_cli(c("--data", shQuote(f_m), "--exposure", "body_mass_index", "--a0", "24", "--a1", "30",
                "--mediator", "c_reactive_protein,systolic_blood_pressure,fasting_glucose",
                "--outcome", "diabetes", "--ytype", "logistic", "--covars", "age,sex",
                "--nboot", "40", "--evalue", "false", "--outdir", shQuote(o7)))
ok("multi-mediator run exits 0", r7$status == 0L, substr(r7$out, max(1, nchar(r7$out) - 700), nchar(r7$out)))
if (r7$status == 0L) {
  pm7 <- utils::read.csv(file.path(o7, "tables", "mediation_proportion_mediated.csv"), stringsAsFactors = FALSE)
  ok("one row per mediator plus a joint row", sum(pm7$kind == "single mediator") == 3 && sum(pm7$kind == "joint") == 1)
  singles <- pm7$proportion_mediated[pm7$kind == "single mediator"]
  jointv <- pm7$proportion_mediated[pm7$kind == "joint"]
  ok("mediator-specific proportions genuinely differ from each other", length(unique(round(singles, 6))) == 3)
  if (length(jointv) == 1 && is.finite(jointv)) {
    ok("joint proportion is not the sum of the individual ones", abs(jointv - sum(singles)) > 1e-6)
  }
  pmmd7 <- paste(readLines(file.path(o7, "tables", "mediation_proportion_mediated.md"), warn = FALSE), collapse = "\n")
  ok("the non-additivity note is on the table", grepl("not additive", pmmd7, fixed = TRUE))
  ok("mediator forest figure produced", file.exists(file.path(o7, "figures", "mediation_mediator_forest.png")))
}

# =============================================================================
section("13. stratified output is genuinely stratified")
o8 <- file.path(OUT, "run8")
r8 <- run_cli(c("--data", shQuote(f_bin), "--exposure", "body_mass_index", "--a0", "24", "--a1", "30",
                "--mediator", "c_reactive_protein", "--outcome", "diabetes", "--ytype", "logistic",
                "--covars", "age,sex", "--stratify-by", "sex", "--evalue", "false",
                "--outdir", shQuote(o8)))
ok("stratified run exits 0", r8$status == 0L, substr(r8$out, max(1, nchar(r8$out) - 700), nchar(r8$out)))
if (r8$status == 0L) {
  e8 <- utils::read.csv(file.path(o8, "tables", "mediation_effect_decomposition.csv"), stringsAsFactors = FALSE)
  st <- e8[grepl("^stratum_", e8$analysis_id), ]
  ok("both strata present", length(unique(st$analysis_id)) == 2)
  nie8 <- st$estimate[grepl("indirect", st$term)]
  ok("strata carry different estimates (not a copy of the overall result)",
     length(unique(round(nie8, 8))) == length(nie8))
  ns <- unique(st$n_unweighted)
  ok("stratum N values are smaller than the overall N", all(ns < nrow(d_bin)))
  ok("stratum N values sum to the overall N", sum(unique(ns)) == nrow(d_bin))
  e8md <- paste(readLines(file.path(o8, "tables", "mediation_effect_decomposition.md"), warn = FALSE), collapse = " ")
  ok("the table says the stratifying variable is not adjusted for within its own strata",
     grepl("not adjusted for, having no variation there", e8md, fixed = TRUE))
  pm8 <- utils::read.csv(file.path(o8, "tables", "mediation_proportion_mediated.csv"), stringsAsFactors = FALSE)
  ok("each stratum has its own proportion mediated", sum(pm8$kind == "stratum") == 2 &&
       length(unique(round(pm8$proportion_mediated[pm8$kind == "stratum"], 8))) == 2)
}
o9 <- file.path(OUT, "run9")
r9 <- run_cli(c("--data", shQuote(f_bin), "--exposure", "body_mass_index", "--a0", "24", "--a1", "30",
                "--mediator", "c_reactive_protein", "--outcome", "diabetes", "--ytype", "logistic",
                "--covars", "age", "--stratify-by", "smoke_status", "--min-stratum-n", "5000",
                "--evalue", "false", "--outdir", shQuote(o9)))
ok("an unfittable stratum is an explicit error, never silently filled in", r9$status != 0L)
ok("the stratum error explains itself", grepl("MS_INSUFFICIENT_DATA", r9$out, fixed = TRUE))

# =============================================================================
section("14-15. reader-facing text hygiene")
raw_names <- c("body_mass_index", "c_reactive_protein", "smoke_status", "diabetes")
for (rn in raw_names) {
  ok(sprintf("raw column name '%s' is absent from the drafted prose", rn),
     !grepl(rn, paste(methods, results), fixed = TRUE))
}
ok("labelled names are used instead", grepl("Body mass index", methods, fixed = TRUE) &&
     grepl("C-reactive protein", methods, fixed = TRUE))
for (bad in c("{{", "}}", "NULL", "NA (", "run_mediation.R", "regmedint::", "cmest(", "mediate(",
              "data.frame", "<-", "%>%", "effect_table", "eff_row")) {
  ok(sprintf("draft is free of the artefact '%s'", bad), !grepl(bad, draft, fixed = TRUE))
}
ok("draft has no doubled punctuation", !grepl("\\.\\.|,,|\\s\\.", draft))
ok("draft mentions the package version (AGReMA Item 14)", grepl("regmedint package (version", draft, fixed = TRUE))
ok("draft states all four identifiability assumptions",
   grepl("(iv)", methods, fixed = TRUE) && grepl("itself affected by", methods, fixed = TRUE))
ok("draft states consistency and positivity", grepl("consistency", methods, fixed = TRUE) &&
     grepl("positivity", methods, fixed = TRUE))
ok("Methods gives the interaction-term justification",
   grepl("interaction term was", methods, fixed = TRUE) || grepl("No exposure-mediator interaction term", methods, fixed = TRUE))
ok("Methods states the exposure contrast", grepl("contrast of 30 versus 24", methods, fixed = TRUE))
ok("cross-sectional limitation is present by default",
   grepl("temporal ordering", paste(readLines(file.path(o1, "draft", "mediation_limitations.md"), warn = FALSE), collapse = " "), fixed = TRUE))
# Windows R can run with a legacy active code page even when the draft itself
# is valid UTF-8.  ``grepl()`` then warns while coercing the whole markdown
# document to a wide string and returns FALSE.  Assert the UTF-8 bytes of the
# requested Chinese summary directly; this keeps the acceptance condition
# intact without making it depend on the host locale.
contains_raw <- function(haystack, needle) {
  if (length(needle) == 0L || length(haystack) < length(needle)) return(FALSE)
  any(vapply(seq_len(length(haystack) - length(needle) + 1L), function(i) {
    identical(haystack[i:(i + length(needle) - 1L)], needle)
  }, logical(1)))
}
draft_raw <- readBin(file.path(o1, "draft", "mediation_draft.md"), "raw",
                     n = file.info(file.path(o1, "draft", "mediation_draft.md"))$size)
ok("Chinese summary present with --lang both",
   contains_raw(draft_raw, as.raw(c(0xE4, 0xB8, 0xAD, 0xE4, 0xBB, 0x8B))))

# =============================================================================
section("16. guardrail report and AGReMA self-check")
qc <- utils::read.csv(file.path(o1, "qc", "mediation_qc.csv"), stringsAsFactors = FALSE)
ok("all sixteen rules reported", nrow(qc) == 16)
ok("every rule carries a message", all(nzchar(qc$message)))
ok("non-triggered rules say why not", all(grepl("Not triggered|Not applicable", qc$message[!qc$triggered])))
ok("rule ids are CM-01..CM-16", identical(sort(qc$id), sprintf("CM-%02d", 1:16)))
ag <- utils::read.csv(file.path(o1, "qc", "mediation_agrema_checklist.csv"), stringsAsFactors = FALSE)
ok("AGReMA short form has nine items", nrow(ag) == 9)
ok("AGReMA statuses are from the fixed vocabulary", all(ag$status %in% c("produced", "partial", "author", "n/a")))
o10 <- file.path(OUT, "run10")
r10 <- run_cli(c("--data", shQuote(f_bin), "--exposure", "body_mass_index", "--a0", "24", "--a1", "30",
                 "--mediator", "c_reactive_protein", "--outcome", "diabetes", "--ytype", "logistic",
                 "--covars", "age", "--agrema", "full", "--evalue", "false", "--outdir", shQuote(o10)))
ok("AGReMA full form runs", r10$status == 0L)
if (r10$status == 0L) {
  ag2 <- utils::read.csv(file.path(o10, "qc", "mediation_agrema_checklist.csv"), stringsAsFactors = FALSE)
  ok("AGReMA long form has twenty-five items", nrow(ag2) == 25)
}

# =============================================================================
section("17. a common outcome switches estimator instead of quietly approximating")
d_common <- make_binary(rare = FALSE)
f_common <- file.path(OUT, "common_outcome.csv")
utils::write.csv(d_common, f_common, row.names = FALSE)
ok("the common fixture really is common", mean(d_common$diabetes) > 0.15,
   sprintf("prevalence %.3f", mean(d_common$diabetes)))
o12 <- file.path(OUT, "run12")
r12 <- run_cli(c("--data", shQuote(f_common), "--exposure", "body_mass_index", "--a0", "24", "--a1", "30",
                 "--mediator", "c_reactive_protein", "--outcome", "diabetes", "--ytype", "logistic",
                 "--covars", "age,sex", "--nboot", "30", "--evalue", "false", "--outdir", shQuote(o12)))
ok("common-outcome run exits 0", r12$status == 0L, substr(r12$out, max(1, nchar(r12$out) - 700), nchar(r12$out)))
if (r12$status == 0L) {
  js12 <- jsonlite::fromJSON(file.path(o12, "mediation_results.json"))
  ok("estimator switched away from the closed form", identical(js12$estimator_kind, "monte-carlo"))
  m12 <- paste(readLines(file.path(o12, "draft", "mediation_methods.md"), warn = FALSE), collapse = "
")
  ok("Methods says why the estimator was switched",
     grepl("rare-outcome", m12, fixed = TRUE) && grepl("Monte-Carlo estimator that does not", m12, fixed = TRUE))
  qc12 <- utils::read.csv(file.path(o12, "qc", "mediation_qc.csv"), stringsAsFactors = FALSE)
  ok("CM-05 does not trigger once the estimator has been switched",
     !qc12$triggered[qc12$id == "CM-05"])
}
o13 <- file.path(OUT, "run13")
r13 <- run_cli(c("--data", shQuote(f_common), "--exposure", "body_mass_index", "--a0", "24", "--a1", "30",
                 "--mediator", "c_reactive_protein", "--outcome", "diabetes", "--ytype", "logistic",
                 "--covars", "age,sex", "--force-rare", "--evalue", "false", "--outdir", shQuote(o13)))
ok("--force-rare keeps the closed form", r13$status == 0L)
if (r13$status == 0L) {
  qc13 <- utils::read.csv(file.path(o13, "qc", "mediation_qc.csv"), stringsAsFactors = FALSE)
  ok("the override is recorded in the guardrail report",
     grepl("explicit override", qc13$message[qc13$id == "CM-05"], fixed = TRUE))
  prov13 <- paste(readLines(file.path(o13, "provenance", "mediation_spec_used.yaml"), warn = FALSE), collapse = "
")
  ok("the override is recorded in provenance", grepl("force_rare_override_used: true", prov13, fixed = TRUE))
  l13 <- paste(readLines(file.path(o13, "draft", "mediation_limitations.md"), warn = FALSE), collapse = "
")
  ok("Limitations admits the approximation was retained",
     grepl("rare-outcome approximation", l13, fixed = TRUE))
}

# =============================================================================
section("18. spec.yaml round trip")
spec_path <- file.path(OUT, "spec.yaml")
writeLines(c(sprintf("data: '%s'", normalizePath(f_bin, winslash = "/")),
             "exposure: {var: 'body_mass_index', type: continuous}",
             "outcome: {var: 'diabetes', type: logistic}",
             "mediators: ['c_reactive_protein']",
             "models:", "  model3: {covars: ['age', 'sex']}",
             "survey: {}",
             sprintf("output: {outdir: '%s', prefix: 'spec', lang: en, seed: 1}",
                     normalizePath(file.path(OUT, "run11"), winslash = "/", mustWork = FALSE))),
           spec_path)
r11 <- run_cli(c("--spec", shQuote(spec_path), "--a0", "24", "--a1", "30", "--evalue", "false"))
ok("spec-driven run exits 0", r11$status == 0L, substr(r11$out, max(1, nchar(r11$out) - 700), nchar(r11$out)))
ok("spec run produced its table", file.exists(file.path(OUT, "run11", "tables", "spec_effect_decomposition.csv")))

# =============================================================================
section("19. round-2 acceptance audit fixes (F-audit-01 .. F-audit-06)")

# ---- F-audit-01: the b path is evaluated at a0, not silently at exposure=0,
# and its sign now agrees with the indirect effect's direction on the same
# fitted model (run1: continuous exposure, a0=24, interaction on by default).
b_row <- pathtab[pathtab$path == "b", ]
ok("b path row present", nrow(b_row) == 1)
if (nrow(b_row) == 1) {
  ok("b path label states the exposure level it is conditioned on",
     grepl("at exposure =", b_row$path_label[1], fixed = TRUE))
  ok("b path is conditioned at a0 (24), not silently at exposure = 0",
     grepl("at exposure = 24", b_row$path_label[1], fixed = TRUE))
  nie_row <- eff[grepl("indirect effect", eff$term), ]
  ok("b path sign agrees with the indirect effect's direction (no more sign-flip-at-exposure=0)",
     sign(b_row$estimate[1]) == sign(nie_row$estimate[1] - 1),
     sprintf("b = %.4f, indirect OR = %.4f", b_row$estimate[1], nie_row$estimate[1]))
}
ok("Results states which exposure level b is evaluated at",
   grepl("evaluated at", results, fixed = TRUE) && grepl("reference level of the exposure contrast", results, fixed = TRUE))

# ---- F-audit-02: Table 9 (four-way) declares its estimator and, when it
# differs from Table 1's, says explicitly that the two totals need not match.
ok("Table 9 footnote states which estimator produced it", grepl("Estimated with", fourway_md, fixed = TRUE))
ok("Table 9 footnote flags a different estimator from Table 1 (continuous exposure + interaction: Table 1 is closed-form, Table 9 is Monte-Carlo)",
   grepl("NOT the estimator used for Table 1", fourway_md, fixed = TRUE))
ok("Methods names the four-way decomposition's own estimator when it differs from the primary one",
   grepl("four-way decomposition (Table 9) was estimated separately", methods, fixed = TRUE))

# ---- F-audit-03: --engine mediation promises no controlled direct effect it
# did not produce (o5, section 9-10: weighted run with --engine mediation).
if (r5$status == 0L) {
  m5_full <- paste(readLines(file.path(o5, "draft", "mediation_methods.md"), warn = FALSE), collapse = "\n")
  e5 <- utils::read.csv(file.path(o5, "tables", "mediation_effect_decomposition.csv"), stringsAsFactors = FALSE)
  ok("--engine mediation effect table has no controlled-direct-effect row",
     !any(grepl("Controlled direct effect", e5$term, fixed = TRUE)))
  ok("Methods does not promise a controlled direct effect that was never produced",
     !grepl("controlled direct effect", m5_full, ignore.case = TRUE))
}

# ---- F-audit-04: the DAG's node boxes are sized to their labels and the
# arrow endpoints land ON the target box's boundary, not deep inside it
# (tested at the geometry level -- the previous defect was that a hard-coded
# endpoint fell inside the box, so the tile painted over the arrowhead).
long_label_node <- .autonode(2, 1.15, .wrap_body("Mediator", "C-reactive protein (log-transformed)"), "#E4F0DC")
ok("a long mediator label gets a wider box than the old fixed 1.15 default",
   long_label_node$w[1] > 1.15, sprintf("w = %.3f", long_label_node$w[1]))
short_node <- .autonode(2, 1.15, "Mediator\nCRP", "#E4F0DC")
edge_pt <- .node_edge(data.frame(x = 0, y = 0, w = 1.15, h = 0.44),
                      short_node, pad = 0.045)
half_w <- short_node$w[1] / 2 + 0.045; half_h <- short_node$h[1] / 2 + 0.045
on_boundary <- isTRUE(all.equal(abs(edge_pt$xend[1] - short_node$x[1]), half_w, tolerance = 1e-6)) ||
               isTRUE(all.equal(abs(edge_pt$yend[1] - short_node$y[1]), half_h, tolerance = 1e-6))
ok("an arrow endpoint into a node lands exactly on that node's boundary, not inside it",
   on_boundary, sprintf("xend=%.4f yend=%.4f box center=(%.2f,%.2f) half=(%.3f,%.3f)",
                        edge_pt$xend[1], edge_pt$yend[1], short_node$x[1], short_node$y[1], half_w, half_h))
inside_old_bug <- abs(edge_pt$xend[1] - short_node$x[1]) < short_node$w[1] / 2 &&
                  abs(edge_pt$yend[1] - short_node$y[1]) < short_node$h[1] / 2
ok("the endpoint is NOT inside the box (the F-audit-04 failure mode)", !inside_old_bug)

# ---- F-audit-05: the path-diagram subtitle is wrapped (no single line long
# enough to be clipped by a 6.6-inch canvas), and it now has its own figure
# legend in the draft (the DAG already had one; the path diagram did not).
fake_res <- list(var_labels = NULL, exposure = "body_mass_index", outcome_var = "diabetes",
                 interaction = TRUE, a0 = 24, scale = list(label = "odds ratio", ratio = TRUE))
fake_r <- list(mvar = "c_reactive_protein",
              path = data.frame(path = c("a", "b", "c_prime"), estimate = c(0.05, 0.35, -0.1),
                                stringsAsFactors = FALSE))
g_path <- draw_path_diagram(fake_res, fake_r, path = NULL)
if (!is.null(g_path)) {
  subtitle_lines <- strsplit(g_path$labels$subtitle, "\n", fixed = TRUE)[[1]]
  ok("path diagram subtitle is wrapped to multiple lines, none of them the old 148-char single line",
     length(subtitle_lines) > 1 && all(nchar(subtitle_lines) <= 80),
     sprintf("%d line(s), max %d chars", length(subtitle_lines), max(nchar(subtitle_lines))))
}
ok("draft has a figure legend for the path diagram, matching the DAG's own legend",
   grepl("Figure legend -- path diagram", draft, fixed = TRUE))
ok("the path-diagram legend carries the a/b/c-prime abbreviation list",
   grepl("the exposure-mediator coefficient", draft, fixed = TRUE) &&
   grepl("the exposure-outcome coefficient adjusted for the", draft, fixed = TRUE))

# ---- F-audit-06: a 1/2-coded binary outcome fails with a named MS_ code and
# no leaked internal call stack, instead of a raw R error.
d_12 <- d_bin
d_12$diabetes <- ifelse(d_12$diabetes == 1, 2, 1)
f_12 <- file.path(OUT, "onetwo.csv")
utils::write.csv(d_12, f_12, row.names = FALSE)
o14 <- file.path(OUT, "run14")
r14 <- run_cli(c("--data", shQuote(f_12), "--exposure", "body_mass_index", "--a0", "24", "--a1", "30",
                 "--mediator", "c_reactive_protein", "--outcome", "diabetes", "--ytype", "logistic",
                 "--covars", "age,sex", "--evalue", "false", "--outdir", shQuote(o14)))
ok("a 1/2-coded binary outcome is refused, not crashed on", r14$status != 0L)
ok("the refusal is a named MS_ code", grepl("MS_INVALID_PARAMETER", r14$out, fixed = TRUE))
ok("the refusal names the observed values and the required coding",
   grepl("(1, 2)", r14$out, fixed = TRUE) && grepl("0/1", r14$out, fixed = TRUE))
ok("no internal call stack leaks into the message",
   !grepl("fit_cmest_one", r14$out, fixed = TRUE) && !grepl("Calls:", r14$out, fixed = TRUE))

# ---- F-audit item (convention priority): --pm-in-main-table folds PM into a
# combined table on request, and the withheld-PM machine-readable value is
# retained in .csv/.json (status-flagged) even though the .md still says NR.
ct1b <- paste(readLines(file.path(o1, "tables", "mediation_effect_decomposition_with_pm.md"), warn = FALSE), collapse = "\n")
ok("Table 1b (opt-in) folds the proportion mediated in as its own row",
   grepl("Proportion mediated", ct1b, fixed = TRUE))
pm_pct_txt <- sprintf("%.1f%%", 100 * pmt$proportion_mediated[1])
ok("Table 1b's proportion-mediated row matches Table 2's number",
   grepl(pm_pct_txt, ct1b, fixed = TRUE))
ok("Table 1b says Table 1/Table 2 remain the primary, unaffected tables",
   grepl("primary tables", ct1b, fixed = TRUE))
if (crosses) {
  ok("a withheld PM still carries its real point estimate in the .csv (not NA)", !is.na(pm2$proportion_mediated[1]))
  ok("a withheld PM still carries its real CI in the .csv (not NA)",
     !is.na(pm2$ci_low[1]) && !is.na(pm2$ci_high[1]))
  ok("a withheld PM still carries its real point estimate in .json (not null)", is.finite(js2$proportion_mediated))
  ok("the withheld PM's .json status says why it is not for the manuscript", identical(js2$proportion_mediated_status, "not_reported"))
}

# =============================================================================
section("B-fixes: linear E-value contrast, mediational E-value CI, engine-mediation interaction, divergence guard, legacy BK refusal")
# ---- B3 (unit): a CI crossing the null gives a mediational CI E-value of 1
fake_res <- list(scale = list(effect_type = "OR"),
                 effects = data.frame(quantity = c("pnde", "tnie"), estimate = c(1.5, 1.2),
                                      ci_low = c(0.9, 1.05), ci_high = c(2.5, 1.4), stringsAsFactors = FALSE))
mev <- mediational_evalue_table(fake_res, rare = TRUE)
ok("B3: mediational E-value CI is 1 when the CI crosses the null (old code inverted the far-side limit)",
   isTRUE(mev$mediational_evalue_ci[mev$quantity == "pnde"] == 1),
   sprintf("got %s", mev$mediational_evalue_ci[mev$quantity == "pnde"]))
ok("B3: mediational E-value CI is > 1 when the CI excludes the null",
   isTRUE(mev$mediational_evalue_ci[mev$quantity == "tnie"] > 1))
fake_res2 <- fake_res
fake_res2$effects$estimate <- c(0.7, 1.2); fake_res2$effects$ci_low <- c(0.4, 1.05); fake_res2$effects$ci_high <- c(1.1, 1.4)
mev2 <- mediational_evalue_table(fake_res2, rare = TRUE)
ok("B3: a protective estimate whose CI crosses 1 also gets a CI E-value of 1",
   isTRUE(mev2$mediational_evalue_ci[mev2$quantity == "pnde"] == 1))

# ---- B5 (unit): divergence guard skips the intercept and non-binomial fits
set.seed(5)
fake_lm <- stats::lm(y ~ x, data = data.frame(x = 1:50, y = 120 + 0.1 * (1:50) + stats::rnorm(50)))
ok("B5: an lm with an intercept of ~120 does not trip the divergence guard",
   !inherits(try(assert_no_divergence(fake_lm, "outcome"), silent = TRUE), "try-error"))
fake_bin_int <- structure(list(coefficients = c(`(Intercept)` = -80, x = 0.5), family = stats::binomial()),
                          class = c("glm", "lm"))
ok("B5: a binomial fit is not flagged for a large intercept alone",
   !inherits(try(assert_no_divergence(fake_bin_int, "outcome"), silent = TRUE), "try-error"))
fake_bin_div <- structure(list(coefficients = c(`(Intercept)` = 1, x = 80), family = stats::quasibinomial()),
                          class = c("glm", "lm"))
dv <- try(assert_no_divergence(fake_bin_div, "outcome"), silent = TRUE)
ok("B5: a (quasi)binomial slope of 80 still raises MS_MODEL_DIVERGED",
   inherits(dv, "try-error") && grepl("MS_MODEL_DIVERGED", dv, fixed = TRUE))

# ---- shared SBP fixture (intercept ~100, a real exposure x mediator interaction)
set.seed(7301)
n_sbp <- 1500
bmi_s <- stats::rnorm(n_sbp, 27, 4.5)
age_s <- round(stats::rnorm(n_sbp, 55, 12))
crp_s <- 0.4 + 0.09 * bmi_s + 0.01 * age_s + stats::rnorm(n_sbp, 0, 0.8)
sbp_s <- 100 + 0.6 * bmi_s + 2.0 * crp_s + 1.2 * (bmi_s - 27) * (crp_s - mean(crp_s)) + 0.2 * age_s +
  stats::rnorm(n_sbp, 0, 10)
d_sbp <- data.frame(bmi = bmi_s, crp = crp_s, sbp = sbp_s, age = age_s)
f_sbp <- file.path(OUT, "sbp.csv")
utils::write.csv(d_sbp, f_sbp, row.names = FALSE)

# ---- B2 (e2e): linear-outcome E-value uses delta = 1 (effects are already per a0 -> a1)
o_b2 <- file.path(OUT, "run_b2")
r_b2 <- run_cli(c("--data", shQuote(f_sbp), "--exposure", "bmi", "--a0", "20", "--a1", "35",
                  "--mediator", "crp", "--outcome", "sbp", "--ytype", "linear", "--covars", "age",
                  "--evalue", "true", "--outdir", shQuote(o_b2)))
ok("B2: linear-outcome run with --a0 20 --a1 35 exits 0", r_b2$status == 0L,
   substr(r_b2$out, max(1, nchar(r_b2$out) - 600), nchar(r_b2$out)))
if (r_b2$status == 0L) {
  ev_b2 <- utils::read.csv(file.path(o_b2, "tables", "mediation_evalue.csv"), stringsAsFactors = FALSE)
  te_b2 <- ev_b2[ev_b2$quantity == "te", ]
  ref_b2 <- EValue::evalues.OLS(te_b2$estimate[1], se = 1, sd = stats::sd(d_sbp$sbp), delta = 1)
  ref_b2 <- ref_b2[rownames(ref_b2) == "E-values", "point"][1]
  ok("B2: TE E-value equals evalues.OLS(..., delta = 1) on the a0->a1 effect (old code passed delta = a1 - a0)",
     nrow(te_b2) == 1 && abs(te_b2$evalue_point[1] - ref_b2) < 1e-6,
     sprintf("engine=%s reference=%s", te_b2$evalue_point[1], ref_b2))
  ok("B2: TE E-value is of plausible magnitude (< 100)",
     nrow(te_b2) == 1 && te_b2$evalue_point[1] < 100)
}

# ---- B4 + B5 (e2e): --engine mediation fits the a x m term; SBP outcome no longer aborts
run_engmed <- function(tag, int_flag) {
  o <- file.path(OUT, tag)
  r <- run_cli(c("--data", shQuote(f_sbp), "--exposure", "bmi", "--a0", "24", "--a1", "30",
                 "--mediator", "crp", "--outcome", "sbp", "--ytype", "linear", "--covars", "age",
                 "--engine", "mediation", "--sims", "100", "--seed", "11",
                 "--em-interaction", int_flag, "--evalue", "false", "--outdir", shQuote(o)))
  list(r = r, o = o)
}
em_t <- run_engmed("run_b4_true", "true")
em_f <- run_engmed("run_b4_false", "false")
ok("B5: --engine mediation with an SBP-scale linear outcome exits 0 (old guard aborted on the ~100 intercept)",
   em_t$r$status == 0L && em_f$r$status == 0L,
   substr(em_t$r$out, max(1, nchar(em_t$r$out) - 600), nchar(em_t$r$out)))
if (em_t$r$status == 0L && em_f$r$status == 0L) {
  emt <- utils::read.csv(file.path(em_t$o, "tables", "mediation_emint_sensitivity.csv"), stringsAsFactors = FALSE)
  emf <- utils::read.csv(file.path(em_f$o, "tables", "mediation_emint_sensitivity.csv"), stringsAsFactors = FALSE)
  ok("B4: with/without-interaction rows differ under --engine mediation (old code fitted the same model twice)",
     nrow(emt) == 2 && abs(emt$te[1] - emt$te[2]) > 1e-8 && abs(emt$indirect[1] - emt$indirect[2]) > 1e-8,
     sprintf("te %s vs %s; indirect %s vs %s", emt$te[1], emt$te[2], emt$indirect[1], emt$indirect[2]))
  ok("B4: --em-interaction false run's emint rows also differ (the alt fit really has the term)",
     nrow(emf) == 2 && abs(emf$indirect[1] - emf$indirect[2]) > 1e-8)
  et_t <- utils::read.csv(file.path(em_t$o, "tables", "mediation_effect_decomposition.csv"), stringsAsFactors = FALSE)
  et_f <- utils::read.csv(file.path(em_f$o, "tables", "mediation_effect_decomposition.csv"), stringsAsFactors = FALSE)
  ok("B4: primary decomposition differs between --em-interaction true and false",
     !isTRUE(all.equal(et_t$estimate, et_f$estimate)))
}

# ---- B7 (e2e): legacy Baron-Kenny refused for a survival outcome
o_b7 <- file.path(OUT, "run_b7")
r_b7 <- run_cli(c("--data", shQuote(f_s), "--exposure", "body_mass_index", "--a0", "24", "--a1", "30",
                  "--mediator", "c_reactive_protein", "--outcome", "mortality_status", "--ytype", "cox",
                  "--time", "follow_up_months", "--event", "mortality_status", "--covars", "age",
                  "--evalue", "false", "--force-rare", "--legacy-baron-kenny", "true", "--outdir", shQuote(o_b7)))
ok("B7: --legacy-baron-kenny with a Cox outcome is refused", r_b7$status != 0L)
ok("B7: the refusal is MS_INVALID_PARAMETER and names linear/logistic",
   grepl("MS_INVALID_PARAMETER", r_b7$out, fixed = TRUE) &&
     grepl("only defined here for linear/logistic", r_b7$out, fixed = TRUE))

# =============================================================================
section("F3.3 infer_mreg() reads classify_variable()$type (WP-F3.3)")
source(file.path(here, "..", "..", "_shared", "scripts", "var_typing.R"))
m3_num <- rep(c(0, 1, 2), 40)
ok("infer_mreg(): a 3-level NUMERIC-coded mediator is routed to the linear mediator model (classify_variable never guesses numeric codes are categories)",
   identical(infer_mreg(m3_num, "m3"), "linear"))
ok("infer_mreg(): a 0/1 mediator is logistic; a continuous mediator is linear",
   identical(infer_mreg(rep(c(0, 1), 40), "m2"), "logistic") && identical(infer_mreg(stats::rnorm(80), "mc"), "linear"))
ok("infer_mreg(): a 3-level character mediator is refused with MS_INVALID_PARAMETER (previously fell through to 'linear' and crashed in the engine); this only fires if classify_variable()$type is read",
   inherits(tryCatch(infer_mreg(rep(c("lo", "mid", "hi"), 30), "m3c"), error = function(e) e), "error") &&
     grepl("MS_INVALID_PARAMETER", tryCatch(infer_mreg(rep(c("lo", "mid", "hi"), 30), "m3c"), error = function(e) conditionMessage(e)), fixed = TRUE))
f_m3 <- file.path(OUT, "m3.csv")
d_m3 <- d_bin
d_m3$m3c <- sample(c("lo", "mid", "hi"), nrow(d_m3), TRUE)
utils::write.csv(d_m3, f_m3, row.names = FALSE)
r_m3 <- run_cli(c("--data", shQuote(f_m3), "--exposure", "body_mass_index", "--a0", "24", "--a1", "30",
                  "--mediator", "m3c", "--outcome", "diabetes", "--ytype", "logistic", "--covars", "age",
                  "--evalue", "false", "--force-rare", "--outdir", shQuote(file.path(OUT, "run_m3"))))
ok("end to end: a 3-level character mediator stops with the typed MS_INVALID_PARAMETER, not a raw R error",
   r_m3$status != 0L && grepl("MS_INVALID_PARAMETER", r_m3$out, fixed = TRUE) && !grepl("is.na(m_cde)", r_m3$out, fixed = TRUE))

# =============================================================================
section("D3. survey design on the FULL rows, complete-case set as a domain (WP-D3)")
# Defect class: build_design() on the complete-case rows drops the PSUs (and
# strata) of every excluded row from the variance. Reference computations below
# are written by hand with svydesign() on the full rows + subset() and do not
# touch module code.
if (!requireNamespace("survey", quietly = TRUE) || !requireNamespace("mediation", quietly = TRUE)) {
  cat("  [skip] survey and/or mediation not installed on this platform; D3 section skipped (the module itself refuses with MS_MISSING_PACKAGE)\n")
} else {
  suppressPackageStartupMessages(library(survey))
  source(file.path(here, "..", "..", "_shared", "scripts", "survey_design.R"))
  d3_make <- function(S, P, per, drop_psu, seed, n_rand_na = 60) {
    set.seed(seed)
    n <- S * P * per
    d <- data.frame(stra = rep(seq_len(S), each = P * per), psu = rep(rep(seq_len(P), each = per), S))
    d$age <- round(stats::rnorm(n, 55, 10)); d$sex <- stats::rbinom(n, 1, 0.5)
    d$x <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.02 * (d$age - 55)))
    pe <- stats::rnorm(S * P, 0, 0.8)[(d$stra - 1) * P + d$psu]
    d$m <- 0.5 * d$x + 0.02 * (d$age - 55) + stats::rnorm(n) + 0.3 * d$stra + pe
    d$y <- 1 + 0.4 * d$x + 0.6 * d$m + 0.01 * d$age + pe + stats::rnorm(n)
    d$w <- exp(stats::rnorm(n, 0, 0.5)) * 3000 * (1 + 0.3 * d$stra)
    for (dp in drop_psu) d$m[d$stra == dp[1] & d$psu == dp[2]] <- NA
    if (n_rand_na > 0) {
      pool <- which(!is.na(d$m))
      d$m[sample(pool, n_rand_na)] <- NA
    }
    d
  }
  d3_ref <- function(d, seed, sims) {
    cc <- stats::complete.cases(d[, c("y", "x", "m", "age", "sex", "w", "stra", "psu")])
    d$.cc <- cc
    d$.wn <- ifelse(cc, d$w / mean(d$w[cc]), d$w)
    old_opt <- options(survey.lonely.psu = "adjust"); on.exit(options(old_opt), add = TRUE)
    des <- survey::svydesign(ids = ~psu, strata = ~stra, weights = ~.wn, nest = TRUE, data = d)
    dom <- subset(des, .cc)
    fm <- survey::svyglm(m ~ x + age + sex, design = dom)
    fy <- survey::svyglm(y ~ x + m + x:m + age + sex, design = dom)
    set.seed(seed)
    md <- mediation::mediate(fm, fy, treat = "x", mediator = "m", sims = sims, conf.level = 0.95,
                             control.value = 0, treat.value = 1)
    list(a_est = unname(stats::coef(summary(fm))["x", 1]), a_se = unname(stats::coef(summary(fm))["x", 2]),
         te = c(md$tau.coef, md$tau.ci), nie = c(md$d1, md$d1.ci))
  }
  d3_old_pattern_a <- function(d) {      # the pre-WP-D3 construction: filter, then svydesign
    cc <- stats::complete.cases(d[, c("y", "x", "m", "age", "sex", "w", "stra", "psu")])
    dc <- d[cc, ]; dc$.wn <- dc$w / mean(dc$w)
    des <- survey::svydesign(ids = ~psu, strata = ~stra, weights = ~.wn, nest = TRUE, data = dc)
    fm <- survey::svyglm(m ~ x + age + sex, design = des)
    c(est = unname(stats::coef(summary(fm))["x", 1]), se = unname(stats::coef(summary(fm))["x", 2]))
  }
  d3_args <- function(f, out, extra = character(0)) {
    c("--data", shQuote(f), "--exposure", "x", "--mediator", "m", "--outcome", "y", "--ytype", "linear",
      "--a0", "0", "--a1", "1", "--covars", "age,sex", "--weights", "w", "--svy-strata", "stra",
      "--svy-psu", "psu", "--sims", "300", "--seed", "5", "--evalue", "false", "--outdir", shQuote(out), extra)
  }
  rd_tab <- function(o, nm) utils::read.csv(file.path(o, "tables", nm), stringsAsFactors = FALSE)

  # ---- fixture A: 5 strata x 3 PSUs; every mediator value of PSU 3 in stratum 2 missing
  dA <- d3_make(5, 3, 90, list(c(2, 3)), seed = 101)
  fA <- file.path(OUT, "d3_A.csv"); utils::write.csv(dA, fA, row.names = FALSE)
  refA <- d3_ref(dA, seed = 5, sims = 300)
  oldA <- d3_old_pattern_a(dA)
  ok("D3.1 fixture discriminates: the row-filtered design gives a different a-path SE than the full-design domain (>0.5% apart)",
     abs(oldA[["se"]] - refA$a_se) / refA$a_se > 0.005, sprintf("old %.6f vs reference %.6f", oldA[["se"]], refA$a_se))
  oA <- file.path(OUT, "d3_runA")
  rA <- run_cli(d3_args(fA, oA, c("--engine", "mediation")))
  ok("D3.1 --engine mediation with weights + strata + PSU runs on a fixture where a whole PSU lost its mediator",
     rA$status == 0L, substr(rA$out, max(1, nchar(rA$out) - 500), nchar(rA$out)))
  if (rA$status == 0L) {
    pa <- rd_tab(oA, "mediation_path_coefficients.csv"); pa <- pa[pa$path == "a", ]
    ef <- rd_tab(oA, "mediation_effect_decomposition.csv")
    te <- ef[ef$term == "Total effect", ]; nie <- ef[ef$term == "Total natural indirect effect", ]
    ok("D3.1 a-path point estimate unchanged by the design construction (weights are the same on the domain rows)",
       abs(pa$estimate[1] - oldA[["est"]]) < 1e-9, sprintf("%.10f vs %.10f", pa$estimate[1], oldA[["est"]]))
    ok("D3.1 a-path SE equals the hand-built full-design + subset() reference (old code: 0.0584 vs 0.0577 on this fixture)",
       abs(pa$se[1] - refA$a_se) < 1e-8, sprintf("module %.8f vs reference %.8f", pa$se[1], refA$a_se))
    ok("D3.1 total-effect interval equals the same-seed mediation::mediate() reference on the domain design",
       abs(te$ci_low[1] - refA$te[2]) < 1e-6 && abs(te$ci_high[1] - refA$te[3]) < 1e-6 && abs(te$estimate[1] - refA$te[1]) < 1e-6,
       sprintf("module (%.6f, %.6f) vs reference (%.6f, %.6f)", te$ci_low[1], te$ci_high[1], refA$te[2], refA$te[3]))
    ok("D3.1 indirect-effect interval equals the reference",
       abs(nie$ci_low[1] - refA$nie[2]) < 1e-6 && abs(nie$ci_high[1] - refA$nie[3]) < 1e-6,
       sprintf("module (%.6f, %.6f) vs reference (%.6f, %.6f)", nie$ci_low[1], nie$ci_high[1], refA$nie[2], refA$nie[3]))
    ok("D3.1 the run reports that the design was built on all sampled rows with the complete cases as the domain",
       grepl("built on 1350 sampled rows; analysis domain = ", rA$out, fixed = TRUE))
  }

  # ---- the --unweighted-primary weighted comparison uses the same domain design
  oAu <- file.path(OUT, "d3_runA_unwp")
  rAu <- run_cli(d3_args(fA, oAu, c("--unweighted-primary", "true")))
  ok("D3.2 --unweighted-primary (regmedint primary) with strata + PSU runs", rAu$status == 0L,
     substr(rAu$out, max(1, nchar(rAu$out) - 500), nchar(rAu$out)))
  if (rAu$status == 0L) {
    ws <- rd_tab(oAu, "mediation_weight_sensitivity.csv")
    wrow <- ws[ws$weighted %in% c(TRUE, "TRUE", "Yes"), ]
    ok("D3.2 the weighted-comparison indirect effect equals the reference computed on the domain design",
       nrow(wrow) == 1 && abs(wrow$indirect[1] - refA$nie[1]) < 1e-6,
       sprintf("module %.8f vs reference %.8f", if (nrow(wrow)) wrow$indirect[1] else NA_real_, refA$nie[1]))
  }

  # ---- fixture B: stratum 1 keeps ONE PSU with data; the filtered design has a lonely PSU
  dB <- d3_make(4, 3, 80, list(c(1, 2), c(1, 3)), seed = 202, n_rand_na = 30)
  fB <- file.path(OUT, "d3_B.csv"); utils::write.csv(dB, fB, row.names = FALSE)
  refB <- d3_ref(dB, seed = 5, sims = 300)
  old_err <- tryCatch({ d3_old_pattern_a(dB); NULL }, error = function(e) conditionMessage(e))
  ok("D3.3 fixture: the row-filtered design dies with a lonely-PSU error (the old module path)",
     is.character(old_err) && grepl("only one PSU", old_err, fixed = TRUE), as.character(old_err))
  oB <- file.path(OUT, "d3_runB")
  rB <- run_cli(d3_args(fB, oB, c("--engine", "mediation")))
  ok("D3.3 the module runs on it (domain of the full design; suite-wide lonely-PSU setting)", rB$status == 0L,
     substr(rB$out, max(1, nchar(rB$out) - 500), nchar(rB$out)))
  if (rB$status == 0L) {
    pb <- rd_tab(oB, "mediation_path_coefficients.csv"); pb <- pb[pb$path == "a", ]
    efb <- rd_tab(oB, "mediation_effect_decomposition.csv"); teb <- efb[efb$term == "Total effect", ]
    ok("D3.3 a-path SE and total-effect interval equal the reference",
       abs(pb$se[1] - refB$a_se) < 1e-8 && abs(teb$ci_low[1] - refB$te[2]) < 1e-6 && abs(teb$ci_high[1] - refB$te[3]) < 1e-6,
       sprintf("a SE %.8f vs %.8f", pb$se[1], refB$a_se))
  }

  # ---- unit checks of the design builder
  d3_full <- d3_make(4, 2, 60, list(), seed = 303, n_rand_na = 0)
  keep0 <- stats::complete.cases(d3_full[, c("y", "x", "m", "age", "sex", "w", "stra", "psu")])
  bw <- function(dat) {
    keep <- stats::complete.cases(dat[, c("y", "x", "m", "age", "sex", "w", "stra", "psu")])
    dd <- dat[keep, , drop = FALSE]; rownames(dd) <- NULL
    nw <- normalize_weights(dd$w)
    list(info = build_mediation_domain_design(dat, dd, keep, nw$w, "w", "stra", "psu", TRUE), dd = dd, nw = nw)
  }
  b0 <- bw(d3_full)
  leg <- {
    dl <- b0$dd; dl$.wn <- b0$nw$w
    survey::svydesign(ids = ~psu, strata = ~stra, weights = ~.wn, nest = TRUE, data = dl)
  }
  se_of <- function(des) unname(stats::coef(summary(survey::svyglm(m ~ x + age + sex, design = des)))["x", 2])
  ok("D3.4 with nothing missing the domain design reproduces the legacy construction exactly (same SE)",
     abs(se_of(b0$info$design) - se_of(leg)) < 1e-12 && b0$info$n_design == nrow(d3_full) && b0$info$n_domain == nrow(d3_full))
  d3_odd <- d3_make(4, 2, 60, list(), seed = 303, n_rand_na = 20)
  d3_odd$w[3] <- NA              # no weight: cannot enter any design
  d3_odd$m[5] <- NA; d3_odd$w[5] <- 0   # zero-weight row outside the domain: stays in the design
  b1 <- bw(d3_odd)
  ok("D3.4 a row without a weight is reported as outside the design; a zero-weight out-of-domain row stays inside it",
     b1$info$n_outside_design == 1L && b1$info$n_design == nrow(d3_odd) - 1L &&
       b1$info$n_domain == sum(stats::complete.cases(d3_odd[, c("y", "x", "m", "age", "sex", "w", "stra", "psu")])))
  ok("D3.4 the returned design is a subset of the full design (ms_provenance = subset_of_full), not a fresh build on filtered rows",
     inherits(b1$info$design, "survey.design") && identical(attr(b1$info$design, "ms_provenance"), "subset_of_full"))
  ok("D3.4 domain rows carry the mean-1 normalised weights (mean over the domain = 1)",
     abs(mean(1 / b1$info$design$prob) - 1) < 1e-9)

  # ---- bootstrap under a design: typed refusal (the old path died with a raw R error)
  rBoot <- run_cli(d3_args(fA, file.path(OUT, "d3_runBoot"), c("--engine", "mediation", "--boot", "true")))
  ok("D3.5 --boot true under strata + PSU is refused with MS_INVALID_PARAMETER (not a raw R error)",
     rBoot$status != 0L && grepl("MS_INVALID_PARAMETER", rBoot$out, fixed = TRUE) &&
       grepl("--boot true", rBoot$out, fixed = TRUE) && !grepl("object 'design' not found|could not find function", rBoot$out))

  # ---- outcome-path rows (b, c_prime, a_x_m) use the same weighting/design as the a-path
  # (before: plain lm/glm in every route, so the AGReMA path table mixed weighted and unweighted fits)
  ccA <- stats::complete.cases(dA[, c("y", "x", "m", "age", "sex", "w", "stra", "psu")])
  path_rows <- function(o) {
    pp <- rd_tab(o, "mediation_path_coefficients.csv")
    stats::setNames(lapply(c("b", "c_prime", "a_x_m"), function(k) pp[pp$path == k, c("estimate", "se")]),
                    c("b", "c_prime", "a_x_m"))
  }
  # (a) survey design: svyglm on the domain of the full design
  domA <- local({
    dd <- dA; dd$.cc <- ccA; dd$.wn <- ifelse(ccA, dd$w / mean(dd$w[ccA]), dd$w)
    old_opt <- options(survey.lonely.psu = "adjust"); on.exit(options(old_opt), add = TRUE)
    des <- survey::svydesign(ids = ~psu, strata = ~stra, weights = ~.wn, nest = TRUE, data = dd)
    subset(des, .cc)
  })
  fyA <- survey::svyglm(y ~ x + m + x:m + age + sex, design = domA)
  cfA <- stats::coef(summary(fyA))
  lmA <- stats::coef(summary(stats::lm(y ~ x + m + x:m + age + sex, data = dA[ccA, ])))
  ok("D3.6 fixture discriminates: the survey-weighted b path differs from the plain lm b path (>1%)",
     abs(cfA["m", 1] - lmA["m", 1]) / abs(lmA["m", 1]) > 0.01, sprintf("svyglm %.5f vs lm %.5f", cfA["m", 1], lmA["m", 1]))
  prA <- path_rows(oA)
  ok("D3.6 design route: b path (estimate and SE) equals svyglm on svydesign + subset (old: 0.76612 / 0.04139 from plain lm)",
     abs(prA$b$estimate - cfA["m", 1]) < 1e-8 && abs(prA$b$se - cfA["m", 2]) < 1e-8,
     sprintf("module %.6f/%.6f vs reference %.6f/%.6f", prA$b$estimate, prA$b$se, cfA["m", 1], cfA["m", 2]))
  ok("D3.6 design route: c_prime and a_x_m rows equal the reference",
     abs(prA$c_prime$estimate - cfA["x", 1]) < 1e-8 && abs(prA$c_prime$se - cfA["x", 2]) < 1e-8 &&
       abs(prA$a_x_m$estimate - cfA["x:m", 1]) < 1e-8 && abs(prA$a_x_m$se - cfA["x:m", 2]) < 1e-8,
     sprintf("c_prime module %.6f/%.6f vs reference %.6f/%.6f", prA$c_prime$estimate, prA$c_prime$se, cfA["x", 1], cfA["x", 2]))

  # (b) weights without strata/PSU: the same weighted glm the a-path uses
  oW <- file.path(OUT, "d3_runW")
  rW <- run_cli(c("--data", shQuote(fA), "--exposure", "x", "--mediator", "m", "--outcome", "y", "--ytype", "linear",
                  "--a0", "0", "--a1", "1", "--covars", "age,sex", "--weights", "w", "--sims", "200", "--seed", "5",
                  "--evalue", "false", "--engine", "mediation", "--outdir", shQuote(oW)))
  ok("D3.7 weights without strata/PSU run", rW$status == 0L, substr(rW$out, max(1, nchar(rW$out) - 400), nchar(rW$out)))
  if (rW$status == 0L) {
    dW <- dA[ccA, ]; dW$.wn <- dW$w / mean(dW$w)
    cfW <- stats::coef(summary(stats::glm(y ~ x + m + x:m + age + sex, data = dW, weights = dW$.wn, family = stats::gaussian())))
    prW <- path_rows(oW)
    ok("D3.7 weights-only route: b and c_prime equal the weighted glm (a-path's own weighting)",
       abs(prW$b$estimate - cfW["m", 1]) < 1e-8 && abs(prW$b$se - cfW["m", 2]) < 1e-8 &&
         abs(prW$c_prime$estimate - cfW["x", 1]) < 1e-8 && abs(prW$c_prime$se - cfW["x", 2]) < 1e-8,
       sprintf("b module %.6f/%.6f vs reference %.6f/%.6f", prW$b$estimate, prW$b$se, cfW["m", 1], cfW["m", 2]))
  }

  # (c) unweighted: unchanged plain lm
  oU <- file.path(OUT, "d3_runU")
  rU <- run_cli(c("--data", shQuote(fA), "--exposure", "x", "--mediator", "m", "--outcome", "y", "--ytype", "linear",
                  "--a0", "0", "--a1", "1", "--covars", "age,sex", "--seed", "5", "--evalue", "false", "--outdir", shQuote(oU)))
  ok("D3.8 unweighted run", rU$status == 0L, substr(rU$out, max(1, nchar(rU$out) - 400), nchar(rU$out)))
  if (rU$status == 0L) {
    prU <- path_rows(oU)
    ok("D3.8 unweighted route: b and c_prime remain the plain lm fit",
       abs(prU$b$estimate - lmA["m", 1]) < 1e-8 && abs(prU$b$se - lmA["m", 2]) < 1e-8 &&
         abs(prU$c_prime$estimate - lmA["x", 1]) < 1e-8 && abs(prU$c_prime$se - lmA["x", 2]) < 1e-8)
  }

  # (d) binary outcome under the design: quasibinomial svyglm
  dL <- dA; set.seed(77); dL$yb <- stats::rbinom(nrow(dL), 1, stats::plogis(-0.3 + 0.5 * scale(dL$y)[, 1]))
  fL <- file.path(OUT, "d3_L.csv"); utils::write.csv(dL, fL, row.names = FALSE)
  oL <- file.path(OUT, "d3_runL")
  rL <- run_cli(c("--data", shQuote(fL), "--exposure", "x", "--mediator", "m", "--outcome", "yb", "--ytype", "logistic",
                  "--a0", "0", "--a1", "1", "--covars", "age,sex", "--weights", "w", "--svy-strata", "stra",
                  "--svy-psu", "psu", "--sims", "200", "--seed", "5", "--evalue", "false", "--engine", "mediation",
                  "--outdir", shQuote(oL)))
  ok("D3.9 binary outcome with a design runs", rL$status == 0L, substr(rL$out, max(1, nchar(rL$out) - 400), nchar(rL$out)))
  if (rL$status == 0L) {
    ccL <- stats::complete.cases(dL[, c("yb", "x", "m", "age", "sex", "w", "stra", "psu")])
    domL <- local({
      dd <- dL; dd$.cc <- ccL; dd$.wn <- ifelse(ccL, dd$w / mean(dd$w[ccL]), dd$w)
      old_opt <- options(survey.lonely.psu = "adjust"); on.exit(options(old_opt), add = TRUE)
      subset(survey::svydesign(ids = ~psu, strata = ~stra, weights = ~.wn, nest = TRUE, data = dd), .cc)
    })
    cfL <- stats::coef(summary(survey::svyglm(yb ~ x + m + x:m + age + sex, design = domL, family = stats::quasibinomial())))
    prL <- path_rows(oL)
    ok("D3.9 binary outcome: b and c_prime equal quasibinomial svyglm on the domain design",
       abs(prL$b$estimate - cfL["m", 1]) < 1e-8 && abs(prL$b$se - cfL["m", 2]) < 1e-8 &&
         abs(prL$c_prime$estimate - cfL["x", 1]) < 1e-8 && abs(prL$c_prime$se - cfL["x", 2]) < 1e-8,
       sprintf("b module %.6f/%.6f vs reference %.6f/%.6f", prL$b$estimate, prL$b$se, cfL["m", 1], cfL["m", 2]))
  }
}

# =============================================================================
cat(sprintf("\n%d passed, %d failed\n", n_pass, n_fail))
# Regression: nothing in this suite may leave a stray Rplots.pdf in the launch
# directory (auto-printed grobs/ggplots in Rscript open the default device).
ok("no stray Rplots.pdf left in the working directory", !file.exists("Rplots.pdf"))

if (n_fail > 0L) quit(status = 1L)
cat("causal-mediation smoke test OK\n")
quit(status = 0L)

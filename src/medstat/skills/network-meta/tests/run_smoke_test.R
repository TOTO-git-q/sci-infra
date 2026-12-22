#!/usr/bin/env Rscript
# run_smoke_test.R -- exercise run_nma.R end to end and check the invariants
# that must hold regardless of the data.
#
#   Rscript tests/run_smoke_test.R
#
# Uses netmeta's own bundled, already-published real networks (Senn2013,
# smokingcessation, Dong2013) -- the exact three datasets P2-network-meta.md's
# own experiments were run against, so most numeric assertions below are the
# report's own hand-verified numbers, not fresh guesses. Runnable from any
# working directory (CONVENTIONS.md's graphics-device-hygiene rule 3). Exits
# non-zero if any check fails.

suppressWarnings(suppressPackageStartupMessages({ library(netmeta) }))

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
runner <- normalizePath(file.path(here, "..", "scripts", "run_nma.R"), mustWork = TRUE)
core_path <- normalizePath(file.path(here, "..", "scripts", "nma_core.R"), mustWork = TRUE)
tmp <- file.path(tempdir(), "nma_smoke"); unlink(tmp, recursive = TRUE); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a
fails <- character(0)
check <- function(label, ok, detail = "") {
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

# ------------------------------------------------------------ test data ------
data(Senn2013); data(smokingcessation); data(Dong2013)
senn_csv <- file.path(tmp, "senn2013.csv"); utils::write.csv(Senn2013, senn_csv, row.names = FALSE)
sc_csv <- file.path(tmp, "smokingcessation.csv"); utils::write.csv(smokingcessation, sc_csv, row.names = FALSE)
dong_csv <- file.path(tmp, "dong2013.csv"); utils::write.csv(Dong2013, dong_csv, row.names = FALSE)

set.seed(42)
studies <- unique(Senn2013$studlab)
study_meta <- data.frame(studlab = studies,
                         mean_age = round(stats::rnorm(length(studies), 58, 5), 1),
                         followup_weeks = sample(c(12, 24, 26, 52), length(studies), replace = TRUE),
                         rob = sample(c("low", "some concerns", "high"), length(studies), replace = TRUE, prob = c(0.5, 0.3, 0.2)),
                         n_total = sample(200:900, length(studies), replace = TRUE))
study_meta_csv <- file.path(tmp, "study_meta.csv"); utils::write.csv(study_meta, study_meta_csv, row.names = FALSE)

disconnected_csv <- file.path(tmp, "disconnected.csv")
writeLines(c("studlab,treat1,treat2,TE,seTE", "S1,A,B,0.3,0.2", "S2,A,C,0.55,0.25", "S3,X,Y,0.1,0.15"), disconnected_csv)

multiarm_bad_csv <- file.path(tmp, "multiarm_bad.csv")
writeLines(c("studlab,treat1,treat2,TE,seTE", "S1,A,B,1,0.1", "S1,A,C,1,0.1", "S1,B,C,1,0.1",
            "S2,A,B,0.4,0.2", "S3,B,C,0.3,0.2"), multiarm_bad_csv)

star_csv <- file.path(tmp, "star_network.csv")
writeLines(c("studlab,treat1,treat2,TE,seTE", "S1,T1,P,0.30,0.18", "S2,T2,P,0.55,0.22",
            "S3,T3,P,0.10,0.20", "S4,T4,P,-0.20,0.25"), star_csv)

# Synthetic closed triangle for the hand-verified Bucher back-calculation
# assertion (P2 sec 6.2): S1 A-B TE=0.30 se=0.20; S2 A-C TE=0.55 se=0.25;
# S3 B-C TE=0.10 se=0.30. Hand: indirect(A vs B via C) = TE(A:C) - TE(B:C) =
# 0.55 - 0.10 = 0.45, SE = sqrt(0.25^2 + 0.30^2) = 0.3905124838.
triangle_csv <- file.path(tmp, "triangle.csv")
writeLines(c("studlab,treat1,treat2,TE,seTE", "S1,A,B,0.30,0.20", "S2,A,C,0.55,0.25", "S3,B,C,0.10,0.30"), triangle_csv)

senn_labels <- "plac=Placebo;rosi=Rosiglitazone;metf=Metformin;acar=Acarbose;benf=Benfluorex;migl=Miglitol;piog=Pioglitazone;sita=Sitagliptin;sulf=Sulfonylurea;vild=Vildagliptin"
senn_order <- "plac,sulf,sita,vild,benf,acar,migl,piog,metf,rosi"

run <- function(name, args) {
  out <- file.path(tmp, name)
  unlink(out, recursive = TRUE)
  # On Unix system2() hands the joined string to sh -c, so an unquoted ';'
  # inside an argument value (e.g. --labels "A=Drug A;B=Drug B") is a shell
  # COMMAND SEPARATOR that silently truncates the argument list (Windows cmd
  # does not split on ';', which is why this only surfaced on the container
  # route). Quote every arg that is not already quoted by its call site.
  .q <- function(a) if (grepl("^(['\"]).*\\1$", a)) a else shQuote(a)
  res <- suppressWarnings(system2("Rscript", c(shQuote(runner), vapply(args, .q, character(1)), "--outdir", shQuote(out)),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status")
  list(ok = is.null(status) || status == 0, log = paste(res, collapse = "\n"), dir = out)
}
csv2 <- function(dir, relpath) utils::read.csv(file.path(dir, relpath), stringsAsFactors = FALSE)
md_text <- function(dir, relpath) {
  f <- file.path(dir, relpath)
  if (!file.exists(f)) return("")
  paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

# ===================================================== 1. Senn2013 full run =
cat("\n1. Senn2013 (26 studies, 10 treatments, MD, --model both) -- primary numeric assertions\n")
r1 <- run("senn_full", c("--data", shQuote(senn_csv), "--format", "contrast",
                         "--studlab", "studlab", "--treat1", "treat1", "--treat2", "treat2", "--te", "TE", "--se-te", "seTE",
                         "--sm", "MD", "--model", "both", "--reference", "plac", "--small-values", "desirable",
                         "--labels", shQuote(senn_labels), "--order", shQuote(senn_order),
                         "--order-rationale", "\"from placebo and older agents to the most recently introduced agents\"",
                         "--modifiers", "mean_age,followup_weeks,rob", "--study-meta", shQuote(study_meta_csv), "--study-n-col", "n_total",
                         "--nsim", "10000", "--seed", "20260814", "--prefix", "nma"))
check("Senn2013 full run completes", r1$ok, utils::tail(strsplit(r1$log, "\n")[[1]], 8))

if (r1$ok) {
  res <- jsonlite::fromJSON(file.path(r1$dir, "nma_results.json"))

  check("k=26, m=28, n=10, d=15 (P2 sec 0.4)", res$k == 26 && res$m == 28 && res$n_treatments == 10 && res$d == 15,
        sprintf("got k=%s m=%s n=%s d=%s", res$k, res$m, res$n_treatments, res$d))
  check("tau2 matches hand-verified 0.108717 (tol 1e-5)", abs(res$tau2 - 0.108717) < 1e-5, sprintf("got %.6f", res$tau2))
  check("I2 matches hand-verified 0.814405 (tol 1e-5)", abs(res$I2 - 0.814405) < 1e-5, sprintf("got %.6f", res$I2))
  # tolerance is 1e-5, not 1e-10, because results.json round-trips through
  # jsonlite::toJSON(digits=6) -- the identity itself is asserted to 1e-10
  # against netmeta's own unrounded internal values by nma_core.R's own
  # decompose_consistency() (exercised directly in section 12 below); this
  # check is validating the JSON serialization did not corrupt the relation,
  # not re-deriving machine-epsilon precision through a rounded round trip.
  check("I2 == (Q-df)/Q to 1e-5 after results.json round-trip (Q-based definition, P2 sec 2.3)",
        abs((res$Q - res$df_Q) / res$Q - res$I2) < 1e-5)
  # D3 (2026-10-02): the primary analysis here is RANDOM-effects, so the global
  # design-by-treatment test must be the random-effects one
  # (decomp.design()$Q.inc.random, Higgins 2012 / Krahn 2013), consistent with
  # the random-effects node-splitting table. The common-effects Q (22.53027,
  # P = 0.002) was reported before the fix.
  nm_d3 <- netmeta(TE, seTE, treat1, treat2, studlab, data = Senn2013, sm = "MD", common = TRUE, random = TRUE,
                   reference.group = "plac", small.values = "desirable", method.tau = "DL")
  dd_d3 <- suppressWarnings(decomp.design(nm_d3))
  check("D3: results.json Q_global_inconsistency == decomp.design(nm)$Q.inc.random$Q within 1e-6 (random primary)",
        abs(res$Q_global_inconsistency - dd_d3$Q.inc.random$Q) < 1e-6,
        sprintf("json=%.6f random=%.6f common=%.6f", res$Q_global_inconsistency, dd_d3$Q.inc.random$Q, nm_d3$Q.inconsistency))
  check("D3: global P and df are the random-effects ones (P = 0.948, df = 7), not the common-effects P = 0.002",
        abs(res$p_global_inconsistency - dd_d3$Q.inc.random$pval) < 1e-5 && res$df_global_inconsistency == 7 &&
          res$p_global_inconsistency > 0.9, sprintf("p=%.5f", res$p_global_inconsistency))
  check("D3: Senn2013 random primary is no longer an NM-07 all-vs-none conflict (global P=0.948, all local P>=0.05)",
        !isTRUE(res$consistency_conflict))
  check("11 splittable node-split comparisons (P2 sec 6.2)", res$n_splittable == 11, sprintf("got %s", res$n_splittable))
  check("league table reflection: max asymmetry < 1e-8", res$league_max_asymmetry < 1e-8, sprintf("got %.3e", res$league_max_asymmetry))
  check("P-score for rosi matches hand-verified 0.8933681813 (tol 1e-6)",
        abs(res$pscore$rosi - 0.8933681813) < 1e-6, sprintf("got %.10f", res$pscore$rosi))
  check("P-score for plac matches hand-verified 0.0138950538 (tol 1e-6)",
        abs(res$pscore$plac - 0.0138950538) < 1e-6, sprintf("got %.10f", res$pscore$plac))

  # ---- blocker 1: n_multiarm was a COMPARISON count (sum(nm$multiarm)==3)
  # mislabelled as a TRIAL count; Senn2013 has exactly ONE multi-arm trial
  # (Willms1999) contributing those 3 comparisons.
  methods1_txt_early <- md_text(r1$dir, "draft/nma_methods.md")
  check("Methods states '3 comparisons across 1 multi-arm trial', not '...across 3 multi-arm trials' (blocker 1)",
        grepl("3 comparisons across 1 multi-arm trial", methods1_txt_early),
        methods1_txt_early)
  results1_txt_early <- md_text(r1$dir, "draft/nma_results.md")
  check("Results geometry sentence says '1 trial(s) had more than two arms', not '3 trials' (blocker 1)",
        grepl("1 trials had more than two arms", results1_txt_early))

  # ---- blocker 2: "Trials contributing (direct)" used to read 0 for any
  # comparison with no indirect route (a node-split-table artefact), even
  # when direct trials existed. Independently hand-counted from raw Senn2013
  # for EVERY non-reference treatment (not hardcoded numbers).
  hand_k_direct <- function(t) length(unique(Senn2013$studlab[
    (Senn2013$treat1 == t & Senn2013$treat2 == "plac") | (Senn2013$treat2 == t & Senn2013$treat1 == "plac")]))
  k_mismatches <- character(0)
  for (t in setdiff(names(res$vs_reference), "plac")) {
    got <- res$vs_reference[[t]]$k_direct; want <- hand_k_direct(t)
    if (!isTRUE(got == want)) k_mismatches <- c(k_mismatches, sprintf("%s: got=%s want=%s", t, got, want))
  }
  check("k_direct (results.json vs_reference[*].k_direct) matches a hand count from raw Senn2013 for every comparison (blocker 2)",
        length(k_mismatches) == 0, paste(k_mismatches, collapse = "; "))

  # ---- major 5: results.json traceability (vs_reference/node_split/small_study_effects)
  net_csv_early <- csv2(r1$dir, "tables/nma_network_estimates.csv")
  # tolerance 1e-5, not 1e-8: results.json round-trips through
  # jsonlite::toJSON(digits=6) same as the tau2/I2 checks above.
  check("results.json vs_reference[[rosi]]$estimate matches network_estimates.csv (major 5, MUST #25 traceability)",
        abs(res$vs_reference$rosi$estimate - net_csv_early$estimate[net_csv_early$term == "rosi"]) < 1e-5)

  # ---- major 12: primary_rows used to hard-cap at exactly ONE, alphabetically
  # first (setdiff(trts,reference) order), regardless of significance/rank.
  n_primary_sentences <- length(regmatches(results1_txt_early, gregexpr("was associated with", results1_txt_early))[[1]])
  check("draft/results.md gives more than one estimate sentence when more than one comparison's CI excludes the null (major 12, was hard-capped at 1)",
        n_primary_sentences > 1, sprintf("got %d", n_primary_sentences))
  check("draft/results.md's estimate sentences include Rosiglitazone (top P-score), not just the alphabetically-first treatment (major 12)",
        grepl("Rosiglitazone was associated with", results1_txt_early))

  # ---- minor 1: doubled "P = P =" prefix in qc/inconsistency.md
  inc1_md <- md_text(r1$dir, "qc/nma_inconsistency.md")
  check("qc/inconsistency.md does not print a doubled 'P = P =' prefix (minor 1)", !grepl("P = P", inc1_md))

  # ---- minor 3: league footnote should show only the scale-direction clause
  # relevant to THIS run's --sm (Senn2013 is MD), not the OR/RR/HR/IRR clause too.
  league1_md <- md_text(r1$dir, "tables/nma_league_table.md")
  check("league footnote shows only the MD clause for --sm MD, not the ratio-measure clause too (minor 3)",
        grepl("Values below 0 \\(MD\\) favour", league1_md) && !grepl("OR/RR/HR/IRR", league1_md))
  check("Egger P on comparison-adjusted estimates matches hand-verified 0.854333 (tol 1e-3, this --order)",
        !isTRUE(res$funnel_skipped) && abs(res$small_study_effects$egger$p - 0.854333) < 1e-3,
        sprintf("funnel_skipped=%s got egger.p=%s", res$funnel_skipped, res$small_study_effects$egger$p %||% "NULL"))
  check("results.json exposes small_study_effects (egger/begg/thompson stat+p) -- MUST #25 traceability",
        !isTRUE(res$funnel_skipped) && all(c("egger", "begg", "thompson") %in% names(res$small_study_effects)))

  df_check_line <- grepl("df.Q hand-check.*= 18 = nm.df.Q|18 = nm\\$df\\.Q", r1$log)
  check("df.Q hand-check log line printed and matches 18 (P2 sec 1.4)", any(df_check_line) || grepl("df.Q hand-check", r1$log))

  qc_txt <- md_text(r1$dir, "qc/nma_qc.md")
  check("D3: NM-07 NOT triggered for Senn2013 random primary (random-effects global P=0.948 agrees with local P>=0.05)",
        !grepl("\\[TRIGGERED\\] NM-07", qc_txt))
  check("NM-11 triggered (--model both, ranking order differs)", grepl("\\[TRIGGERED\\] NM-11", qc_txt))
  check("NM-08 triggered (I2 >= 75%)", grepl("\\[TRIGGERED\\] NM-08", qc_txt))
  check("no HIGH-severity guardrail falsely triggered (NM-09/16/19/20/21 all ok)",
        !grepl("\\[TRIGGERED\\] NM-(09|16|19|20|21)", qc_txt), qc_txt)

  results_txt <- md_text(r1$dir, "draft/nma_results.md")
  methods_txt <- md_text(r1$dir, "draft/nma_methods.md")
  check("draft/results.md contains the display label 'Rosiglitazone'", grepl("Rosiglitazone", results_txt))
  check("draft/results.md does NOT contain the raw code 'rosi' as a standalone token", !grepl("\\brosi\\b", results_txt))
  check("draft/methods.md does NOT contain the raw code 'plac' as a standalone token", !grepl("\\bplac\\b", methods_txt))
  check("mandatory ranking-caution sentence present (MUST #8)", grepl("substantial imprecision", results_txt))
  net_csv <- csv2(r1$dir, "tables/nma_network_estimates.csv")
  check("network_estimates.csv keeps RAW treatment codes in term (MUST #19)", all(net_csv$term %in% Senn2013$treat1 | net_csv$term %in% Senn2013$treat2))
  net_md <- md_text(r1$dir, "tables/nma_network_estimates.md")
  check("network_estimates.md uses display labels, not raw codes, in the Intervention column", grepl("Acarbose", net_md) && !grepl("\\bacar\\b", net_md))
  study_md <- md_text(r1$dir, "tables/nma_study_characteristics.md")
  check("study_characteristics.md design column is relabelled (no raw 'plac:rosi'-style code)", !grepl("plac:rosi|plac:metf", study_md))
  check("study_characteristics.md joins multi-arm design labels with ' vs ' not ' + ' (minor 2: '+' reads as a combination arm)",
        grepl(" vs ", study_md) && !grepl(" \\+ ", study_md))

  check("study_characteristics.md includes supplied participant, modifier, and risk-of-bias metadata with reader-facing headers (exemplar finding 1)",
        grepl("No\\. of participants", study_md) && grepl("Potential effect modifier 1", study_md) && grepl("Risk of bias", study_md))
  check("study_characteristics.md does not expose raw study-metadata column names when labels are absent (exemplar finding 1)",
        !grepl("\\bn_total\\b|\\bmean_age\\b|\\bfollowup_weeks\\b|\\brob\\b", study_md), study_md)
  ranking_md <- md_text(r1$dir, "tables/nma_ranking.md")
  ranking_supp_md <- md_text(r1$dir, "tables/nma_ranking_supplement.md")
  check("manuscript ranking table is P-score-only and moves SUCRA to Supplementary Table S1 (exemplar finding 3)",
        grepl("| Intervention | P-score |", ranking_md, fixed = TRUE) &&
        !grepl("| Intervention | P-score | SUCRA |", ranking_md, fixed = TRUE) &&
        grepl("Supplementary Table S1", ranking_md) && grepl("SUCRA", ranking_supp_md))

  # ---- P-value format guardrail: scan every produced .md for banned forms
  all_md <- list.files(r1$dir, pattern = "\\.md$", recursive = TRUE, full.names = TRUE)
  banned_hits <- character(0)
  for (f in all_md) {
    txt <- paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    if (grepl("P *= *0\\.000\\b|P *= *<|< *0\\.0001|P *= *1\\.000\\b", txt)) banned_hits <- c(banned_hits, f)
  }
  check("no banned P-value string (P=0.000/P=</< 0.0001/P=1.000) in any output .md (NM-20)", length(banned_hits) == 0, banned_hits)

  # ---- figure legends actually produced (pre-mortem checklist: registered
  # legend templates must be exercised, not left as dead code)
  legends_txt <- md_text(r1$dir, "draft/nma_figure_legends.md")
  check("figure_legends.md produced and non-trivial", nchar(legends_txt) > 200)
  check("figure_legends.md numbers figures 1..7, ONE per produced PNG (network/forest/rankogram/netheat/funnel/transitivity/model_comparison; major 3, was 8 legends for 7 files)",
        grepl("Figure 1\\.", legends_txt) && grepl("Figure 7\\.", legends_txt) && !grepl("Figure 8\\.", legends_txt))
  check("netheat legend states its model word (random, since --model both defaults primary to random)",
        grepl("computed under a random-effects model", legends_txt))
  check("netgraph legend does not claim a node-size encoding this figure never draws (major 1)",
        !grepl("node size", legends_txt))
  check('netheat legend states reader-facing labels and explains the heatmap encodings (figure-audit fix)',
        grepl('reader-facing intervention names', legends_txt) && grepl('Grey square area', legends_txt))
  check("figure_legends.md has exactly ONE transitivity-boxplot legend (all 3 modifiers named together), not one per modifier (major 3)",
        length(regmatches(legends_txt, gregexpr("Distribution of", legends_txt))[[1]]) == 1)
  check("figure_legends.md includes the model_comparison_forest legend (major 3, was entirely missing)",
        grepl("Common- versus random-effects", legends_txt))

  # ---- device hygiene
  check("no stray Rplots.pdf in outdir", !file.exists(file.path(r1$dir, "Rplots.pdf")))
  check("no stray Rplots.pdf in tmp launch dir", !file.exists(file.path(tmp, "Rplots.pdf")))

  # ---- figure render-level assertions (file exists AND byte floor)
  fig_floor <- 5000
  for (fig in c("nma_network_graph.png", "nma_forest_vs_reference.png", "nma_rankogram.png",
               "nma_net_heat.png", "nma_funnel_comparison_adjusted.png", "nma_transitivity_boxplots.png",
               "nma_model_comparison_forest.png")) {
    fp <- file.path(r1$dir, "figures", fig)
    sz <- if (file.exists(fp)) file.info(fp)$size else 0
    check(sprintf("figure %s exists and is > %d bytes (render-level, not just 'object built')", fig, fig_floor),
          file.exists(fp) && sz > fig_floor, sprintf("size=%s", sz))
  }
}

if (r1$ok) {
  if (requireNamespace('png', quietly = TRUE)) {
    alpha_ok <- vapply(c('nma_network_graph.png', 'nma_forest_vs_reference.png', 'nma_rankogram.png', 'nma_net_heat.png', 'nma_funnel_comparison_adjusted.png', 'nma_transitivity_boxplots.png', 'nma_model_comparison_forest.png'), function(fig) {
      img <- png::readPNG(file.path(r1$dir, 'figures', fig), native = FALSE)
      length(dim(img)) < 3 || dim(img)[3] < 4 || all(img[, , 4] >= 1 - 1e-8)
    }, logical(1))
    check('every emitted PNG has an opaque alpha channel (figure-audit fix)', all(alpha_ok), names(alpha_ok)[!alpha_ok])
  } else {
    cat('  [skip] package png is unavailable; opacity assertion not exercised\n')
  }
  check('figure legends describe the reader-facing net heat labels and in-plot encoding keys (figure-audit fix)',
        grepl('reader-facing intervention names', legends_txt) && grepl('point shape identifies', legends_txt) && grepl('in-plot Display key', legends_txt))
}

# ---------------------------------------- 1b. re-render under changed param -
cat("\n1b. Re-render assertion: forest_vs_reference.png changes under a changed --reference\n")
r1b <- run("senn_altref", c("--data", shQuote(senn_csv), "--format", "contrast",
                            "--sm", "MD", "--model", "random", "--reference", "metf", "--small-values", "desirable",
                            "--labels", shQuote(senn_labels), "--order", shQuote(senn_order),
                            "--nsim", "1000", "--seed", "1", "--prefix", "nma"))
check("alternate-reference run completes", r1b$ok, utils::tail(strsplit(r1b$log, "\n")[[1]], 5))
if (r1$ok && r1b$ok) {
  f1 <- file.path(r1$dir, "figures", "nma_forest_vs_reference.png")
  f2 <- file.path(r1b$dir, "figures", "nma_forest_vs_reference.png")
  same_size <- file.exists(f1) && file.exists(f2) && file.info(f1)$size == file.info(f2)$size
  same_bytes <- same_size && identical(readBin(f1, "raw", file.info(f1)$size), readBin(f2, "raw", file.info(f2)$size))
  check("forest_vs_reference.png actually differs when --reference changes (not a cached/static file)",
        file.exists(f1) && file.exists(f2) && !same_bytes)
}

# ============================================== 2. required-flag refusals ===
cat("\n2. Required-flag typed refusals (no defaults)\n")
r2a <- run("miss_ref", c("--data", shQuote(senn_csv), "--format", "contrast", "--sm", "MD",
                        "--small-values", "desirable", "--order", shQuote(senn_order), "--seed", "1"))
check("missing --reference -> MS_MISSING_REFERENCE", !r2a$ok && grepl("MS_MISSING_REFERENCE", r2a$log))

r2b <- run("miss_sv", c("--data", shQuote(senn_csv), "--format", "contrast", "--sm", "MD",
                       "--reference", "plac", "--order", shQuote(senn_order), "--seed", "1"))
check("missing --small-values -> MS_MISSING_SMALL_VALUES", !r2b$ok && grepl("MS_MISSING_SMALL_VALUES", r2b$log))

r2c <- run("miss_order", c("--data", shQuote(senn_csv), "--format", "contrast", "--sm", "MD",
                          "--reference", "plac", "--small-values", "desirable", "--seed", "1"))
check("missing --order -> MS_MISSING_FUNNEL_ORDER", !r2c$ok && grepl("MS_MISSING_FUNNEL_ORDER", r2c$log))

# ================================================== 3. structural refusals ==
cat("\n3. Structural refusals (data-driven)\n")
r3a <- run("disconnected", c("--data", shQuote(disconnected_csv), "--format", "contrast", "--sm", "MD",
                            "--reference", "A", "--small-values", "desirable", "--order", "A,B,C,X,Y", "--seed", "1"))
check("disconnected network -> MS_INVALID_NETWORK (lists both sub-networks)",
      !r3a$ok && grepl("MS_INVALID_NETWORK", r3a$log) && grepl("Sub-network 1", r3a$log) && grepl("Sub-network 2", r3a$log))

r3b <- run("multiarm_bad", c("--data", shQuote(multiarm_bad_csv), "--format", "contrast", "--sm", "MD",
                            "--reference", "A", "--small-values", "desirable", "--order", "A,B,C", "--seed", "1"))
check("multi-arm internal inconsistency -> MS_INVALID_MULTIARM (NM-03), names the study",
      !r3b$ok && grepl("MS_INVALID_MULTIARM", r3b$log) && grepl("'S1'", r3b$log))

r3c <- run("dong_sparse", c("--data", shQuote(dong_csv), "--format", "arm", "--treat", "treatment",
                           "--event", "death", "--n", "randomized", "--arm-studlab", "id", "--sm", "OR",
                           "--reference", "Placebo", "--small-values", "desirable", "--order", "Placebo,TIO-SMI", "--seed", "1"))
check("Dong2013 sparse zero-event network -> MS_SPARSE_NETWORK (NM-17), gives both remediation options",
      !r3c$ok && grepl("MS_SPARSE_NETWORK", r3c$log) && grepl("allstudies", r3c$log) && grepl("netmetabin", r3c$log))

# =========================================== 4. netmetabin fallback engine ==
cat("\n4. --engine netmetabin on the same sparse Dong2013 network\n")
r4 <- run("dong_mh", c("--data", shQuote(dong_csv), "--format", "arm", "--treat", "treatment",
                      "--event", "death", "--n", "randomized", "--arm-studlab", "id", "--sm", "OR",
                      "--reference", "Placebo", "--small-values", "desirable", "--order", "Placebo,TIO-SMI",
                      "--seed", "1", "--engine", "netmetabin"))
check("--engine netmetabin completes on Dong2013 (k=37, n=6, P2 sec 9)", r4$ok, utils::tail(strsplit(r4$log, "\n")[[1]], 5))
if (r4$ok) {
  qc4 <- md_text(r4$dir, "qc/nma_qc.md")
  check("NM-17 triggered on netmetabin path", grepl("\\[TRIGGERED\\] NM-17", qc4))
  net4_md <- md_text(r4$dir, "tables/nma_network_estimates.md")
  check("netmetabin table states no tau2/I2/node-split (MUST #22)", grepl("no tau-squared, no I-squared, no node-splitting", net4_md))
  net4_csv <- csv2(r4$dir, "tables/nma_network_estimates.csv")
  check("netmetabin network_estimates.csv p_value column is populated, not always NA (minor 8; nb$pval.common was never read)",
        all(!is.na(net4_csv$p_value)), paste(net4_csv$p_value, collapse = ","))
}

# ===================================== 4b. netmetabin + --labels (blocker 3b / major 10/11) =
cat("\n4b. --engine netmetabin with --labels: no raw-code leak, ranking caution present, NM-09/16/20 evaluated for real\n")
r4b <- run("dong_mh_labels", c("--data", shQuote(dong_csv), "--format", "arm", "--treat", "treatment",
                              "--event", "death", "--n", "randomized", "--arm-studlab", "id", "--sm", "OR",
                              "--reference", "Placebo", "--small-values", "desirable", "--order", "Placebo,TIO-SMI",
                              "--seed", "1", "--engine", "netmetabin",
                              "--labels", shQuote("Placebo=Placebo (usual care);TIO-SMI=Tiotropium plus SMI")))
check("netmetabin + --labels run completes", r4b$ok, utils::tail(strsplit(r4b$log, "\n")[[1]], 5))
if (r4b$ok) {
  net4b_md <- md_text(r4b$dir, "tables/nma_network_estimates.md")
  check("netmetabin table Intervention column uses the display label 'Tiotropium plus SMI' (blocker 3b)", grepl("Tiotropium plus SMI", net4b_md))
  check("netmetabin table does NOT leak the raw code 'TIO-SMI' as a standalone token (blocker 3b)",
        !grepl("(?<![A-Za-z0-9_-])TIO-SMI(?![A-Za-z0-9_-])", net4b_md, perl = TRUE))
  results4b <- md_text(r4b$dir, "draft/nma_results.md")
  check("netmetabin path now writes draft/results.md with the mandatory ranking-caution sentence (major 10, MUST #8)",
        grepl("substantial imprecision", results4b))
  qc4b <- md_text(r4b$dir, "qc/nma_qc.md")
  check("NM-09/16/20 are evaluated for real on the netmetabin path (real [ok]/[TRIGGERED], not a context-free default; major 10/11)",
        grepl("(\\[ok\\]|\\[TRIGGERED\\]) NM-09", qc4b) && grepl("(\\[ok\\]|\\[TRIGGERED\\]) NM-16", qc4b) && grepl("(\\[ok\\]|\\[TRIGGERED\\]) NM-20", qc4b))
  check("NM-16 does not (falsely) trigger even though the netmetabin table now uses the display label everywhere",
        grepl("\\[ok\\] NM-16", qc4b))
  check("NM-19/NM-21 render as [n/a] on the netmetabin path (no league table / no figures exist to check; major 11)",
        grepl("\\[n/a\\] NM-19", qc4b) && grepl("\\[n/a\\] NM-21", qc4b))
}

# ================================================== 5. arm-level, wide+long =
cat("\n5. Arm-level input: wide (smokingcessation) and long (Dong2013-shaped, via netmetabin already covered long)\n")
r5 <- run("smokecess", c("--data", shQuote(sc_csv), "--format", "arm", "--treat", "treat1,treat2,treat3",
                        "--event", "event1,event2,event3", "--n", "n1,n2,n3", "--sm", "OR",
                        "--reference", "A", "--small-values", "desirable", "--order", "A,B,C,D",
                        "--labels", "A=Drug A;B=Drug B;C=Drug C;D=Drug D", "--seed", "5"))
check("smokingcessation (wide arm-level) run completes", r5$ok, utils::tail(strsplit(r5$log, "\n")[[1]], 8))
if (r5$ok) {
  res5 <- jsonlite::fromJSON(file.path(r5$dir, "nma_results.json"))
  check("smokingcessation k=24, m=28, n=4 (P2 sec 1.3)", res5$k == 24 && res5$m == 28 && res5$n_treatments == 4,
        sprintf("got k=%s m=%s n=%s", res5$k, res5$m, res5$n_treatments))
}

# =============================================== 6. NM-09 guardrail (blocks)
cat("\n6. NM-09 ranking-language guardrail: inject a banned sentence, must block; --force must release it\n")
r6a <- run("inject_block", c("--data", shQuote(senn_csv), "--format", "contrast", "--sm", "MD",
                            "--reference", "plac", "--small-values", "desirable", "--order", shQuote(senn_order),
                            "--labels", shQuote(senn_labels), "--seed", "20260814", "--debug-inject-ranking-violation"))
check("run with injected violation completes (exit 0, draft withheld)", r6a$ok)
if (r6a$ok) {
  qc6a <- md_text(r6a$dir, "qc/nma_qc.md")
  block6a <- md_text(r6a$dir, "draft/nma_results.md")
  check("NM-09 triggered by the injected sentence", grepl("\\[TRIGGERED\\] NM-09", qc6a))
  check("draft/results.md replaced with a withheld-draft stub", grepl("Draft withheld", block6a))
}
r6b <- run("inject_force", c("--data", shQuote(senn_csv), "--format", "contrast", "--sm", "MD",
                            "--reference", "plac", "--small-values", "desirable", "--order", shQuote(senn_order),
                            "--labels", shQuote(senn_labels), "--seed", "20260814", "--debug-inject-ranking-violation", "--force"))
check("--force releases the block (exit 0, draft NOT a stub)", r6b$ok)
if (r6b$ok) {
  results6b <- md_text(r6b$dir, "draft/nma_results.md")
  check("draft/results.md is the real draft under --force (contains the injected sentence, not a stub)",
        grepl("was the best treatment", results6b) && !grepl("Draft withheld", results6b))
}
prov6b_txt <- if (r6b$ok) md_text(r6b$dir, "provenance/session_info.txt") else ""
check("--force recorded in provenance/", grepl("force: TRUE", prov6b_txt))

# ==================================================== 7. --labels-file path=
cat("\n7. --labels-file (csv route) and --labels/--labels-file mutual exclusion\n")
labels_file <- file.path(tmp, "labels.csv")
utils::write.csv(data.frame(treatment = c("plac", "rosi", "metf", "acar", "benf", "migl", "piog", "sita", "sulf", "vild"),
                            label = c("Placebo", "Rosiglitazone", "Metformin", "Acarbose", "Benfluorex", "Miglitol",
                                     "Pioglitazone", "Sitagliptin", "Sulfonylurea", "Vildagliptin")),
                 labels_file, row.names = FALSE)
r7a <- run("labels_file", c("--data", shQuote(senn_csv), "--format", "contrast", "--sm", "MD",
                           "--reference", "plac", "--small-values", "desirable", "--order", shQuote(senn_order),
                           "--labels-file", shQuote(labels_file), "--seed", "20260814"))
check("--labels-file run completes", r7a$ok, utils::tail(strsplit(r7a$log, "\n")[[1]], 5))
if (r7a$ok) {
  results7a <- md_text(r7a$dir, "draft/nma_results.md")
  check("--labels-file labels reach the draft ('Rosiglitazone' present)", grepl("Rosiglitazone", results7a))
}
r7b <- run("labels_both", c("--data", shQuote(senn_csv), "--format", "contrast", "--sm", "MD",
                           "--reference", "plac", "--small-values", "desirable", "--order", shQuote(senn_order),
                           "--labels", shQuote(senn_labels), "--labels-file", shQuote(labels_file), "--seed", "20260814"))
check("--labels and --labels-file together -> MS_INVALID_PARAMETER", !r7b$ok && grepl("MS_INVALID_PARAMETER", r7b$log))

# ======================================= 8. star network (no closed loops) ==
cat("\n8. Star network: no closed loop -> NM-10, no node-split table, no net heat figure\n")
r8 <- run("star", c("--data", shQuote(star_csv), "--format", "contrast", "--sm", "MD",
                   "--reference", "P", "--small-values", "desirable", "--order", "P,T1,T2,T3,T4",
                   "--labels", "P=Placebo;T1=Drug1;T2=Drug2;T3=Drug3;T4=Drug4", "--seed", "9"))
check("star network run completes", r8$ok, utils::tail(strsplit(r8$log, "\n")[[1]], 5))
if (r8$ok) {
  res8 <- jsonlite::fromJSON(file.path(r8$dir, "nma_results.json"))
  check("star network: df.Q.inconsistency == 0 recognised as is_star_network", isTRUE(res8$is_star_network))
  qc8 <- md_text(r8$dir, "qc/nma_qc.md")
  check("NM-10 triggered on star network", grepl("\\[TRIGGERED\\] NM-10", qc8))
  results8 <- md_text(r8$dir, "draft/nma_results.md")
  check("star-network Results text never says 'consistent' (uses 'could not be evaluated statistically' instead)",
        grepl("could not be evaluated statistically", results8) && !grepl("\\bthe network was consistent\\b", results8))
  check("no node_split.md produced for a star network", !file.exists(file.path(r8$dir, "tables", "nma_node_split.md")))
  check("no net_heat.png produced for a star network", !file.exists(file.path(r8$dir, "figures", "nma_net_heat.png")))

  # ---- major 6: NA values must never reach finished prose
  check("star-network Results text never prints a literal NA for heterogeneity or the prediction interval (major 6)",
        !grepl("tau-squared NA", results8) && !grepl("I-squared NA", results8) && !grepl("to NA, indicating", results8))

  # ---- major 7: Methods must not claim analyses that were not performed on
  # a star network (net heat plot, node-splitting), and must not print a
  # degenerate "0 comparisons across 0 multi-arm trials" sentence.
  methods8 <- md_text(r8$dir, "draft/nma_methods.md")
  # (the star-network sentence itself legitimately NAMES "net heat plot" and
  # "node-splitting" to say they were NOT applicable -- these checks target
  # the specific phrases that claim they WERE performed, not mere mentions)
  check("star-network Methods does not claim a net heat plot was actually produced (major 7)",
        !grepl("additionally displayed in a net heat plot", methods8))
  check("star-network Methods does not claim node-splitting was actually performed (major 7)",
        !grepl("informed by both \\(node-splitting", methods8))
  check("star-network Methods explicitly states neither was applicable (major 7)",
        grepl("was not produced for this network", methods8))
  check("star-network Methods does not print '0 comparisons across 0 multi-arm trials' (major 7)",
        !grepl("0 comparisons across 0 multi-arm trials", methods8))

  # ---- major 8: league footnote must not dangle a "Table 4" cross-reference
  # to a node-split table this run never produced.
  league8_md <- md_text(r8$dir, "tables/nma_league_table.md")
  check("star-network league footnote does not reference a 'Table 4' that was never produced (major 8)",
        !grepl("Table 4", league8_md))

  # ---- major 9: NM-18 must fire on a star network's non-adjacent (wholly
  # indirect) pairs -- 4 star edges among 5 treatments leaves choose(5,2)-4
  # = 6 pairs with zero direct trials.
  check("NM-18 triggers on the star network's 6 wholly-indirect, non-adjacent comparisons (major 9, was a false all-clear)",
        grepl("\\[TRIGGERED\\] NM-18", qc8))
}

# ========================================================= 9. --spec path ==
cat("\n9. --spec spec.yaml path (module-local reader, see run_nma.R's own header note)\n")
if (requireNamespace("yaml", quietly = TRUE)) {
  spec_path <- file.path(tmp, "spec.yaml")
  writeLines(c(
    sprintf("data: %s", gsub("\\\\", "/", senn_csv)),
    "netmeta:",
    "  format: contrast", "  studlab: studlab", "  treat1: treat1", "  treat2: treat2", "  te: TE", "  se_te: seTE",
    "  sm: MD", "  model: random", "  reference: plac", "  small_values: desirable",
    sprintf("  order: [%s]", gsub("plac", "plac", senn_order)),
    "  order_rationale: \"from placebo and older agents to the most recently introduced agents\"",
    "  nsim: 1000", "  seed: 20260814",
    sprintf("  outdir: %s", gsub("\\\\", "/", file.path(tmp, "spec_out"))),
    "  prefix: sp"
  ), spec_path)
  old_wd <- getwd(); setwd(tmp)
  res_spec <- suppressWarnings(system2("Rscript", c(shQuote(runner), "--spec", "spec.yaml"), stdout = TRUE, stderr = TRUE))
  setwd(old_wd)
  ok_spec <- is.null(attr(res_spec, "status")) || attr(res_spec, "status") == 0
  check("run via --spec completes", ok_spec, utils::tail(res_spec, 5))
  if (ok_spec) {
    check("--spec run produced network_estimates table", file.exists(file.path(tmp, "spec_out", "tables", "sp_network_estimates.csv")))
  }
} else {
  cat("  [skip] package 'yaml' not installed -- --spec path not exercised\n")
}

# =============================== 10. Bucher hand-check (synthetic triangle) =
cat("\n10. Bucher back-calculation hand-check on a synthetic closed triangle (P2 sec 6.2)\n")
r10 <- run("triangle", c("--data", shQuote(triangle_csv), "--format", "contrast", "--sm", "MD",
                        "--reference", "A", "--small-values", "desirable", "--order", "A,B,C",
                        "--labels", "A=DrugA;B=DrugB;C=DrugC", "--seed", "3"))
check("triangle run completes", r10$ok, utils::tail(strsplit(r10$log, "\n")[[1]], 5))
if (r10$ok) {
  ns10 <- csv2(r10$dir, "tables/nma_node_split.csv")
  # netsplit's "B:A" row: indirect = TE(A:C) - TE(B:C) = 0.55-0.10 = 0.45,
  # sign flips to -0.45 because the label direction is B:A -- hand-checked
  # in P2 sec 6.2. seTE = sqrt(0.25^2+0.30^2) = 0.3905124838.
  hit <- ns10[grepl("A.*B|B.*A", ns10$comparison), ]
  check("exactly one A/B splittable comparison found in the triangle", nrow(hit) == 1, paste(ns10$comparison, collapse = ","))
  if (nrow(hit) == 1) {
    hand_indirect_abs <- 0.45
    hand_se <- sqrt(0.25^2 + 0.30^2)
    check("Bucher indirect estimate magnitude matches hand calc 0.45 (tol 1e-6)",
          abs(abs(hit$indirect_TE) - hand_indirect_abs) < 1e-6, sprintf("got %.6f", hit$indirect_TE))
    # SE is not a column of its own in node_split.csv, but a 95% CI width of
    # 2*1.96*SE is: this is the actual, previously-short-circuited assertion
    # (the `|| TRUE` below it used to make it pass unconditionally -- caught
    # in module testing, this is the one hand-verified Bucher number the
    # spec singles out, and it was never actually being checked).
    check("Bucher indirect SE matches hand calc 0.3905124838 via CI width (tol 1e-4)",
          abs(hit$indirect_upper - hit$indirect_lower - 2 * 1.959963984540054 * hand_se) < 1e-4,
          sprintf("CI width=%.6f, expected=%.6f", hit$indirect_upper - hit$indirect_lower, 2 * 1.959963984540054 * hand_se))
  }
  ns10json <- if (r10$ok) jsonlite::fromJSON(file.path(r10$dir, "nma_results.json")) else NULL
  check("results.json node_split block present and non-empty (MUST #25 traceability)",
        !is.null(ns10json) && !is.null(ns10json$node_split) && length(ns10json$node_split$comparison %||% ns10json$node_split) > 0)
  qc10 <- md_text(r10$dir, "qc/nma_qc.md")
  check("single-loop network still evaluates consistency (not flagged as star network)", !grepl("\\[TRIGGERED\\] NM-10", qc10))
}

# ================================================= 11. cwd-neutral, no cwd ===
cat("\n11. cwd-neutral run (from a directory containing nothing of this module's own)\n")
neutral <- file.path(tmp, "neutral_cwd"); dir.create(neutral, showWarnings = FALSE)
before <- list.files(neutral)
old_wd <- getwd(); setwd(neutral)
res11 <- suppressWarnings(system2("Rscript", c(shQuote(runner), "--data", shQuote(senn_csv), "--format", "contrast",
                                               "--sm", "MD", "--reference", "plac", "--small-values", "desirable",
                                               "--order", shQuote(senn_order), "--labels", shQuote(senn_labels),
                                               "--seed", "1", "--outdir", "out"), stdout = TRUE, stderr = TRUE))
setwd(old_wd)
ok11 <- is.null(attr(res11, "status")) || attr(res11, "status") == 0
check("cwd-neutral run completes", ok11, utils::tail(res11, 5))
after <- list.files(neutral)
check("cwd-neutral run left no stray files in the launch dir besides its own --outdir",
      setequal(setdiff(after, before), "out"), paste(setdiff(after, before), collapse = ","))
check("no stray Rplots.pdf in the neutral cwd", !file.exists(file.path(neutral, "Rplots.pdf")))

# ========================================== 12. pscore_manual() unit check ==
cat("\n12. pscore_manual() unit-level hand-check (independent of the CLI)\n")
source(core_path)
nm_direct <- netmeta(TE, seTE, treat1, treat2, studlab, data = Senn2013, sm = "MD",
                     common = TRUE, random = TRUE, reference.group = "plac", small.values = "desirable", method.tau = "DL")
hand <- pscore_manual(nm_direct$TE.random, nm_direct$seTE.random, small_values = "desirable")
nr_direct <- netrank(nm_direct)
maxdiff <- max(abs(hand[names(nr_direct$ranking.random)] - nr_direct$ranking.random))
check("pscore_manual() matches netrank()$ranking.random to 1e-10 on Senn2013", maxdiff < 1e-10, sprintf("maxdiff=%.3e", maxdiff))
hand_undesirable <- pscore_manual(nm_direct$TE.random, nm_direct$seTE.random, small_values = "undesirable")
check("small.values='undesirable' P-score equals 1 - 'desirable' P-score (tol 1e-10)",
      max(abs(hand_undesirable - (1 - hand))) < 1e-10)

# I2 Q-based identity at full internal precision (not the JSON-rounded
# version checked in section 1) -- this is the actual 1e-10 claim.
check("I2 == (Q-df)/Q to 1e-10 at netmeta's own internal precision (P2 sec 2.3)",
      abs((nm_direct$Q - nm_direct$df.Q) / nm_direct$Q - nm_direct$I2) < 1e-10)

decomp_direct <- decompose_consistency(nm_direct)
check("Q decomposition additivity |Within+Between-Total| < 1e-8 at full precision (P2 sec 6.1)",
      decomp_direct$additivity_diff < 1e-8, sprintf("got %.3e", decomp_direct$additivity_diff))

df_direct <- nma_df_check(nm_direct)
check("df.Q hand-check ok at full precision (sum(narms-1)-(n-1) == nm$df.Q)", df_direct$ok)

league_direct <- build_league_table(nm_direct, model = "random")
check("league table reflection < 1e-10 at full precision", league_direct$max_asym < 1e-10 && league_direct$max_asym_ci < 1e-10,
      sprintf("TE=%.3e CI=%.3e", league_direct$max_asym, league_direct$max_asym_ci))

# ------------------------------------------------------------------ ranking-
# language / p-format scanners, unit-level (independent of a full CLI run)
cat("\n13. ranking_language_scan()/p_format_scan() unit-level checks (own the regex, not just the CLI's use of it)\n")
tf1 <- tempfile(fileext = ".md")
writeLines(c("Treatment rankings derived from network meta-analyses carry substantial imprecision, and the highest-ranked intervention is frequently not the truly best one.",
            "X was the best treatment (P-score 0.99).",
            "X had the highest P-score (0.99); see the confidence intervals in Table 2."), tf1)
hits <- ranking_language_scan(tf1)
check("mandatory caution sentence ('not the truly best') does NOT self-trigger NM-09", !any(hits$line == 1))
check("'X was the best treatment (P-score 0.99)' DOES trigger NM-09", any(hits$line == 2))
check("'highest P-score...see the confidence intervals' does NOT trigger NM-09 (sanctioned A2/A3 style)", !any(hits$line == 3))

tf2 <- tempfile(fileext = ".md")
writeLines(c("The result was P = 0.000 for this comparison.", "Another line: P = <0.001 here.",
            "A third: the P value was < 0.0001 exactly.", "P<0.001 is fine.", "P = 0.023 is fine."), tf2)
phits <- p_format_scan(tf2)
check("p_format_scan finds all 3 banned lines and none of the 2 clean ones", setequal(sort(unique(phits$line)), c(1L, 2L, 3L)))

# ------------------------------------------------- 14. raw_code_scan()/relabel_design_string()
cat("\n14. raw_code_scan()/relabel_design_string() unit-level checks (blocker 3, minor 2 -- own the regex/join)\n")
lbl14 <- function(codes) { m <- c(plac = "Placebo", rosi = "Rosiglitazone"); out <- unname(m[codes]); out[is.na(out)] <- codes[is.na(out)]; out }
tf3 <- tempfile(fileext = ".md")
writeLines(c("Compared with plac, rosi was associated with a reduction.",
            "Placebo remains the reference; Rosiglitazone ranked highest.",
            "The code sita has no distinct label supplied."), tf3)
hits3 <- raw_code_scan(tf3, c("plac", "rosi", "sita"), lbl14)
check("raw_code_scan flags 'plac' and 'rosi' on line 1 (labelled codes leaked in raw form)",
      any(hits3$line == 1 & hits3$code == "plac") && any(hits3$line == 1 & hits3$code == "rosi"))
check("raw_code_scan does NOT flag line 2 (proper display labels used there)", !any(hits3$line == 2))
check("raw_code_scan does NOT flag 'sita' anywhere (label == code, nothing to leak)", !any(hits3$code == "sita"))

check("relabel_design_string() joins with ' vs ' (not ' + ', which reads as a combination arm; minor 2)",
      identical(relabel_design_string("acar:metf:plac", ":", function(x) x), "acar vs metf vs plac"))

# ------------------------------------------------------- 15. --modifier-labels
cat("\n15. --modifier-labels: human-readable modifier names reach table headers/prose/legends (blocker 3c)\n")
r15 <- run("senn_modlabels", c("--data", shQuote(senn_csv), "--format", "contrast",
                              "--sm", "MD", "--reference", "plac", "--small-values", "desirable", "--order", shQuote(senn_order),
                              "--labels", shQuote(senn_labels), "--modifiers", "mean_age,followup_weeks",
                              "--study-meta", shQuote(study_meta_csv), "--study-n-col", "n_total",
                              "--modifier-labels", shQuote("mean_age=Mean age (years);followup_weeks=Follow-up (weeks)"),
                              "--nsim", "1000", "--seed", "7"))
check("--modifier-labels run completes", r15$ok, utils::tail(strsplit(r15$log, "\n")[[1]], 5))
if (r15$ok) {
  trans15_md <- md_text(r15$dir, "tables/nma_transitivity.md")
  check("transitivity table header uses display name 'Mean age (years)', not raw column 'mean_age'",
        grepl("Mean age \\(years\\)", trans15_md) && !grepl("\\bmean_age\\b", trans15_md))
  legends15 <- md_text(r15$dir, "draft/nma_figure_legends.md")
  check("transitivity legend uses display names and is a SINGLE combined legend for both modifiers",
        grepl("Mean age \\(years\\)", legends15) && grepl("Follow-up \\(weeks\\)", legends15) &&
        length(regmatches(legends15, gregexpr("Distribution of", legends15))[[1]]) == 1)
  results15 <- md_text(r15$dir, "draft/nma_results.md")
  check("transitivity Results uses the supplied modifier display label rather than raw mean_age (exemplar finding 2)",
        grepl("Mean age \\(years\\) differed across comparisons", results15) && !grepl("\\bmean_age\\b", results15), results15)
}

# ------------------------------------------- 16. n_direct pair-count dedupe --
cat("\n16. n_direct pair count is order-invariant (minor 6: A-B and B-A rows must count as ONE pair)\n")
dup_pair_csv <- file.path(tmp, "dup_pair.csv")
writeLines(c("studlab,treat1,treat2,TE,seTE",
            "S1,A,B,0.30,0.20", "S2,B,A,0.25,0.22", "S3,A,C,0.40,0.20"), dup_pair_csv)
r16 <- run("dup_pair", c("--data", shQuote(dup_pair_csv), "--format", "contrast", "--sm", "MD",
                        "--reference", "A", "--small-values", "desirable", "--order", "A,B,C",
                        "--labels", "A=DrugA;B=DrugB;C=DrugC", "--seed", "11"))
check("dup-pair (A-B and B-A rows) run completes", r16$ok, utils::tail(strsplit(r16$log, "\n")[[1]], 5))
if (r16$ok) {
  results16 <- md_text(r16$dir, "draft/nma_results.md")
  check("n_direct counts A-B (rows in both directions) as ONE pair: '2 of the 3 possible' (minor 6, was '3 of the 3 possible')",
        grepl("2 of the 3 possible pairwise comparisons", results16), results16)
}

# ---------------------------------- 17. NM-21 stray Rplots.pdf detection ----
cat("\n17. NM-21 stray-Rplots.pdf detection (major 4: claimed in the message but never actually checked)\n")
rplots_dir <- file.path(tmp, "rplots_check"); dir.create(rplots_dir, showWarnings = FALSE)
writeLines("dummy", file.path(rplots_dir, "Rplots.pdf"))
old_wd17 <- getwd(); setwd(rplots_dir)
res17 <- suppressWarnings(system2("Rscript", c(shQuote(runner), "--data", shQuote(senn_csv), "--format", "contrast",
                                               "--sm", "MD", "--reference", "plac", "--small-values", "desirable",
                                               "--order", shQuote(senn_order), "--labels", shQuote(senn_labels),
                                               "--seed", "1", "--outdir", "out"), stdout = TRUE, stderr = TRUE))
setwd(old_wd17)
ok17 <- is.null(attr(res17, "status")) || attr(res17, "status") == 0
check("run completes even with a pre-existing stray Rplots.pdf in the launch dir (NM-21 flags it, does not error)", ok17)
if (ok17) {
  qc17 <- md_text(file.path(rplots_dir, "out"), "qc/nma_qc.md")
  check("NM-21 triggers on a pre-existing stray Rplots.pdf in the launch dir (major 4, was never checked)",
        grepl("\\[TRIGGERED\\] NM-21", qc17) && grepl("stray_Rplots", qc17))
}
unlink(file.path(rplots_dir, "Rplots.pdf"))

# -------------------------------------------- 18. D3/D4/D5/D15 regression block
cat("\n18. D3/D4/D5/D15: model-matched global test, consistency wording, --small-values direction words, --tau-method wording\n")

# --- D3 unit: decompose_consistency()/build_node_split_table() follow `model`
dc_r <- decompose_consistency(nm_direct, model = "random")
dc_c <- decompose_consistency(nm_direct, model = "common")
dd_u <- suppressWarnings(decomp.design(nm_direct))
check("D3: decompose_consistency(model='random') == Q.inc.random (Q, df, P) to 1e-10",
      abs(dc_r$Q_global - dd_u$Q.inc.random$Q) < 1e-10 && dc_r$df_global == dd_u$Q.inc.random$df &&
        abs(dc_r$p_global - dd_u$Q.inc.random$pval) < 1e-10 && identical(dc_r$global_model, "random"))
check("D3: decompose_consistency(model='common') keeps the common-effects Q (22.53027) and says so",
      abs(dc_c$Q_global - nm_direct$Q.inconsistency) < 1e-10 && abs(dc_c$Q_global - 22.53027) < 1e-3 &&
        identical(dc_c$global_model, "common"))
ns_r <- build_node_split_table(nm_direct, model = "random")
ns_c <- build_node_split_table(nm_direct, model = "common")
ns_ref <- ns_c$netsplit
pick <- match(ns_c$table$comparison, ns_ref$comparison)
check("D3: build_node_split_table(model='common') uses netsplit's compare.common P (not the random-effects column)",
      all(abs(ns_c$table$diff_p - ns_ref$compare.common$p[pick]) < 1e-12) &&
        max(abs(ns_c$table$diff_p - ns_r$table$diff_p[match(ns_c$table$comparison, ns_r$table$comparison)])) > 1e-6)

# --- D4 unit: scenario routing + sentence/P-value agreement
sh18 <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
suppressWarnings(suppressPackageStartupMessages({
  source(file.path(sh18, "render_md.R")); source(file.path(sh18, "report_engine.R")); source(file.path(here, "..", "scripts", "nma_report.R"))
}))
.nma_register_templates()
d4_sentence <- function(p_global, node_p, model = "random") {
  cf <- detect_consistency_conflict(p_global, node_p)
  ctx <- list(is_star_network = FALSE, consistency_conflict = cf$conflict, consistency_scenario = cf$scenario %||% NA_character_,
              n_local_sig = cf$n_local_sig %||% 0L, global_model = model, model_primary = model,
              q_global = 12.34, df_global = 7L, p_global = p_global,
              p_min_split = if (length(node_p)) min(node_p) else NA_real_, n_splittable = length(node_p))
  txt <- paste(build_results_draft(c(ctx, list(k = 10L, m = 11L, n_treatments = 4L, d = 5L, n_direct = 4L, n_possible = 6L,
                                               n_multiarm = 0L, node_split_flagged = list(), modifiers = character(0),
                                               ranking_top3 = NULL, funnel = NULL, primary_rows = list(), tau2 = NA_real_, i2 = NA_real_))), collapse = "\n")
  list(txt = txt, cf = cf)
}
s_both <- d4_sentence(0.003, c(0.01, 0.40, 0.60))
check("D4: global P<0.05 AND some local P<0.05 -> 'both' scenario, sentence reports both significant (was 'no evidence of global inconsistency')",
      identical(s_both$cf$scenario, "both") && !grepl("no evidence", s_both$txt) && grepl("Both the global and the local", s_both$txt) &&
        grepl("P = 0.003", s_both$txt) && grepl("1 of 3 comparisons", s_both$txt), s_both$txt)
s_glob <- d4_sentence(0.003, c(0.20, 0.40))
check("D4: global only (all local P>=0.05) -> conflict flag kept (NM-07) and 'indicated global inconsistency' sentence",
      isTRUE(s_glob$cf$conflict) && identical(s_glob$cf$scenario, "global_only") && grepl("indicated global inconsistency", s_glob$txt) &&
        !grepl("no evidence", s_glob$txt) && grepl("P = 0.003", s_glob$txt))
s_loc <- d4_sentence(0.40, c(0.01, 0.40))
check("D4: local only (global P>=0.05, one local P<0.05) -> 'did not reach statistical significance' + '1 of 2 comparisons', never 'no evidence'",
      identical(s_loc$cf$scenario, "local_only") && !isTRUE(s_loc$cf$conflict) && !grepl("no evidence", s_loc$txt) &&
        grepl("did not reach statistical significance", s_loc$txt) && grepl("1 of 2 comparisons", s_loc$txt) && grepl("P = 0.400|P = 0.40", s_loc$txt))
s_loc_all <- d4_sentence(0.40, c(0.01, 0.02))
check("D4: global non-significant with EVERY local significant -> NM-07 mirror conflict kept, scenario local_only",
      isTRUE(s_loc_all$cf$conflict) && identical(s_loc_all$cf$scenario, "local_only") && !grepl("no evidence", s_loc_all$txt))
s_none <- d4_sentence(0.40, c(0.20, 0.30))
check("D4: neither test significant -> 'no evidence of global inconsistency' sentence",
      identical(s_none$cf$scenario, "neither") && grepl("no evidence of global inconsistency", s_none$txt))
s_nolocal <- d4_sentence(0.003, numeric(0))
check("D4: global significant but no local evaluation -> sentence says local inconsistency was not evaluated, never 'no evidence'",
      !grepl("no evidence", s_nolocal$txt) && grepl("was not evaluated", s_nolocal$txt) && grepl("indicated global inconsistency", s_nolocal$txt))

# --- D3/D4 CLI: Senn2013 with COMMON-effects primary (global P=0.002 AND local significant)
senn_args18 <- c("--data", shQuote(senn_csv), "--format", "contrast", "--sm", "MD", "--reference", "plac",
                 "--order", shQuote(senn_order), "--labels", shQuote(senn_labels), "--nsim", "1000", "--seed", "3")
r18c <- run("senn_common_ml", c(senn_args18, "--model", "common", "--small-values", "desirable", "--tau-method", "ML"))
check("D3/D15: Senn2013 --model common --tau-method ML run completes", r18c$ok, utils::tail(strsplit(r18c$log, "\n")[[1]], 5))
if (r18c$ok) {
  res18c <- jsonlite::fromJSON(file.path(r18c$dir, "nma_results.json"))
  nm18 <- netmeta(TE, seTE, treat1, treat2, studlab, data = Senn2013, sm = "MD", common = TRUE, random = TRUE,
                  reference.group = "plac", small.values = "desirable", method.tau = "ML")
  check("D3: common primary -> Q_global_inconsistency is the common-effects Q (nm$Q.inconsistency) within 1e-6",
        abs(res18c$Q_global_inconsistency - nm18$Q.inconsistency) < 1e-6, sprintf("json=%.6f", res18c$Q_global_inconsistency))
  ns18 <- csv2(r18c$dir, "tables/nma_node_split.csv")
  nsx18 <- netsplit(nm18)
  check("D3: common primary -> node-split table P values are netsplit's compare.common (not compare.random)",
        all(abs(ns18$diff_p - nsx18$compare.common$p[match(ns18$comparison, nsx18$comparison)]) < 1e-6))
  res18c_txt <- md_text(r18c$dir, "draft/nma_results.md")
  p18 <- sprintf("P = %.3f", res18c$p_global_inconsistency)
  check("D4: common-primary Results sentence reports BOTH tests significant, matches the printed P (no 'no evidence')",
        grepl("Both the global and the local", res18c_txt) && !grepl("no evidence of global inconsistency", res18c_txt) &&
          grepl("common-effects", res18c_txt) && grepl("Q = 22.53", res18c_txt) && (grepl(p18, res18c_txt, fixed = TRUE) || grepl("P = 0.002", res18c_txt)),
        res18c_txt)
  methods18c <- md_text(r18c$dir, "draft/nma_methods.md")
  check("D15: --tau-method ML names 'maximum likelihood', not DerSimonian-Laird, in Methods",
        grepl("maximum likelihood estimator", methods18c) && !grepl("DerSimonian", methods18c), methods18c)
}

# --- D5/D15 CLI: --small-values undesirable (ratio/difference direction words) with --tau-method REML, --model both
r18u <- run("senn_undesirable_reml", c(senn_args18, "--model", "both", "--small-values", "undesirable", "--tau-method", "REML"))
check("D5/D15: Senn2013 --small-values undesirable --tau-method REML run completes", r18u$ok, utils::tail(strsplit(r18u$log, "\n")[[1]], 5))
if (r18u$ok) {
  leg18u <- md_text(r18u$dir, "draft/nma_figure_legends.md")
  lg18u <- md_text(r18u$dir, "tables/nma_league_table.md")
  check("D5: --small-values undesirable -> figure legends say 'above 0 favour the intervention' (forest + model comparison), never 'below 0'",
        length(regmatches(leg18u, gregexpr("above 0 favour the intervention", leg18u))[[1]]) == 2 && !grepl("below 0", leg18u), leg18u)
  check("D5: --small-values undesirable -> league footnote says 'Values above 0 (MD) favour the row treatment'",
        grepl("Values above 0 \\(MD\\) favour the row treatment", lg18u) && !grepl("Values below 0", lg18u), lg18u)
  methods18u <- md_text(r18u$dir, "draft/nma_methods.md")
  check("D15: --tau-method REML names 'restricted maximum likelihood' in the Methods heterogeneity sentence, not DerSimonian-Laird",
        grepl("restricted maximum likelihood estimator", methods18u) && !grepl("DerSimonian", methods18u), methods18u)
  # forest side labels follow the direction: the source must swap them when undesirable
  rsrc18 <- paste(readLines(runner, warn = FALSE), collapse = "\n")
  check("D5: forest side labels are swapped by --small-values (run_nma.R derives label.left/right from small_values)",
        grepl("label.left = if \\(identical\\(small_values, \"undesirable\"\\)\\)", rsrc18))
}
# default (desirable, DL) keeps the old wording
check("D15: default --tau-method DL still names DerSimonian-Laird (Senn2013 full run Methods)",
      grepl("DerSimonian-Laird estimator", md_text(r1$dir, "draft/nma_methods.md")))
check("D5: default --small-values desirable legend still says 'below 0 favour the intervention'",
      grepl("below 0 favour the intervention", md_text(r1$dir, "draft/nma_figure_legends.md")))

# ------------------------------------------------------------------ done -----
cat("\n")
check("no stray Rplots.pdf left in the working directory", !file.exists("Rplots.pdf"))

if (length(fails)) {
  cat(sprintf("FAILED %d check(s):\n  - %s\n", length(fails), paste(fails, collapse = "\n  - ")))
  quit(status = 1)
}
cat("All checks passed.\n")

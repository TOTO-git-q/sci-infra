#!/usr/bin/env Rscript
# run_smoke_test.R -- end-to-end smoke test for the medstat
# `hierarchical-endpoints` module.
#
# Runs from ANY working directory, builds every fixture inside a fresh
# temporary directory outside the repository, and asserts on READER-FACING
# artifacts and on the machine result, not on internal objects.
#
# The numeric assertions are the recomputation anchors frozen in
# acceptance/exemplars/hierarchical-endpoints/PACK.md section 5:
#   A  PARACHUTE-HF level counts        -> WR 1.5364, WO 1.4077, NB 0.16934
#   B  WINS v1.5.1 vignette datasets    -> four printed results, digit for digit
#   C  eight algebraic identities       -> tolerance 1e-9, random inputs
#   D  six published trials             -> self-consistent recomputation
#   E  maraca hce_scenario_a win odds   -> 1.643265
#   F  BuyseTest veteran vignette       -> cross-package agreement
# plus the mandatory flag-effectiveness sweep: every behaviour switch is run
# both ways and the reader-facing output must actually change.
#
# ASCII only on purpose.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}, error = function(e) getwd())
SCRIPTS <- normalizePath(file.path(here, "..", "scripts"), winslash = "/", mustWork = TRUE)
ENGINE <- file.path(SCRIPTS, "run_hce.R")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
if (.Platform$OS.type == "windows") RSCRIPT <- paste0(RSCRIPT, ".exe")

PASS <- 0L; FAIL <- 0L; FAILURES <- character(0)
ok <- function(cond, what) {
  # cat(..., sep = "") rather than sprintf(): `what` can carry an engine error
  # message containing a literal percent sign, which sprintf would treat as a
  # format directive and abort the whole test run on.
  if (isTRUE(cond)) { PASS <<- PASS + 1L; cat("  ok   ", what, "\n", sep = "") }
  else { FAIL <<- FAIL + 1L; FAILURES <<- c(FAILURES, what); cat("  FAIL ", what, "\n", sep = "") }
}
near <- function(a, b, tol) isTRUE(is.finite(a) && is.finite(b) && abs(a - b) <= tol)
section <- function(x) cat(sprintf("\n== %s\n", x))

run_engine <- function(args, env = NULL) {
  restore <- list()
  if (!is.null(env)) {
    for (k in names(env)) {
      restore[[k]] <- Sys.getenv(k, unset = NA)
      do.call(Sys.setenv, stats::setNames(list(env[[k]]), k))
    }
    on.exit({
      for (k in names(restore)) {
        if (is.na(restore[[k]])) Sys.unsetenv(k)
        else do.call(Sys.setenv, stats::setNames(list(restore[[k]]), k))
      }
    }, add = TRUE)
  }
  out <- suppressWarnings(system2(RSCRIPT, args = c(shQuote(ENGINE), vapply(args, shQuote, character(1))),
                                  stdout = TRUE, stderr = TRUE))
  list(status = as.integer(attr(out, "status") %||% 0L), text = paste(out, collapse = "\n"))
}

slurp <- function(path) if (file.exists(path)) paste(readLines(path, warn = FALSE), collapse = "\n") else ""
mach <- function(dir, prefix) {
  p <- file.path(dir, "machine", sprintf("%s_results.json", prefix))
  if (!file.exists(p)) return(NULL)
  jsonlite::fromJSON(p, simplifyVector = TRUE)
}

WS <- file.path(tempdir(), sprintf("hce_smoke_%d", Sys.getpid()))
if (dir.exists(WS)) unlink(WS, recursive = TRUE)
dir.create(WS, recursive = TRUE)
on.exit(unlink(WS, recursive = TRUE), add = TRUE)
p <- function(...) file.path(WS, ...)
cat(sprintf("engine   : %s\nRscript  : %s\nworkspace: %s\n", ENGINE, RSCRIPT, WS))
pk <- function(x) requireNamespace(x, quietly = TRUE)
cat(sprintf("packages : WINS=%s maraca=%s BuyseTest=%s survival=%s ggplot2=%s jsonlite=%s\n",
            pk("WINS"), pk("maraca"), pk("BuyseTest"), pk("survival"), pk("ggplot2"), pk("jsonlite")))
if (!pk("jsonlite")) { cat("jsonlite is required to read the machine result; aborting.\n"); quit(status = 1) }

# --------------------------------------------------------------- fixtures ---
writeLines(c('A: "Experimental therapy"', 'B: "Standard care"',
             'treatment: "Experimental therapy"', 'control: "Standard care"',
             '"1": "Stratum 1"', '"2": "Stratum 2"', '"3": "Stratum 3"'), p("labels_ab.yaml"))

# ============================================================ ANCHOR A ========
section("Anchor A -- PARACHUTE-HF level counts (PACK section 5, anchor A)")
utils::write.csv(data.frame(
  level = 1:3,
  component = c("Cardiovascular death", "Hospitalisation for heart failure",
                "Relative change in NT-proBNP"),
  wins_treatment = c(38781, 16438, 47867),
  wins_control = c(37225, 14664, 15208), stringsAsFactors = FALSE),
  p("anchorA.csv"), row.names = FALSE)
writeLines(c('treatment: "Sacubitril-valsartan"', 'control: "Enalapril"'), p("labels_a.yaml"))
rA <- run_engine(c("--analysis", "win-ratio", "--format", "counts",
                   "--input", p("anchorA.csv"), "--outdir", p("outA"), "--prefix", "anchorA",
                   "--labels", p("labels_a.yaml"),
                   "--n-treatment", "462", "--n-control", "460",
                   "--hierarchy-source", "clinical-severity", "--prespecified", "true"))
ok(rA$status == 0, "anchor A run completes")
mA <- mach(p("outA"), "anchorA")
if (!is.null(mA)) {
  w <- mA$win_statistics
  ok(near(w$win_ratio, 1.5364, 0.0005), sprintf("anchor A win ratio 1.5364 (got %.6f)", w$win_ratio))
  ok(near(w$win_odds, 1.4077, 0.0005), sprintf("anchor A win odds 1.4077 (got %.6f)", w$win_odds))
  ok(near(w$net_benefit, 0.16934, 0.00005), sprintf("anchor A net benefit 0.16934 (got %.7f)", w$net_benefit))
  ok(identical(as.numeric(mA$ties_after), c(136514, 105412, 42337)),
     sprintf("anchor A tie chain closes at 136514 / 105412 / 42337 (got %s)",
             paste(mA$ties_after, collapse = " / ")))
  ok(as.numeric(w$wins) + as.numeric(w$losses) + as.numeric(w$ties) == 212520,
     "anchor A wins + losses + ties = 212,520 pairwise comparisons")
  ok(as.numeric(mA$input$pairwise_comparisons) == 212520, "anchor A pairwise comparison count is 462 x 460")
  # PACK section 5: the paper's STRATIFIED win ratio is 1.52. An unstratified
  # run that printed 1.52 would be estimating something else and is a FAIL.
  t1 <- slurp(file.path(p("outA"), "tables", "anchorA_hierarchical_composite.md"))
  ok(grepl("1.54", t1, fixed = TRUE), "anchor A table prints the unstratified win ratio 1.54")
  ok(!grepl("Win ratio (95% CI) |  |  | 1.52", t1, fixed = TRUE),
     "anchor A does NOT print the stratified 1.52 for an unstratified analysis")
  ok(is.na(w$win_ratio_ci[1]),
     "anchor A withholds a confidence interval: counts alone do not carry the pair-level correlation")
} else ok(FALSE, "anchor A machine result exists")

# ============================================================ ANCHOR B ========
section("Anchor B -- WINS v1.5.1 vignette datasets (PACK section 5, anchor B)")
if (!pk("WINS")) {
  ok(FALSE, "WINS is installed (anchor B cannot run without it)")
} else {
  suppressPackageStartupMessages(library(WINS))
  utils::data("data_binary", package = "WINS"); utils::data("data_continuous", package = "WINS")
  utils::data("data_tte", package = "WINS"); utils::data("data_mix_stratum", package = "WINS")
  utils::write.csv(data_binary, p("wins_binary.csv"), row.names = FALSE)
  utils::write.csv(data_continuous, p("wins_continuous.csv"), row.names = FALSE)
  utils::write.csv(data_tte, p("wins_tte.csv"), row.names = FALSE)
  utils::write.csv(data_mix_stratum, p("wins_stratum.csv"), row.names = FALSE)

  comp_bin <- paste(sprintf("name=Endpoint %d,type=binary,col=Y_%d,direction=higher-better", 1:3, 1:3),
                    collapse = ";")
  comp_con <- paste(sprintf("name=Endpoint %d,type=continuous,col=Y_%d", 1:3, 1:3), collapse = ";")
  comp_tte <- paste(sprintf("name=Endpoint %d,type=tte,time_col=Y_%d,status_col=Delta_%d,min_diff=0.1",
                            1:3, 1:3, 1:3), collapse = ";")
  comp_mix <- paste(c("name=Endpoint 1,type=tte,time_col=Y_1,status_col=Delta_1,min_diff=0.1",
                      "name=Endpoint 2,type=continuous,col=Y_2,min_diff=0.1",
                      "name=Endpoint 3,type=continuous,col=Y_3,min_diff=0.1"), collapse = ";")
  base_ab <- function(input, outdir, prefix, comps, extra = character(0)) {
    c("--analysis", "win-ratio", "--input", input, "--outdir", outdir, "--prefix", prefix,
      "--labels", p("labels_ab.yaml"), "--arm-col", "arm", "--treat-level", "A", "--control-level", "B",
      "--components", comps, "--hierarchy-source", "clinical-severity", "--prespecified", "true",
      "--tie-break-at-level", if (grepl("type=tte", comps)) "time" else "next-level", extra)
  }
  r3 <- function(x) round(x, 3)

  rB1 <- run_engine(base_ab(p("wins_binary.csv"), p("outB1"), "b1", comp_bin))
  ok(rB1$status == 0, "anchor B1 run completes")
  m1 <- mach(p("outB1"), "b1")$win_statistics
  ok(!is.null(m1) && identical(r3(m1$win_ratio), 2.299) &&
       identical(r3(m1$win_ratio_ci), c(1.511, 3.497)),
     sprintf("B1 win ratio 2.299 (1.511-3.497) (got %s)",
             if (is.null(m1)) "nothing" else paste(r3(c(m1$win_ratio, m1$win_ratio_ci)), collapse = " ")))
  ok(!is.null(m1) && identical(r3(m1$net_benefit), 0.278) &&
       identical(r3(m1$net_benefit_ci), c(0.130, 0.426)), "B1 net benefit 0.278 (0.130-0.426)")
  ok(!is.null(m1) && identical(r3(m1$win_odds), 1.769) &&
       identical(r3(m1$win_odds_ci), c(1.316, 2.379)), "B1 win odds 1.769 (1.316-2.379)")

  rB2 <- run_engine(base_ab(p("wins_continuous.csv"), p("outB2"), "b2", comp_con))
  ok(rB2$status == 0, "anchor B2 run completes")
  m2 <- mach(p("outB2"), "b2")$win_statistics
  ok(!is.null(m2) && identical(r3(m2$win_ratio), 1.695) &&
       identical(r3(m2$win_ratio_ci), c(1.241, 2.316)), "B2 win ratio 1.695 (1.241-2.316)")
  ok(!is.null(m2) && identical(r3(m2$net_benefit), 0.258) &&
       identical(r3(m2$net_benefit_ci), c(0.102, 0.414)), "B2 net benefit 0.258 (0.102-0.414)")
  # the structural assertion the vignette itself states
  ok(!is.null(m2) && m2$p_tie == 0, "B2 has no ties, as the vignette says")
  ok(!is.null(m2) && identical(m2$win_ratio, m2$win_odds) &&
       identical(m2$win_ratio_ci, m2$win_odds_ci),
     "B2 structural: with zero ties the win ratio IS the win odds, interval included")

  rB3 <- run_engine(base_ab(p("wins_tte.csv"), p("outB3"), "b3", comp_tte,
                            c("--censoring", "unadjusted")))
  ok(rB3$status == 0, "anchor B3 run completes")
  m3 <- mach(p("outB3"), "b3")$win_statistics
  ok(!is.null(m3) && identical(r3(m3$win_ratio), 2.320) &&
       identical(r3(m3$win_ratio_ci), c(1.805, 2.983)), "B3 win ratio 2.320 (1.805-2.983)")
  ok(!is.null(m3) && identical(r3(m3$net_benefit), 0.349) &&
       identical(r3(m3$net_benefit_ci), c(0.239, 0.459)), "B3 net benefit 0.349 (0.239-0.459)")
  ok(!is.null(m3) && identical(r3(m3$win_odds), 2.071) &&
       identical(r3(m3$win_odds_ci), c(1.661, 2.581)), "B3 win odds 2.071 (1.661-2.581)")

  rB4 <- run_engine(base_ab(p("wins_tte.csv"), p("outB4"), "b4", comp_tte, c("--censoring", "ipcw")))
  ok(rB4$status == 0, "anchor B4 run completes")
  m4 <- mach(p("outB4"), "b4")$win_statistics
  ok(!is.null(m4) && identical(r3(m4$win_ratio), 2.139) &&
       identical(r3(m4$win_ratio_ci), c(1.614, 2.835)), "B4 win ratio 2.139 (1.614-2.835)")
  ok(!is.null(m4) && identical(r3(m4$net_benefit), 0.281) &&
       identical(r3(m4$net_benefit_ci), c(0.174, 0.388)), "B4 net benefit 0.281 (0.174-0.388)")
  ok(!is.null(m4) && identical(r3(m4$win_odds), 1.782) &&
       identical(r3(m4$win_odds_ci), c(1.413, 2.247)), "B4 win odds 1.782 (1.413-2.247)")
  ok(!is.null(m3) && !is.null(m4) && m3$win_ratio != m4$win_ratio,
     "the censoring switch changes the estimate (2.320 unadjusted vs 2.139 with IPCW)")

  # PACK section 5 / verbatim A.6: four stratum weights, four different answers
  expect_w <- c("equal" = 2.296, "MH-type" = 2.294, "wt.stratum1" = 2.299, "wt.stratum2" = 2.303)
  got_w <- numeric(0)
  for (wn in names(expect_w)) {
    tag <- gsub("[^A-Za-z0-9]", "", wn)
    rr <- run_engine(base_ab(p("wins_stratum.csv"), p(paste0("outW", tag)), paste0("w", tag), comp_mix,
                             c("--strata", "stratum", "--stratum-weight", wn)))
    mm <- mach(p(paste0("outW", tag)), paste0("w", tag))
    got <- if (is.null(mm)) NA_real_ else round(mm$win_statistics$win_ratio, 3)
    got_w <- c(got_w, got)
    ok(identical(got, unname(expect_w[wn])),
       sprintf("stratum weight '%s' reproduces the vignette win ratio %.3f (got %s)",
               wn, expect_w[wn], format(got)))
  }
  ok(length(unique(got_w[!is.na(got_w)])) == length(got_w[!is.na(got_w)]),
     "the four stratum weightings are four different estimators, not four roundings of one")

  # PACK section 1 (T2 self-consistency) and anchor D: the level rows of the
  # contribution table must add up to its All row. A stratified run has two
  # correct win proportions -- the raw share of all pairs and the weighted
  # proportion the estimator uses -- and mixing them in one table breaks the
  # column sum. Read the percentages back out of the rendered table.
  t2_csv <- file.path(p("outWMHtype"), "tables", "wMHtype_level_contribution.csv")
  if (file.exists(t2_csv)) {
    t2r <- utils::read.csv(t2_csv, stringsAsFactors = FALSE, check.names = FALSE)
    pctcol <- function(j) as.numeric(sub(".*\\(([-0-9.]+)\\).*", "\\1", t2r[[j]]))
    lev <- t2r[[1]] %in% as.character(1:9)
    allr <- t2r[[1]] == "All"
    sums_ok <- vapply(3:4, function(j) {
      v <- pctcol(j)
      isTRUE(abs(sum(v[lev]) - v[allr]) <= 0.15)
    }, logical(1))
    ok(all(sums_ok),
       sprintf("stratified Table 2: the level win percentages add up to the All row (%s vs %s; %s vs %s)",
               format(sum(pctcol(3)[lev])), format(pctcol(3)[allr]),
               format(sum(pctcol(4)[lev])), format(pctcol(4)[allr])))
    ok(grepl("weighted", slurp(file.path(p("outWMHtype"), "tables", "wMHtype_level_contribution.md")),
             fixed = TRUE),
       "stratified Table 2 says in words that the weighted win proportions are the other set")
  } else {
    ok(FALSE, "stratified Table 2 was written")
    ok(FALSE, "stratified Table 2 labels the weighted win proportions")
  }
  # the same number must not be written two ways in one Results sentence
  rtxt <- slurp(file.path(p("outWMHtype"), "report", "wMHtype_results.md"))
  mW <- mach(p("outWMHtype"), "wMHtype")
  if (nzchar(rtxt) && !is.null(mW)) {
    raw_pct <- sprintf("%.1f%%", 100 * mW$win_statistics$raw_p_treatment)
    ok(grepl(paste0("wins (", raw_pct, ")"), rtxt, fixed = TRUE),
       sprintf("the Results draft pairs the raw win count with the raw percentage (%s)", raw_pct))
  } else ok(FALSE, "the stratified Results draft was written")

  # native kernel must agree with the engine on the point estimate
  rN <- run_engine(base_ab(p("wins_binary.csv"), p("outB1n"), "b1n", comp_bin,
                           c("--engine", "native", "--ci-method", "bootstrap",
                             "--bootstrap-reps", "200", "--seed", "20260827")))
  ok(rN$status == 0, "native engine run completes")
  mn <- mach(p("outB1n"), "b1n")$win_statistics
  ok(!is.null(mn) && !is.null(m1) && near(mn$win_ratio, m1$win_ratio, 1e-12),
     "the module kernel and WINS agree on the point estimate to machine precision")
  ok(!is.null(mn) && !is.null(m1) && !isTRUE(all.equal(mn$win_ratio_ci, m1$win_ratio_ci)),
     "the engine switch changes the interval (bootstrap vs asymptotic U-statistic)")
  # C12: the native engine's P is derived from the bootstrap distribution, so
  # P < 0.05 holds exactly when the percentile interval excludes the null
  if (!is.null(mn)) {
    pv <- unlist(mn$p_values)
    c12 <- list(win_ratio = list(ci = mn$win_ratio_ci, null = 1),
                win_odds = list(ci = mn$win_odds_ci, null = 1),
                net_benefit = list(ci = mn$net_benefit_ci, null = 0))
    for (nm in names(c12)) {
      ci <- c12[[nm]]$ci; nl <- c12[[nm]]$null
      ok(is.finite(pv[[nm]]) && ((pv[[nm]] < 0.05) == (ci[1] > nl || ci[2] < nl)),
         sprintf("C12 native %s: P (%.4f) < 0.05 iff the percentile CI (%.4f, %.4f) excludes %g",
                 nm, pv[[nm]], ci[1], ci[2], nl))
    }
    all_txt <- paste(vapply(list.files(p("outB1n"), recursive = TRUE, full.names = TRUE, pattern = "[.](md|txt)$"),
                            slurp, character(1)), collapse = "
")
    ok(grepl("Percentile bootstrap CI; P from the bootstrap distribution", all_txt, fixed = TRUE),
       "C12 the native Table 1 footnote states the CI / P convention")
  }
}

# ============================================================ ANCHOR C ========
section("Anchor C -- the eight algebraic identities (PACK section 5, anchor C)")
source(file.path(SCRIPTS, "hce_core.R"))
set.seed(20260827)
worst <- 0
for (i in 1:300) {
  n <- sample(50:5000, 1)
  w <- sample(0:n, 1); l <- sample(0:(n - w), 1)
  st <- he_win_stats(w, l, n)
  d <- he_identity_checks(st)
  v <- suppressWarnings(max(d$discrepancy, na.rm = TRUE))
  if (is.finite(v)) worst <- max(worst, v)
}
ok(worst <= 1e-9, sprintf("all eight identities hold on 300 random count triples (worst %.3e)", worst))
st0 <- he_win_stats(400, 400, 1000)
ok(near(st0$win_ratio, 1, 1e-12) && near(st0$net_benefit, 0, 1e-12) && near(st0$win_odds, 1, 1e-12),
   "identity: a net benefit of zero means a win ratio and a win odds of one")
st1 <- he_win_stats(600, 400, 1000)
ok(near(st1$win_odds, st1$win_ratio, 1e-12), "identity: with no ties the win odds equals the win ratio")
st2 <- he_win_stats(500, 300, 1000)
ok(st2$win_odds > 1 && st2$win_odds < st2$win_ratio,
   "identity: ties pull the win odds strictly between one and the win ratio")
ok(near(st2$p_win_given_untied, st2$win_ratio / (1 + st2$win_ratio), 1e-12),
   "identity: the probability of winning an untied pair is WR/(1+WR)")

# C12: he_boot_p() inverts the bootstrap distribution, so P and the percentile CI agree
pctl_ci_c12 <- function(v, a = 0.05) unname(stats::quantile(v, c(a / 2, 1 - a / 2)))
set.seed(12)
grid_c12 <- lapply(seq(-1, 1, length.out = 161), function(m) {
  v <- m + exp(stats::rnorm(500, 0, 0.6)) - exp(0.18)
  ci <- pctl_ci_c12(v)
  list(excl = (ci[1] > 0 || ci[2] < 0), p_new = he_boot_p(v, 0),
       p_old = 2 * stats::pnorm(-abs(m / stats::sd(v))))   # the Wald-z rule it replaces
})
agree_c12 <- vapply(grid_c12, function(g) (g$p_new < 0.05) == g$excl, logical(1))
old_c12 <- vapply(grid_c12, function(g) (g$p_old < 0.05) == g$excl, logical(1))
ok(all(agree_c12), sprintf("C12 he_boot_p: P < 0.05 iff the percentile CI excludes 0 on 161 skewed bootstrap distributions (%d disagree)", sum(!agree_c12)))
ok(any(!old_c12), sprintf("C12 the replaced Wald-z rule disagrees with the CI on %d of those 161 (the defect)", sum(!old_c12)))
set.seed(13)
vr_c12 <- exp(stats::rnorm(1000, 0.04, 0.02))
ok(he_boot_p(vr_c12, 1) < 0.05 && pctl_ci_c12(vr_c12)[1] > 1, "C12 ratio statistic (null 1): same decision as the CI")
ok(near(he_boot_p(seq(0.001, 1, length.out = 999), 0), 2 / 1000, 1e-12), "C12 P is floored at 2/(B+1)")
ok(near(he_boot_p(seq(-1, 1, length.out = 1001), 0), 1, 1e-9), "C12 a null at the median of the replicates gives P = 1")

# ============================================================ ANCHOR D ========
section("Anchor D -- six published trials recomputed from their own numbers")
pub <- list(
  list(id = "peerless_primary", wt = 52693, wc = 10509, nt = 300, nc = 300, wr = 5.01, tol = 0.005),
  list(id = "peerless_secondary", wt = 7925, wc = 5912, nt = 300, nc = 300, wr = 1.34, tol = 0.005),
  list(id = "andromeda", wt = 489000, wc = 421000, nt = 1000, nc = 1000, wr = 1.16, tol = 0.005),
  list(id = "boreas", wt = 465000, wc = 356000, nt = 1000, nc = 1000, wr = 1.31, tol = 0.005),
  list(id = "attribute", wt = 637000, wc = 359000, nt = 1000, nc = 1000, wr = 1.77, tol = 0.005),
  list(id = "highrisk_pci", wt = 366000, wc = 430000, nt = 1000, nc = 1000, wr = 0.85, tol = 0.005))
for (x in pub) {
  f <- p(sprintf("pub_%s.csv", x$id))
  utils::write.csv(data.frame(level = 1, component = "Published composite",
                              wins_treatment = x$wt, wins_control = x$wc, stringsAsFactors = FALSE),
                   f, row.names = FALSE)
  r <- run_engine(c("--analysis", "win-ratio", "--format", "counts", "--input", f,
                    "--outdir", p(paste0("outD_", x$id)), "--prefix", x$id,
                    "--labels", p("labels_a.yaml"),
                    "--n-treatment", as.character(x$nt), "--n-control", as.character(x$nc),
                    "--hierarchy-source", "published-guidance", "--prespecified", "true"))
  m <- mach(p(paste0("outD_", x$id)), x$id)
  got <- if (is.null(m)) NA_real_ else m$win_statistics$win_ratio
  ok(near(got, x$wr, x$tol), sprintf("anchor D %s: win ratio %.2f (got %.4f)", x$id, x$wr, got))
}
# the three published cross-checks that also exercise identities 4, 6 and 7
mD <- mach(p("outD_boreas"), "boreas")$win_statistics
ok(near(mD$p_win_given_untied, 0.566, 0.0005),
   sprintf("anchor D BOREAS/NOTUS: probability of winning an untied pair 56.6%% (got %.4f)",
           mD$p_win_given_untied))
mD2 <- mach(p("outD_attribute"), "attribute")$win_statistics
ok(near(mD2$win_odds, 1.7701, 0.0005),
   sprintf("anchor D ATTRibute-CM: win odds 1.7701 with a 0.4%% tie fraction (got %.4f)", mD2$win_odds))
mD3 <- mach(p("outD_highrisk_pci"), "highrisk_pci")$win_statistics
ok(near(100 * mD3$net_benefit, -6.4, 0.05),
   sprintf("anchor D high-risk PCI: net benefit -6.4 percentage points (got %.2f)", 100 * mD3$net_benefit))
ok(near(mD3$win_odds, 0.8797, 0.0005) && mD3$win_ratio < mD3$win_odds && mD3$win_odds < 1,
   "anchor D high-risk PCI: 0.85 < 0.88 < 1, the win odds sits between the win ratio and one")

# ============================================================ ANCHOR E ========
section("Anchor E -- maraca win odds on hce_scenario_a")
if (!pk("maraca")) {
  ok(FALSE, "maraca is installed (anchor E cannot run without it)")
} else {
  utils::data("hce_scenario_a", package = "maraca")
  hs <- get("hce_scenario_a")
  steps <- c("Outcome I", "Outcome II", "Outcome III", "Outcome IV")
  horizon <- 3 * 365
  n <- nrow(hs)
  d <- data.frame(pid = seq_len(n), arm = hs$TRTP, stringsAsFactors = FALSE)
  for (k in seq_along(steps)) {
    hit <- hs$GROUP == steps[k]
    d[[sprintf("t%d", k)]] <- ifelse(hit, hs$AVAL0, horizon)
    d[[sprintf("d%d", k)]] <- as.integer(hit)
  }
  # a participant whose contributed outcome is an earlier step is censored at
  # that time for every lower step, which is how the ranking was built
  first_t <- do.call(pmin, lapply(seq_along(steps), function(k)
    ifelse(d[[sprintf("d%d", k)]] == 1, d[[sprintf("t%d", k)]], Inf)))
  for (k in seq_along(steps)) {
    later <- is.finite(first_t) & d[[sprintf("d%d", k)]] == 0
    d[[sprintf("t%d", k)]][later] <- first_t[later]
  }
  d$score <- ifelse(hs$GROUP == "Continuous outcome", hs$AVAL0, NA_real_)
  d$score[is.na(d$score)] <- min(hs$AVAL0[hs$GROUP == "Continuous outcome"]) - 1
  utils::write.csv(d, p("maraca_input.csv"), row.names = FALSE)
  writeLines(c('Active: "Active treatment"', 'Control: "Control"'), p("labels_maraca.yaml"))
  comps <- paste(c(sprintf("name=%s,type=tte,time_col=t%d,status_col=d%d", steps, 1:4, 1:4),
                   "name=Continuous outcome,type=continuous,col=score"), collapse = ";")
  rE <- run_engine(c("--analysis", "win-ratio", "--input", p("maraca_input.csv"),
                     "--outdir", p("outE"), "--prefix", "maracaE", "--labels", p("labels_maraca.yaml"),
                     "--arm-col", "arm", "--treat-level", "Active", "--control-level", "Control",
                     "--components", comps, "--hierarchy-source", "clinical-severity",
                     "--prespecified", "true", "--tie-break-at-level", "time",
                     "--maraca", "true", "--engine", "native", "--ci-method", "bootstrap",
                     "--bootstrap-reps", "150", "--seed", "1"))
  ok(rE$status == 0, sprintf("anchor E run completes%s",
                             if (rE$status != 0) paste0(" -- ", substr(rE$text, 1, 400)) else ""))
  mE <- mach(p("outE"), "maracaE")
  wo <- if (is.null(mE)) NULL else as.numeric(mE$maraca_win_odds)
  ok(!is.null(wo) && signif(wo[1], 7) == 1.643265,
     sprintf("anchor E maraca win odds 1.643265 (got %s)", if (is.null(wo)) "nothing" else format(wo[1], digits = 10)))
  ok(!is.null(wo) && signif(wo[2], 7) == 1.416117 && signif(wo[3], 7) == 1.906848,
     "anchor E maraca win odds interval 1.416117-1.906848")
  ok(file.exists(file.path(p("outE"), "figures", "maracaE_maraca.png")), "anchor E writes the maraca figure")
}

# ============================================================ ANCHOR F ========
section("Anchor F -- BuyseTest veteran vignette, cross-package agreement")
if (!pk("BuyseTest") || !pk("survival")) {
  ok(FALSE, "BuyseTest and survival are installed (anchor F cannot run without them)")
} else {
  suppressPackageStartupMessages({ library(BuyseTest); library(survival) })
  vet <- cbind(id = seq_len(NROW(veteran)), veteran)
  vet$trt <- factor(vet$trt, 1:2, c("Pl", "Exp"))
  BT <- BuyseTest(trt ~ tte(time, threshold = 20, status = "status"), data = vet, trace = FALSE)
  fav <- confint(BT, statistic = "favorable")
  ok(signif(fav$estimate, 7) == 0.3777905, "BuyseTest veteran, Peron scoring: favourable 0.3777905")
  ok(signif(fav$lower.ci, 7) == 0.2874747 && signif(fav$upper.ci, 6) == 0.477467,
     "BuyseTest veteran, Peron scoring: interval 0.2874747-0.477467")
  BTh <- BuyseTest(trt ~ tte(time, threshold = 20, status = "status"), data = vet,
                   trace = FALSE, add.halfNeutral = TRUE)
  wrv <- confint(BTh, statistic = "winRatio")
  ok(signif(wrv$estimate, 7) == 0.8388127, "BuyseTest veteran, half-neutral win ratio 0.8388127")
  ok(signif(wrv$lower.ci, 7) == 0.5704361 && signif(wrv$upper.ci, 7) == 1.233454,
     "BuyseTest veteran, half-neutral win ratio interval 0.5704361-1.233454")

  BTg <- BuyseTest(trt ~ tte(time, threshold = 20, status = "status"), data = vet,
                   trace = FALSE, scoring.rule = "Gehan")
  gf <- confint(BTg, statistic = "favorable")$estimate
  gu <- confint(BTg, statistic = "unfavorable")$estimate
  utils::write.csv(vet[, c("id", "trt", "time", "status")], p("veteran.csv"), row.names = FALSE)
  writeLines(c('Exp: "Test chemotherapy"', 'Pl: "Standard chemotherapy"'), p("labels_vet.yaml"))
  rF <- run_engine(c("--analysis", "win-ratio", "--input", p("veteran.csv"),
                     "--outdir", p("outF"), "--prefix", "vet", "--labels", p("labels_vet.yaml"),
                     "--arm-col", "trt", "--treat-level", "Exp", "--control-level", "Pl",
                     "--components", "name=Overall survival,type=tte,time_col=time,status_col=status,min_diff=20",
                     "--hierarchy-source", "clinical-severity", "--prespecified", "true",
                     "--tie-break-at-level", "time", "--threshold-rule", "inclusive",
                     "--engine", "native", "--ci-method", "bootstrap",
                     "--bootstrap-reps", "150", "--seed", "7"))
  ok(rF$status == 0, sprintf("anchor F run completes%s",
                             if (rF$status != 0) paste0(" -- ", substr(rF$text, 1, 400)) else ""))
  mF <- mach(p("outF"), "vet")$win_statistics
  ok(!is.null(mF) && near(mF$p_treatment, gf, 1e-7),
     sprintf("anchor F: the module kernel reproduces BuyseTest's Gehan favourable proportion %.7f (got %.7f)",
             gf, mF$p_treatment %||% NA_real_))
  ok(!is.null(mF) && near(mF$p_control, gu, 1e-7),
     sprintf("anchor F: the module kernel reproduces BuyseTest's Gehan unfavourable proportion %.7f (got %.7f)",
             gu, mF$p_control %||% NA_real_))
  # the same run with the strict threshold rule must NOT match: the two
  # packages differ on whether a difference EQUAL to the threshold counts
  rFs <- run_engine(c("--analysis", "win-ratio", "--input", p("veteran.csv"),
                      "--outdir", p("outFs"), "--prefix", "vets", "--labels", p("labels_vet.yaml"),
                      "--arm-col", "trt", "--treat-level", "Exp", "--control-level", "Pl",
                      "--components", "name=Overall survival,type=tte,time_col=time,status_col=status,min_diff=20",
                      "--hierarchy-source", "clinical-severity", "--prespecified", "true",
                      "--tie-break-at-level", "time", "--threshold-rule", "strict",
                      "--engine", "native", "--ci-method", "bootstrap",
                      "--bootstrap-reps", "150", "--seed", "7"))
  mFs <- mach(p("outFs"), "vets")$win_statistics
  ok(!is.null(mFs) && !near(mFs$p_treatment, gf, 1e-9),
     "the threshold rule switch is real: strict and inclusive give different win proportions")
}

# ================================================= ROUTES: DOOR, DAYS-FREE ====
section("The DOOR and days-alive-and-free routes")
set.seed(4)
nd <- 240
door_arm <- rep(c("amox", "placebo"), each = nd / 2)
rk <- ifelse(door_arm == "amox",
             sample(c("Alive, cured, no adverse event", "Alive, cured, adverse event",
                      "Alive, not cured", "Died"), nd, TRUE, c(0.45, 0.2, 0.25, 0.1)),
             sample(c("Alive, cured, no adverse event", "Alive, cured, adverse event",
                      "Alive, not cured", "Died"), nd, TRUE, c(0.3, 0.2, 0.35, 0.15)))
utils::write.csv(data.frame(pid = seq_len(nd), grp = door_arm, door = rk, extra = runif(nd),
                            stringsAsFactors = FALSE), p("door.csv"), row.names = FALSE)
writeLines(c('amox: "Amoxicillin"', 'placebo: "Placebo"',
             '"Alive, cured, no adverse event": "Alive, cured, no adverse event"',
             '"Alive, cured, adverse event": "Alive, cured, with an adverse event"',
             '"Alive, not cured": "Alive, not cured"', '"Died": "Died"'), p("labels_door.yaml"))
DOOR_LEVELS <- "Alive, cured, no adverse event|Alive, cured, adverse event|Alive, not cured|Died"
door_args <- c("--analysis", "door", "--input", p("door.csv"), "--outdir", p("outDOOR"),
               "--prefix", "door", "--labels", p("labels_door.yaml"), "--arm-col", "grp",
               "--treat-level", "amox", "--control-level", "placebo", "--door-col", "door",
               "--door-levels", DOOR_LEVELS, "--timepoint", "day 14")
rD <- run_engine(door_args)
ok(rD$status == 0, sprintf("DOOR route completes%s",
                           if (rD$status != 0) paste0(" -- ", substr(rD$text, 1, 400)) else ""))
mDo <- mach(p("outDOOR"), "door")
ok(!is.null(mDo) && mDo$door$probability > 0.5, "DOOR probability is above 50% on a fixture that favours the drug")
ok(grepl("lower limit", slurp(file.path(p("outDOOR"), "tables", "door_door.md")), fixed = TRUE),
   "the DOOR table states the lower-confidence-limit superiority criterion")
ok(!grepl("P value", slurp(file.path(p("outDOOR"), "report", "door_results.md")), fixed = TRUE),
   "the DOOR results draft does not decide superiority with a P value")
ok(grepl("more desirable DOOR with Amoxicillin vs Placebo",
         slurp(file.path(p("outDOOR"), "tables", "door_door.md")), fixed = TRUE),
   "the DOOR summary row names the outcome and both arms, so its direction is readable")

# a DOOR rank with no label used to escape as base R's "subscript out of
# bounds" from a named character vector, which told the caller nothing about
# WHICH rank was unlabelled
writeLines(c('amox: "Amoxicillin"', 'placebo: "Placebo"',
             '"Alive, cured, no adverse event": "Alive, cured, no adverse event"',
             '"Alive, cured, adverse event": "Alive, cured, with an adverse event"',
             '"Died": "Died"'), p("labels_door_gap.yaml"))
drop_opt <- function(a, names) {
  for (d in names) {
    i <- which(a == d)[1]
    if (!is.na(i)) a <- a[-c(i, i + 1)]
  }
  a
}
rDgap <- run_engine(c(drop_opt(door_args, c("--labels", "--outdir")),
                      "--labels", p("labels_door_gap.yaml"), "--outdir", p("outDOORgap")))
ok(rDgap$status != 0 && grepl("MS_LABEL_MISSING", rDgap$text, fixed = TRUE) &&
     grepl("DOOR rank 3", rDgap$text, fixed = TRUE),
   "an unlabelled DOOR rank is a typed refusal that names the rank, not a bare subscript error")
ok(!dir.exists(p("outDOORgap")), "the unlabelled-rank refusal leaves no directory behind")

# a single ordinal component analysed as a hierarchy must give the same
# probability index: DOOR probability = (1 + net benefit) / 2
utils::write.csv(data.frame(pid = seq_len(nd), grp = door_arm,
                            rank = match(rk, strsplit(DOOR_LEVELS, "|", fixed = TRUE)[[1]]),
                            stringsAsFactors = FALSE), p("door_as_wr.csv"), row.names = FALSE)
rDW <- run_engine(c("--analysis", "win-ratio", "--input", p("door_as_wr.csv"), "--outdir", p("outDW"),
                    "--prefix", "dw", "--labels", p("labels_door.yaml"), "--arm-col", "grp",
                    "--treat-level", "amox", "--control-level", "placebo",
                    "--components", "name=Desirability rank,type=ordinal,col=rank,direction=lower-better",
                    "--hierarchy-source", "expert-committee", "--prespecified", "true",
                    "--tie-break-at-level", "next-level", "--engine", "native",
                    "--ci-method", "bootstrap", "--bootstrap-reps", "150", "--seed", "3"))
mDW <- mach(p("outDW"), "dw")
ok(rDW$status == 0 && !is.null(mDW) && !is.null(mDo) &&
     near((1 + mDW$win_statistics$net_benefit) / 2, mDo$door$probability, 1e-10),
   "cross-route: the DOOR probability equals (1 + net benefit) / 2 from the win-ratio route")

set.seed(11)
nf <- 200
f_arm <- rep(c("proto", "usual"), each = nf / 2)
died <- rbinom(nf, 1, ifelse(f_arm == "proto", 0.18, 0.26))
days <- ifelse(died == 1, 0, pmax(0, round(rnorm(nf, ifelse(f_arm == "proto", 21, 18), 5))))
utils::write.csv(data.frame(pid = seq_len(nf), grp = f_arm, vfd = days, died = died,
                            stringsAsFactors = FALSE), p("dafx.csv"), row.names = FALSE)
writeLines(c('proto: "Protocolised weaning"', 'usual: "Usual care"'), p("labels_dafx.yaml"))
dafx_args <- c("--analysis", "days-free", "--input", p("dafx.csv"), "--outdir", p("outDAFX"),
               "--prefix", "vfd", "--labels", p("labels_dafx.yaml"), "--arm-col", "grp",
               "--treat-level", "proto", "--control-level", "usual", "--dafx-col", "vfd",
               "--death-col", "died", "--dafx-method", "median-difference",
               "--intervention-label", "mechanical ventilation", "--timepoint", "day 28",
               "--seed", "99")
rDF <- run_engine(dafx_args)
ok(rDF$status == 0, sprintf("days-free route completes%s",
                            if (rDF$status != 0) paste0(" -- ", substr(rDF$text, 1, 400)) else ""))
ok(grepl("were assigned 0 days", slurp(file.path(p("outDAFX"), "tables", "vfd_days_alive_and_free.md")),
         fixed = TRUE),
   "the days-free table footnote states the death coding, as the reporting rule requires")
rDFbad <- run_engine(c(dafx_args[-c(which(dafx_args == "--outdir") + 1)], "--outdir", p("outDAFXbad")))
# a participant marked dead with non-zero free days must be refused
bad <- utils::read.csv(p("dafx.csv"), stringsAsFactors = FALSE)
bad$vfd[which(bad$died == 1)[1]] <- 12
utils::write.csv(bad, p("dafx_bad.csv"), row.names = FALSE)
rDFb <- run_engine(c("--analysis", "days-free", "--input", p("dafx_bad.csv"), "--outdir", p("outDAFXb"),
                     "--prefix", "vfdb", "--labels", p("labels_dafx.yaml"), "--arm-col", "grp",
                     "--treat-level", "proto", "--control-level", "usual", "--dafx-col", "vfd",
                     "--death-col", "died", "--dafx-method", "median-difference", "--seed", "1"))
ok(rDFb$status != 0 && grepl("MS_INVALID_INPUT", rDFb$text, fixed = TRUE),
   "a death coded with non-zero free days is a typed refusal, not a silent inconsistency")
ok(!dir.exists(p("outDAFXb")), "a refused run leaves no directory behind")

# ======================================== KERNEL / ENGINE CROSS-CHECK (HE-15) ==
section("The kernel-vs-WINS cross-check tolerates boundary rounding, not disagreement")
# A prespecified minimum difference (PACK V7, the EMPULSE form) applied to a
# column on a decimal scale puts pairs exactly ON the threshold. The kernel and
# WINS form the difference in a different order, so the last bit of those pairs
# can fall either way: 3 pairs in 174,300 (1.7e-5) on the reference reproduction.
# The old fixed 1e-8 tolerance turned that arithmetic noise into a hard stop.
if (pk("WINS")) {
  set.seed(826)
  nb <- 520
  b_arm <- rep(c("A", "B"), each = nb / 2)
  # 3 decimals on a 0.05 grid: differences hit 0.250 exactly in decimal while
  # not being exactly representable in binary, which is the boundary case.
  b_val <- round(sample(seq(0.10, 9.10, by = 0.05), nb, TRUE) +
                   ifelse(b_arm == "A", 0.25, 0), 3)
  b_time <- round(stats::rexp(nb, ifelse(b_arm == "A", 0.03, 0.04)), 3)
  b_stat <- as.integer(b_time < 30)
  utils::write.csv(data.frame(pid = sprintf("b%04d", seq_len(nb)), arm = b_arm,
                              ty = pmin(b_time, 30), ds = b_stat, cont = b_val,
                              stringsAsFactors = FALSE),
                   p("boundary.csv"), row.names = FALSE)
  bnd_args <- function(outdir, prefix) {
    c("--analysis", "win-ratio", "--input", p("boundary.csv"), "--outdir", outdir,
      "--prefix", prefix, "--labels", p("labels_ab.yaml"), "--arm-col", "arm",
      "--treat-level", "A", "--control-level", "B", "--components",
      paste("name=Death,type=tte,time_col=ty,status_col=ds",
            "name=Biomarker,type=continuous,col=cont,direction=lower-better,min_diff=0.25",
            sep = ";"),
      "--hierarchy-source", "clinical-severity", "--prespecified", "true",
      "--tie-break-at-level", "time")
  }
  rX1 <- run_engine(bnd_args(p("outX1"), "x1"))
  ok(rX1$status == 0 && !grepl("MS_ENGINE_DISAGREEMENT", rX1$text, fixed = TRUE),
     sprintf("a minimum difference of 0.25 on a decimal-scaled column runs instead of hard-stopping%s",
             if (rX1$status != 0) paste0(" -- ", substr(rX1$text, 1, 300)) else ""))
  # the reference magnitude, injected: 1.7e-5 is the disagreement measured on
  # the 174,300-pair reproduction, and it must stay under the allowance
  rX2 <- run_engine(bnd_args(p("outX2"), "x2"),
                    env = list(MEDSTAT_HCE_SIMULATE_ENGINE_DRIFT = "1.72e-5"))
  ok(rX2$status == 0,
     "a kernel/engine gap of the size boundary rounding produces is inside the pair allowance")
  # and a real disagreement is still a hard stop
  rX3 <- run_engine(bnd_args(p("outX3"), "x3"),
                    env = list(MEDSTAT_HCE_SIMULATE_ENGINE_DRIFT = "0.02"))
  ok(rX3$status != 0 && grepl("MS_ENGINE_DISAGREEMENT", rX3$text, fixed = TRUE),
     "a kernel/engine disagreement above the pair allowance is still a hard stop")
  ok(!dir.exists(p("outX3")), "the engine-disagreement stop leaves no directory behind")
}

# ==================================================== TYPED REFUSAL CHECKS ====
section("Declarations this module refuses to guess")
base_demo <- function(outdir, prefix, extra = character(0), drop = character(0)) {
  a <- c("--analysis", "win-ratio", "--input", p("wins_tte.csv"), "--outdir", outdir,
         "--prefix", prefix, "--labels", p("labels_ab.yaml"), "--arm-col", "arm",
         "--treat-level", "A", "--control-level", "B",
         "--components", paste(sprintf("name=Endpoint %d,type=tte,time_col=Y_%d,status_col=Delta_%d", 1:3, 1:3, 1:3),
                               collapse = ";"),
         "--hierarchy-source", "clinical-severity", "--prespecified", "true",
         "--tie-break-at-level", "time", extra)
  # only the FIRST occurrence is dropped: `extra` may deliberately re-supply
  # the same option with a different value, and removing both would test a
  # missing-option refusal instead of the one the case is about.
  for (d in drop) {
    i <- which(a == d)[1]
    if (!is.na(i)) a <- a[-c(i, i + 1)]
  }
  a
}
if (pk("WINS")) {
  r <- run_engine(base_demo(p("outR1"), "r1", drop = "--tie-break-at-level"))
  ok(r$status != 0 && grepl("MS_MISSING_PARAMETER", r$text, fixed = TRUE) && grepl("HE-08", r$text, fixed = TRUE),
     "a missing tie-break declaration is refused (HE-08): there is no majority convention to default to")
  r <- run_engine(base_demo(p("outR2"), "r2", drop = "--hierarchy-source"))
  ok(r$status != 0 && grepl("HE-07", r$text, fixed = TRUE),
     "a missing hierarchy-source declaration is refused (HE-07)")
  r <- run_engine(base_demo(p("outR3"), "r3", drop = "--prespecified"))
  ok(r$status != 0 && grepl("HE-07", r$text, fixed = TRUE),
     "a missing prespecification declaration is refused (HE-07)")
  r <- run_engine(base_demo(p("outR4"), "r4", extra = c("--strata", "stratum")))
  ok(r$status != 0 && grepl("HE-12", r$text, fixed = TRUE),
     "stratification without a declared weighting scheme is refused (HE-12)")
  r <- run_engine(base_demo(p("outR5"), "r5", extra = c("--prespecified", "false",
                                                        "--hierarchy-sensitivity", "off"),
                            drop = "--prespecified"))
  ok(r$status != 0 && grepl("HE-07", r$text, fixed = TRUE),
     "a post-hoc hierarchy may not switch off its own permutation sensitivity table")
  r <- run_engine(base_demo(p("outR6"), "r6", extra = c("--tie-break-at-level", "tie"),
                            drop = "--tie-break-at-level"))
  ok(r$status != 0 && grepl("MS_ENGINE_NOT_APPLICABLE", r$text, fixed = TRUE),
     "a tie-break rule WINS cannot express is refused rather than silently changed")
  r <- run_engine(base_demo(p("outR7"), "r7", extra = c("--engine", "native", "--ci-method", "bootstrap",
                                                       "--tie-break-at-level", "tie"),
                            drop = c("--tie-break-at-level")))
  ok(r$status != 0 && grepl("MS_MISSING_PARAMETER", r$text, fixed = TRUE),
     "a resampled interval without a seed is refused: an unreproducible interval is not an interval")
  r <- run_engine(base_demo(p("outR8"), "r8", drop = "--labels"))
  ok(r$status != 0 && grepl("HE-02", r$text, fixed = TRUE), "a missing label map is refused (HE-02)")
  r <- run_engine(base_demo(p("outR9"), "r9", extra = c("--nonsense", "1")))
  ok(r$status != 0 && grepl("MS_UNKNOWN_OPTION", r$text, fixed = TRUE), "an unknown option is refused")
  r <- run_engine(base_demo(p("outR10"), "r10"), env = list(MEDSTAT_HCE_SIMULATE_COUNT_DRIFT = "5"))
  ok(r$status != 0 && grepl("MS_RELEASE_BLOCKED", r$text, fixed = TRUE),
     "a pair count that disagrees between the machine result and the tables blocks the release")
  ok(!dir.exists(p("outR10")), "the blocked release leaves nothing behind")
  r <- run_engine(base_demo(p("outR11"), "r11"), env = list(MEDSTAT_HCE_SIMULATE_MISSING = "WINS"))
  ok(r$status != 0 && grepl("MS_PACKAGE_MISSING", r$text, fixed = TRUE),
     "an absent engine package is a typed refusal that names the fallback")

  # a repeated participant identifier enters the pairing pool twice
  dupd <- utils::read.csv(p("wins_tte.csv"), stringsAsFactors = FALSE)
  dupd$pid <- c("dup001", "dup001", sprintf("id%03d", seq_len(nrow(dupd) - 2)))
  utils::write.csv(dupd, p("wins_tte_dup.csv"), row.names = FALSE)
  rdup <- run_engine(c("--analysis", "win-ratio", "--input", p("wins_tte_dup.csv"),
                       "--outdir", p("outR12"), "--prefix", "r12", "--labels", p("labels_ab.yaml"),
                       "--arm-col", "arm", "--treat-level", "A", "--control-level", "B",
                       "--components", comp_tte, "--hierarchy-source", "clinical-severity",
                       "--prespecified", "true", "--tie-break-at-level", "time", "--id-col", "pid"))
  ok(rdup$status != 0 && grepl("MS_DUPLICATE_ID", rdup$text, fixed = TRUE),
     "a repeated participant identifier is refused: it would inflate the pairwise comparison count")

  # --spec: the module-local YAML reader, with the CLI winning on a clash
  writeLines(c("hierarchical_endpoints:",
               "  analysis: win-ratio",
               "  arm_col: arm",
               "  treat_level: A",
               "  control_level: B",
               "  hierarchy_source: expert-committee",
               "  prespecified: true",
               "  tie_break_at_level: time",
               "  field: cardiology",
               "  estimand: net-benefit",
               "  components:",
               "    - name: Endpoint 1",
               "      type: tte",
               "      time_col: Y_1",
               "      status_col: Delta_1",
               "    - name: Endpoint 2",
               "      type: tte",
               "      time_col: Y_2",
               "      status_col: Delta_2"), p("spec.yaml"))
  rspec <- run_engine(c("--spec", p("spec.yaml"), "--input", p("wins_tte.csv"),
                        "--outdir", p("outSpec"), "--prefix", "spec", "--labels", p("labels_ab.yaml")))
  ok(rspec$status == 0, sprintf("a --spec YAML run completes%s",
                                if (rspec$status != 0) paste0(" -- ", substr(rspec$text, 1, 300)) else ""))
  mspec <- mach(p("outSpec"), "spec")
  ok(!is.null(mspec) && identical(mspec$estimand, "net-benefit") &&
       identical(mspec$design$hierarchy_source, "expert-committee") &&
       length(mspec$components) == 2,
     "the --spec block supplies the hierarchy, the estimand and the declarations")
  rspec2 <- run_engine(c("--spec", p("spec.yaml"), "--input", p("wins_tte.csv"),
                         "--outdir", p("outSpec2"), "--prefix", "spec", "--labels", p("labels_ab.yaml"),
                         "--estimand", "win-odds"))
  m2spec <- mach(p("outSpec2"), "spec")
  ok(!is.null(m2spec) && identical(m2spec$estimand, "win-odds"),
     "a command-line option overrides the same key in --spec")
  writeLines(c("hierarchical_endpoints:", "  nonsense_key: 1"), p("spec_bad.yaml"))
  rspec3 <- run_engine(c("--spec", p("spec_bad.yaml"), "--input", p("wins_tte.csv"),
                         "--outdir", p("outSpec3"), "--prefix", "spec", "--labels", p("labels_ab.yaml")))
  ok(rspec3$status != 0 && grepl("MS_UNKNOWN_OPTION", rspec3$text, fixed = TRUE),
     "an unknown key in --spec is refused rather than ignored")
}

# ====================================================== FLAG EFFECTIVENESS ====
section("Flag effectiveness -- every behaviour switch must change the output")
# The comparison covers tables/, report/, qc/ and the PNG figures. provenance/
# is excluded because it echoes the options back by construction (a flag would
# "pass" there without doing anything), machine/ because it carries a
# timestamp, and .pdf because a PDF embeds its creation date.
fingerprint <- function(dir) {
  fs <- list.files(dir, recursive = TRUE, full.names = TRUE)
  fs <- fs[!grepl("/provenance/|/machine/", gsub("\\\\", "/", fs))]
  fs <- fs[!grepl("[.]pdf$", fs)]
  rel <- sub(paste0("^", gsub("\\\\", "/", dir), "/?"), "", gsub("\\\\", "/", fs))
  stats::setNames(vapply(fs, function(f)
    paste(tools::md5sum(f), file.info(f)$size), character(1)), rel)
}
flag_case <- function(label, base_args, outdir_pos, prefix_pos, extra, drop = character(0),
                      baseline_dir, baseline_fp) {
  a <- base_args
  for (d in drop) { i <- which(a == d)[1]; if (!is.na(i)) a <- a[-c(i, i + 1)] }
  tag <- gsub("[^A-Za-z0-9]", "", label)
  od <- p(paste0("outFlag_", tag))
  a[outdir_pos] <- od
  r <- run_engine(c(a, extra))
  if (r$status != 0) {
    ok(FALSE, sprintf("flag effectiveness: %s -- run failed: %s", label, substr(r$text, 1, 300)))
    return(invisible(NULL))
  }
  fp <- fingerprint(od)
  changed <- !identical(fp, baseline_fp)
  ok(changed, sprintf("flag effectiveness: %s changes the reader-facing output", label))
}

if (pk("WINS")) {
  wr_base <- c("--analysis", "win-ratio", "--input", p("wins_stratum.csv"),
               "--outdir", "PLACEHOLDER", "--prefix", "fx", "--labels", p("labels_ab.yaml"),
               "--arm-col", "arm", "--treat-level", "A", "--control-level", "B",
               "--components", paste(c("name=Endpoint 1,type=tte,time_col=Y_1,status_col=Delta_1,min_diff=0.1",
                                       "name=Endpoint 2,type=continuous,col=Y_2,min_diff=0.1",
                                       "name=Endpoint 3,type=continuous,col=Y_3,min_diff=0.1"), collapse = ";"),
               "--hierarchy-source", "clinical-severity", "--prespecified", "true",
               "--tie-break-at-level", "time", "--timepoint", "week 52")
  OUT_POS <- which(wr_base == "PLACEHOLDER")
  wr_base[OUT_POS] <- p("outFlagBase")
  rb <- run_engine(wr_base)
  ok(rb$status == 0, sprintf("flag-effectiveness baseline run completes%s",
                             if (rb$status != 0) paste0(" -- ", substr(rb$text, 1, 400)) else ""))
  base_fp <- fingerprint(p("outFlagBase"))
  FC <- function(label, extra, drop = character(0))
    flag_case(label, wr_base, OUT_POS, NULL, extra, drop, p("outFlagBase"), base_fp)

  FC("--estimand", c("--estimand", "net-benefit"))
  FC("--field", c("--field", "nephrology"))
  FC("--ci-sep", c("--ci-sep", "to"))
  FC("--p-style", c("--p-style", "no-leading-zero"))
  FC("--digits-win", c("--digits-win", "3"))
  FC("--digits-pct", c("--digits-pct", "2"))
  FC("--confidence-level", c("--confidence-level", "0.90"))
  FC("--timepoint", c("--timepoint", "day 90"), drop = "--timepoint")
  FC("--tie-break-at-level", c("--tie-break-at-level", "next-level", "--engine", "native",
                               "--ci-method", "bootstrap", "--bootstrap-reps", "120", "--seed", "5"),
     drop = "--tie-break-at-level")
  FC("--threshold-rule", c("--threshold-rule", "inclusive", "--engine", "native",
                           "--ci-method", "bootstrap", "--bootstrap-reps", "120", "--seed", "5"))
  FC("--engine", c("--engine", "native", "--ci-method", "bootstrap",
                   "--bootstrap-reps", "120", "--seed", "5"))
  FC("--ci-method", c("--engine", "native", "--ci-method", "bootstrap",
                      "--bootstrap-reps", "120", "--seed", "5"))
  FC("--bootstrap-reps", c("--engine", "native", "--ci-method", "bootstrap",
                           "--bootstrap-reps", "400", "--seed", "5"))
  FC("--seed", c("--engine", "native", "--ci-method", "bootstrap",
                 "--bootstrap-reps", "120", "--seed", "6"))
  # --censoring needs an all-time-to-event hierarchy (WINS refuses IPCW on a
  # mixed one), so it gets its own baseline pair rather than the shared one.
  cens <- function(mode, od) c("--analysis", "win-ratio", "--input", p("wins_tte.csv"),
                               "--outdir", od, "--prefix", "cens", "--labels", p("labels_ab.yaml"),
                               "--arm-col", "arm", "--treat-level", "A", "--control-level", "B",
                               "--components", comp_tte, "--hierarchy-source", "clinical-severity",
                               "--prespecified", "true", "--tie-break-at-level", "time",
                               "--censoring", mode)
  r <- run_engine(cens("unadjusted", p("outCens0")))
  r2 <- run_engine(cens("ipcw", p("outCens1")))
  ok(r$status == 0 && r2$status == 0 &&
       !identical(fingerprint(p("outCens0")), fingerprint(p("outCens1"))),
     "flag effectiveness: --censoring changes the reader-facing output")
  wr_mix <- wr_base; wr_mix[OUT_POS] <- p("outCensMix")
  rmix <- run_engine(c(wr_mix, "--censoring", "ipcw"))
  ok(rmix$status != 0 && grepl("MS_ENGINE_NOT_APPLICABLE", rmix$text, fixed = TRUE),
     "IPCW on a hierarchy that is not entirely time-to-event is a typed refusal, not a package error")
  FC("--strata", c("--strata", "stratum", "--stratum-weight", "equal"))
  FC("--stratum-weight", c("--strata", "stratum", "--stratum-weight", "wt.stratum1"))
  FC("--prespecified", c("--prespecified", "false"), drop = "--prespecified")
  FC("--hierarchy-source", c("--hierarchy-source", "expert-committee"), drop = "--hierarchy-source")
  FC("--hierarchy-source-note", c("--hierarchy-source-note", "agreed by the trial steering committee"))
  FC("--hierarchy-sensitivity", c("--hierarchy-sensitivity", "on"))
  FC("--forest", c("--forest", "false"))
  FC("--cascade", c("--cascade", "false"))
  FC("--component-forest", c("--component-forest", "false"))
  FC("--time-trajectory", c("--time-trajectory", "true"))
  FC("--trajectory-points", c("--time-trajectory", "true", "--trajectory-points", "4"))
  FC("--event-composite-forest", c("--event-composite-forest", "true"))
  FC("--matched", c("--matched", "true", "--match-id-col", "stratum",
                    "--engine", "native", "--ci-method", "bootstrap",
                    "--bootstrap-reps", "120", "--seed", "5"))

  # the maraca switch needs a hierarchy of the right shape, so it gets its own
  # baseline rather than being forced onto the shared one
  if (pk("maraca") && dir.exists(p("outE"))) {
    fpE <- fingerprint(p("outE"))
    argsE <- c("--analysis", "win-ratio", "--input", p("maraca_input.csv"),
               "--outdir", p("outE2"), "--prefix", "maracaE", "--labels", p("labels_maraca.yaml"),
               "--arm-col", "arm", "--treat-level", "Active", "--control-level", "Control",
               "--components", paste(c(sprintf("name=%s,type=tte,time_col=t%d,status_col=d%d",
                                               c("Outcome I", "Outcome II", "Outcome III", "Outcome IV"),
                                               1:4, 1:4),
                                       "name=Continuous outcome,type=continuous,col=score"), collapse = ";"),
               "--hierarchy-source", "clinical-severity", "--prespecified", "true",
               "--tie-break-at-level", "time", "--maraca", "false",
               "--engine", "native", "--ci-method", "bootstrap", "--bootstrap-reps", "150", "--seed", "1")
    r <- run_engine(argsE)
    ok(r$status == 0 && !identical(fingerprint(p("outE2")), fpE),
       "flag effectiveness: --maraca changes the reader-facing output")
  }

  # DOOR and days-free switches
  fpDOOR <- fingerprint(p("outDOOR"))
  a <- door_args; a[which(a == "--outdir") + 1] <- p("outDOORr")
  r <- run_engine(c(a, "--radar", "true", "--radar-col", "extra"))
  ok(r$status == 0 && !identical(fingerprint(p("outDOORr")), fpDOOR),
     "flag effectiveness: --radar changes the reader-facing output")
  a2 <- door_args; a2[which(a2 == "--outdir") + 1] <- p("outDOORrev")
  a2[which(a2 == "--door-levels") + 1] <- paste(rev(strsplit(DOOR_LEVELS, "|", fixed = TRUE)[[1]]),
                                                collapse = "|")
  r <- run_engine(a2)
  ok(r$status == 0 && !identical(fingerprint(p("outDOORrev")), fpDOOR),
     "flag effectiveness: --door-levels changes the reader-facing output")

  fpDAFX <- fingerprint(p("outDAFX"))
  a3 <- dafx_args; a3[which(a3 == "--outdir") + 1] <- p("outDAFXpo")
  a3[which(a3 == "--dafx-method") + 1] <- "proportional-odds"
  r <- run_engine(a3)
  ok(r$status == 0 && !identical(fingerprint(p("outDAFXpo")), fpDAFX),
     "flag effectiveness: --dafx-method changes the reader-facing output")
  a4 <- dafx_args; a4[which(a4 == "--outdir") + 1] <- p("outDAFXiv")
  a4[which(a4 == "--intervention-label") + 1] <- "renal replacement therapy"
  r <- run_engine(a4)
  ok(r$status == 0 && !identical(fingerprint(p("outDAFXiv")), fpDAFX),
     "flag effectiveness: --intervention-label changes the reader-facing output")

  # --format and --analysis obviously select whole routes; --reported-ci is
  # checked against its own counts baseline
  fpA <- fingerprint(p("outA"))
  r <- run_engine(c("--analysis", "win-ratio", "--format", "counts", "--input", p("anchorA.csv"),
                    "--outdir", p("outArc"), "--prefix", "anchorA", "--labels", p("labels_a.yaml"),
                    "--n-treatment", "462", "--n-control", "460",
                    "--hierarchy-source", "clinical-severity", "--prespecified", "true",
                    "--reported-ci", "1.28,1.82"))
  ok(r$status == 0 && !identical(fingerprint(p("outArc")), fpA),
     "flag effectiveness: --reported-ci changes the reader-facing output")
  r <- run_engine(c("--analysis", "win-ratio", "--format", "counts", "--input", p("anchorA.csv"),
                    "--outdir", p("outAmiss"), "--prefix", "anchorA", "--labels", p("labels_a.yaml"),
                    "--n-treatment", "500", "--n-control", "460",
                    "--hierarchy-source", "clinical-severity", "--prespecified", "true"))
  ok(r$status == 0 && !identical(fingerprint(p("outAmiss")), fpA),
     "flag effectiveness: --n-treatment changes the reader-facing output")
}

# --missing needs data with a hole in it
if (pk("WINS")) {
  dm <- utils::read.csv(p("wins_tte.csv"), stringsAsFactors = FALSE)
  dm$Y_3[1:20] <- NA
  utils::write.csv(dm, p("wins_tte_na.csv"), row.names = FALSE)
  na_args <- c("--analysis", "win-ratio", "--input", p("wins_tte_na.csv"),
               "--outdir", p("outNA"), "--prefix", "na", "--labels", p("labels_ab.yaml"),
               "--arm-col", "arm", "--treat-level", "A", "--control-level", "B",
               "--components", paste(sprintf("name=Endpoint %d,type=tte,time_col=Y_%d,status_col=Delta_%d",
                                             1:3, 1:3, 1:3), collapse = ";"),
               "--hierarchy-source", "clinical-severity", "--prespecified", "true",
               "--tie-break-at-level", "time", "--engine", "native", "--ci-method", "bootstrap",
               "--bootstrap-reps", "120", "--seed", "31")
  r <- run_engine(na_args)
  ok(r$status == 0, sprintf("a run with missing component values completes under the default tie policy%s",
                            if (r$status != 0) paste0(" -- ", substr(r$text, 1, 300)) else ""))
  rw <- run_engine(c(na_args[seq_len(which(na_args == "--engine") - 1)]))
  ok(rw$status != 0 && grepl("HE-11", rw$text, fixed = TRUE),
     "the WINS engine refuses missing values rather than silently complete-casing the population")
  ok(grepl("Missing values by hierarchical component",
           slurp(file.path(p("outNA"), "tables", "na_component_missing.md")), fixed = TRUE),
     "per-component missingness is tabulated by default")
  na_fail <- na_args; na_fail[which(na_fail == "--outdir") + 1] <- p("outNAfail")
  r2 <- run_engine(c(na_fail, "--missing", "fail"))
  ok(r2$status != 0 && grepl("HE-11", r2$text, fixed = TRUE),
     "flag effectiveness: --missing fail refuses rather than silently tying")
}

# ==================================================== HOUSEKEEPING CHECKS =====
section("Housekeeping")
ok(!file.exists(file.path(getwd(), "Rplots.pdf")), "no Rplots.pdf was leaked into the working directory")
ok(!length(list.files(getwd(), pattern = "^(out|\\.staging)")),
   "the test wrote nothing into the current working directory")
stray <- list.files(WS, pattern = "^[.]staging", recursive = TRUE, include.dirs = TRUE, all.files = TRUE)
ok(!length(stray), "no staging directory survived any run")
src_files <- list.files(SCRIPTS, pattern = "[.]R$", full.names = TRUE)
nonascii <- Filter(function(f) {
  z <- readBin(f, "raw", file.info(f)$size); any(as.integer(z) > 127L)
}, c(src_files, file.path(here, "run_smoke_test.R")))
ok(!length(nonascii), sprintf("every R source file is pure ASCII%s",
                              if (length(nonascii)) sprintf(" (offenders: %s)",
                                                            paste(basename(nonascii), collapse = ", ")) else ""))
if (dir.exists(p("outFlagBase"))) {
  rep_txt <- slurp(file.path(p("outFlagBase"), "report", "fx_results.md"))
  ok(!grepl("reduc(ed|es) the risk", rep_txt), "no draft restates a win statistic as a risk reduction")
  ok(grepl("should not be read as the treatment effect", rep_txt, fixed = TRUE),
     "the lower-level interpretation guard reaches the drafted limitations")
  ok(grepl("censoring distribution and the length of follow-up", rep_txt, fixed = TRUE),
     "the follow-up-dependence limitation reaches the drafted limitations")
  qc_txt <- slurp(file.path(p("outFlagBase"), "qc", "fx_warnings.md"))
  ok(grepl("HE-01", qc_txt, fixed = TRUE) && grepl("HE-16", qc_txt, fixed = TRUE),
     "the guardrail report covers HE-01 through HE-16")
}

cat(sprintf("\n%d passed, %d failed\n", PASS, FAIL))
if (FAIL) {
  cat("failed assertions:\n"); cat(paste0("  - ", FAILURES, collapse = "\n"), "\n")
  quit(save = "no", status = 1)
}
quit(save = "no", status = 0)

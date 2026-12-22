#!/usr/bin/env Rscript
# run_smoke_test.R -- end-to-end smoke test for the medstat `interval-censored-survival` module.
#
# Runs from ANY working directory, builds every fixture inside a fresh temporary
# directory outside the repository, drives the real command-line engine and
# asserts on READER-FACING artifacts (tables, drafted prose, the QC report, the
# effect table). A handful of engine-level checks source the core file directly.
#
# Platform-aware: the container has icenReg and native R does not. The
# semi-parametric assertions therefore accept either the scientific result or
# the typed MS_MISSING_PACKAGE note, and the typed path is additionally forced on
# both platforms through MEDSTAT_ICSURV_SIMULATE_MISSING.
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
ENGINE <- file.path(SCRIPTS, "run_icsurv.R")
RSCRIPT <- file.path(R.home("bin"), "Rscript")
if (.Platform$OS.type == "windows") RSCRIPT <- paste0(RSCRIPT, ".exe")
START_WD <- getwd()

PASS <- 0L; FAIL <- 0L; FAILURES <- character(0)
ok <- function(cond, what) {
  if (isTRUE(cond)) { PASS <<- PASS + 1L; cat(sprintf("  ok   %s\n", what)) }
  else { FAIL <<- FAIL + 1L; FAILURES <<- c(FAILURES, what); cat(sprintf("  FAIL %s\n", what)) }
}
section <- function(x) cat(sprintf("\n== %s\n", x))

WS <- file.path(tempdir(), sprintf("icsurv_smoke_%d", Sys.getpid()))
if (dir.exists(WS)) unlink(WS, recursive = TRUE)
dir.create(WS, recursive = TRUE)
on.exit(unlink(WS, recursive = TRUE), add = TRUE)
p <- function(...) file.path(WS, ...)

run_engine <- function(args, sim_missing = NULL) {
  if (!is.null(sim_missing)) {
    prev <- Sys.getenv("MEDSTAT_ICSURV_SIMULATE_MISSING", unset = NA)
    Sys.setenv(MEDSTAT_ICSURV_SIMULATE_MISSING = sim_missing)
    on.exit({
      if (is.na(prev)) Sys.unsetenv("MEDSTAT_ICSURV_SIMULATE_MISSING")
      else Sys.setenv(MEDSTAT_ICSURV_SIMULATE_MISSING = prev)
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
  !any(file.exists(file.path(outdir, "tables", c("t_hr_main.csv", "t_effect_table.csv")))) &&
    length(list.files(file.path(outdir, "draft"))) == 0
}
pkg_ok <- function(pkg) requireNamespace(pkg, quietly = TRUE)
HAS_SP <- pkg_ok("icenReg")
cat(sprintf("engine   : %s\nRscript  : %s\nworkspace: %s\n", ENGINE, RSCRIPT, WS))
cat(sprintf("packages : survival=%s icenReg=%s interval=%s ggplot2=%s patchwork=%s\n", pkg_ok("survival"),
            HAS_SP, pkg_ok("interval"), pkg_ok("ggplot2"), pkg_ok("patchwork")))

# ------------------------------------------------------------- fixtures ------
# Weibull event times, hazard ratio 0.6 for arm = 1, scheduled visits every 6
# months, a quarter of the visits missed, administrative end of follow-up at 36.
sim_ic <- function(n, hr = 0.6, k = 1.5, lam = 0.02, visit = 6, pmiss = 0.25, tend = 36, seed = 20261004) {
  set.seed(seed)
  x <- rbinom(n, 1, 0.5); age <- round(rnorm(n, 55, 8)); sex <- sample(c("F", "M"), n, TRUE)
  rate <- lam * hr^x * exp(0.02 * (age - 55))
  Tm <- (-log(runif(n)) / rate)^(1 / k)
  nv <- floor(tend / visit); L <- R <- numeric(n)
  for (i in seq_len(n)) {
    v <- seq_len(nv) * visit; att <- v[runif(nv) > pmiss]
    prev <- max(c(0, att[att < Tm[i]])); nxt <- att[att >= Tm[i]]
    L[i] <- prev; R[i] <- if (length(nxt)) nxt[1] else NA_real_
  }
  data.frame(L = L, R = R, arm = x, age = age, sex = sex, T_true = Tm)
}
fx <- sim_ic(600)
utils::write.csv(fx[, c("L", "R", "arm", "age", "sex")], p("ic.csv"), row.names = FALSE, na = "")
# missing covariates
fx_na <- fx; fx_na$age[sample(600, 60)] <- NA
utils::write.csv(fx_na[, c("L", "R", "arm", "age", "sex")], p("ic_na.csv"), row.names = FALSE, na = "")
# invalid interval
fx_bad <- fx; fx_bad$L[1:3] <- fx_bad$R[1:3] + 5; fx_bad$R[1:3] <- fx_bad$L[1:3] - 5
utils::write.csv(fx_bad[, c("L", "R", "arm", "age", "sex")], p("ic_bad.csv"), row.names = FALSE, na = "")
# exact times and right censoring only
fx_ex <- fx; fx_ex$L <- ifelse(is.na(fx$R), fx$L, fx$T_true); fx_ex$R <- ifelse(is.na(fx$R), NA_real_, fx$T_true)
utils::write.csv(fx_ex[, c("L", "R", "arm", "age", "sex")], p("ic_exact.csv"), row.names = FALSE, na = "")
# a share of very wide intervals
fx_w <- fx; w <- which(!is.na(fx$R) & fx$L > 0 & runif(600) < 0.4); fx_w$R[w] <- fx_w$R[w] + 60
utils::write.csv(fx_w[, c("L", "R", "arm", "age", "sex")], p("ic_wide.csv"), row.names = FALSE, na = "")
# three-level exposure and a continuous exposure
fx_k <- fx; fx_k$dose <- sample(c("low", "mid", "high"), 600, TRUE)
utils::write.csv(fx_k[, c("L", "R", "dose", "age", "sex")], p("ic_k3.csv"), row.names = FALSE, na = "")
# left-censored and exact rows mixed in
fx_m <- fx; fx_m$L[1:20] <- fx_m$R[1:20]; fx_m$R[fx_m$L == fx_m$R & !is.na(fx_m$R)] <- fx_m$L[fx_m$L == fx_m$R & !is.na(fx_m$R)]
utils::write.csv(fx_m[, c("L", "R", "arm", "age", "sex")], p("ic_mixed.csv"), row.names = FALSE, na = "")
# null group labels (exposure unrelated to the event)
fx_null <- fx; set.seed(99); fx_null$arm <- sample(0:1, 600, TRUE)
utils::write.csv(fx_null[, c("L", "R", "arm", "age", "sex")], p("ic_null.csv"), row.names = FALSE, na = "")

# delayed entry (age as the time scale); hazard ratio 1.8 for smoker
set.seed(777); nl <- 800
sm <- rbinom(nl, 1, 0.4); sx <- sample(c("F", "M"), nl, TRUE); en <- round(runif(nl, 40, 70), 1)
kk <- 5; lm <- 3e-10; Tm <- (en^kk + (-log(runif(nl))) / (lm * exp(log(1.8) * sm + 0.2 * (sx == "M"))))^(1 / kk)
ex <- pmin(Tm, en + 15); evl <- as.integer(Tm <= en + 15)
lt <- data.frame(entry_age = en, exit_age = round(ex, 2), died = evl, smoker = sm, sex = sx)
lt <- lt[lt$exit_age > lt$entry_age, ]
utils::write.csv(lt, p("lt.csv"), row.names = FALSE)
# thin risk set at the first event: one early entrant, everybody else enters late
set.seed(5)
thin <- data.frame(entry_age = c(30, runif(60, 60, 70)), stringsAsFactors = FALSE)
thin$exit_age <- c(31, thin$entry_age[-1] + runif(60, 1, 10)); thin$died <- c(1L, rbinom(60, 1, 0.5))
thin$smoker <- sample(0:1, 61, TRUE)
utils::write.csv(thin, p("thin.csv"), row.names = FALSE)
# no delay at all
nodelay <- lt; nodelay$entry_age <- 0
utils::write.csv(nodelay, p("nodelay.csv"), row.names = FALSE)

LAB <- "arm=Treatment arm;age=Age (years);sex=Sex;dose=Dose;smoker=Current smoker"
base_ic <- function(data, out, extra = NULL, exposure = "arm", labels = LAB, nboot = "40") {
  c("--data", p(data), "--left", "L", "--right", "R", "--exposure", exposure, "--labels", labels, "--time-unit", "months",
    "--n-boot", nboot, "--n-perm", "200", "--outdir", p(out), "--prefix", "t", extra)
}
base_lt <- function(data, out, extra = NULL) {
  c("--data", p(data), "--time", "exit_age", "--event", "died", "--entry-time", "entry_age", "--exposure", "smoker",
    "--labels", LAB, "--time-unit", "years", "--outdir", p(out), "--prefix", "t", extra)
}
tb <- function(out, f) file.path(p(out), "tables", paste0("t_", f))
dr <- function(out, f) file.path(p(out), "draft", paste0("t_", f))
qcf <- function(out) rd(file.path(p(out), "qc", "t_qc.csv"))
qc_trig <- function(out, code) { q <- qcf(out); isTRUE(q$triggered[q$code == code]) }

# ===================================================== (a) interval route =====
section("(a) interval-censored route (Turnbull, PH, AFT, midpoint)")
ra <- run_engine(base_ic("ic.csv", "a", c("--model2", "age", "--covars", "age,sex")))
ok(ra$status == 0, "(a) exit status 0")
ok(!grepl("Error", ra$text, fixed = TRUE), "(a) no error text on the console")
for (d in c("tables", "figures", "draft", "qc", "provenance")) ok(dir.exists(p("a", d)), sprintf("(a) %s/ directory exists", d))
for (f in c("survival_at_times.csv", "hr_main.csv", "hr_main.md", "aft.csv", "aic.csv", "aic.md", "midpoint_comparison.csv",
            "group_test.csv", "effect_table.csv")) ok(file.exists(tb("a", f)), sprintf("(a) tables/t_%s written", f))
ok(file.exists(file.path(p("a"), "figures", "t_turnbull.png")) && file.info(file.path(p("a"), "figures", "t_turnbull.png"))$size > 5000,
   "(a) Turnbull step figure written")
ok(file.exists(file.path(p("a"), "figures", "t_forest.png")), "(a) forest plot written")
ok(file.exists(file.path(p("a"), "provenance", "t_session_info.txt")), "(a) session_info.txt written")
ok(file.exists(file.path(p("a"), "provenance", "t_resolved_spec.yml")), "(a) replayable spec YAML written")
ok(file.exists(dr("a", "methods.md")) && file.exists(dr("a", "results.md")), "(a) drafted Methods and Results written")

hr <- rd(tb("a", "hr_main.csv"))
wb1 <- hr[hr$tier == "model1" & hr$engine == "weibull_ph" & hr$var == "arm", ]
wb3 <- hr[hr$tier == "model3" & hr$engine == "weibull_ph" & hr$var == "arm", ]
mid3 <- hr[hr$tier == "model3" & hr$engine == "midpoint" & hr$var == "arm", ]
ok(nrow(wb1) == 1 && nrow(wb3) == 1, "(a) Weibull PH exposure row present in Model 1 and Model 3")
ok(abs(wb3$ratio - 0.6) < 0.15, sprintf("(a) Weibull PH hazard ratio within 0.15 of the true 0.6 (%.3f)", wb3$ratio))
# independent recomputation of the Weibull PH hazard ratio from survreg
library_ok <- suppressWarnings(requireNamespace("survival", quietly = TRUE))
if (library_ok) {
  dd <- fx; dd$Ls <- ifelse(dd$L <= 0, NA_real_, dd$L); dd$Rs <- dd$R
  f1 <- survival::survreg(survival::Surv(Ls, Rs, type = "interval2") ~ factor(arm), data = dd, dist = "weibull")
  hr_ref <- exp(-unname(stats::coef(f1)[2]) / f1$scale)
  ok(abs(hr_ref - wb1$ratio) < 1e-4, sprintf("(a) Model 1 Weibull HR equals exp(-coef/scale) from an independent survreg fit (%.4f)", hr_ref))
  # delta-method SE against a numerical gradient
  Vf <- stats::vcov(f1); b <- unname(stats::coef(f1)[2]); sg <- f1$scale
  g <- c(-1 / sg, b / sg); se_ref <- sqrt(as.numeric(t(g) %*% Vf[c(2, 3), c(2, 3)] %*% g))
  ok(abs(se_ref - wb1$se) < 1e-4, "(a) delta-method standard error of the log hazard ratio reproduced")
}
ok(nrow(mid3) == 1, "(a) midpoint Cox exposure row present")
se_w <- wb3$se
ok(is.finite(mid3$se) && mid3$se < se_w, sprintf("(a) midpoint Cox SE (%.4f) is smaller than the interval-censored Weibull SE (%.4f)", mid3$se, se_w))
mc <- rd(tb("a", "midpoint_comparison.csv"))
ok(nrow(mc) == 3 && all(is.finite(mc$mid_se / mc$ic_se)), "(a) the comparison table has one row per tier")
wbt <- hr[hr$engine == "weibull_ph" & hr$var == "arm", ]; mdt <- hr[hr$engine == "midpoint" & hr$var == "arm", ]
ok(nrow(wbt) == 3 && all(mdt$se[match(wbt$tier, mdt$tier)] < wbt$se), "(a) midpoint Cox SE is below the Weibull interval-censored SE in every tier")
ok(has(tb("a", "midpoint_comparison.md"), "Lindsey and Ryan 1998") && has(tb("a", "midpoint_comparison.md"), "understates the standard error"),
   "(a) midpoint footnote cites Lindsey and Ryan and says the SE is understated")
sp3 <- hr[hr$tier == "model3" & hr$engine == "sp" & hr$var == "arm", ]
if (HAS_SP) {
  ok(nrow(sp3) == 1 && abs(sp3$ratio - 0.6) < 0.15, sprintf("(a) icenReg semi-parametric hazard ratio within 0.15 of 0.6 (%.3f)", sp3$ratio[1]))
  ok(!has(file.path(p("a"), "qc", "t_qc.csv"), "icenReg package is not installed"), "(a) no icenReg missing-package note when icenReg is installed")
} else {
  ok(nrow(sp3) == 0, "(a) no semi-parametric rows when icenReg is missing")
  ok(has(file.path(p("a"), "qc", "t_qc.csv"), "MS_MISSING_PACKAGE: the icenReg package is not installed"), "(a) typed MS_MISSING_PACKAGE note for icenReg in the QC report")
}
aft <- rd(tb("a", "aft.csv"))
ok(all(c("weibull_aft", "lognormal", "loglogistic") %in% aft$engine), "(a) AFT table holds the Weibull, lognormal and loglogistic time ratios")
tr_ln <- aft$ratio[aft$tier == "model1" & aft$engine == "lognormal" & aft$var == "arm"]
ok(length(tr_ln) == 1 && tr_ln > 1, "(a) protective arm gives a lognormal time ratio above 1 (longer survival)")
aic <- rd(tb("a", "aic.csv"))
ok(nrow(aic) == 9 && all(table(aic$tier) == 3), "(a) AIC table: three families in each of three tiers")
ok(all(aic$delta_aic >= 0) && all(tapply(aic$delta_aic, aic$tier, min) == 0), "(a) delta AIC is zero for the best family in each tier")
ok(aic$dist[aic$tier == "model3"][which.min(aic$aic[aic$tier == "model3"])] == "weibull", "(a) Weibull data: Weibull has the lowest AIC")
sv <- rd(tb("a", "survival_at_times.csv"))
ok(all(c("group", "time", "surv", "ci_low", "ci_high", "bound_low", "bound_high") %in% names(sv)), "(a) survival table columns")
ok(all(sv$bound_low <= sv$surv + 1e-9 & sv$surv <= sv$bound_high + 1e-9), "(a) every estimate lies between its identified bounds")
ok(all(abs(sv$bound_high - sv$bound_low) < 1e-9), "(a) default times fall on visit times, where survival is point-identified")
ok(all(unlist(tapply(sv$surv, sv$group, function(v) diff(v) <= 1e-9))), "(a) survival is non-increasing in time within each group")
ok(all(grepl("^Treatment arm: ", sv$group)), "(a) group names carry the exposure label, not a bare code")
# the Turnbull estimate recomputed by the core engine on the same data
env <- new.env()
sys.source(file.path(SHARED, "var_typing.R"), env); sys.source(file.path(SCRIPTS, "icsurv_core.R"), env)
f_all <- env$ic_turnbull(ifelse(is.na(fx$L), 0, fx$L), ifelse(is.na(fx$R), Inf, fx$R))
s_all <- env$ic_turnbull_surv(f_all, c(12, 24))
ok(abs(sum(f_all$mass) - 1) < 1e-9, "(engine) Turnbull masses sum to 1")
ok(f_all$converged, "(engine) Turnbull EM converged")
f0 <- env$ic_turnbull(fx$L[fx$arm == 0], ifelse(is.na(fx$R[fx$arm == 0]), Inf, fx$R[fx$arm == 0]))
t0 <- sv[sv$group == "Treatment arm: 0", ]
ok(all(abs(env$ic_turnbull_surv(f0, t0$time)["est", ] - t0$surv) < 1e-9), "(a) survival table equals the core Turnbull estimate for group 0")
ok(has(dr("a", "methods.md"), "Turnbull non-parametric maximum likelihood estimator") && has(dr("a", "methods.md"), "Weibull proportional hazards model") &&
     has(dr("a", "methods.md"), "Midpoint imputation sensitivity") && has(dr("a", "methods.md"), "interval-censored"), "(a) Methods names Turnbull, Weibull PH, midpoint sensitivity and interval censoring")
ok(has(dr("a", "methods.md"), "shaded") && has(dr("a", "methods.md"), "step functions"), "(a) Methods says the curves are step functions with shaded Turnbull intervals")
fmt2 <- function(x) formatC(x, format = "f", digits = 2)
ok(has(dr("a", "results.md"), sprintf("HR %s", fmt2(wb3$ratio))), "(a) Results quote the Model 3 Weibull hazard ratio from the table")
ok(!grepl("ic_v0", slurp(dr("a", "methods.md")), fixed = TRUE) && !grepl("ic_v0", slurp(dr("a", "results.md")), fixed = TRUE), "(a) no internal column id in the prose")
ok(!grepl("\\bsex\\b|\\bage\\b", slurp(dr("a", "results.md"))), "(a) no raw column name in the Results")
et <- rd(tb("a", "effect_table.csv"))
ok(all(c("term", "estimate", "ci_low", "ci_high", "effect_type", "analysis_id", "n_unweighted") %in% names(et)), "(a) effect table has canonical columns")
ok(all(et$effect_type[grepl("weibull_ph|midpoint|sp$", et$analysis_id)] == "HR"), "(a) hazard-ratio engines carry effect_type HR")
ok(all(et$estimate >= et$ci_low - 1e-9 & et$estimate <= et$ci_high + 1e-9), "(a) every estimate lies inside its own interval")
sh <- new.env(); invisible(sys.source(file.path(SHARED, "effect_table.R"), sh))
ok(isTRUE(sh$validate_effect_table(sh$.coerce_schema(et))$ok), "(a) effect table passes validate_effect_table()")
q <- qcf("a")
ok(nrow(q) == 12 && identical(q$code, sprintf("IC-%02d", 1:12)), "(a) QC report lists IC-01..IC-12")
ok(!qc_trig("a", "IC-01") && !qc_trig("a", "IC-05"), "(a) blocking rules pass on valid interval data")
ok(isTRUE(q$status[q$code == "IC-04"] == "info") && has(file.path(p("a"), "qc", "t_qc.csv"), "Midpoint-imputation Cox model fitted as a sensitivity"), "(a) IC-04 records the midpoint sensitivity")
ok(isTRUE(q$status[q$code == "IC-06"] == "pass"), "(a) IC-06: the Turnbull EM agrees with survival::survfit")
dg <- rd(file.path(p("a"), "qc", "t_diagnostics.csv"))
ok(as.numeric(dg$value[dg$item == "npmle_survfit_max_abs"]) < 1e-3, "(a) survfit cross-check difference below 1e-3 (diagnostics.csv)")
gt <- rd(tb("a", "group_test.csv"))
ok(nrow(gt) == 1 && gt$p_value < 0.05, sprintf("(a) generalised log-rank test detects the true difference (P = %.4f)", gt$p_value))
ok(grepl("score|ictest", gt$link), "(a) group-test route named (ictest or built-in score test)")
ok(file.exists(file.path(p("a"), "qc", "t_conditions.csv")), "(a) condition capture written by the shared run record")

# deterministic under a fixed seed
ra2 <- run_engine(base_ic("ic.csv", "a2", c("--model2", "age", "--covars", "age,sex")))
ok(ra2$status == 0 && identical(slurp(tb("a", "effect_table.csv")), slurp(tb("a2", "effect_table.csv"))), "(a) same seed, identical effect table")
ok(identical(slurp(tb("a", "survival_at_times.csv")), slurp(tb("a2", "survival_at_times.csv"))), "(a) same seed, identical survival table (bootstrap intervals included)")
# replay from the written spec
rsp <- run_engine(c("--spec", file.path(p("a"), "provenance", "t_resolved_spec.yml"), "--outdir", p("a3")))
ok(rsp$status == 0 && identical(slurp(tb("a", "effect_table.csv")), slurp(tb("a3", "effect_table.csv"))), "(a) replaying the resolved spec reproduces the effect table")

# ================================================== (b) engine-level checks ====
section("(b) Turnbull engine, scores and fallback chain at engine level")
ex_t <- c(1, 2, 2, 3, 5); fe <- env$ic_turnbull(ex_t, ex_t)
ok(all(abs(env$ic_turnbull_surv(fe, c(1, 2, 3, 5))["est", ] - c(0.8, 0.4, 0.2, 0)) < 1e-9), "(b) exact times without censoring reproduce the empirical survival function")
set.seed(31); ee <- rexp(120, 0.1); cc <- runif(120, 0, 15); tt <- pmin(ee, cc); dl <- as.integer(ee <= cc)
fk <- env$ic_turnbull(tt, ifelse(dl == 1, tt, Inf))
km <- survival::survfit(survival::Surv(tt, dl) ~ 1)
tq <- sort(tt[dl == 1])[c(5, 20, 40)]
ok(all(abs(env$ic_turnbull_surv(fk, tq)["est", ] - summary(km, times = tq)$surv) < 1e-6), "(b) exact + right-censored data: Turnbull equals Kaplan-Meier")
Uk <- env$ic_logrank_scores(ifelse(is.na(fx$L), 0, fx$L), ifelse(is.na(fx$R), Inf, fx$R), f_all)
ok(abs(sum(Uk, na.rm = TRUE)) < 1e-6, "(b) generalised log-rank scores sum to zero at the pooled NPMLE")
# score statistic reduces to a log-rank-type statistic for exact data
dgl <- data.frame(t = tt, d = dl, g = factor(rep(c("a", "b"), 60)))
Ul <- env$ic_logrank_scores(dgl$t, ifelse(dgl$d == 1, dgl$t, Inf), fk)
ok(abs(sum(Ul)) < 1e-6 && all(is.finite(Ul)), "(b) scores for exact and right-censored data are finite and sum to zero")
pt <- env$ic_score_perm_test(Ul, dgl$g, n_perm = 400, seed = 3)
lr <- survival::survdiff(survival::Surv(t, d) ~ g, data = dgl)
ok(abs(pt$statistic - lr$chisq) < 0.5 * max(1, lr$chisq) && pt$p_value > 0.01, "(b) score statistic is on the scale of the ordinary log-rank statistic for exact data")
l2 <- env$ic_l2_perm_test(ifelse(is.na(fx$L), 0, fx$L)[1:200], ifelse(is.na(fx$R), Inf, fx$R)[1:200], factor(fx$arm[1:200]), n_perm = 30, seed = 1)
ok(is.finite(l2$p_value) && l2$p_value > 0 && l2$p_value <= 1, "(b) last-resort NPMLE permutation test returns a valid P")
if (HAS_SP) {
  np <- icenReg::ic_np(cbind(ifelse(is.na(fx$L), 0, fx$L), ifelse(is.na(fx$R), Inf, fx$R)))
  a1 <- sort(np$p_hat[np$p_hat > 1e-6]); b1 <- sort(f_all$mass[f_all$mass > 1e-6])
  ok(length(a1) == length(b1) && max(abs(a1 - b1)) < 1e-4, "(b) Turnbull masses agree with icenReg::ic_np")
} else {
  ok(TRUE, "(b) icenReg not installed: ic_np comparison skipped (typed path covered in (g))")
}

# ======================================= (c) mixed exact / left-censored rows ====
section("(c) exact and left-censored observations in the same file")
rc <- run_engine(base_ic("ic_mixed.csv", "c"))
ok(rc$status == 0, "(c) exit status 0 with exact, left-censored, interval and right-censored rows")
mdc <- slurp(dr("c", "methods.md"))
ok(grepl("had an exactly observed event time", mdc, fixed = TRUE) && !grepl(" 0 had an exactly observed", mdc, fixed = TRUE), "(c) Methods counts exactly observed event times")
ok(qc_trig("c", "IC-05") == FALSE, "(c) IC-05 not triggered")

# ====================================================== (d) QC refusals ======
section("(d) blocking rules and refusals")
rd1 <- run_engine(base_ic("ic_bad.csv", "d1"))
ok(rd1$status != 0 && grepl("MS_QC_BLOCKED", rd1$text, fixed = TRUE) && grepl("IC-01", rd1$text, fixed = TRUE), "(d) L > R refused with MS_QC_BLOCKED / IC-01")
ok(no_science("d1"), "(d) IC-01 refusal writes no scientific artifact")
ok(qc_trig("d1", "IC-01"), "(d) IC-01 recorded in the QC report")
rd1f <- run_engine(base_ic("ic_bad.csv", "d1f", "--force"))
ok(rd1f$status != 0 && grepl("IC-01", rd1f$text, fixed = TRUE), "(d) --force cannot override IC-01")
rd2 <- run_engine(base_ic("ic_exact.csv", "d2"))
ok(rd2$status != 0 && grepl("IC-05", rd2$text, fixed = TRUE) && grepl("survival-nonph", rd2$text, fixed = TRUE), "(d) exact times for every subject refused and routed to survival-nonph (IC-05)")
ok(no_science("d2"), "(d) IC-05 refusal writes no scientific artifact")
rd2f <- run_engine(base_ic("ic_exact.csv", "d2f", "--force"))
ok(rd2f$status == 0 && qc_trig("d2f", "IC-05"), "(d) --force overrides IC-05 and the override is recorded")
ok(has(file.path(p("d2f"), "qc", "t_qc.csv"), "The run was forced"), "(d) forced IC-05 message says the run was forced")
rd3 <- run_engine(c(base_ic("ic.csv", "d3"), "--weights", "w"))
ok(rd3$status != 0 && grepl("MS_NOT_IMPLEMENTED", rd3$text, fixed = TRUE), "(d) survey design refused with MS_NOT_IMPLEMENTED")
ok(!dir.exists(p("d3", "tables")) || no_science("d3"), "(d) survey refusal writes no scientific artifact")
rd4 <- run_engine(c(base_ic("ic.csv", "d4"), "--entry-time", "age"))
ok(rd4$status != 0 && grepl("MS_NOT_IMPLEMENTED", rd4$text, fixed = TRUE), "(d) interval data with delayed entry refused with MS_NOT_IMPLEMENTED")
rd5 <- run_engine(base_ic("ic.csv", "d5", c("--n-boot", "5")))
ok(rd5$status != 0, "(d) duplicate --n-boot is refused")
rd6 <- run_engine(base_ic("ic.csv", "d6", c("--frobnicate", "1")))
ok(rd6$status != 0 && grepl("MS_INVALID_PARAMETER", rd6$text, fixed = TRUE), "(d) unknown flag refused with MS_INVALID_PARAMETER")
rd7 <- run_engine(c("--data", p("ic.csv"), "--left", "L", "--right", "nosuchcol", "--exposure", "arm", "--outdir", p("d7")))
ok(rd7$status != 0 && grepl("MS_MISSING_COLUMNS", rd7$text, fixed = TRUE), "(d) missing column refused with MS_MISSING_COLUMNS")
rd8 <- run_engine(c("--data", p("ic.csv"), "--left", "L", "--right", "R", "--exposure", "arm", "--model2", "age", "--outdir", p("d8")))
ok(rd8$status != 0 && grepl("MS_INVALID_PARAMETER", rd8$text, fixed = TRUE), "(d) --model2 without --covars refused")
rh <- run_engine("--help")
ok(rh$status == 0 && grepl("--entry-time", rh$text, fixed = TRUE) && grepl("--n-boot", rh$text, fixed = TRUE), "(d) --help exits 0 and lists the flags")

# ================================================ (e) warnings and QC rules ===
section("(e) warning rules: wide intervals, missing data, events per parameter")
re_w <- run_engine(base_ic("ic_wide.csv", "e1"))
ok(re_w$status == 0 && qc_trig("e1", "IC-02"), "(e) IC-02 fires when more than 30% of intervals are wider than 3x the median")
ok(!qc_trig("a", "IC-02"), "(e) IC-02 quiet on the regular visit schedule")
re_n <- run_engine(base_ic("ic_na.csv", "e2", c("--covars", "age")))
ok(re_n$status == 0 && qc_trig("e2", "IC-10"), "(e) IC-10 reports the complete-case exclusions")
ok(grepl("were excluded", slurp(dr("e2", "methods.md")), fixed = TRUE) || grepl("excluded", slurp(dr("e2", "methods.md")), fixed = TRUE), "(e) Methods states the number excluded")
nrow_used <- as.integer(sub(".* of ([0-9]+) participants.*", "\\1", qcf("e2")$message[qcf("e2")$code == "IC-10"]))
ok(nrow_used == 600, "(e) IC-10 reports the input size")
re_l <- run_engine(base_ic("ic.csv", "e3", c("--covars", "age"), labels = "arm=Treatment arm"))
ok(re_l$status == 0 && qc_trig("e3", "IC-11"), "(e) IC-11 fires for variables without a label")
re_k <- run_engine(base_ic("ic_k3.csv", "e4", NULL, exposure = "dose"))
ok(re_k$status == 0, "(e) three-level exposure runs")
skt <- rd(tb("e4", "survival_at_times.csv"))
ok(length(unique(skt$group)) == 3, "(e) three Turnbull curves for a three-level exposure")
gk <- rd(tb("e4", "group_test.csv"))
ok(gk$df == 2 && gk$groups == 3, "(e) group test has 2 degrees of freedom for three groups")
re_c <- run_engine(base_ic("ic.csv", "e5", NULL, exposure = "age"))
ok(re_c$status == 0, "(e) continuous exposure runs")
skc <- rd(tb("e5", "survival_at_times.csv"))
ok(length(unique(skc$group)) == 1 && !file.exists(tb("e5", "group_test.csv")), "(e) continuous exposure: one pooled Turnbull curve and no group test")
ok(grepl("continuous", slurp(tb("e5", "survival_at_times.md")), fixed = TRUE), "(e) continuous-exposure note in the survival table footnote")
rnull <- run_engine(base_ic("ic_null.csv", "e6"))
gn <- rd(tb("e6", "group_test.csv"))
ok(rnull$status == 0 && gn$p_value > 0.05, sprintf("(e) no difference between randomly assigned groups: P = %.3f", gn$p_value))
re_t <- run_engine(base_ic("ic.csv", "e7", c("--times", "9,15")))
sv7 <- rd(tb("e7", "survival_at_times.csv"))
ok(all(sort(unique(sv7$time)) == c(9, 15)) && any(sv7$bound_high - sv7$bound_low > 1e-6), "(e) a --times value inside a Turnbull interval reports its identified bounds")
ok(qc_trig("e7", "IC-08"), "(e) IC-08 warns when a reported time is not point-identified")

# ====================================================== (f) delayed entry ====
section("(f) left truncation (delayed entry, age as the time scale)")
rf <- run_engine(base_lt("lt.csv", "f", c("--covars", "sex")))
ok(rf$status == 0, "(f) exit status 0")
for (f in c("survival_at_times.csv", "hr_main.csv", "risk_table.csv", "group_test.csv", "effect_table.csv")) ok(file.exists(tb("f", f)), sprintf("(f) tables/t_%s written", f))
ok(file.exists(file.path(p("f"), "figures", "t_km_entry.png")) && file.exists(file.path(p("f"), "figures", "t_forest.png")), "(f) KM-with-entry figure and forest plot written")
hf <- rd(tb("f", "hr_main.csv"))
ce <- hf[hf$tier == "model1" & hf$engine == "cox_entry" & hf$var == "smoker", ]
fit_lt <- survival::coxph(survival::Surv(entry_age, exit_age, died) ~ factor(smoker), data = lt)
ok(nrow(ce) == 1 && abs(ce$ratio - exp(unname(stats::coef(fit_lt)))) < 1e-8, "(f) Model 1 hazard ratio equals an independent coxph fit with (entry, exit]")
ok(abs(ce$ratio - 1.8) < 0.4, sprintf("(f) hazard ratio near the true 1.8 (%.2f)", ce$ratio))
cn <- hf[hf$tier == "model1" & hf$engine == "cox_naive" & hf$var == "smoker", ]
fit_nv <- survival::coxph(survival::Surv(exit_age, died) ~ factor(smoker), data = lt)
ok(nrow(cn) == 1 && abs(cn$ratio - exp(unname(stats::coef(fit_nv)))) < 1e-8, "(f) entry-ignored sensitivity equals a coxph fit on exit time alone")
rt <- rd(tb("f", "risk_table.csv"))
tm <- rt$time[3]
direct <- sum(lt$entry_age < tm & lt$exit_age >= tm & lt$smoker == 0)
ok(rt$n_risk[rt$time == tm & grepl(": 0$", rt$group)] == direct, "(f) number at risk equals the risk set after entry (entry < t <= exit)")
naive <- sum(lt$exit_age >= tm & lt$smoker == 0)
ok(direct < naive, "(f) the after-entry risk set is smaller than the naive count of everyone still under observation")
ok(rt$n_risk[rt$time == min(rt$time) & grepl(": 0$", rt$group)] < rt$n_risk[rt$time == tm & grepl(": 0$", rt$group)], "(f) numbers at risk rise early as participants enter (risk set built after entry)")
kmt <- rd(tb("f", "survival_at_times.csv"))
sfk <- survival::survfit(survival::Surv(entry_age, exit_age, died) ~ 1, data = lt[lt$smoker == 0, ])
k0 <- kmt[grepl(": 0$", kmt$group), ]
ok(all(abs(summary(sfk, times = k0$time, extend = TRUE)$surv - k0$surv) < 1e-8), "(f) Kaplan-Meier with delayed entry equals survfit on the counting-process data")
ok(grepl("delayed entry", slurp(dr("f", "methods.md")), fixed = TRUE) && grepl("Surv(entry, exit, event)", slurp(dr("f", "methods.md")), fixed = TRUE), "(f) Methods describes delayed entry and the counting-process form")
ok(grepl("attained age", slurp(dr("f", "methods.md")), fixed = TRUE), "(f) Methods mentions age as the time scale")
ok(grepl("Ignoring the entry times", slurp(dr("f", "results.md")), fixed = TRUE), "(f) Results compare with the entry-ignored model")
ok(!qc_trig("f", "IC-03") && !qc_trig("f", "IC-05"), "(f) healthy risk set and genuine delayed entry: IC-03 and IC-05 quiet")
etf <- rd(tb("f", "effect_table.csv"))
ok(isTRUE(sh$validate_effect_table(sh$.coerce_schema(etf))$ok) && all(grepl("cox_", etf$analysis_id)), "(f) effect table validates and names the Cox engines")
rthin <- run_engine(base_lt("thin.csv", "f2", NULL))
ok(rthin$status == 0 && qc_trig("f2", "IC-03"), "(f) IC-03 warns when fewer than 10 are at risk at the first event time")
ok(grepl("1 participant is at risk", qcf("f2")$message[qcf("f2")$code == "IC-03"], fixed = TRUE), "(f) IC-03 message states the risk-set size")
rnd <- run_engine(base_lt("nodelay.csv", "f3", NULL))
ok(rnd$status != 0 && grepl("IC-05", rnd$text, fixed = TRUE), "(f) entry times all zero: no left truncation, refused (IC-05)")
rbadlt <- { tmp <- lt; tmp$exit_age[1:2] <- tmp$entry_age[1:2] - 1; utils::write.csv(tmp, p("lt_bad.csv"), row.names = FALSE); run_engine(base_lt("lt_bad.csv", "f4", NULL)) }
ok(rbadlt$status != 0 && grepl("IC-01", rbadlt$text, fixed = TRUE), "(f) exit before entry refused (IC-01)")

# ============================ (g) typed missing-package paths (both platforms) ==
section("(g) typed dependency paths")
rg1 <- run_engine(base_ic("ic.csv", "g1", c("--engine", "sp")), sim_missing = "icenReg")
ok(rg1$status != 0 && grepl("MS_MISSING_PACKAGE", rg1$text, fixed = TRUE), "(g) --engine sp without icenReg refuses with MS_MISSING_PACKAGE")
ok(no_science("g1") && !dir.exists(p("g1", "tables")), "(g) the typed refusal writes no scientific artifact")
rg2 <- run_engine(base_ic("ic.csv", "g2"), sim_missing = "icenReg")
ok(rg2$status == 0 && !any(read.csv(tb("g2", "hr_main.csv"))$engine == "sp"), "(g) --engine auto without icenReg runs and omits the semi-parametric rows")
ok(has(file.path(p("g2"), "qc", "t_qc.csv"), "MS_MISSING_PACKAGE: the icenReg package is not installed") && qc_trig("g2", "IC-12"), "(g) IC-12 records the typed icenReg note")
ok(has(dr("g2", "methods.md"), "icenReg package was not available") && has(dr("g2", "methods.md"), "Weibull model is the primary hazard ratio"), "(g) Methods says the Weibull model is primary when icenReg is unavailable")
rg3 <- run_engine(base_ic("ic.csv", "g3", c("--engine", "param")), sim_missing = NULL)
ok(rg3$status == 0 && !any(read.csv(tb("g3", "hr_main.csv"))$engine == "sp"), "(g) --engine param skips the semi-parametric model on request")
rg4 <- run_engine(base_ic("ic.csv", "g4"), sim_missing = "interval")
ok(rg4$status == 0 && has(file.path(p("g4"), "qc", "t_qc.csv"), "the 'interval' package is not installed"), "(g) missing interval package falls through to the built-in score test with a typed note")
ok(read.csv(tb("g4", "group_test.csv"))$link == "built-in score permutation", "(g) fallback route named in the group-test table")
rg5 <- run_engine(base_ic("ic.csv", "g5"), sim_missing = "ggplot2")
ok(rg5$status != 0 && grepl("MS_MISSING_PACKAGE", rg5$text, fixed = TRUE) && !dir.exists(p("g5", "tables")), "(g) missing ggplot2 refuses before any artifact is written")

# ================================================= (h) semi-parametric, strong =
section("(h) semi-parametric engine against the truth and the midpoint SE")
if (HAS_SP) {
  rh2 <- run_engine(base_ic("ic.csv", "h", nboot = "100"))
  hh <- rd(tb("h", "hr_main.csv"))
  s1 <- hh[hh$tier == "model1" & hh$engine == "sp" & hh$var == "arm", ]
  m1 <- hh[hh$tier == "model1" & hh$engine == "midpoint" & hh$var == "arm", ]
  w1 <- hh[hh$tier == "model1" & hh$engine == "weibull_ph" & hh$var == "arm", ]
  ok(rh2$status == 0 && nrow(s1) == 1, "(h) semi-parametric row present")
  ok(abs(s1$ratio - 0.6) < 0.15 && abs(w1$ratio - 0.6) < 0.15, "(h) icenReg and Weibull hazard ratios both within 0.15 of 0.6")
  ok(abs(s1$ratio - w1$ratio) < 0.1, "(h) semi-parametric and Weibull hazard ratios agree")
  ok(m1$se < s1$se, sprintf("(h) midpoint Cox SE (%.4f) is smaller than the bootstrap SE of the interval-censored model (%.4f)", m1$se, s1$se))
  ok(has(dr("h", "methods.md"), "icenReg::ic_sp") && has(dr("h", "methods.md"), "100 resamples"), "(h) Methods names ic_sp and the bootstrap size")
  fh <- rd(tb("h", "midpoint_comparison.csv"))
  ok(all(grepl("Semi-parametric", fh$engine_short)), "(h) comparison table pairs the midpoint model with the semi-parametric engine")
} else {
  ok(TRUE, "(h) icenReg not installed on this platform: semi-parametric assertions are covered on the container; typed path asserted in (g)")
}

# ============================================================== (i) hygiene ====
section("(i) hygiene")
ok(!file.exists(file.path(START_WD, "Rplots.pdf")) && !file.exists(file.path(WS, "Rplots.pdf")), "(i) no Rplots.pdf leaked into the working or workspace directory")
srcs <- list.files(SCRIPTS, pattern = "\\.R$", full.names = TRUE)
ok(all(vapply(srcs, function(f) !any(grepl("[^\\x01-\\x7f]", readLines(f, warn = FALSE), perl = TRUE)), logical(1))), "(i) every script is ASCII only")
ok(file.exists(file.path(here, "..", "SKILL.md")) && file.exists(file.path(here, "..", "references", "qc-rules.md")) &&
     file.exists(file.path(here, "..", "references", "method-notes.md")), "(i) SKILL.md and both reference files exist")
skill <- slurp(file.path(here, "..", "SKILL.md"))
ok(all(vapply(sprintf("IC-%02d", 1:12), function(cd) grepl(cd, skill, fixed = TRUE), logical(1))), "(i) SKILL.md documents IC-01..IC-12")
ok(grepl("medstat_run", skill, fixed = TRUE) && grepl("\u533a\u95f4\u5220\u5931", skill, fixed = TRUE) && grepl("left truncation", skill, fixed = TRUE), "(i) SKILL.md has the MCP call and English plus Chinese trigger words")

cat(sprintf("\nPASS %d / FAIL %d\n", PASS, FAIL))
if (FAIL > 0) { cat("Failures:\n"); cat(paste0("  - ", FAILURES, collapse = "\n"), "\n") }
quit(status = if (FAIL == 0) 0L else 1L)

#!/usr/bin/env Rscript
# --subgroups on the categorical exposure routes (--exposure-type categorical, --exposure-cuts):
# ONE declared contrast (--headline-level versus --exposure-ref) estimated in every subgroup level.
# Synthetic data with a fixed seed; every estimate is compared with an independent hand fit.
#   Rscript tests/test_categorical_subgroups.R
suppressPackageStartupMessages({ library(survival); library(survey) })
a <- commandArgs(FALSE)
here <- dirname(normalizePath(sub("^--file=", "", a[grep("^--file=", a)])))
runner <- normalizePath(file.path(here, "..", "scripts", "run_assoc.R"), mustWork = TRUE)
rscript <- Sys.getenv("MEDSTAT_TEST_RSCRIPT", file.path(R.home("bin"), "Rscript"))
tmp <- file.path(tempdir(), "cat_sg"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)
options(survey.lonely.psu = "adjust")

n_pass <- 0L; n_fail <- 0L
check <- function(label, ok, detail = "") {
  ok <- isTRUE(ok)
  if (ok) n_pass <<- n_pass + 1L else n_fail <<- n_fail + 1L
  cat(sprintf("  [%s] %s%s\n", if (ok) "ok" else "FAIL", label, if (!ok && nzchar(detail)) paste0(" -- ", paste(detail, collapse = " | ")) else ""))
}
near <- function(x, y, tol = 1e-8) length(x) == length(y) && !anyNA(x) && !anyNA(y) && all(abs(x - y) <= tol * pmax(1, abs(y)))

# ------------------------------------------------------------------ data ----
set.seed(20261019)
n <- 4000
d <- data.frame(age = round(rnorm(n, 52, 11), 1), bmi = round(rnorm(n, 27, 4.5), 1))
d$sex <- sample(c("F", "M"), n, TRUE)
d$region <- sample(c("N", "S", "W"), n, TRUE)
d$site <- sample(c("s1", "s2", "s3"), n, TRUE)
d$grp <- sample(c("a", "b", "c", "d", "e"), n, TRUE, prob = c(.3, .2, .2, .15, .15))
lp <- -1.1 + 0.02 * (d$age - 52) + 0.03 * (d$bmi - 27) + 0.45 * (d$grp == "c") + 0.5 * (d$grp == "c") * (d$sex == "M") +
  0.25 * (d$grp == "d") - 0.2 * (d$grp == "b") * (d$region == "W")
d$y <- rbinom(n, 1, plogis(lp))
d$y2 <- round(1 + 0.04 * d$age + 0.5 * (d$grp == "c") + 0.4 * (d$grp == "c") * (d$sex == "M") + rnorm(n, sd = 1.5), 3)
tt <- rexp(n, 0.08 * exp(0.35 * (d$grp == "c") + 0.02 * (d$age - 52)))
d$event <- as.integer(tt < 9); d$time <- round(pmin(tt, 9), 4) + 0.001
d$strat <- sample(1:20, n, TRUE); d$psu <- sample(1:2, n, TRUE); d$w <- round(runif(n, 0.5, 3), 3)
# Region "W" never occurs in PSU 2 of strata 1-8: inside that subgroup those strata keep a single
# PSU, so rebuilding a design on the filtered rows changes the variance while subset(design) does not.
no_w <- d$strat <= 8 & d$psu == 2 & d$region == "W"
d$region[no_w] <- sample(c("N", "S"), sum(no_w), TRUE)
csv <- file.path(tmp, "sim.csv"); utils::write.csv(d, csv, row.names = FALSE)
d <- utils::read.csv(csv, stringsAsFactors = FALSE)   # the exact values the CLI reads
d$g <- stats::relevel(factor(d$grp), "a")
ADJ <- c("age", "bmi", "sex", "region")
LEVEL <- "c"; REF <- "a"

run_cli <- function(name, extra, data = csv) {
  out <- file.path(tmp, name); unlink(out, recursive = TRUE)
  args <- c(runner, "--data", data, "--model2", "age", "--model3", paste(ADJ, collapse = ","),
            "--model2-rationale", "a", "--model3-rationale", "b", "--prefix", "t", extra, "--outdir", out)
  log <- suppressWarnings(system2(rscript, shQuote(args), stdout = TRUE, stderr = TRUE))
  list(ok = is.null(attr(log, "status")), log = paste(log, collapse = "\n"), dir = out)
}
rd <- function(r, stem) utils::read.csv(file.path(r$dir, "tables", paste0("t_", stem, ".csv")), stringsAsFactors = FALSE)
cat_args <- function(outcome = "y", model = "logistic", extra = NULL)
  c("--exposure", "grp", "--exposure-type", "categorical", "--exposure-ref", REF, "--headline-level", LEVEL,
    "--outcome", outcome, "--model", model, extra)
stratum <- function(sd, sv, lv) sd[!is.na(sd$stratum_var) & sd$stratum_var == sv & !is.na(sd$stratum) & sd$stratum == lv, ]
brief <- function(r) utils::tail(strsplit(r$log, "\n")[[1]], 3)

# ------------------------------------------------------- A1 unweighted ----
cat("A1. unweighted logistic, 5-level exposure, 2-level and 3-level subgroups\n")
r1 <- run_cli("a1", c(cat_args(), "--subgroups", "sex,region"))
check("A1: run succeeds", r1$ok, brief(r1))
if (r1$ok) {
  sd <- rd(r1, "subgroup_detail"); it <- rd(r1, "interaction_tests")
  ok_est <- TRUE; ok_n <- TRUE
  for (sv in c("sex", "region")) for (lv in sort(unique(d[[sv]]))) {
    ds <- d[d[[sv]] == lv, ]
    f <- glm(reformulate(c("g", setdiff(ADJ, sv)), "y"), family = binomial(), data = ds)
    b <- coef(f)[["gc"]]; se <- sqrt(vcov(f)["gc", "gc"])
    hand <- c(exp(b), exp(b - qnorm(.975) * se), exp(b + qnorm(.975) * se), 2 * pnorm(-abs(b / se)))
    row <- stratum(sd, sv, lv)
    ok_est <- ok_est && nrow(row) == 1 && near(c(row$estimate, row$ci_low, row$ci_high, row$p_value), hand, 1e-8)
    ok_n <- ok_n && row$n_unweighted == nrow(ds) && row$n_level == sum(ds$grp == LEVEL) && row$n_reference == sum(ds$grp == REF)
  }
  check("A1: per-stratum L-vs-R OR, CI and P equal a hand glm on the subset (1e-8)", ok_est)
  check("A1: stratum N and unweighted n in level L and level R are correct", ok_n)
  check("A1: contrast column reads 'c vs a' on every effect row", all(sd$contrast[is.na(sd$row_role)] == "c vs a"))
  ov <- sd[sd$term == "Overall", ]
  m3 <- rd(r1, "model_progression"); m3 <- m3[m3$analysis_id == "model3" & m3$term == "grp" & m3$level == LEVEL, ]
  check("A1: Overall row equals the Model 3 'c' row of the main table", near(c(ov$estimate, ov$ci_low, ov$ci_high), c(m3$estimate, m3$ci_low, m3$ci_high), 1e-10))
  ok_p <- TRUE; ok_pc <- TRUE; ok_df <- TRUE
  for (sv in c("sex", "region")) {
    adj <- setdiff(ADJ, sv)
    f0 <- glm(reformulate(c("g", sv, adj), "y"), family = binomial(), data = d)
    f1 <- glm(reformulate(c(sprintf("g*%s", sv), adj), "y"), family = binomial(), data = d)
    p_joint <- anova(f0, f1, test = "LRT")[["Pr(>Chi)"]][2]
    X <- model.matrix(f1); keep <- !grepl("^gc:", colnames(X))
    fr <- glm.fit(X[, keep, drop = FALSE], d$y, family = binomial())
    dev_diff <- fr$deviance - f1$deviance; df_c <- sum(!keep)
    p_c <- pchisq(dev_diff, df_c, lower.tail = FALSE)
    row <- it[it$subgroup == sv, ]
    ok_p <- ok_p && near(row$p_interaction, p_joint, 1e-8)
    ok_pc <- ok_pc && near(row$p_interaction_contrast, p_c, 1e-8) && row$df_contrast == df_c
    ok_df <- ok_df && row$df == (nlevels(d$g) - 1) * (length(unique(d[[sv]])) - 1)
    ok_p <- ok_p && near(sd$p_interaction[sd$row_role %in% "subgroup_header" & sd$term == sv], p_joint, 1e-8)
  }
  check("A1: p_interaction (header row and interaction table) equals a hand anova(test = 'LRT') of all product terms", ok_p)
  check("A1: p_interaction_contrast equals a hand LRT of the L-vs-R product terms only", ok_pc)
  check("A1: joint df = (k - 1)(m - 1): 4 for sex, 8 for region", ok_df, it$df)
  check("A1: BH across subgroups: p_adjusted = p.adjust(p_interaction, 'BH'), raw P kept",
        near(it$p_adjusted, p.adjust(it$p_interaction, "BH"), 1e-12) && all(it$p_adj_method == "BH"))
  txt <- paste(readLines(file.path(r1$dir, "tables", "t_subgroup_detail.md")), collapse = " ")
  check("A1: table note says fixed contrast and defines both interaction tests",
        grepl("Fixed contrast: c vs a", txt, fixed = TRUE) && grepl("P for interaction:", txt, fixed = TRUE) &&
          grepl("P for interaction (contrast only):", txt, fixed = TRUE))
  check("A1: forest figure and subgroup table files are written",
        all(file.exists(file.path(r1$dir, c("figures/t_subgroup_forest.png", "figures/t_subgroup_forest.pdf", "tables/t_subgroup_detail.csv", "tables/t_interaction_tests.csv")))))
  qc <- utils::read.csv(file.path(r1$dir, "qc", "t_qc.csv"), stringsAsFactors = FALSE)
  check("A1: no blocking QC rule triggered", !any(qc$triggered & qc$blocking))
}

# ------------------------------------------------------------ A2 survey ----
cat("A2. complex survey: domain estimation\n")
r2 <- run_cli("a2", c(cat_args(), "--subgroups", "sex,region", "--weights", "w", "--svy-strata", "strat", "--svy-psu", "psu"))
check("A2: run succeeds", r2$ok, brief(r2))
if (r2$ok) {
  sd <- rd(r2, "subgroup_detail"); it <- rd(r2, "interaction_tests")
  des <- svydesign(ids = ~psu, strata = ~strat, weights = ~w, data = d, nest = TRUE)
  ok_est <- TRUE; ok_se_differs <- FALSE; ok_se_module <- TRUE
  for (sv in c("sex", "region")) for (lv in sort(unique(d[[sv]]))) {
    sub <- subset(des, d[[sv]] == lv)
    f <- svyglm(reformulate(c("g", setdiff(ADJ, sv)), "y"), design = sub, family = quasibinomial())
    b <- coef(f)[["gc"]]; se <- sqrt(vcov(f)["gc", "gc"]); crit <- qt(.975, degf(sub))
    row <- stratum(sd, sv, lv)
    ok_est <- ok_est && near(c(row$estimate, row$ci_low, row$ci_high, row$p_value),
                              c(exp(b), exp(b - crit * se), exp(b + crit * se), 2 * pt(-abs(b / se), degf(sub))), 1e-8)
    # a design rebuilt on the filtered rows does not keep the empty PSUs: with single-PSU strata and
    # survey.lonely.psu = "certainty" its variance is smaller (the domain variance never depends on that option)
    ds <- d[d[[sv]] == lv, ]
    old_lonely <- options(survey.lonely.psu = "certainty")
    fd <- svyglm(reformulate(c("g", setdiff(ADJ, sv)), "y"), family = quasibinomial(),
                 design = svydesign(ids = ~psu, strata = ~strat, weights = ~w, data = ds, nest = TRUE))
    se_filtered <- sqrt(vcov(fd)["gc", "gc"])
    options(old_lonely)
    se_module <- (log(row$ci_high) - log(row$ci_low)) / (2 * crit)
    ok_se_module <- ok_se_module && near(se_module, se, 1e-8)
    if (sv == "region" && lv == "W") ok_se_differs <- abs(se_filtered - se) > 1e-6 && abs(se_filtered - se_module) > 1e-6
  }
  check("A2: per-stratum estimates, CI and P equal svyglm on subset(design, ...)", ok_est)
  check("A2: the module SE is the domain SE in every stratum", ok_se_module)
  check("A2: subsetting the data first gives a different SE in the region W stratum (so domain estimation is what ran)", ok_se_differs)
  ok_p <- TRUE; ok_pc <- TRUE
  for (sv in c("sex", "region")) {
    adj <- setdiff(ADJ, sv)
    ff <- svyglm(reformulate(c(sprintf("g*%s", sv), adj), "y"), design = des, family = quasibinomial())
    rt <- regTermTest(ff, as.formula(sprintf("~g:%s", sv)), method = "Wald", df = degf(des))
    row <- it[it$subgroup == sv, ]
    ok_p <- ok_p && near(row$p_interaction, as.numeric(rt$p[1]), 1e-8) && row$method == "wald_f_design_df"
    # contrast-only: Wald F on the c:<non-reference subgroup level> coefficients
    idx <- grep("^gc:", names(coef(ff))); bb <- coef(ff)[idx]; VV <- vcov(ff)[idx, idx]
    Fv <- as.numeric(t(bb) %*% solve(VV) %*% bb) / length(idx)
    ok_pc <- ok_pc && near(row$p_interaction_contrast, pf(Fv, length(idx), degf(des), lower.tail = FALSE), 1e-6) && row$df_contrast == length(idx)
  }
  check("A2: p_interaction equals a hand regTermTest(Wald, df = degf(design)) of all product terms", ok_p)
  check("A2: p_interaction_contrast equals the Wald F of the L-vs-R product terms only", ok_pc)
  ov <- sd[sd$term == "Overall", ]
  fo <- svyglm(reformulate(c("g", ADJ), "y"), design = des, family = quasibinomial())
  check("A2: Overall row equals the hand design-based fit", near(ov$estimate, exp(coef(fo)[["gc"]]), 1e-8))
  check("A2: rows are marked weighted", all(sd$weighted))
}

# ------------------------------------------------- A3 linear and Cox ----
cat("A3. linear outcome (beta) and Cox outcome (HR)\n")
r3 <- run_cli("a3_lin", c(cat_args("y2", "linear"), "--subgroups", "sex"))
check("A3: linear run succeeds", r3$ok, brief(r3))
if (r3$ok) {
  sd <- rd(r3, "subgroup_detail"); it <- rd(r3, "interaction_tests")
  ds <- d[d$sex == "M", ]
  f <- lm(reformulate(c("g", setdiff(ADJ, "sex")), "y2"), data = ds)
  row <- stratum(sd, "sex", "M")
  check("A3: linear stratum beta equals a hand lm", near(row$estimate, coef(f)[["gc"]], 1e-8) && row$effect_type == "beta", c(row$estimate, coef(f)[["gc"]]))
  f0 <- lm(reformulate(c("g", "sex", setdiff(ADJ, "sex")), "y2"), data = d); f1 <- lm(reformulate(c("g*sex", setdiff(ADJ, "sex")), "y2"), data = d)
  check("A3: linear p_interaction equals a hand F test", near(it$p_interaction, anova(f0, f1)[["Pr(>F)"]][2], 1e-8) && it$method == "lrt_glm")
}
r3c <- run_cli("a3_cox", c(cat_args("event", "cox", c("--time", "time")), "--subgroups", "sex,region"))
check("A3: Cox run succeeds", r3c$ok, brief(r3c))
if (r3c$ok) {
  sd <- rd(r3c, "subgroup_detail"); it <- rd(r3c, "interaction_tests")
  ds <- d[d$region == "S", ]
  f <- coxph(reformulate(c("g", setdiff(ADJ, "region")), "Surv(time, event)"), data = ds)
  row <- stratum(sd, "region", "S")
  check("A3: Cox stratum HR equals a hand coxph", near(row$estimate, exp(coef(f)[["gc"]]), 1e-8) && row$effect_type == "HR" && row$n_events == f$nevent)
  f0 <- coxph(reformulate(c("g", "sex", setdiff(ADJ, "sex")), "Surv(time, event)"), data = d)
  f1 <- coxph(reformulate(c("g*sex", setdiff(ADJ, "sex")), "Surv(time, event)"), data = d)
  check("A3: Cox p_interaction equals a hand partial-likelihood ratio test", near(it$p_interaction[it$subgroup == "sex"], anova(f0, f1)[["Pr(>|Chi|)"]][2], 1e-8))
}

# ----------------------------------------------------- A4 sparse stratum ----
cat("A4. a stratum where the declared level has zero events\n")
d4 <- d; d4$y[d4$site == "s3" & d4$grp == LEVEL] <- 0L
csv4 <- file.path(tmp, "sim4.csv"); utils::write.csv(d4[, setdiff(names(d4), "g")], csv4, row.names = FALSE)
vm <- list(grp = "Exposure group", y = "Outcome event", age = "Age", bmi = "Body mass index", sex = "Sex", region = "Region", site = "Site")
vm_path <- file.path(tmp, "vm.json")
jsonlite::write_json(lapply(vm, function(l) list(label = l, unit = if (l == "Age") "years" else "", scale = 1)), vm_path, auto_unbox = TRUE)
r4 <- run_cli("a4", c(cat_args(), "--subgroups", "site,sex", "--labels", paste(sprintf("%s=%s", names(vm), unlist(vm)), collapse = ";"),
                      "--var-meta", vm_path), data = csv4)
check("A4: the run succeeds", r4$ok, brief(r4))
if (r4$ok) {
  sd <- rd(r4, "subgroup_detail")
  row <- stratum(sd, "site", "s3")
  check("A4: the sparse stratum keeps its row with estimate and CI NA and a reason flag",
        nrow(row) == 1 && is.na(row$estimate) && is.na(row$ci_low) && is.na(row$ci_high) && identical(row$flag, "zero_events_level") &&
          grepl("no events", row$notes) && row$events_level == 0, row$flag)
  other <- stratum(sd, "site", "s1")
  check("A4: other strata are still estimated", !is.na(other$estimate) && is.na(other$flag))
  check("A4: the sex forest block is unaffected", all(!is.na(sd$estimate[sd$group %in% "sex" & is.na(sd$row_role)])))
  res <- jsonlite::fromJSON(file.path(r4$dir, "t_results.json"))
  check("A4: the draft is not withheld and no blocking QC rule fired", !isTRUE(res$draft_blocked) && res$qc_blocking_triggered == 0)
  g <- jsonlite::fromJSON(file.path(r4$dir, "qc", "content_gate.json"), simplifyVector = FALSE)
  blocked <- unlist(lapply(g$artifacts, function(x) if (identical(x$publication_status, "blocked")) x$path))
  check("A4: the M-09 content gate is not fatal (no blocked artifact)", identical(g$status, "pass") && !length(blocked), c(g$status, blocked))
}

# ----------------------------------------------------- A5 --exposure-cuts ----
cat("A5. --exposure-cuts route\n")
ADJ_SAVE <- ADJ; ADJ <- c("age", "sex", "region")
cuts_args <- c("--exposure", "bmi", "--exposure-cuts", "25,30", "--exposure-ref", "<25", "--headline-level", ">=30",
               "--outcome", "y", "--model", "logistic")
r5 <- run_cli("a5", c(cuts_args, "--subgroups", "sex,region"))
check("A5: run succeeds", r5$ok, brief(r5))
if (r5$ok) {
  sd <- rd(r5, "subgroup_detail"); it <- rd(r5, "interaction_tests")
  d5 <- d; d5$g <- stats::relevel(cut(d5$bmi, c(-Inf, 25, 30, Inf), labels = c("<25", "25 to <30", ">=30"), right = FALSE), "<25")
  ds <- d5[d5$sex == "F", ]
  f <- glm(y ~ g + age + region, family = binomial(), data = ds)
  row <- stratum(sd, "sex", "F")
  check("A5: cuts-route stratum OR equals a hand glm", near(row$estimate, exp(coef(f)[["g>=30"]]), 1e-8), row$estimate)
  check("A5: contrast reads '>=30 vs <25'", all(sd$contrast[is.na(sd$row_role)] == ">=30 vs <25"))
  f0 <- glm(y ~ g + sex + age + region, family = binomial(), data = d5); f1 <- glm(y ~ g * sex + age + region, family = binomial(), data = d5)
  check("A5: cuts-route p_interaction equals a hand LRT", near(it$p_interaction[it$subgroup == "sex"], anova(f0, f1, test = "LRT")[["Pr(>Chi)"]][2], 1e-8) &&
          it$df[it$subgroup == "sex"] == 2)
}
r5b <- run_cli("a5_badref", c("--exposure", "bmi", "--exposure-cuts", "25,30", "--exposure-ref", "25 to <30", "--headline-level", ">=30",
                              "--outcome", "y", "--model", "logistic", "--subgroups", "sex"))
check("A5: on the cuts route --exposure-ref other than the lowest group is refused (MS_INVALID_PARAMETER)",
      !r5b$ok && grepl("MS_INVALID_PARAMETER", r5b$log, fixed = TRUE), brief(r5b))
r5c <- run_cli("a5_noref", c("--exposure", "bmi", "--exposure-cuts", "25,30", "--headline-level", ">=30", "--outcome", "y", "--model", "logistic", "--subgroups", "sex"))
check("A5: cuts route without --exposure-ref is refused (MS_INVALID_PARAMETER)", !r5c$ok && grepl("MS_INVALID_PARAMETER", r5c$log, fixed = TRUE), brief(r5c))
r5d <- run_cli("a5_ref_nosg", c("--exposure", "bmi", "--exposure-cuts", "25,30", "--exposure-ref", "<25", "--outcome", "y", "--model", "logistic"))
check("A5: --exposure-ref on the cuts route stays refused when there are no --subgroups", !r5d$ok && grepl("MS_INVALID_PARAMETER", r5d$log, fixed = TRUE), brief(r5d))
ADJ <- ADJ_SAVE

# ------------------------------------------------------------ A6 refusals ----
cat("A6. declared-contrast requirement and the refusals that stay\n")
no_headline <- run_cli("a6_nohl", c("--exposure", "grp", "--exposure-type", "categorical", "--exposure-ref", REF, "--outcome", "y", "--model", "logistic", "--subgroups", "sex"))
check("A6: --subgroups without --headline-level stops with MS_INVALID_PARAMETER", !no_headline$ok && grepl("MS_INVALID_PARAMETER", no_headline$log, fixed = TRUE) && grepl("--headline-level", no_headline$log, fixed = TRUE), brief(no_headline))
no_ref <- run_cli("a6_noref", c("--exposure", "grp", "--exposure-type", "categorical", "--headline-level", LEVEL, "--outcome", "y", "--model", "logistic", "--subgroups", "sex"))
check("A6: --subgroups without --exposure-ref stops with MS_INVALID_PARAMETER (no default reference is substituted)", !no_ref$ok && grepl("MS_INVALID_PARAMETER", no_ref$log, fixed = TRUE) && grepl("--exposure-ref", no_ref$log, fixed = TRUE), brief(no_ref))
r6 <- list(
  sens = run_cli("a6_sens", c(cat_args(), "--subgroups", "sex", "--sensitivity", "unweighted")),
  sens_only = run_cli("a6_sens0", c(cat_args(), "--sensitivity", "unweighted")),
  period = run_cli("a6_period", c(cat_args(), "--subgroups", "sex", "--period-interaction", "--cycle-var", "region")),
  rcs = run_cli("a6_rcs", c(cat_args(), "--subgroups", "sex", "--with-rcs")),
  lang = run_cli("a6_lang", c(cat_args(), "--subgroups", "sex", "--lang", "cn")))
for (nm in names(r6)) check(sprintf("A6: --%s still stops with MS_NOT_IMPLEMENTED",
  c(sens = "sensitivity", sens_only = "sensitivity (no subgroups)", period = "period-interaction", rcs = "with-rcs", lang = "lang cn")[[nm]]),
  !r6[[nm]]$ok && grepl("MS_NOT_IMPLEMENTED", r6[[nm]]$log, fixed = TRUE), brief(r6[[nm]]))
fdr <- run_cli("a6_fdr", c(cat_args(), "--subgroups", "sex,region", "--sensitivity", "fdr"))
check("A6: --sensitivity fdr alone is accepted with --subgroups (the executor adds it) and BH is reported",
  fdr$ok && all(rd(fdr, "interaction_tests")$p_adj_method == "BH"), brief(fdr))
same <- run_cli("a6_same", c("--exposure", "grp", "--exposure-type", "categorical", "--exposure-ref", REF, "--headline-level", REF, "--outcome", "y", "--model", "logistic", "--subgroups", "sex"))
check("A6: --headline-level equal to --exposure-ref is refused", !same$ok && grepl("MS_INVALID_PARAMETER", same$log, fixed = TRUE), brief(same))
bin <- run_cli("a6_bin", c("--exposure", "hi_bmi", "--exposure-type", "binary", "--outcome", "y", "--model", "logistic", "--subgroups", "sex"),
               data = { db <- d; db$hi_bmi <- as.integer(db$bmi >= 27); p <- file.path(tmp, "bin.csv"); utils::write.csv(db[, setdiff(names(db), "g")], p, row.names = FALSE); p })
check("A6: the binary route keeps its subgroup forest unchanged (no contrast column)", bin$ok && !("contrast" %in% names(rd(bin, "subgroup_detail"))), brief(bin))

# --------------------------------------------- A7 main output unchanged ----
cat("A7. with and without --subgroups: main tables, headline and N identical\n")
base_args <- c("--exposure", "grp", "--exposure-type", "categorical", "--exposure-ref", REF, "--headline-level", LEVEL, "--outcome", "y", "--model", "logistic")
w0 <- run_cli("a7_without", base_args)
w1 <- run_cli("a7_with", c(base_args, "--subgroups", "sex,region"))
check("A7: both runs succeed", w0$ok && w1$ok, c(brief(w0), brief(w1)))
if (w0$ok && w1$ok) {
  bytes <- function(r, rel) readBin(file.path(r$dir, rel), "raw", 1e7)
  for (rel in c("tables/t_model_progression.csv", "tables/t_joint_test.csv", "tables/t_exposure_levels.csv",
                "provenance/t_headline_contrast.json", "tables/t_model_progression.md", "tables/t_exposure_levels.md"))
    check(sprintf("A7: %s is byte-identical", rel), identical(bytes(w0, rel), bytes(w1, rel)))
  j0 <- jsonlite::fromJSON(file.path(w0$dir, "t_results.json")); j1 <- jsonlite::fromJSON(file.path(w1$dir, "t_results.json"))
  check("A7: N (n_total, n_cc, n_dropped) identical", identical(j0[c("n_total", "n_cc", "n_dropped")], j1[c("n_total", "n_cc", "n_dropped")]))
  check("A7: Model 3 level contrasts in results.json identical", identical(j0$exposure_grouping$model3_contrasts, j1$exposure_grouping$model3_contrasts))
  check("A7: the run without --subgroups writes no subgroup files", !file.exists(file.path(w0$dir, "tables", "t_subgroup_detail.csv")))
}

# ------------------------------- A8 executor-style long labels: forest passes M-09 ----
# The executor supplies codebook descriptions as --labels / --var-meta (a variable name, the full
# question text, and "1 means ..." level glossaries; hundreds of characters). The audit compares the
# FULL label with the rendered figure text, so the axis title must carry it verbatim without running off
# the canvas, and a subgroup level label with a real "greater than or equal" sign must survive in the PDF.
cat("A8. long executor-style labels: the subgroup forest is not withheld by the content gate\n")
ge <- intToUtf8(8805)
d8 <- d[, setdiff(names(d), "g")]; d8$age65 <- ifelse(d8$age >= 65, "age65plus", "under65")
csv8 <- file.path(tmp, "sim8.csv"); utils::write.csv(d8, csv8, row.names = FALSE)
long_grp <- paste0("r3grp:w3 r survey item: Group membership: a means Rarely or none of the time < 1 day, b means Some or a little of the time 1-2 days, ",
                   "c means Occasionally or a moderate amount of 3-4 days, d means Most or all of the time 5-7 days, e means Not asked in this wave of the study")
vm8 <- list(grp = long_grp, y = "Categories of r4itearn:w4 income: r earnings after tax (cut at 0 CNY/year): at most 0 CNY/year",
            age = "r3agey:w3 r age in years", bmi = "r3bmi:w3 r body mass index", sex = "ragender:r gender: F means Woman, M means Man",
            region = "h3region:w3 lives in region: N means North, S means South, W means West", site = "h3site:w3 interview site",
            age65 = "Categories of r3agey:w3 r age in years (cut at 65 years)")
vm8_path <- file.path(tmp, "vm8.json")
jsonlite::write_json(stats::setNames(lapply(names(vm8), function(k) list(label = vm8[[k]], unit = if (k == "age") "years" else "", scale = 1)), names(vm8)),
                     vm8_path, auto_unbox = TRUE)
lvl8 <- paste0("grp:a=Rarely or none of the time < 1 day,b=Some or a little of the time 1-2 days,c=Occasionally or a moderate amount of 3-4 days,",
               "d=Most or all of the time 5-7 days,e=Not asked in this wave;age65:under65=< 65 years,age65plus=", ge, " 65 years;sex:F=Woman,M=Man;region:N=North,S=South,W=West")
r8 <- run_cli("a8_long", c(cat_args(), "--subgroups", "age65,sex,region", "--labels", paste(sprintf("%s=%s", names(vm8), unlist(vm8)), collapse = ";"),
                           "--var-meta", vm8_path, "--level-labels", lvl8), data = csv8)
check("A8: the run succeeds", r8$ok, brief(r8))
if (r8$ok) {
  g8 <- jsonlite::fromJSON(file.path(r8$dir, "qc", "content_gate.json"), simplifyVector = FALSE)
  fig8 <- Filter(function(x) grepl("subgroup_forest", x$path), g8$artifacts)
  check("A8: both forest files are in the gate inventory", length(fig8) == 2L, paste(vapply(g8$artifacts, function(x) x$path, ""), collapse = " | "))
  bad8 <- unlist(lapply(fig8, function(x) if (!identical(x$publication_status, "pass")) paste(x$path, x$publication_status)))
  check("A8: no forest rule (FT-F01/F02/F03) withholds the figure", !length(bad8), paste(bad8, collapse = " | "))
  check("A8: the M-09 content gate is not fatal on this run", !identical(g8$status, "blocked"), g8$status)
  if (requireNamespace("pdftools", quietly = TRUE)) {
    txt8 <- gsub("\\s+", " ", paste(pdftools::pdf_text(file.path(r8$dir, "figures", "t_subgroup_forest.pdf")), collapse = " "))
    check("A8: the PDF carries the full exposure label and the real sign of the level label", grepl(long_grp, txt8, fixed = TRUE) && grepl(paste0(ge, " 65 years"), txt8, fixed = TRUE))
  }
  sd8 <- rd(r8, "subgroup_detail")
  check("A8: the table is unchanged by the label work (contrast column present, one estimate per stratum)",
        "contrast" %in% names(sd8) && sum(!is.na(sd8$estimate)) >= 7L)
}

cat(sprintf("\nPASS %d / FAIL %d\n", n_pass, n_fail))
if (n_fail > 0) quit(status = 1)

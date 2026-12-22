#!/usr/bin/env Rscript
# test_survey_design.R -- exercises every exported function in
# scripts/survey_design.R against the invariants the source report
# (research/phase2/P0-survey-design.md) demonstrated numerically.
#
#   Rscript tests/test_survey_design.R
#
# No network access. Uses:
#   - fixtures/nh.rds: a synthetic NHANES-shaped design (15 strata x 2 PSU,
#     a rare subgroup clustered in only 6/30 PSUs, one weight column) that
#     was generated and used as the primary evidence base for the source
#     report (see report Sec 11, s03_subset.R). Kept as a committed fixture
#     per the report's own recommendation, since scratchpad is not durable.
#   - small data.frames built inline for the cycle-merge, weight_advisor
#     and multiple-imputation checks, so those paths need no extra fixture.
#
# Exits non-zero if any check fails.

suppressPackageStartupMessages({ library(survey); library(mitools) })

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(here, "..", "scripts", "survey_design.R"))

fails <- character(0)
check <- function(label, ok, detail = "") {
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}
expect_error <- function(code_str, env = parent.frame()) {
  tryCatch({ eval(parse(text = code_str), envir = env); "no error" },
           error = function(e) conditionMessage(e))
}

nh <- readRDS(file.path(here, "fixtures", "nh.rds"))
cat(sprintf("fixture: n=%d, strata=%d, PSUs=%d, rare n=%d (clustered in a subset of PSUs)\n\n",
            nrow(nh), length(unique(nh$SDMVSTRA)), length(unique(nh$psuid)), sum(nh$rare)))

# ============================================================ 1. cycles ====
cat("1. cycle_merge_coefficients() -- NCHS combining-cycles rules\n")
cc <- cycle_merge_coefficients(c("2011-2012", "2013-2014", "2015-2016"))
check("3 standard cycles each get span 2", all(cc$spans == 2))
check("coefficients are each 1/3", all(abs(cc$coefficients - 1 / 3) < 1e-10))
check("coefficients sum to 1", abs(sum(cc$coefficients) - 1) < 1e-10)
check("hit_2017_2020 is FALSE for an ordinary pool", !cc$hit_2017_2020)

cc2 <- cycle_merge_coefficients(c("2015-2016", "2017-2020"))
check("2017-2020 flagged as the special case", cc2$hit_2017_2020)
check("2015-2016 coefficient = 2/5.2 (report Sec 1.3, quoted NCHS text)",
      abs(cc2$coefficients[["2015-2016"]] - 2 / 5.2) < 1e-10,
      sprintf("%.6f", cc2$coefficients[["2015-2016"]]))
check("2017-2020 coefficient = 3.2/5.2",
      abs(cc2$coefficients[["2017-2020"]] - 3.2 / 5.2) < 1e-10,
      sprintf("%.6f", cc2$coefficients[["2017-2020"]]))
cc2b <- cycle_merge_coefficients(c("2015-2016", "2017-March 2020"))
check("'2017-March 2020' spelling normalises the same as '2017-2020'",
      abs(cc2b$coefficients[["2017-March 2020"]] - 3.2 / 5.2) < 1e-10)

err99 <- expect_error('cycle_merge_coefficients(c("1999-2000","2001-2002"))')
check("1999-2000/2001-2002 refuse to auto-resolve (report Sec 1.2 exception)",
      grepl("MS_CYCLE_SPAN_UNKNOWN", err99), err99)
cc99 <- cycle_merge_coefficients(c("1999-2000", "2001-2002"),
                                 cycle_weight_map = c("1999-2000" = 4, "2001-2002" = 2))
check("explicit cycle_weight_map overrides the refusal", abs(sum(cc99$coefficients) - 1) < 1e-10)

err_unknown <- expect_error('cycle_merge_coefficients(c("cycleA","cycleB"))')
check("an unrecognized cycle code without cycle_weight_map errors",
      grepl("MS_CYCLE_SPAN_UNKNOWN", err_unknown))

# ======================================================= 2. build_design ===
cat("\n2. build_design() -- construction, cycle pooling, error paths\n")
des <- build_design(nh, weights = "WTMEC2YR", svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU")
check("class is survey.design", inherits(des, "survey.design"))
check("full-design df = PSUs - strata (report Sec 1.5)",
      degf(des) == length(unique(nh$psuid)) - length(unique(nh$SDMVSTRA)),
      sprintf("degf=%d", degf(des)))
check("ms_provenance='full' attribute set", identical(attr(des, "ms_provenance"), "full"))
check("ms_lonely_psu_default='adjust' attribute set", identical(attr(des, "ms_lonely_psu_default"), "adjust"))

nhc <- rbind(transform(nh, cyc = "2011-2012"), transform(nh, cyc = "2013-2014"))
desc <- build_design(nhc, weights = "WTMEC2YR", svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU", cycle_var = "cyc")
wt_col <- grep("^\\.ms_weight", names(desc$variables), value = TRUE)[1]
check("adjusted weight = raw weight / 2 for 2 pooled standard cycles",
      max(abs(desc$variables[[wt_col]] - nhc$WTMEC2YR / 2)) < 1e-8)
check("cycle_info attribute records hit_2017_2020 = FALSE for an ordinary pool",
      !attr(desc, "ms_cycle_info")$hit_2017_2020)

nh17 <- rbind(transform(nh, cyc = "2015-2016"), transform(nh, cyc = "2017-2020"))
des17 <- build_design(nh17, weights = "WTMEC2YR", svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU", cycle_var = "cyc")
w17 <- grep("^\\.ms_weight", names(des17$variables), value = TRUE)[1]
exp17 <- ifelse(nh17$cyc == "2015-2016", nh17$WTMEC2YR * 2 / 5.2, nh17$WTMEC2YR * 3.2 / 5.2)
check("2017-March2020 pool applies the 3.2/5.2 special-case coefficient, not 1/2",
      max(abs(des17$variables[[w17]] - exp17)) < 1e-8)
check("build_design flags hit_2017_2020 on the returned design's attribute",
      isTRUE(attr(des17, "ms_cycle_info")$hit_2017_2020))

err_wt <- expect_error('build_design(nh, weights = NULL)')
check("missing weights argument is rejected",
      grepl("MS_INVALID_PARAMETER", err_wt))
err_col <- expect_error('build_design(nh, weights = "NOT_A_COLUMN", svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU")')
check("a weight column that does not exist is rejected by name",
      grepl("MS_MISSING_COLUMNS", err_col))

# ========================================================= 3. safe_domain =
cat("\n3. safe_domain() -- always subset(), never filter-then-rebuild\n")

sub_rare <- safe_domain(des, expr = "rare")
manual_sub <- subset(des, rare)
m_safe <- svymean(~bmi, sub_rare); m_manual <- svymean(~bmi, manual_sub)
check("safe_domain(expr=) exactly reproduces subset(design, rare) -- point estimate",
      isTRUE(all.equal(coef(m_safe)[1], coef(m_manual)[1])))
check("safe_domain(expr=) exactly reproduces subset(design, rare) -- SE",
      isTRUE(all.equal(SE(m_safe)[1], SE(m_manual)[1])))
check("ms_provenance becomes 'subset_of_full' after safe_domain()",
      identical(attr(sub_rare, "ms_provenance"), "subset_of_full"))

# THE regression anchor: under MCAR missingness that does not cluster within
# PSUs, safe_domain()'s subset-based complete-case path and a naive
# filter-then-svydesign() must agree exactly (report Sec 2.4: "MCAR
# scenario, both should be equal"). This does not by itself prove subset()
# is always safe (report Sec 2.2 shows it diverges once missingness
# clusters within a PSU) -- it is the "safe when it should be safe" half of
# the regression pair; the PSU-clustered case below is the other half.
set.seed(42)
nh_mcar <- nh
nh_mcar$bmi[runif(nrow(nh_mcar)) < 0.15] <- NA
des_mcar <- build_design(nh_mcar, weights = "WTMEC2YR", svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU")
sub_cc <- safe_domain(des_mcar, complete_vars = "bmi")
m_cc <- svymean(~bmi, sub_cc)
d_filtered <- nh_mcar[!is.na(nh_mcar$bmi), ]
des_filtered <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTMEC2YR, nest = TRUE, data = d_filtered)
m_filtered <- svymean(~bmi, des_filtered)
check("MCAR anchor: safe_domain(complete_vars=) == filter-then-rebuild point estimate",
      isTRUE(all.equal(coef(m_cc)[1], coef(m_filtered)[1], tolerance = 1e-8)),
      sprintf("%.6f vs %.6f", coef(m_cc)[1], coef(m_filtered)[1]))
check("MCAR anchor: safe_domain(complete_vars=) == filter-then-rebuild SE",
      isTRUE(all.equal(SE(m_cc)[1], SE(m_filtered)[1], tolerance = 1e-8)),
      sprintf("%.6f vs %.6f", SE(m_cc)[1], SE(m_filtered)[1]))

# The other half: missingness clustered inside a single PSU. Here subset()
# and filter-then-rebuild MUST diverge (report Sec 2.2), and safe_domain()
# must produce the subset() answer, not the filtered one.
nh_clus <- nh
nh_clus$bmi[nh_clus$SDMVSTRA %in% c(101, 102, 103, 104) & nh_clus$SDMVPSU == 2] <- NA
des_clus <- build_design(nh_clus, weights = "WTMEC2YR", svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU")
sub_cc2 <- safe_domain(des_clus, complete_vars = "bmi")
d_filtered2 <- nh_clus[!is.na(nh_clus$bmi), ]
des_filtered2 <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTMEC2YR, nest = TRUE, data = d_filtered2)

# Under the survey package's own default (lonely.psu="fail"), subset()
# quietly succeeds -- because $fpc$sampsize is inherited from the full
# design and still says 2 PSUs per stratum -- while filter-then-rebuild
# genuinely has only 1 PSU left in those strata and must error. This
# contrast IS the mechanism report Sec 2/Sec 6 #1 is about, not just a
# numeric side effect of it.
old_lonely <- getOption("survey.lonely.psu")
options(survey.lonely.psu = "fail")
m_cc2_fail <- tryCatch(svymean(~bmi, sub_cc2), error = function(e) e)
m_filtered2_fail <- tryCatch(svymean(~bmi, des_filtered2), error = function(e) e)
options(survey.lonely.psu = old_lonely)
check("under lonely.psu='fail': safe_domain()'s subset succeeds",
      !inherits(m_cc2_fail, "error"),
      if (inherits(m_cc2_fail, "error")) conditionMessage(m_cc2_fail) else "")
check("under lonely.psu='fail': filter-then-rebuild errors out (report Sec 2.2's exact contrast)",
      inherits(m_filtered2_fail, "error") && grepl("only one PSU", conditionMessage(m_filtered2_fail)),
      if (inherits(m_filtered2_fail, "error")) conditionMessage(m_filtered2_fail) else "no error raised")

# Now compare the two under a setting where BOTH can produce a number and
# they are known to diverge: lonely.psu="average" with the default
# adjust.domain.lonely=FALSE (report Sec 2.2's table: this combination is
# the one that shows filter-then-rebuild's SE coming out ~38% too small,
# not the lonely.psu="adjust" row, which happens to coincide at this
# adjust.domain.lonely setting).
options(survey.lonely.psu = "average", survey.adjust.domain.lonely = FALSE)
m_cc2 <- svymean(~bmi, sub_cc2)
m_filtered2 <- svymean(~bmi, des_filtered2)
options(survey.lonely.psu = old_lonely)
check("PSU-clustered missingness: safe_domain() SE differs from filter-then-rebuild SE (they must NOT agree here)",
      !isTRUE(all.equal(SE(m_cc2)[1], SE(m_filtered2)[1], tolerance = 1e-6)),
      sprintf("safe_domain SE=%.6f filtered SE=%.6f", SE(m_cc2)[1], SE(m_filtered2)[1]))
options(survey.lonely.psu = "average")
manual_cc2 <- subset(des_clus, stats::complete.cases(des_clus$variables[, "bmi", drop = FALSE]))
m_manual_cc2 <- svymean(~bmi, manual_cc2)
options(survey.lonely.psu = old_lonely)
check("PSU-clustered missingness: safe_domain() matches subset() exactly (the correct answer)",
      isTRUE(all.equal(SE(m_cc2)[1], SE(m_manual_cc2)[1])))

err_domain <- expect_error('safe_domain(des)')
check("safe_domain() with neither complete_vars nor expr is rejected",
      grepl("MS_INVALID_PARAMETER", err_domain))
err_expr <- expect_error('safe_domain(des, expr = "not_a_real_column > 1")')
check("safe_domain() with an expr referencing an unknown column errors",
      grepl("MS_INVALID_EXPR", err_expr))

# ========================================================= 4. audit_design =
cat("\n4. audit_design() -- Sec 7 field completeness and lonely-PSU sensitivity\n")
REQUIRED_FIELDS <- c("weight_var", "weight_scale_note", "n_unweighted", "n_weighted",
                     "implied_population_total", "domain_retention", "strata_n", "psu_n",
                     "design_df", "lonely_psu_count", "lonely_psu_strata",
                     "adjust_domain_lonely_sensitivity", "nest_check", "deff_table",
                     "subset_provenance", "mi_order_check", "cycle_combination",
                     "df_source_for_ci")
a_full <- audit_design(des, original_data = nh, known_pop_total = 250000000)
check("all Sec 7 fields present", all(REQUIRED_FIELDS %in% names(a_full$checks)),
      paste(setdiff(REQUIRED_FIELDS, names(a_full$checks)), collapse = ", "))
check("overall status is one of PASS/WARN/FAIL", a_full$status %in% c("PASS", "WARN", "FAIL"))
check("known_pop_total 250M vs synthetic weights triggers a WARN (numbers are not close)",
      a_full$checks$implied_population_total$status == "WARN")
check("domain_retention reports 100% for the unsubsetted full design",
      abs(a_full$checks$domain_retention$value$pct_kept - 100) < 1e-8)
check("design_df on the full design is >= 8 (no clearance-review warning)",
      a_full$checks$design_df$status == "PASS")

a_rare <- audit_design(sub_rare)
check("lonely-PSU domain: lonely_psu_count > 0 detected", a_rare$checks$lonely_psu_count$value > 0,
      a_rare$checks$lonely_psu_count$value)
check("lonely-PSU domain: overall status is WARN or FAIL, never silently PASS",
      a_rare$status %in% c("WARN", "FAIL"))
sens <- a_rare$checks$adjust_domain_lonely_sensitivity$value
check("lonely-PSU sensitivity table has all 5 lonely.psu values x 2 adjust.domain.lonely = 10 rows",
      is.data.frame(sens) && nrow(sens) == 10)
check("lonely-PSU sensitivity table covers all 5 documented survey.lonely.psu settings",
      setequal(unique(sens$lonely_psu), c("fail", "remove", "adjust", "average", "certainty")))
check("options() are restored after the sensitivity scan (no global side effect)",
      identical(getOption("survey.lonely.psu"), "fail"))

a_noaudit <- audit_design(des)
check("no lonely PSUs on the full design: sensitivity table not computed, status stays clean on that field",
      a_noaudit$checks$adjust_domain_lonely_sensitivity$status == "PASS")

des_bare <- svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTMEC2YR, nest = TRUE, data = nh)
a_bare <- audit_design(des_bare)
check("a design NOT built by build_design() gets subset_provenance WARN (cannot verify no filter-then-rebuild)",
      a_bare$checks$subset_provenance$status == "WARN")
check("a design NOT built by build_design() gets weight_var WARN (no ms_weight_var attribute)",
      a_bare$checks$weight_var$status == "WARN")

a17 <- audit_design(des17)
check("cycle_combination flags the 2017-March2020 special case",
      isTRUE(a17$checks$cycle_combination$value$hit_2017_march2020))

err_audit <- expect_error('audit_design(data.frame(x=1))')
check("audit_design() rejects a plain data.frame", grepl("MS_INVALID_PARAMETER", err_audit))

# ------------------------------------------------- 4b. nest_check unit test
cat("\n4b. nest_check internals -- reused-PSU detection (unit, no svydesign() needed)\n")
check(".ms_psu_reused_across_strata() detects a PSU code reused across strata",
      .ms_psu_reused_across_strata(cluster = c(1, 1, 2, 2), strata = c("A", "B", "A", "B")))
check(".ms_psu_reused_across_strata() clears a genuinely nested (globally unique) PSU coding",
      !.ms_psu_reused_across_strata(cluster = c("A.1", "A.2", "B.1", "B.2"), strata = c("A", "A", "B", "B")))

# ============================================================ 5. lonely-PSU
cat("\n5. .ms_lonely_strata() -- matches the report's own worked example\n")
lon_full <- .ms_lonely_strata(des)
check("no lonely strata in the unsubsetted full design", lon_full$n == 0)
lon_rare <- .ms_lonely_strata(sub_rare)
check("lonely strata detected for the rare/clustered domain (report Sec 2.2 scenario)", lon_rare$n > 0)
check("lonely strata are a subset of the full design's strata",
      all(lon_rare$strata %in% as.character(unique(nh$SDMVSTRA))))

# ======================================================= 6. weight_advisor =
cat("\n6. weight_advisor() -- empirical least-common-denominator\n")
set.seed(7)
wdat <- nh
wdat$WTINT2YR <- wdat$WTMEC2YR * 1.3
wdat$WTSAF2YR <- wdat$WTMEC2YR
fast_idx <- sample(nrow(wdat), floor(nrow(wdat) * 0.45))
wdat$WTSAF2YR[-fast_idx] <- 0
wdat$glucose <- NA_real_
wdat$glucose[fast_idx] <- stats::rnorm(length(fast_idx), 95, 10)

wa <- weight_advisor(wdat, vars = c("age", "glucose"))
check("weight_advisor recommends a MEC/interview-tier weight for a variable observed on everyone",
      wa$var_table$recommended_weight[wa$var_table$var == "age"] %in% c("WTINT2YR", "WTMEC2YR"))
check("weight_advisor recommends the fasting-subsample weight for a fasting-only variable",
      wa$var_table$recommended_weight[wa$var_table$var == "glucose"] == "WTSAF2YR")
check("weight_advisor's overall recommendation is the most restrictive (least-common-denominator) weight",
      wa$recommended_weight == "WTSAF2YR")
check("weight_advisor labels WTSAF2YR as the fasting_subsample component",
      wa$weight_candidates$component[wa$weight_candidates$weight_var == "WTSAF2YR"] == "fasting_subsample")
check("weight_advisor labels WTINT2YR as the interview component",
      wa$weight_candidates$component[wa$weight_candidates$weight_var == "WTINT2YR"] == "interview")

wa_noweights <- weight_advisor(data.frame(age = 1:5), vars = "age")
check("weight_advisor degrades gracefully with no candidate weight columns (still returns a table, WARN status)",
      wa_noweights$var_table$status == "WARN")

err_wa <- expect_error('weight_advisor(wdat, vars = "not_a_column")')
check("weight_advisor rejects an unknown analysis variable", grepl("MS_MISSING_COLUMNS", err_wa))

# ============================================================ 7. MI order ==
cat("\n7. Multiple imputation: design-inside-imputation order (report Sec 5)\n")
set.seed(11)
M <- 5
imps <- lapply(seq_len(M), function(i) {
  d <- nh
  na_idx <- sample(nrow(d), floor(nrow(d) * 0.2))
  d$bmi[na_idx] <- NA
  fill <- is.na(d$bmi)
  d$bmi[fill] <- stats::rnorm(sum(fill), mean(d$bmi, na.rm = TRUE), stats::sd(d$bmi, na.rm = TRUE))
  d
})
des_mi <- build_design(imps, weights = "WTMEC2YR", svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU")
check("build_design(list of data.frames) returns a svyimputationList", inherits(des_mi, "svyimputationList"))
check("build_design(imputationList) also works",
      inherits(build_design(mitools::imputationList(imps), weights = "WTMEC2YR",
                            svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU"), "svyimputationList"))

res <- with(des_mi, svymean(~bmi))
mc <- MIcombine(res)
check("MIcombine() runs on a design-inside-imputation object and returns a finite estimate",
      is.finite(coef(mc)[1]))

sub_mi <- safe_domain(des_mi, expr = "age >= 40")
check("safe_domain() works on a svyimputationList and stays a svyimputationList",
      inherits(sub_mi, "svyimputationList"))
res2 <- with(sub_mi, svymean(~bmi))
mc2 <- MIcombine(res2)
check("MIcombine() runs on the MI domain subset", is.finite(coef(mc2)[1]))

a_mi <- audit_design(des_mi)
check("audit_design() detects the svyimputationList and records M correctly",
      a_mi$is_mi && a_mi$n_imputations == M)
check("audit_design() mi_order_check reports PASS (design was built inside each imputation)",
      a_mi$checks$mi_order_check$status == "PASS")

# ------------------------------- 7b. wrong order does NOT go through this
# library's own functions -- there is no code path in build_design()/
# safe_domain() that lets a caller average or stack imputations first, so
# the "wrong order" failure mode from report Sec 5.1 is prevented by
# construction rather than caught after the fact. This is asserted here as
# a structural check: the only two `data` shapes build_design() accepts
# that represent multiple data.frames are `imputationList` and a bare list
# of data.frames, and both build one svydesign() per element.
cat("\n7b. Structural guarantee: build_design() cannot average/stack imputations first\n")
check("build_design() builds exactly M per-imputation designs, not 1 stacked design",
      length(des_mi$designs) == M)

# --------------------------------- 7c. ms_mi_combine() closes the mitools
# df.complete=Inf footgun (P1-missing-data.md Sec 4.3): mitools::MIcombine()'s
# own default silently gives the unbounded Rubin (1987) df instead of the
# Barnard-Rubin df, inflating df and narrowing CIs ~10-12% on a small-degf
# design. ms_mi_combine() must (a) resolve df.complete from design= by
# default, (b) match a hand-written MIcombine(df.complete=degf(...)) call
# exactly, (c) refuse to silently fall back to Inf when neither design= nor
# df.complete= is given, and (d) leave the point estimate/SE untouched.
cat("\n7c. ms_mi_combine() -- df.complete footgun (report Sec P1-4.3)\n")
true_degf <- degf(des_mi$designs[[1]])
mc_default_raw <- MIcombine(res)          # mitools' own silent Inf default
mc_wrapped <- ms_mi_combine(res, design = des_mi)
mc_manual <- MIcombine(res, df.complete = true_degf)

check("ms_mi_combine(design=) resolves df.complete via degf(design$designs[[1]]) (Barnard-Rubin shrinkage means the OUTPUT df is < degf, not equal to it -- degf feeds the formula, it is not echoed back)",
      mc_wrapped$df < true_degf, sprintf("wrapped df=%.4f, degf(design)=%.4f", mc_wrapped$df, true_degf))
check("ms_mi_combine(design=) matches a hand-written MIcombine(df.complete=degf(...)) call exactly",
      isTRUE(all.equal(mc_wrapped$df, mc_manual$df)) && isTRUE(all.equal(coef(mc_wrapped), coef(mc_manual))))
check("ms_mi_combine()'s df is NOT the mitools Inf-default df (the footgun this wrapper exists to close)",
      !isTRUE(all.equal(mc_wrapped$df, mc_default_raw$df)),
      sprintf("wrapped=%.4f raw-default=%.4f", mc_wrapped$df, mc_default_raw$df))
check("mitools' own default really is the inflated, unbounded-Rubin df (precondition: confirms the bug still exists upstream)",
      mc_default_raw$df > 10 * true_degf, sprintf("mitools default df=%.2f vs degf=%.2f", mc_default_raw$df, true_degf))
check("ms_mi_combine() does not change the point estimate vs raw MIcombine()",
      isTRUE(all.equal(coef(mc_wrapped), coef(mc_default_raw))))
check("ms_mi_combine() does not change the SE vs raw MIcombine()",
      isTRUE(all.equal(sqrt(diag(vcov(mc_wrapped))), sqrt(diag(vcov(mc_default_raw))))))

mc_explicit_df <- ms_mi_combine(res, df.complete = 12)
mc_explicit_manual <- MIcombine(res, df.complete = 12)
check("ms_mi_combine(df.complete=) explicit override is passed through to MIcombine() unchanged",
      isTRUE(all.equal(mc_explicit_df$df, mc_explicit_manual$df)))

err_mi_noargs <- expect_error('ms_mi_combine(res)')
check("ms_mi_combine() with neither design= nor df.complete= refuses to fall back to Inf",
      grepl("MS_INVALID_PARAMETER", err_mi_noargs) && grepl("Inf", err_mi_noargs))

err_mi_baddesign <- expect_error('ms_mi_combine(res, design = data.frame(x = 1))')
check("ms_mi_combine() rejects a design= that is not a survey.design/svyimputationList",
      grepl("MS_INVALID_PARAMETER", err_mi_baddesign))

mc_domain <- ms_mi_combine(res2, design = sub_mi)
mc_domain_manual <- MIcombine(res2, df.complete = degf(sub_mi$designs[[1]]))
check("ms_mi_combine() also works with design= a svyimputationList domain subset",
      is.finite(mc_domain$df) && isTRUE(all.equal(mc_domain$df, mc_domain_manual$df)))

mc_plain <- ms_mi_combine(res, design = des)
mc_plain_manual <- MIcombine(res, df.complete = degf(des))
check("ms_mi_combine() also accepts design= a plain (non-MI) survey.design (df resolution path, not a realistic MI design pairing)",
      isTRUE(all.equal(mc_plain$df, mc_plain_manual$df)))

# ======================================================= 8. report/write ==
cat("\n8. render_audit_md() / write_audit_json() smoke\n")
md <- render_audit_md(a_rare)
check("render_audit_md() returns a non-empty character vector", is.character(md) && length(md) > 5)
check("render_audit_md() header carries the overall status", grepl("WARN|FAIL|PASS", md[1]))

# -- regression: value=NULL checks must not print the literal string "NULL"
# (format(NULL) == "NULL" in base R; render_audit_md() used to paste that
# straight into the report). a_rare has at least two NULL-valued checks
# under these inputs: cycle_combination (single-cycle domain, no cycle_var
# supplied) and domain_retention (no original_data passed to audit_design()).
check("a_rare$checks$cycle_combination$value is NULL (precondition for the check below)",
      is.null(a_rare$checks$cycle_combination$value))
check("a_rare$checks$domain_retention$value is NULL (precondition for the check below)",
      is.null(a_rare$checks$domain_retention$value))
check("render_audit_md() never emits a bare 'NULL' line for a NULL check value",
      !any(grepl("^NULL$", trimws(md))))
md_txt <- paste(md, collapse = "\n")
check("render_audit_md() output contains no literal NULL token at all",
      !grepl("\\bNULL\\b", md_txt), md_txt)

tmp_json <- tempfile(fileext = ".json")
write_audit_json(a_full, tmp_json)
check("write_audit_json() writes a file", file.exists(tmp_json))
if (requireNamespace("jsonlite", quietly = TRUE)) {
  j <- jsonlite::fromJSON(tmp_json)
  check("written JSON round-trips the overall status field", identical(j$status, a_full$status))
}

# ============================================ 9. audit-driven regressions ==
# Each check below reproduces a specific blocker/major finding from the
# statistics/code audits (docs/audit-statistics.md, docs/audit-code.md) and
# asserts the FIXED behaviour, not just "no error".

cat("\n9. Regression tests for audit findings (blocker/major fixes)\n")

# -- 9.1 safe_domain() on a svyimputationList: keep computed per imputation --
cat("\n9.1 safe_domain() on MI designs recomputes the domain per imputation\n")
set.seed(99)
mk_imp <- function(shift) {
  rows <- list()
  for (s in 1:10) for (p in 1:2) {
    n <- 20
    rows[[length(rows) + 1]] <- data.frame(SDMVSTRA = s, SDMVPSU = p, WTMEC2YR = runif(n, 900, 1100),
                                           bmi = rnorm(n, 27 + shift, 4))
  }
  do.call(rbind, rows)
}
imps9 <- lapply(1:5, function(i) mk_imp(i * 0.8))
il9 <- mitools::imputationList(imps9)
dil9 <- build_design(il9, weights = "WTMEC2YR", svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU", svy_nest = TRUE)
dom9 <- suppressWarnings(safe_domain(dil9, expr = "bmi >= 30", label = "obese"))
n_per_imp_lib <- vapply(dom9$designs, function(dd) nrow(dd$variables), integer(1))
n_per_imp_truth <- vapply(imps9, function(d) sum(d$bmi >= 30), integer(1))
check("safe_domain() on MI: per-imputation row counts match complete.cases() truth, not imputation 1 broadcast to all",
      identical(as.integer(n_per_imp_lib), as.integer(n_per_imp_truth)),
      sprintf("lib=%s truth=%s", paste(n_per_imp_lib, collapse=","), paste(n_per_imp_truth, collapse=",")))
ref9 <- suppressWarnings(subset(dil9, bmi >= 30))
m_lib9 <- MIcombine(with(dom9, svymean(~bmi)))
m_ref9 <- MIcombine(with(ref9, svymean(~bmi)))
check("safe_domain() on MI: MIcombine() point estimate matches survey's own subset() exactly",
      isTRUE(all.equal(coef(m_lib9)[1], coef(m_ref9)[1])),
      sprintf("%.6f vs %.6f", coef(m_lib9)[1], coef(m_ref9)[1]))
check("safe_domain() on MI: MIcombine() SE matches survey's own subset() exactly",
      isTRUE(all.equal(sqrt(diag(vcov(m_lib9)))[1], sqrt(diag(vcov(m_ref9)))[1])))
check("safe_domain() on MI: ms_domain_n_kept is a length-M vector, not a single collapsed number",
      length(attr(dom9, "ms_domain_n_kept")) == 5)

# -- 9.2 safe_domain(expr=) no longer leaks into its own internal locals ----
cat("\n9.2 safe_domain(expr=) scoping: no internal leak, caller locals resolve\n")
err_leak <- expect_error('safe_domain(des, expr = "keep")')
check("safe_domain(expr='keep') no longer silently resolves to the function's own internal 'keep' variable",
      grepl("MS_INVALID_EXPR", err_leak), err_leak)
my_caller_flag <- rep(c(TRUE, FALSE), length.out = nrow(des$variables))
sub_caller_flag <- safe_domain(des, expr = "my_caller_flag")
check("safe_domain(expr=) can now resolve a variable that lives in the caller's own frame",
      nrow(sub_caller_flag$variables) == sum(my_caller_flag))

# -- 9.3 nchs_cycle_span(): 2019-March 2020 / 2019-2020 forbidden split -----
cat("\n9.3 nchs_cycle_span(): the 2019-March 2020 component cannot be treated as a standalone cycle\n")
err_2019a <- expect_error('nchs_cycle_span("2019-March 2020")')
check("'2019-March 2020' alone is refused, not silently treated as a standard 2-year cycle",
      grepl("MS_CYCLE_FORBIDDEN_SPLIT", err_2019a), err_2019a)
err_2019b <- expect_error('nchs_cycle_span("2019-2020")')
check("'2019-2020' alone is refused the same way", grepl("MS_CYCLE_FORBIDDEN_SPLIT", err_2019b), err_2019b)
err_2019c <- expect_error('cycle_merge_coefficients(c("2017-2018", "2019-March 2020"))')
check("pooling '2017-2018' + '2019-March 2020' as two separate cycles is refused (must be pooled as one '2017-2020' cycle instead)",
      grepl("MS_CYCLE_FORBIDDEN_SPLIT", err_2019c), err_2019c)
cc_override <- cycle_merge_coefficients(c("2017-2018", "2019-March 2020"),
                                        cycle_weight_map = c("2019-March 2020" = 2))
check("an explicit cycle_weight_map override still works for the forbidden code (escape hatch preserved)",
      abs(sum(cc_override$coefficients) - 1) < 1e-10)

# -- 9.4 audit_design(): FAIL when multi-cycle data has no cycle_var -------
cat("\n9.4 audit_design(): pooled data without cycle_var now FAILs instead of silently PASSing\n")
d9 <- rbind(transform(nh, cyc = "2011-2012", SDDSRVYR = 7),
           transform(nh, cyc = "2013-2014", SDDSRVYR = 8),
           transform(nh, cyc = "2015-2016", SDDSRVYR = 9))
des_nocyc9 <- build_design(d9, weights = "WTMEC2YR", svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU")
au_nocyc9 <- audit_design(des_nocyc9)
check("pooled 3-cycle data without cycle_var: cycle_combination is now FAIL, not PASS",
      au_nocyc9$checks$cycle_combination$status == "FAIL")
check("pooled 3-cycle data without cycle_var: overall audit status is FAIL",
      au_nocyc9$status == "FAIL")
check("passing cycle_scan_var=NULL silences the scan (caller's explicit escape hatch)",
      audit_design(des_nocyc9, cycle_scan_var = NULL)$checks$cycle_combination$status == "PASS")

# -- 9.5 audit_design(): forces its own lonely.psu default, doesn't inherit --
cat("\n9.5 audit_design() computes n_weighted/DEFF under its own lonely.psu default, not the ambient session option\n")
d5 <- nh[!(nh$SDMVSTRA == 101 & nh$SDMVPSU == 2), ]
des5 <- build_design(d5, weights = "WTMEC2YR", svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU", svy_nest = TRUE)
old_lp <- getOption("survey.lonely.psu")
options(survey.lonely.psu = "fail")
au5 <- audit_design(des5, known_pop_total = 250000000)
check("under ambient survey.lonely.psu='fail', audit_design() still computes a finite n_weighted",
      is.finite(au5$checks$n_weighted$value), format(au5$checks$n_weighted$value))
check("n_weighted status is PASS, not a silently-passing NA", au5$checks$n_weighted$status == "PASS")
check("implied_population_total actually ran (not 'not_checked') when known_pop_total was supplied",
      au5$checks$implied_population_total$status %in% c("PASS", "WARN"))
check("deff_table has at least one non-NA row under audit_design()'s own default",
      !all(is.na(au5$checks$deff_table$value$deff_true)))
check("the ambient session option is restored after audit_design() returns",
      identical(getOption("survey.lonely.psu"), "fail"))
options(survey.lonely.psu = old_lp)

# -- 9.6 audit_design(): missing PSU/strata degenerates to WARN, not PASS ---
cat("\n9.6 audit_design(): degenerate (row-count-scale) df is WARN even when nominally >= 8\n")
des_weightonly <- build_design(nh, weights = "WTMEC2YR", svy_strata = NULL, svy_psu = NULL, svy_nest = FALSE)
au_wo <- audit_design(des_weightonly)
check("weight-only design (no strata, no PSU): strata_n is WARN", au_wo$checks$strata_n$status == "WARN")
check("weight-only design (no strata, no PSU): psu_n is WARN", au_wo$checks$psu_n$status == "WARN")
check("weight-only design (no strata, no PSU): design_df is WARN despite being numerically large",
      au_wo$checks$design_df$status == "WARN", format(au_wo$checks$design_df$value))
des_nopsu <- build_design(nh, weights = "WTMEC2YR", svy_strata = "SDMVSTRA", svy_psu = NULL, svy_nest = FALSE)
au_nopsu <- audit_design(des_nopsu)
check("strata-only design (no PSU): psu_n is WARN (defaulted to one PSU per row)",
      au_nopsu$checks$psu_n$status == "WARN")
check("strata-only design (no PSU): design_df is WARN even though it is numerically >= 8",
      au_nopsu$checks$design_df$status == "WARN")

# -- 9.7 weight_advisor(): a zero-observation variable no longer hijacks LCD -
cat("\n9.7 weight_advisor(): zero-observation variable excluded from the LCD race\n")
dw7 <- wdat
dw7$ogtt <- NA_real_
dw7$WTSOG2YR <- 0
dw7$WTSOG2YR[1:120] <- runif(120, 1e4, 8e4)
adv7 <- weight_advisor(dw7, vars = c("age", "glucose", "ogtt"))
check("the zero-observation variable ('ogtt') is WARN, not PASS", adv7$var_table$status[adv7$var_table$var == "ogtt"] == "WARN")
check("the overall recommendation is no longer driven by the zero-observation variable's weight",
      adv7$recommended_weight != "WTSOG2YR", adv7$recommended_weight)
check("the note explains the zero-observation variable was excluded",
      grepl("ogtt", adv7$note) && grepl("zero observation", adv7$note, ignore.case = TRUE))

# -- 9.8 weight_advisor(): back-check catches incompatible disjoint subsamples --
cat("\n9.8 weight_advisor(): recommended weight is back-checked against every variable's observed rows\n")
set.seed(7)
N8 <- 1000
dw8 <- data.frame(WTINT2YR = runif(N8, 5000, 20000), WTSA2YR = 0, WTSB2YR = 0,
                  chemA = NA_real_, chemB = NA_real_)
A8 <- 1:330; B8 <- 331:660
dw8$WTSA2YR[A8] <- runif(length(A8), 1e4, 6e4); dw8$chemA[A8] <- rnorm(length(A8))
dw8$WTSB2YR[B8] <- runif(length(B8), 1e4, 6e4); dw8$chemB[B8] <- rnorm(length(B8))
adv8 <- weight_advisor(dw8, vars = c("chemA", "chemB"))
check("two mutually-exclusive-subsample variables: both var_table rows individually still say PASS",
      all(adv8$var_table$status == "PASS"))
check("but the overall weight_advisor() status is WARN (the back-check catches the incompatibility)",
      adv8$status == "WARN", adv8$status)
check("the back-check table shows the recommended weight has zero rows overlapping the OTHER variable",
      any(adv8$backtest$n_covered_by_recommended == 0))

# -- 9.9 audit_design(): DEFF survives a non-syntactic column name ----------
cat("\n9.9 audit_design(): DEFF scan degrades gracefully on a non-syntactic column name\n")
nh9 <- nh
nh9[["5yr risk"]] <- rnorm(nrow(nh9))
des9 <- build_design(nh9, weights = "WTMEC2YR", svy_strata = "SDMVSTRA", svy_psu = "SDMVPSU")
au9 <- tryCatch(audit_design(des9), error = function(e) e)
check("audit_design() no longer aborts with a raw R parse error on a non-syntactic column name",
      !inherits(au9, "error"), if (inherits(au9, "error")) conditionMessage(au9) else "")
if (!inherits(au9, "error")) {
  check("the offending column's DEFF row is present with NA rather than the whole table missing",
        "5yr risk" %in% au9$checks$deff_table$value$variable)
}

# ------------------------------------------------------------------ done -----
cat("\n")
if (length(fails)) {
  cat(sprintf("FAILED %d check(s):\n  - %s\n", length(fails), paste(fails, collapse = "\n  - ")))
  quit(status = 1)
}
cat("All checks passed.\n")

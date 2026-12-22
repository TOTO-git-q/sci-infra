#!/usr/bin/env Rscript
# test_integration.R -- end-to-end integration test for the whole _shared
# layer (Phase 0 acceptance). ASCII only on purpose: R on Windows with a GBK
# locale mangles UTF-8 source.
#
# This is NOT a second copy of the per-module smoke tests (test_survey_design.R,
# test_effect_table.R, test_render.R, test_forest.R, test_primitives.R,
# test_var_typing.R, test_spec.R already cover each module's own contract in
# depth). This file's only job is to prove the modules compose: one real
# survey-weighted model fit, run through survey_design.R -> effect_table.R ->
# render_md.R/render_docx.R -> forest.R -> report_engine.R, with NO manual
# retyping of a number at any handoff. Every downstream check re-derives its
# expected value from the upstream object (the fitted svyglm, the design, the
# effect_table) rather than hard-coding a literal, so a real regression in any
# one module's numbers would show up here as a mismatch, not a copy-pasted
# coincidence.
#
# Uses survival::nafld1 (base package data, no network) with a synthetic
# NHANES-shaped overlay (strata/PSU/weight columns), built with a fixed seed
# so the whole run is reproducible.
#
#   Rscript tests/test_integration.R
#
# Exits non-zero and prints FAIL lines on any problem; prints PASS lines and
# exits 0 when every check succeeds.

suppressPackageStartupMessages({
  library(survival)
  library(survey)
})

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
scripts_dir <- file.path(here, "..", "scripts")

# Sourcing order: render_docx.R requires render_md.R to already be sourced
# (it checks for format_effect_table_for_display and stops otherwise); every
# other file is independent of source order. Match run_rcs.R's own explicit
# sourcing convention rather than relying on load-time side effects.
source(file.path(scripts_dir, "var_typing.R"))
source(file.path(scripts_dir, "effect_table.R"))
source(file.path(scripts_dir, "render_md.R"))
source(file.path(scripts_dir, "render_docx.R"))
source(file.path(scripts_dir, "forest.R"))
source(file.path(scripts_dir, "report_engine.R"))
source(file.path(scripts_dir, "survey_design.R"))

fails <- character(0)
check <- function(label, ok, detail = "") {
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}

outdir <- file.path(tempdir(), "medstat_integration_test")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# =============================================================================
# 1. Build an NHANES-shaped data.frame from survival::nafld1
# =============================================================================
cat("1. construct NHANES-style data (weights/strata/PSU) from nafld1\n")

d <- nafld1
d$dead5 <- as.integer(d$status == 1 & d$futime <= 5 * 365.25)

set.seed(20250813L)
n <- nrow(d)
n_strata <- 15L
d$SDMVSTRA <- sample(rep(seq_len(n_strata), length.out = n))
# Globally-unique PSU codes (stratum*10 + local 1/2), matching nest=TRUE.
d$SDMVPSU <- d$SDMVSTRA * 10L + sample(c(1L, 2L), n, replace = TRUE)
d$WTMEC2YR <- exp(rnorm(n, log(20000), 0.5))

check("synthetic strata count is 15", length(unique(d$SDMVSTRA)) == n_strata)
check("synthetic PSU count is 30 (15 strata x 2)", length(unique(d$SDMVPSU)) == 2L * n_strata)
check("weight column is strictly positive", all(d$WTMEC2YR > 0))

# =============================================================================
# 2. build_design() + safe_domain() -- survey_design.R
# =============================================================================
cat("2. build_design() + safe_domain()\n")

des_full <- build_design(d, weights = "WTMEC2YR", svy_strata = "SDMVSTRA",
                          svy_psu = "SDMVPSU", svy_nest = TRUE)
check("build_design() returns a survey.design", inherits(des_full, "survey.design"))
check("ms_provenance == 'full' on the unsubsetted design", identical(attr(des_full, "ms_provenance"), "full"))

model_defs <- list(
  "Model 1" = character(0),
  "Model 2" = c("age", "male"),
  "Model 3" = c("age", "male", "height")
)
all_covars <- unique(unlist(model_defs))
complete_vars <- c("bmi", "dead5", all_covars)
n_expected_domain <- sum(stats::complete.cases(d[, complete_vars, drop = FALSE]))

dom <- safe_domain(des_full, complete_vars = complete_vars,
                    label = "complete-case set (bmi + dead5 + Model 3 covariates)")
n_dom <- nrow(dom$variables)
check("safe_domain() returns a survey.design (subset)", inherits(dom, "survey.design"))
check("ms_provenance == 'subset_of_full' after safe_domain()", identical(attr(dom, "ms_provenance"), "subset_of_full"))
check("domain row count matches a plain complete.cases() count on the same columns",
      n_dom == n_expected_domain, sprintf("domain n=%d, complete.cases n=%d", n_dom, n_expected_domain))
check("safe_domain() actually dropped some incomplete rows (bmi/height have missingness in nafld1)",
      n_dom < nrow(d))

design_df <- survey::degf(dom)
n_event_dom <- sum(dom$variables$dead5)

# =============================================================================
# 3. audit_design() -- Sec 7 health check on the analytic domain
# =============================================================================
cat("3. audit_design() on the analytic domain\n")

audit <- audit_design(dom, original_data = d)
check("audit_design() overall status is PASS/WARN/FAIL", audit$status %in% c("PASS", "WARN", "FAIL"))
check("audit n_unweighted matches the domain row count (same object, not re-derived)",
      identical(audit$checks$n_unweighted$value, n_dom))
check("audit domain_retention$n_domain matches the domain row count",
      identical(audit$checks$domain_retention$value$n_domain, n_dom))
check("audit domain_retention$n_original matches nrow(d)",
      identical(audit$checks$domain_retention$value$n_original, nrow(d)))
check("audit design_df matches survey::degf(dom) directly (no separate recomputation)",
      identical(audit$checks$design_df$value, design_df))
check("audit subset_provenance recognizes this as a safe_domain() subset",
      isTRUE(audit$checks$subset_provenance$value$built_via_subset))

# =============================================================================
# 4. Fit Model 1/2/3 with svyglm() on the SAME domain, build an effect_table
# =============================================================================
cat("4. fit Model 1/2/3 (svyglm, quasibinomial) and build the effect_table\n")

# Deterministic, dependency-free "model spec fingerprint" (not cryptographic;
# the schema only requires it distinguish covariate sets, see
# docs/effect_table_schema.md's model_spec_hash description).
.spec_fingerprint <- function(covars, n) sprintf("covars=%s|n=%d", paste(covars, collapse = "+"), n)

et <- new_effect_table()
fits <- list()
for (mname in names(model_defs)) {
  covars <- model_defs[[mname]]
  f <- stats::as.formula(paste("dead5 ~ bmi",
                               if (length(covars)) paste(c("", covars), collapse = " + ") else ""))
  fit <- survey::svyglm(f, design = dom, family = quasibinomial())
  fits[[mname]] <- fit
  cf <- stats::coef(fit)
  ci <- stats::confint(fit)
  sm <- summary(fit)
  et <- add_effect_rows(et, term = "bmi", analysis_id = mname, effect_type = "OR",
                        estimate = exp(cf[["bmi"]]), ci_low = exp(ci["bmi", 1]), ci_high = exp(ci["bmi", 2]),
                        p_value = sm$coefficients["bmi", "Pr(>|t|)"], n_unweighted = n_dom, n_events = n_event_dom,
                        design_df = design_df, weighted = TRUE, test_name = "svyglm(quasibinomial)",
                        model_spec_hash = .spec_fingerprint(covars, n_dom),
                        notes = if (length(covars)) sprintf("Adjusted for %s.", paste(covars, collapse = ", ")) else "Unadjusted (crude).")
}

check("effect_table has 3 rows (one per model)", nrow(et) == 3)
check("effect_table passes schema validation", validate_effect_table(et)$ok)
check("all 3 rows share the same N (MUST: Model1/2/3 fit the identical complete-case sample)",
      length(unique(et$n_unweighted)) == 1 && et$n_unweighted[1] == n_dom)
check("all 3 rows share the same n_events", length(unique(et$n_events)) == 1 && et$n_events[1] == n_event_dom)
check("all 3 rows share the same design_df, equal to degf(dom)",
      length(unique(et$design_df)) == 1 && et$design_df[1] == design_df)
check("model_spec_hash differs between Model 1 (crude) and Model 3 (fully adjusted)",
      et$model_spec_hash[et$analysis_id == "Model 1"] != et$model_spec_hash[et$analysis_id == "Model 3"])

# No-retyping check: re-derive Model 3's OR/CI straight from the fitted object
# and require bit-for-bit equality against what add_effect_rows() stored.
cf3 <- stats::coef(fits[["Model 3"]]); ci3 <- stats::confint(fits[["Model 3"]])
row3 <- et[et$analysis_id == "Model 3", ]
check("Model 3 OR in effect_table == exp(coef(fit3)) exactly", row3$estimate == exp(cf3[["bmi"]]))
check("Model 3 ci_low in effect_table == exp(confint(fit3))[1] exactly", row3$ci_low == exp(ci3["bmi", 1]))
check("Model 3 ci_high in effect_table == exp(confint(fit3))[2] exactly", row3$ci_high == exp(ci3["bmi", 2]))

# =============================================================================
# 5. render_md.R + render_docx.R -- table output
# =============================================================================
cat("5. render_effect_table_md() and render_effect_table_docx()\n")

md_path <- file.path(outdir, "table_bmi_dead5.md")
md_lines <- render_effect_table_md(et, title = "Table X. OR for 5-year mortality per unit BMI (Model 1-3)",
                                   style = "ama", path = md_path)
check("markdown table file was written", file.exists(md_path))
md_txt <- paste(md_lines, collapse = "\n")
or3_txt <- formatC(row3$estimate, format = "f", digits = 2)
check("Model 3's OR string in the rendered table matches the fitted model (no retyping)",
      grepl(or3_txt, md_txt, fixed = TRUE), sprintf("looked for '%s'", or3_txt))
check("all three model labels appear in the rendered table", all(vapply(names(model_defs), function(m) grepl(m, md_txt, fixed = TRUE), logical(1))))

docx_path <- file.path(outdir, "table_bmi_dead5.docx")
docx_out <- render_effect_table_docx(et, path = docx_path,
                                     title = "Table X. OR for 5-year mortality per unit BMI", style = "ama")
check("docx table file was written", file.exists(docx_path))
check("docx file is non-trivial in size", file.size(docx_path) > 2000, sprintf("size=%d", file.size(docx_path)))
check("render_effect_table_docx() returns the path it wrote", identical(docx_out, docx_path))

# =============================================================================
# 6. forest.R -- multi-model forest plot, fed straight from effect_table.R
# =============================================================================
cat("6. forest_plot(preset='multi-model'), effect_table.R piped in with zero glue code\n")

# effect_table.R's columns already match forest.R's expected names (ci_low/
# ci_high/...), so no as_forest_input() rename step is needed any more; see
# docs/CONVENTIONS.md. as_forest_input() itself is exercised as a deprecated
# no-op passthrough in test_effect_table.R section 6.
fe <- et
fe$panel <- fe$analysis_id
fe$label <- "BMI, per 1-unit"

footnote <- build_forest_footnote(adjustment_vars = c("age", "male", "height"), svy_design = TRUE)
fp <- forest_plot(fe, preset = "multi-model", ratio = TRUE, overall_label = "Overall",
                  title = "Figure X. BMI and 5-year mortality, Model 1-3 (nafld1, synthetic survey design)",
                  footnote = footnote)
check("forest_plot() returns an ms_forest object", inherits(fp, "ms_forest"))
check("forest_plot() used the multi-model preset", identical(fp$preset, "multi-model"))
check("forest_plot() produced one text column per model (Model 1/2/3)",
      all(names(model_defs) %in% names(fp$data)))
n_txt_expected <- format(as.integer(n_dom), big.mark = ",")
check("forest table's N column matches the effect_table's N (same number, not retyped)",
      fp$data$N[1] == n_txt_expected, sprintf("got '%s' expected '%s'", fp$data$N[1], n_txt_expected))
m3_txt_expected <- sprintf("%.2f (%.2f-%.2f)", row3$estimate, row3$ci_low, row3$ci_high)
check("forest table's Model 3 cell matches effect_table's Model 3 estimate/CI exactly",
      fp$data[["Model 3"]][1] == m3_txt_expected)

forest_png <- file.path(outdir, "forest_bmi.png")
save_forest(fp, forest_png)
check("forest PNG was written", file.exists(forest_png))
check("forest PNG is non-trivial in size", file.size(forest_png) > 5000, sprintf("size=%d", file.size(forest_png)))

# =============================================================================
# 7. report_engine.R -- a Methods paragraph built entirely from et/audit
# =============================================================================
cat("7. report_engine.R: a Methods paragraph, no hand-typed numbers\n")

declare_template("ms.integration_test.bmi_assoc",
  paste("In the fully adjusted model ({{model}}), each 1-kg/m^2 higher BMI was associated with",
        "{{effect}} of 5-year mortality ({{direction}}), {{pval}}."),
  list(model = "text", effect = "effect_ci", direction = "direction", pval = "p"))

sentence <- fill("ms.integration_test.bmi_assoc", list(
  model = row3$analysis_id,
  effect = c(row3$estimate, row3$ci_low, row3$ci_high),
  direction = row3$estimate,
  pval = row3$p_value
))
check("template fill() produced a non-empty sentence", is.character(sentence) && nzchar(sentence))
check("sentence never contains the 'P = <0.001' bug pattern", !grepl("P = <", sentence, fixed = TRUE))
check("sentence's OR text matches effect_table's Model 3 OR (fmt_ci, no retyping)",
      grepl(fmt_ci(row3$ci_low, row3$ci_high), sentence, fixed = TRUE))
expected_dir <- fmt_direction_word(row3$estimate)
check("direction slot picked the same word fmt_direction_word() would compute directly",
      grepl(expected_dir, sentence, fixed = TRUE))

n_excluded <- nrow(d) - n_dom
methods_para <- paste(
  software_statement(c("survey", "forestploter"), alpha = 0.05),
  survey_weighting_statement(artifacts = "all tables and figures in this analysis"),
  missing_data_statement(c("BMI", "height"), n_excluded = n_excluded, n_total = nrow(d)),
  sentence
)
check("assembled Methods paragraph is non-empty", nzchar(methods_para))
check("Methods paragraph's exclusion count matches audit_design()'s own domain_retention math",
      grepl(as.character(n_excluded), methods_para, fixed = TRUE))
check("Methods paragraph names the survey package used to build the design",
      grepl("survey", methods_para, fixed = TRUE))
check("Methods paragraph carries the exact same Model 3 OR text as the rendered table (single source of truth)",
      grepl(or3_txt, methods_para, fixed = TRUE))

writeLines(enc2utf8(strsplit(methods_para, "(?<=[.]) ", perl = TRUE)[[1]]),
          file.path(outdir, "methods_paragraph.txt"), useBytes = TRUE)

# =============================================================================
# summary
# =============================================================================
cat("\n")
if (length(fails)) {
  cat(sprintf("FAILED: %d check(s) failed:\n", length(fails)))
  for (f in fails) cat("  -", f, "\n")
  quit(status = 1)
} else {
  cat(sprintf("All checks passed. Integration artifacts are in %s\n", outdir))
  quit(status = 0)
}

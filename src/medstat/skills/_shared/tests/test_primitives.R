#!/usr/bin/env Rscript
# test_primitives.R -- report_engine.R self-test.
#
#   Rscript tests/test_primitives.R
#
# Three things are checked, matching the task brief:
#   1. The formatting primitives (fmt_p, fmt_ci, fmt_pct_direction,
#      smart_round, an, oxford, ordinal, ucfirst) are diffed against the
#      private functions rcs_report.R already ships (.peq/.pfmt/.pbare/.ci/
#      pct_phrase/.smart_round/.an/.oxford/.ordinal/.ucfirst) across a battery
#      of inputs, including the edge cases the rcs-analysis audits called out
#      (negative CI bounds, p just below/above 0.001, "U-shaped").
#   2. The slot engine refuses a hand-typed direction/pct_direction word and
#      accepts the numeric estimate it must be derived from.
#   3. A real Methods paragraph is generated end to end from a coxph fit on
#      survival::lung (base R data, no network), so the templates are
#      exercised against real model output rather than hand-picked numbers.
#
# Read-only with respect to rcs-analysis: rcs_core.R/rcs_report.R are sourced
# into a private environment for comparison, never modified.
# Exits non-zero if any check fails.

suppressPackageStartupMessages({ library(survival) })

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(here, "..", "scripts", "report_engine.R"))

fails <- character(0)
check <- function(label, ok, detail = "") {
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}
same <- function(a, b) identical(a, b)

# ===================================================== 1. primitive parity ===
cat("1. Primitives vs. rcs-analysis/scripts/rcs_report.R (read-only reference)\n")

rcs_dir <- normalizePath(file.path(here, "..", "..", "rcs-analysis", "scripts"), mustWork = TRUE)
ref <- new.env()
suppressPackageStartupMessages({
  source(file.path(rcs_dir, "rcs_core.R"), local = ref)
  source(file.path(rcs_dir, "rcs_report.R"), local = ref)
})

p_cases <- c(0, 1e-9, 0.0001, 0.00099, 0.001, 0.0011, 0.005, 0.019, 0.05, 0.32, 0.999, NA)
for (p in p_cases) {
  lbl <- if (is.na(p)) "NA" else sprintf("%.5g", p)
  check(sprintf("fmt_p full parity (p=%s)", lbl), same(fmt_p(p), ref$.peq(p)))
  check(sprintf("fmt_p eq parity (p=%s)", lbl), same(fmt_p(p, style = "eq"), ref$.pfmt(p)))
  check(sprintf("fmt_p bare parity (p=%s)", lbl), same(fmt_p(p, style = "bare"), ref$.pbare(p)))
}
# The specific bug the reference file calls out by name.
check("fmt_p never emits 'P = <0.001'", !grepl("P = <", fmt_p(0.0001)))

ci_cases <- list(c(1.12, 1.62), c(-2.80, -1.32), c(-0.5, 0.5), c(0, 3.2), c(-3.2, 0))
for (cc in ci_cases) {
  check(sprintf("fmt_ci parity (%.2f, %.2f)", cc[1], cc[2]),
        same(fmt_ci(cc[1], cc[2]), ref$.ci(cc[1], cc[2])))
}

ratio_cases <- c(0.65, 1.35, 1.0, 0.999, 2.4, 0.1)
for (r in ratio_cases) {
  check(sprintf("fmt_pct_direction parity (ratio=%.3f)", r), same(fmt_pct_direction(r), ref$pct_phrase(r)))
}

word_cases <- c("U-shaped", "inverted U-shaped", "J-shaped", "inverse J-shaped",
                "L-shaped (saturation)", "unimodal", "eutrophic", "monotonic increasing")
for (w in word_cases) check(sprintf("an() parity ('%s')", w), same(an(w), ref$.an(w)))

sr_cases <- list(list(v = 9.104, x = c(1, 2, 3, 4, 5)), list(v = 23.456, x = c(15, 20, 25, 30, 800)),
                 list(v = 0.0812, x = c(0.01, 0.02, 0.5)), list(v = 71.9, x = c(60, 65, 70, 75, 90)))
for (s in sr_cases) {
  check(sprintf("smart_round parity (v=%s)", s$v), same(smart_round(s$v, s$x), ref$.smart_round(s$v, s$x)))
}

ord_cases <- c(1, 2, 3, 4, 5, 10, 11, 12, 13, 21, 22, 23, 100, 101, 111, 112, 113, 2.5, 97.5, 5.0)
for (o in ord_cases) check(sprintf("ordinal() parity (%s)", o), same(ordinal(o), ref$.ordinal(o)))

ox_cases <- list("solo", c("a", "b"), c("a", "b", "c"), c("age", "sex", "bmi", "smoking"))
for (v in ox_cases) check(sprintf("oxford() parity (n=%d)", length(v)), same(oxford(v), ref$.oxford(v)))

uc_cases <- c("compared with", "", "u-shaped", "already Capitalized")
for (s in uc_cases) check(sprintf("ucfirst() parity ('%s')", s), same(ucfirst(s), ref$.ucfirst(s)))

# ============================================== 2. slot validation blocks it =
cat("\n2. Slot type checking rejects hand-typed direction/pct_direction words\n")

declare_template("test.dir", "Risk was {{d}} in the exposed group ({{r}}).",
                  list(d = "direction", r = "pct_direction"))

bad1 <- tryCatch({ fill("test.dir", list(d = "higher", r = 0.35)); "no error" },
                 error = function(e) conditionMessage(e))
check("hand-typed direction word is rejected", grepl("^MS_SLOT_TYPE_MISMATCH", bad1),
      substr(bad1, 1, 60))
check("rejection message names the real cause (derived, not hand-filled)",
      grepl("derived from a numeric", bad1))

bad2 <- tryCatch({ fill("test.dir", list(d = 1.2, r = "35% higher")); "no error" },
                 error = function(e) conditionMessage(e))
check("hand-typed pct_direction phrase is rejected", grepl("^MS_SLOT_TYPE_MISMATCH", bad2),
      substr(bad2, 1, 60))

good <- fill("test.dir", list(d = 1.2, r = 1.35))
check("numeric-derived fill succeeds", same(good, "Risk was higher in the exposed group (35% higher)."), good)
good2 <- fill("test.dir", list(d = 0.7, r = 0.65))
check("direction flips sign correctly from the estimate", same(good2, "Risk was lower in the exposed group (35% lower)."), good2)

bad3 <- tryCatch({ fill("test.dir", list(d = 1.2, r = 1.35, extra = 1)); "no error" },
                 error = function(e) conditionMessage(e))
check("unknown slot value is rejected", grepl("^MS_SLOT_UNKNOWN", bad3), substr(bad3, 1, 40))
bad4 <- tryCatch({ fill("test.dir", list(d = 1.2)); "no error" },
                 error = function(e) conditionMessage(e))
check("missing required slot is rejected", grepl("^MS_SLOT_MISSING", bad4), substr(bad4, 1, 40))
bad5 <- tryCatch({ declare_template("test.bad", "no slot here", list(x = "text")); "no error" },
                 error = function(e) conditionMessage(e))
check("declaring an unused slot is rejected", grepl("^MS_INVALID_PARAMETER", bad5), substr(bad5, 1, 40))
bad6 <- tryCatch({ declare_template("test.bad2", "uses {{x}}", list()); "no error" },
                 error = function(e) conditionMessage(e))
check("undeclared placeholder is rejected", grepl("^MS_TEMPLATE_UNFILLED_SLOT", bad6), substr(bad6, 1, 40))

fallback <- fill("test.dir", list(d = "higher", r = "35% higher"), validate = FALSE)
check("validate=FALSE never hard-stops (always produces a string)", is.character(fallback) && nzchar(fallback), fallback)

# ================================================ 3. a real Methods paragraph=
cat("\n3. A Methods paragraph generated end to end from a real coxph fit\n")

d <- lung
d <- d[!is.na(d$age) & !is.na(d$sex) & !is.na(d$ph.ecog), ]
n_before <- nrow(lung)
n_after <- nrow(d)
fit <- coxph(Surv(time, status) ~ age + factor(sex) + ph.ecog, data = d)
sm <- summary(fit)
p_overall <- unname(sm$logtest["pvalue"])
hr_est <- unname(sm$conf.int["age", "exp(coef)"])
hr_lo  <- unname(sm$conf.int["age", "lower .95"])
hr_hi  <- unname(sm$conf.int["age", "upper .95"])

declare_template("test.methods.model",
  paste0("A Cox proportional hazards model was fitted for {{n}} participants ({{n_events}} events) ",
         "after excluding {{n_excl}} participants with missing covariate data ({{covars}}). ",
         "The model was significant overall ({{p_overall}}). Each additional year of age was ",
         "associated with {{hr}} of death, {{age_dir}} risk than a one-year-younger patient."),
  list(n = list(type = "number", fmt = "%d"), n_events = list(type = "number", fmt = "%d"),
       n_excl = list(type = "number", fmt = "%d"), covars = "list",
       p_overall = list(type = "p", prefix = "P-overall"),
       hr = list(type = "effect_ci", label = "HR", digits = 2),
       age_dir = "direction"))

methods_txt <- fill("test.methods.model", list(
  n = fit$n, n_events = fit$nevent, n_excl = n_before - n_after,
  covars = c("age", "sex", "ph.ecog"),
  p_overall = p_overall,
  hr = c(hr_est, hr_lo, hr_hi),
  age_dir = hr_est))

cat("\n---- generated Methods paragraph ----\n")
cat(methods_txt, "\n")
cat("--------------------------------------\n")

check("paragraph contains the model n", grepl(sprintf("%d participants", fit$n), methods_txt))
check("paragraph contains the event count", grepl(sprintf("%d events", fit$nevent), methods_txt))
check("paragraph names all three covariates", grepl("age, sex, and ph.ecog", methods_txt))
check("paragraph never prints 'P = <'", !grepl("P = <", methods_txt))
check("HR text and CI are both present and self-consistent",
      grepl(sprintf("HR %.2f", hr_est), methods_txt) && grepl("95% CI", methods_txt))
check("direction word matches which side of 1 the HR sits on",
      same(hr_est > 1, grepl("higher", methods_txt)))

sw <- software_statement(c("survival"), alpha = 0.05)
check("software_statement produces a complete sentence", grepl("^Analyses were performed in R", sw), sw)
md <- missing_data_statement(c("age", "sex", "ph.ecog"), n_before - n_after, n_before)
check("missing_data_statement derives the percentage, not typed by hand",
      grepl(sprintf("%.1f%%", 100 * (n_before - n_after) / n_before), md), md)

# ==================================================== 4. alpha_phrase() =====
cat("\n4. alpha_phrase() regression (audit:code M-7: fixed %.2f truncated sub-0.01 alphas)\n")
check("alpha_phrase(0.05) unchanged (the common case)", alpha_phrase(0.05) == "P < 0.05")
check("alpha_phrase(0.01) unchanged", alpha_phrase(0.01) == "P < 0.01")
check("alpha_phrase(0.001) no longer prints the meaningless 'P < 0.00'", alpha_phrase(0.001) == "P < 0.001")
check("alpha_phrase(0.005) (a Bonferroni-adjusted threshold, e.g. 0.05/10) is not silently rounded to 0.01",
      alpha_phrase(0.005) == "P < 0.005")
bad_alpha1 <- tryCatch({ alpha_phrase(0); "no error" }, error = function(e) "error")
check("alpha_phrase(0) is rejected (not a valid significance level)", bad_alpha1 == "error")
bad_alpha2 <- tryCatch({ alpha_phrase(1); "no error" }, error = function(e) "error")
check("alpha_phrase(1) is rejected", bad_alpha2 == "error")

# ============================== 5. fmt_p(..., journal=) vs render_md.R::format_p() ====
cat("\n5. fmt_p(..., journal=) matches render_md.R's own format_p() digit rules (audit:code regression)\n")
# fmt_p()'s DEFAULT (journal=NULL) stays the fixed-eps rounding tested for
# parity against rcs_report.R above -- unchanged. journal= is opt-in and
# only cross-checked here, not sourced by report_engine.R itself, so this
# file keeps its documented zero-dependency-on-render_md.R property.
render_md_path <- file.path(here, "..", "scripts", "render_md.R")
ref_render <- new.env()
source(render_md_path, local = ref_render)
p_journal_cases <- c(0.0005, 0.004, 0.032, 0.5)
for (jn in c("generic", "ama", "nejm", "lancet")) {
  for (pv in p_journal_cases) {
    mine <- fmt_p(pv, style = "bare", journal = jn)
    theirs <- ref_render$format_p(pv, style = jn)
    check(sprintf("fmt_p(%.4f, journal='%s') bare numeric matches render_md::format_p()", pv, jn),
          same(mine, theirs), sprintf("mine=%s theirs=%s", mine, theirs))
  }
}
check("fmt_p(0.032, journal='ama') full style assembles 'P = .03' (no leading zero, per AMA)",
      fmt_p(0.032, style = "full", journal = "ama") == "P = .03")
check("fmt_p(0.0005, journal='ama') full style assembles 'P < .001'",
      fmt_p(0.0005, style = "full", journal = "ama") == "P < .001")
check("fmt_p(..., journal=) never produces the 'P = <0.001' bug pattern",
      !grepl("P = <", fmt_p(0.0001, style = "full", journal = "generic")))
bad_journal <- tryCatch({ fmt_p(0.03, journal = "not_a_journal"); "no error" }, error = function(e) "error")
check("an unknown journal= value is rejected", bad_journal == "error")

# =================================== 6. effect_ci slot: conf_level (2026-08-14) ====
cat("\n6. effect_ci slot conf_level= (2026-08-14 addition)\n")
declare_template("test.conf_level.default",
  "Effect estimate: {{eff}}.", list(eff = list(type = "effect_ci", label = "HR", digits = 2)))
default_txt <- fill("test.conf_level.default", list(eff = c(1.35, 1.12, 1.62)))
check("effect_ci with no conf_level= produces the exact pre-existing '95% CI' text",
      default_txt == "Effect estimate: HR 1.35 (95% CI 1.12-1.62).", default_txt)

declare_template("test.conf_level.custom",
  "Effect estimate: {{eff}}.", list(eff = list(type = "effect_ci", label = "HR", digits = 2, conf_level = 90)))
custom_txt <- fill("test.conf_level.custom", list(eff = c(1.35, 1.05, 1.72)))
check("effect_ci with conf_level=90 rewrites the CI-level text to '90% CI'",
      custom_txt == "Effect estimate: HR 1.35 (90% CI 1.05-1.72).", custom_txt)

declare_template("test.conf_level.99",
  "Effect estimate: {{eff}}.", list(eff = list(type = "effect_ci", digits = 1, conf_level = 99)))
txt99 <- fill("test.conf_level.99", list(eff = c(2, 1, 3)))
check("effect_ci with conf_level=99 (and no label=) still assembles cleanly",
      txt99 == "Effect estimate: 2.0 (99% CI 1.0-3.0).", txt99)

declare_template("test.conf_level.bad",
  "Effect estimate: {{eff}}.", list(eff = list(type = "effect_ci", conf_level = 0)))
bad_conf <- tryCatch({ fill("test.conf_level.bad", list(eff = c(1, 0.9, 1.1))); "no error" },
                     error = function(e) conditionMessage(e))
check("conf_level=0 (out of the valid (0,100) range) is rejected with MS_SLOT_INVALID_VALUE",
      grepl("^MS_SLOT_INVALID_VALUE", bad_conf), bad_conf)

# ============================================================== summary ====
cat(sprintf("\n%d check(s) failed out of a total run.\n", length(fails)))
if (length(fails)) {
  cat("Failed:\n"); for (f in fails) cat(" -", f, "\n")
  quit(status = 1)
}
cat("All checks passed.\n")
quit(status = 0)

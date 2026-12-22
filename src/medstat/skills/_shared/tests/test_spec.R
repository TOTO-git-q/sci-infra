#!/usr/bin/env Rscript
# test_spec.R -- unit tests for spec.R (read_spec / validate_spec / spec_to_args).
#
#   Rscript tests/test_spec.R
#
# No network, no external data files beyond the shipped example_spec.yaml. One
# check cross-reads rcs-analysis/scripts/run_rcs.R (read-only, via --help) to
# confirm spec_to_args() emits the CLI flag names that module actually accepts.
# Exits non-zero if any check fails.

here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(here, "..", "scripts", "spec.R"))

docs_dir <- normalizePath(file.path(here, "..", "docs"), mustWork = TRUE)
example_path <- file.path(docs_dir, "example_spec.yaml")

fails <- character(0)
check <- function(label, ok, detail = "") {
  cat(sprintf("  [%s] %s%s\n", if (isTRUE(ok)) "ok" else "FAIL", label,
              if (nzchar(detail)) paste0(" -- ", detail) else ""))
  if (!isTRUE(ok)) fails <<- c(fails, label)
}
expect_error_code <- function(label, expr, code) {
  res <- tryCatch({ force(expr); "no_error" },
                   error = function(e) conditionMessage(e))
  ok <- grepl(paste0("^", code, ":"), res)
  check(label, ok, if (!ok) sprintf("expected %s:..., got: %s", code, res) else "")
}

# ------------------------------------------------------------ 1. good spec ----
cat("-- parsing example_spec.yaml --\n")
spec <- read_spec(example_path)
check("read_spec() returns class medstat_spec", inherits(spec, "medstat_spec"))
check("data field round-trips", identical(spec[["data"]], "nhanes_2011_2018.csv"))
check("exposure.var round-trips", identical(spec[["exposure"]][["var"]], "bmi"))
check("outcome.type round-trips", identical(spec[["outcome"]][["type"]], "cox"))
check("models.model3 is a character vector",
      is.character(spec[["models"]][["model3"]]) && length(spec[["models"]][["model3"]]) == 9)
check("spec_dir attribute is set", nzchar(attr(spec, "spec_dir") %||% ""))

# -------------------------------------------------------- 2. bad specs ----
cat("-- rejecting bad specs --\n")
tmp <- file.path(tempdir(), "medstat_spec_tests"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

write_spec <- function(name, text) {
  p <- file.path(tmp, name)
  writeLines(text, p)
  p
}

expect_error_code("missing file -> MS_FILE_NOT_FOUND",
                   read_spec(file.path(tmp, "does_not_exist.yaml")), "MS_FILE_NOT_FOUND")

bad_yaml <- write_spec("bad_yaml.yaml", "data: [unterminated")
expect_error_code("unparseable YAML -> MS_YAML_PARSE_ERROR", read_spec(bad_yaml), "MS_YAML_PARSE_ERROR")

missing_exposure <- write_spec("missing_exposure.yaml", paste(c(
  "data: x.csv",
  "outcome: {var: y, type: cox, time: t}"
), collapse = "\n"))
expect_error_code("missing exposure.var -> MS_INVALID_SPEC", read_spec(missing_exposure), "MS_INVALID_SPEC")

bad_model_type <- write_spec("bad_model_type.yaml", paste(c(
  "data: x.csv",
  "exposure: {var: bmi}",
  "outcome: {var: y, type: weibull}"
), collapse = "\n"))
expect_error_code("outcome.type not in enum -> MS_INVALID_SPEC", read_spec(bad_model_type), "MS_INVALID_SPEC")

cox_no_time <- write_spec("cox_no_time.yaml", paste(c(
  "data: x.csv",
  "exposure: {var: bmi}",
  "outcome: {var: y, type: cox}"
), collapse = "\n"))
expect_error_code("cox without outcome.time -> MS_INVALID_SPEC", read_spec(cox_no_time), "MS_INVALID_SPEC")

# The classic typo: 'model2: age' instead of 'model2: [age]'. YAML parses this fine as a
# scalar string, so this must be caught by validate_spec(), not by a YAML syntax error.
bad_models_scalar <- write_spec("bad_models_scalar.yaml", paste(c(
  "data: x.csv",
  "exposure: {var: bmi}",
  "outcome: {var: y, type: linear}",
  "models: {model2: 5}"
), collapse = "\n"))
expect_error_code("models.model2 as bare non-string scalar -> MS_INVALID_SPEC",
                   read_spec(bad_models_scalar), "MS_INVALID_SPEC")

# -------------------------------------------------- 3. spec_to_args(module="rcs") ----
cat("-- spec_to_args() translation --\n")
args <- spec_to_args(spec, "rcs")
check("--data present", "--data" %in% args)
check("--exposure bmi present", any(args == "--exposure") && args[which(args == "--exposure") + 1] == "bmi")
check("--outcome mortstat present", any(args == "--outcome") && args[which(args == "--outcome") + 1] == "mortstat")
check("--model cox present", any(args == "--model") && args[which(args == "--model") + 1] == "cox")
check("--time permth_exm present", any(args == "--time") && args[which(args == "--time") + 1] == "permth_exm")
check("--covars uses model3 (9 covariates, comma-joined)",
      any(args == "--covars") &&
        length(strsplit(args[which(args == "--covars") + 1], ",", fixed = TRUE)[[1]]) == 9)
check("--weights WTMEC8YR present", any(args == "--weights") && args[which(args == "--weights") + 1] == "WTMEC8YR")
check("--svy-strata SDMVSTRA present", any(args == "--svy-strata") && args[which(args == "--svy-strata") + 1] == "SDMVSTRA")
check("--svy-psu SDMVPSU present", any(args == "--svy-psu") && args[which(args == "--svy-psu") + 1] == "SDMVPSU")
check("--outdir present", any(args == "--outdir"))
check("data path resolved relative to spec_dir, not passed through raw",
      { dp <- args[which(args == "--data") + 1]; grepl("nhanes_2011_2018.csv$", dp) && .is_abs_path(dp) })

expect_error_code("spec_to_args() with unknown module -> MS_UNKNOWN_MODULE",
                   spec_to_args(spec, "baseline"), "MS_UNKNOWN_MODULE")

# A spec without models/survey/rcs/output blocks must still translate (all those blocks are
# optional per spec_schema.md) -- no --covars / --weights / --outdir should appear, and no
# error should be thrown.
minimal <- validate_spec(list(
  data = "x.csv",
  exposure = list(var = "bmi"),
  outcome = list(var = "y", type = "linear")
))
args_min <- spec_to_args(minimal, "rcs")
check("minimal spec omits --covars", !"--covars" %in% args_min)
check("minimal spec omits --weights", !"--weights" %in% args_min)
check("minimal spec still emits --model linear", any(args_min == "--model") && args_min[which(args_min == "--model") + 1] == "linear")

# ------------------------------------- 3b. audit regressions: models mapping form ----
cat("-- regression: P0-assoc-workflow.md sec 7 mapping form {covars:, rationale:} --\n")
mapping_spec <- write_spec("mapping_form.yaml", paste(c(
  "data: nhanes_2011_2018.csv",
  "exposure: {var: bmi, type: continuous}",
  "outcome:  {var: mortstat, type: cox, time: permth_exm}",
  "models:",
  "  model1: {covars: [], rationale: crude}",
  "  model2: {covars: [age, sex, race], rationale: 'Tier 2: core sociodemographic confounders'}",
  "  model3: {covars: [age, sex, race, smoke], rationale: 'Tier 3: full adjustment'}"
), collapse = "\n"))
spec_map <- tryCatch(read_spec(mapping_spec), error = function(e) e)
check("P0 sec 7 mapping form {covars:[...], rationale:...} is accepted, not rejected",
      !inherits(spec_map, "error"), if (inherits(spec_map, "error")) conditionMessage(spec_map) else "")
if (!inherits(spec_map, "error")) {
  check("mapping form: models.model2.covars round-trips as a character vector",
        identical(spec_map[["models"]][["model2"]][["covars"]], c("age", "sex", "race")))
  check("mapping form: models.model2.rationale is preserved (needed by AW-06's QC rule)",
        identical(spec_map[["models"]][["model2"]][["rationale"]], "Tier 2: core sociodemographic confounders"))
  args_map <- spec_to_args(spec_map, "rcs")
  check("mapping form: spec_to_args() extracts --covars from models.model3.covars",
        any(args_map == "--covars") && args_map[which(args_map == "--covars") + 1] == "age,sex,race,smoke")
}

bad_mapping <- write_spec("bad_mapping.yaml", paste(c(
  "data: x.csv", "exposure: {var: bmi}", "outcome: {var: y, type: linear}",
  "models: {model2: {covars: [age], reasoning: oops}}"
), collapse = "\n"))
expect_error_code("mapping form with an unknown sub-key (reasoning instead of rationale) -> MS_INVALID_SPEC",
                   read_spec(bad_mapping), "MS_INVALID_SPEC")

# -------------------------------- 3c. audit regressions: model_tier mismatch ----
cat("-- regression: spec_to_args() no longer silently drops --covars on a bad model_tier --\n")
err_tier <- expect_error_code("model_tier not present in models: -> MS_INVALID_SPEC, not silent",
                               spec_to_args(spec, "rcs", model_tier = "model_3"), "MS_INVALID_SPEC")

# --------------------------- 3d. audit regressions: unknown-key whitelist -------
cat("-- regression: validate_spec() rejects unknown top-level/sub keys instead of ignoring them --\n")
typo_weight <- write_spec("typo_weight.yaml", paste(c(
  "data: x.csv", "exposure: {var: bmi}", "outcome: {var: mortstat, type: linear}",
  "survey: {weight: WTMEC2YR, strata: SDMVSTRA, psu: SDMVPSU}"
), collapse = "\n"))
err_typo <- tryCatch({ read_spec(typo_weight); "no_error" }, error = function(e) conditionMessage(e))
check("'survey.weight' (singular typo for 'weights') is rejected, not silently ignored",
      grepl("^MS_INVALID_SPEC:", err_typo), err_typo)
check("the typo error suggests the closest real key name", grepl("weights", err_typo), err_typo)

typo_top <- write_spec("typo_top.yaml", paste(c(
  "data: x.csv", "exposure: {var: bmi}", "outcome: {var: y, type: linear}", "subgrops: [sex]"
), collapse = "\n"))
expect_error_code("unknown top-level key 'subgrops' (typo for 'subgroups') is rejected",
                   read_spec(typo_top), "MS_INVALID_SPEC")

# A genuinely unweighted spec (no survey: block at all) must still validate --
# the whitelist only rejects keys that are PRESENT and unrecognized, not the
# absence of survey entirely.
unweighted_ok <- validate_spec(list(data = "x.csv", exposure = list(var = "bmi"),
                                    outcome = list(var = "y", type = "linear")))
check("a spec with no survey: block at all still validates (unweighted analysis remains legal)",
      is.list(unweighted_ok))

# ---------------------------------------------- 4. cross-check against run_rcs.R --help ----
cat("-- cross-checking flag names against the real run_rcs.R --help (read-only) --\n")
run_rcs_path <- normalizePath(file.path(here, "..", "..", "rcs-analysis", "scripts", "run_rcs.R"), mustWork = FALSE)
if (!file.exists(run_rcs_path)) {
  check("run_rcs.R found for cross-check", FALSE, run_rcs_path)
} else {
  help_txt <- suppressWarnings(system2("Rscript", c(shQuote(run_rcs_path), "--help"), stdout = TRUE, stderr = TRUE))
  # Flags look like "  --data PATH" or "  --svy-strata NAME" at the start of a token.
  real_flags <- unique(regmatches(help_txt, regexpr("--[a-z][a-z-]*", help_txt, perl = TRUE)))
  real_flags <- real_flags[nzchar(real_flags) & !is.na(real_flags)]
  check("run_rcs.R --help produced output", length(real_flags) > 0)

  emitted_flags <- unique(args[grepl("^--", args)])
  emitted_flags <- c(emitted_flags, "--covars", "--weights", "--svy-strata", "--svy-psu", "--ref",
                     "--knots", "--knot-values", "--trunc", "--threshold", "--boot",
                     "--prefix", "--lang", "--seed")
  emitted_flags <- unique(emitted_flags)
  unknown <- setdiff(emitted_flags, real_flags)
  check("every flag spec_to_args() can emit exists in run_rcs.R --help",
        length(unknown) == 0, paste(unknown, collapse = ", "))
}

# --------------------------------------------------------------- summary ----
cat("\n")
if (length(fails)) {
  cat(sprintf("FAILED (%d): %s\n", length(fails), paste(fails, collapse = "; ")))
  quit(status = 1)
} else {
  cat("All spec.R checks passed.\n")
  quit(status = 0)
}

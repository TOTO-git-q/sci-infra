#!/usr/bin/env Rscript
# run_mr.R -- two-sample summary-data Mendelian randomization: IVW/MR-Egger/
# weighted median/weighted mode effect table, F-statistic + heterogeneity +
# pleiotropy + directionality diagnostics table, the three IV-assumption
# statements with this run's own evidence attached, the four fixed MR
# figures (scatter/forest/funnel/leave-one-out), and a STROBE-MR-informed
# Methods/Results draft.
#
# Local-data mode only: every number in this module comes from an instrument
# table (or a pair of exposure/outcome extract files) the caller supplies on
# disk. No OpenGWAS/IEU (or any other) network query is made or available --
# see references/troubleshooting.md.
#
# Usage (single pre-harmonised instrument file):
#   Rscript run_mr.R --instruments instruments.csv \
#     --exposure-name "Body mass index" --outcome-name "Coronary artery disease" \
#     --effect-scale OR --n-exposure 700000 --n-outcome 180000 --outdir out/
#
# Usage (two separate exposure/outcome GWAS extracts, harmonised by this run):
#   Rscript run_mr.R --exposure-data exp.csv --outcome-data out.csv \
#     --exposure-name "LDL cholesterol" --outcome-name "Type 2 diabetes" --outdir out/
#
# Run with --help for the full option list.

suppressWarnings(suppressPackageStartupMessages({
  here <- tryCatch({
    a <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", a[grep("^--file=", a)])
    if (length(f)) dirname(normalizePath(f)) else getwd()
  }, error = function(e) getwd())
  shared <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
  source(file.path(shared, "run_record.R"))
  source(file.path(shared, "effect_table.R"))
  source(file.path(shared, "forest.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(here, "mr_core.R"))
  source(file.path(here, "mr_plots.R"))
  source(file.path(here, "mr_report.R"))
}))

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

# ------------------------------------------------------------ arg parsing ----
# Same hand-written parser as assoc-workflow's run_assoc.R (copied, not
# shared, so this module stays runnable standalone -- see that file's own
# comment for the "--key value" / "--key=value" / bare-flag rules).
parse_args <- function(argv) {
  out <- list()
  i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) { i <- i + 1; next }
    key <- sub("^--", "", a)
    if (grepl("=", key, fixed = TRUE)) {
      kv <- strsplit(key, "=", fixed = TRUE)[[1]]
      out[[kv[1]]] <- paste(kv[-1], collapse = "=")
      i <- i + 1
    } else if (i < length(argv) && !startsWith(argv[i + 1], "--")) {
      out[[key]] <- argv[i + 1]; i <- i + 2
    } else { out[[key]] <- "TRUE"; i <- i + 1 }
  }
  out
}

USAGE <- "
Two-sample Mendelian randomization (medstat / mendelian-randomization skill)
Local-data mode only -- no OpenGWAS/network query is made or available.

Input (one of the two)
  --instruments PATH        one row per SNP, already harmonised onto one
                             effect allele: snp, beta_exposure, se_exposure,
                             beta_outcome, se_outcome (eaf/pval_*/alleles
                             optional). Column names are matched flexibly
                             (case/separator-insensitive; see
                             scripts/mr_core.R's MR_COLUMN_ALIASES).
  --exposure-data PATH --outcome-data PATH
                             two separate single-trait GWAS extracts (each:
                             snp, effect_allele, other_allele, beta, se,
                             eaf optional); this run harmonises them onto
                             the exposure file's effect allele, flips
                             beta_outcome where alleles are swapped, and
                             drops SNPs with mismatched or strand-ambiguous
                             (palindromic, MAF close to 0.5) alleles.

Labels (used in every table/figure/draft; default 'exposure'/'outcome')
  --exposure-name TEXT --outcome-name TEXT

Sample sizes (needed only for the Steiger directionality test; omit to skip it)
  --n-exposure N --n-outcome N

Options
  --effect-scale beta|OR    beta = natural scale every method is fit on
                             (default); OR = exponentiate estimate + CI
                             (use when beta_outcome is a log-odds ratio)
  --f-threshold N            weak-instrument F cutoff (default 10)
  --mode-phi N                weighted-mode bandwidth multiplier (default 1;
                             Hartwig et al. 2017's phi -- larger = smoother)
  --nboot N                  bootstrap draws for weighted median/mode SE
                             (default 1000)
  --palindrome-eaf-margin N  |EAF-0.5| needed on BOTH arms to resolve a
                             palindromic SNP's strand in --exposure-data/
                             --outcome-data mode (default 0.08)
  --alpha A                  significance level (default 0.05)
  --seed N                   random seed for the bootstrap SEs (default 20250813)
  --force                    produce the draft even if MR-01 (weak
                             instruments) blocked it (recorded in provenance/)
  --outdir PATH              output directory (default ./mr_output)
  --prefix TEXT               filename prefix (default 'mr')
  --lang en|cn|both          en = English draft only (default); cn/both = the full English
                             draft PLUS a compact Chinese summary appended at the end (cn and
                             both currently produce identical output -- there is no
                             Chinese-only/no-English mode)
"


# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_public_cli <- function(opt) {
  attr(opt,"medstat_labels") <- opt[["labels"]]
  attr(opt,"medstat_labels_file") <- opt[["labels-file"]]
  if (!is.null(opt[["help"]])) return(opt)
  if (!is.null(opt[["spec"]])) {
    if (!requireNamespace("yaml", quietly = TRUE)) stop("MS_MISSING_PACKAGE: yaml", call. = FALSE)
    spec <- yaml::read_yaml(opt[["spec"]])
    if (!is.list(spec) || is.null(names(spec)) || any(vapply(spec, is.list, logical(1))))
      stop("MS_INVALID_PARAMETER: this module's new --spec uses a flat YAML flag mapping.", call. = FALSE)
    names(spec) <- gsub("_", "-", names(spec), fixed = TRUE)
    spec <- lapply(spec, function(x) {
      if (length(x) != 1L || is.na(x)) stop("MS_INVALID_PARAMETER: spec fields must be scalar.", call. = FALSE)
      as.character(x)
    })
    opt[["spec"]] <- NULL
    opt <- utils::modifyList(spec, opt)
  }
  for (key in c("force")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
  if (!is.null(opt[["data"]])) {
    if (!is.null(opt[["instruments"]])) stop("MS_INVALID_PARAMETER: use --data or --instruments, not both.", call. = FALSE)
    opt[["instruments"]] <- opt[["data"]]; opt[["data"]] <- NULL
  }
  if (!is.null(opt[["labels"]]) && !is.null(opt[["labels-file"]]))
    stop("MS_INVALID_PARAMETER: use --labels or --labels-file, not both.", call. = FALSE)
  map <- character(0)
  if (!is.null(opt[["labels-file"]])) {
    d <- utils::read.csv(opt[["labels-file"]], stringsAsFactors = FALSE, check.names = FALSE)
    key <- if ("variable" %in% names(d)) "variable" else "key"
    if (!all(c(key, "label") %in% names(d)) || anyNA(d[,c(key,"label")]) || anyDuplicated(d[[key]]))
      stop("MS_INVALID_PARAMETER: labels CSV needs unique variable (or key),label rows.", call. = FALSE)
    map <- stats::setNames(as.character(d$label), as.character(d[[key]]))
  } else if (!is.null(opt[["labels"]])) {
    parts <- strsplit(opt[["labels"]], ";", fixed = TRUE)[[1L]]
    for (part in parts) {
      at <- regexpr("=", part, fixed = TRUE)[1L]
      if (at < 2L) stop("MS_INVALID_PARAMETER: --labels uses key=Label;key=Label.", call. = FALSE)
      key <- trimws(substr(part,1L,at-1L)); value <- trimws(substring(part,at+1L))
      if (!nzchar(value) || key %in% names(map)) stop("MS_INVALID_PARAMETER: labels must be nonempty and unique.", call. = FALSE)
      map[[key]] <- value
    }
  }
  key <- opt[["exposure"]]
  label <- if (!is.null(key) && key %in% names(map)) map[[key]] else if ("exposure" %in% names(map)) map[["exposure"]] else NULL
  if (is.null(opt[["exposure-name"]]) && !is.null(label)) opt[["exposure-name"]] <- label
  key <- opt[["outcome"]]
  label <- if (!is.null(key) && key %in% names(map)) map[[key]] else if ("outcome" %in% names(map)) map[["outcome"]] else NULL
  if (is.null(opt[["outcome-name"]]) && !is.null(label)) opt[["outcome-name"]] <- label
  opt[["labels"]] <- NULL; opt[["labels-file"]] <- NULL
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --alpha VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --effect-scale VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-data VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --exposure-name VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --f-threshold VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --instruments VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mode-phi VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --n-exposure VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --n-outcome VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --nboot VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-data VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outcome-name VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --palindrome-eaf-margin VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt[["help"]])) { cat(USAGE); quit(status = 0) }

have_single <- !is.null(opt[["instruments"]])
have_pair <- !is.null(opt[["exposure-data"]]) && !is.null(opt[["outcome-data"]])
if (!have_single && !have_pair) {
  cat(USAGE)
  stop("MS_INVALID_PARAMETER: supply either --instruments PATH, or both --exposure-data PATH and --outcome-data PATH.", call. = FALSE)
}
if (have_single && (!is.null(opt[["exposure-data"]]) || !is.null(opt[["outcome-data"]]))) {
  stop("MS_INVALID_PARAMETER: pass either --instruments, or --exposure-data/--outcome-data, not both.", call. = FALSE)
}

num_opt <- function(k, default) if (is.null(opt[[k]])) default else as.numeric(opt[[k]])

outdir <- opt[["outdir"]] %||% "mr_output"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
for (sub in c("tables", "figures", "draft", "qc", "provenance")) {
  dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
}
prefix <- opt[["prefix"]] %||% "mr"
ms_run_start(outdir, prefix, module = "mendelian-randomization")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"mendelian-randomization",outdir,prefix)
alpha  <- num_opt("alpha", 0.05)
seed   <- as.integer(num_opt("seed", 20250813))
lang   <- opt[["lang"]] %||% "en"
exposure_label <- opt[["exposure-name"]] %||% "exposure"
outcome_label  <- opt[["outcome-name"]] %||% "outcome"
effect_scale <- opt[["effect-scale"]] %||% "beta"
if (!effect_scale %in% c("beta", "OR")) stop("MS_INVALID_PARAMETER: --effect-scale must be 'beta' or 'OR'.", call. = FALSE)
f_threshold <- num_opt("f-threshold", 10)
mode_phi <- num_opt("mode-phi", 1)
nboot <- as.integer(num_opt("nboot", 1000))
palindrome_margin <- num_opt("palindrome-eaf-margin", 0.08)
n_exposure <- if (!is.null(opt[["n-exposure"]])) num_opt("n-exposure", NA) else NULL
n_outcome  <- if (!is.null(opt[["n-outcome"]])) num_opt("n-outcome", NA) else NULL
force <- .ms_cli_bool(opt[["force"]])

msg <- function(...) cat(sprintf(...), "\n", sep = "")

# ------------------------------------------------------------------ input ----
harmonized <- FALSE
harm_log <- NULL
if (have_single) {
  if (!file.exists(opt[["instruments"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["instruments"]]), call. = FALSE)
  raw <- utils::read.csv(opt[["instruments"]], stringsAsFactors = FALSE, check.names = FALSE,
                         na.strings = c("NA", ""))
  inst <- normalize_instrument_columns(raw)
} else {
  if (!file.exists(opt[["exposure-data"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["exposure-data"]]), call. = FALSE)
  if (!file.exists(opt[["outcome-data"]])) stop(sprintf("MS_FILE_NOT_FOUND: %s", opt[["outcome-data"]]), call. = FALSE)
  exp_raw <- utils::read.csv(opt[["exposure-data"]], stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("NA", ""))
  out_raw <- utils::read.csv(opt[["outcome-data"]], stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("NA", ""))
  msg("[1/8] harmonising exposure/outcome files on SNP + effect allele")
  h <- harmonize_two_arm_data(exp_raw, out_raw, palindrome_eaf_margin = palindrome_margin)
  inst <- h$instruments
  harmonized <- TRUE
  harm_log <- h
  msg("      %d exposure rows x %d outcome rows -> %d merged -> %d kept after harmonisation (%d dropped)",
      h$n_input_exposure, h$n_input_outcome, h$n_merged, h$n_kept, nrow(h$dropped))
  utils::write.csv(rbind(
    data.frame(snp = inst$snp, action = inst$harmonization_action, stringsAsFactors = FALSE),
    if (nrow(h$dropped)) data.frame(snp = h$dropped$snp, action = h$dropped$harmonization_action) else NULL
  ), file.path(outdir, "tables", paste0(prefix, "_harmonisation_log.csv")), row.names = FALSE)
}
validate_instruments(inst)
n_snp <- nrow(inst)
msg("[2/8] %d instrument(s) ready (%s)", n_snp, if (harmonized) "harmonised from two files" else "pre-harmonised input")

# ---------------------------------------------------------------- fitting ----
msg("[3/8] instrument strength (F-statistics)")
fstats <- instrument_strength(inst, threshold = f_threshold)
msg("      mean F = %.2f, min F = %.2f, %d/%d instrument(s) below F=%.0f",
    mean(fstats$f_statistic), min(fstats$f_statistic), sum(fstats$weak), n_snp, f_threshold)

msg("[4/8] fitting IVW / MR-Egger / weighted median / weighted mode")
ivw <- ivw_fit(inst$beta_exposure, inst$beta_outcome, inst$se_outcome)
egger <- mr_egger_fit(inst$beta_exposure, inst$beta_outcome, inst$se_outcome)
med <- weighted_median_fit(inst$beta_exposure, inst$beta_outcome, inst$se_exposure, inst$se_outcome,
                           nboot = nboot, seed = seed)
mode_fit <- weighted_mode_fit(inst$beta_exposure, inst$beta_outcome, inst$se_exposure, inst$se_outcome,
                              phi = mode_phi, nboot = nboot, seed = seed + 1L)
fits <- list("IVW" = ivw, "MR-Egger" = egger, "Weighted median" = med, "Weighted mode" = mode_fit)
msg("      IVW beta=%.4f se=%.4f %s", ivw$beta, ivw$se, fmt_p(ivw$p_value))

msg("[5/8] leave-one-out, Steiger directionality")
loo <- leave_one_out(inst)
steiger <- steiger_directionality(inst, n_exposure = n_exposure, n_outcome = n_outcome)

# ------------------------------------------------------------------- QC -----
msg("[6/8] QC guardrails (MR-01..MR-06)")
checks <- mr_qc(fstats, egger, ivw, n_snp, steiger, f_threshold = f_threshold)
blocked <- qc_blocks_draft(checks, force = force)
n_trig <- sum(checks$triggered); n_block <- sum(checks$triggered & checks$blocking)
msg("      %d/%d rule(s) triggered ; %d blocking%s", n_trig, nrow(checks), n_block,
    if (n_block && force) " (overridden by --force)" else if (n_block) " -- draft withheld" else "")

# ----------------------------------------------------------------- draft ----
# 4th positional arg is `ivw` (mr_report.R's real signature is (fstats, egger,
# ivw, steiger, n_snp, f_threshold)) -- the previous 4-arg call here matched
# mr_report.R's signature from before it grew the `ivw` parameter and crashed
# every CLI run with "argument n_snp is missing" (round-2 acceptance
# blocker). f_threshold is passed through so the IV-assumption text's F<N
# language matches --f-threshold rather than a hard-coded 10.
iv <- iv_assumption_statements(fstats, egger, ivw, steiger, n_snp, f_threshold = f_threshold)
res <- list(exposure_label = exposure_label, outcome_label = outcome_label, n_snp = n_snp,
           fstats = fstats, fits = fits, iv = iv, steiger = steiger, alpha = alpha,
           mode_phi = mode_phi, nboot = nboot, harmonized = harmonized,
           # These three were missing from `res` entirely (round-2 acceptance
           # blockers): f_threshold left every downstream F<N sentence and
           # MR-01 itself hard-coded at 10 regardless of --f-threshold;
           # effect_scale left mr_results_en()'s OR/beta branch dead code
           # (draft prose stayed on raw log-odds beta while Table 1/forest/
           # leave-one-out all exponentiated); harm left mr_methods_en()'s
           # harmonisation paragraph reading res$harm, which (with `harm`
           # absent) partial-matched to `harmonized` (TRUE) via R's `$`
           # partial-name matching and crashed on TRUE$n_input_exposure.
           f_threshold = f_threshold, effect_scale = effect_scale, harm = harm_log)

methods_txt <- mr_methods_en(res)
results_txt <- mr_results_en(res)

# --------------------------------------------------------------- figures ----
msg("[7/8] figures + tables")
set.seed(seed)
scale_note <- if (identical(effect_scale, "OR")) "Points and fitted lines are on the natural (log-odds/linear) fitting scale, not exponentiated -- see Table 1 for the OR-scale pooled estimates." else NULL
fig_scatter <- mr_scatter_plot(inst, fits, exposure_label = exposure_label, outcome_label = outcome_label,
                               title = sprintf("MR scatter: %s -> %s", exposure_label, outcome_label),
                               caption = scale_note)
(if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_scatter.png")), fig_scatter, width = 6.5, height = 5, dpi = 300, bg = "white")
(if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_scatter.pdf")), fig_scatter, width = 6.5, height = 5)

fig_funnel <- mr_funnel_plot(inst, fits, title = sprintf("MR funnel: %s -> %s", exposure_label, outcome_label),
                             caption = scale_note)
(if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_funnel.png")), fig_funnel, width = 6.5, height = 5, dpi = 300, bg = "white")
(if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_funnel.pdf")), fig_funnel, width = 6.5, height = 5)

# CI-level text follows --alpha (not a hard-coded "95%") so the label on
# every figure that reports a CI names the level it is actually drawn at;
# ci_pct_txt is mr_report.R's own helper, sourced once above.
ci_pct <- .ci_pct_txt(alpha)
fig_loo <- mr_loo_plot(loo, ivw, exponentiate = identical(effect_scale, "OR"), alpha = alpha,
                       effect_label = if (identical(effect_scale, "OR")) sprintf("OR (%s CI)", ci_pct) else sprintf("beta (%s CI)", ci_pct),
                       title = sprintf("MR leave-one-out: %s -> %s", exposure_label, outcome_label))
(if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_leave_one_out.png")), fig_loo,
               width = 6.5, height = max(3, 0.28 * (n_snp + 1) + 1.2), dpi = 300, limitsize = FALSE, bg = "white")
(if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_leave_one_out.pdf")), fig_loo,
               width = 6.5, height = max(3, 0.28 * (n_snp + 1) + 1.2), limitsize = FALSE)

# The per-SNP forest is drawn LOCALLY with mr_forest_plot() (mr_plots.R), not
# via _shared/scripts/forest.R's forest_plot()/save_forest() -- forest.R's
# "subgroup" preset (used here previously) hard-codes a "Subgroup" header and
# an always-empty "P for interaction" column for a test that does not exist
# in two-sample MR, and its grid-graphics device saves a transparent
# background (black text unreadable on a dark-mode/coloured-slide viewer)
# where every other figure in this run is opaque (round-2 acceptance
# majors). mr_forest_plot() also honours --alpha, which forest_plot()'s
# hard-coded qnorm(0.975) did not.
forest_et <- mr_forest_effect_table(inst, ivw, exposure_label = exposure_label,
                                    effect_type = if (identical(effect_scale, "OR")) "OR" else "beta",
                                    alpha = alpha)
fig_forest <- mr_forest_plot(forest_et, ratio = identical(effect_scale, "OR"),
                             effect_label = if (identical(effect_scale, "OR")) sprintf("OR (%s CI)", ci_pct) else sprintf("beta (%s CI)", ci_pct),
                             title = sprintf("Figure. %s and %s: per-instrument Wald ratios and IVW pooled estimate", exposure_label, outcome_label),
                             footnote = sprintf("Individual rows are per-SNP Wald ratios (beta_IV = beta_outcome/beta_exposure); SE by the first-order delta method (|SE_outcome / beta_exposure|). Overall is the IVW pooled estimate across all %d instruments at the %s level. %s",
                                                n_snp, ci_pct, if (identical(effect_scale, "OR")) "Estimates are exponentiated (log-OR beta -> OR)." else "Estimates are on the natural (log-odds or linear) scale beta_outcome/beta_exposure was fit on."))
(if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_forest.png")), fig_forest,
               width = 7.5, height = max(3, 0.28 * (n_snp + 1) + 1.4), dpi = 300, limitsize = FALSE, bg = "white")
(if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(file.path(outdir, "figures", paste0(prefix, "_forest.pdf")), fig_forest,
               width = 7.5, height = max(3, 0.28 * (n_snp + 1) + 1.4), limitsize = FALSE)

pooled_et <- mr_pooled_effect_table(fits, exposure_label = exposure_label, effect_scale = effect_scale, alpha = alpha)
# Captured (not just written to disk): the draft's own appendix reuses these
# same rendered lines instead of a raw print() dump -- see below.
pooled_md_lines <- render_effect_table_md(pooled_et, title = sprintf("Table 1. Two-sample MR estimates of the effect of %s on %s", exposure_label, outcome_label),
                       style = "generic", digits = 3,
                       reader_facing = TRUE,
                       display_names = c(n_unweighted = "No. of SNPs"),
                       footnote = sprintf("N = number of genetic instruments contributing to that estimator (not a participant count). %s",
                                          if (identical(effect_scale, "OR")) "OR = exponentiated beta." else "beta is on the scale the outcome GWAS beta was reported on."),
                       path = file.path(outdir, "tables", paste0(prefix, "_mr_results.md")))
ms_flow_effects(pooled_et, if (have_single) nrow(raw) else h$n_merged,
                if (have_single) "supplied SNP instruments" else "SNP instruments matched between exposure and outcome files")
utils::write.csv(pooled_et, file.path(outdir, "tables", paste0(prefix, "_mr_results.csv")), row.names = FALSE)

# f_threshold is threaded through here too (round-2 acceptance blocker):
# without it, Table 2's weak-instrument cell and footnote stayed on a
# hard-coded 10 no matter what --f-threshold said, contradicting MR-01's own
# (correctly-threaded) pass/fail line in the same run's qc/*_qc.md.
diag_tab <- mr_diagnostics_table(fstats, ivw, egger, steiger, f_threshold = f_threshold)
diag_md_lines <- render_md_table(diag_tab, title = "Table 2. Instrument-strength, heterogeneity, pleiotropy, and directionality diagnostics",
               footnote = sprintf("F-statistic threshold for a weak instrument: %.0f.", f_threshold),
               path = file.path(outdir, "tables", paste0(prefix, "_diagnostics.md")))
utils::write.csv(diag_tab, file.path(outdir, "tables", paste0(prefix, "_diagnostics.csv")), row.names = FALSE)

utils::write.csv(fstats, file.path(outdir, "tables", paste0(prefix, "_instrument_strength.csv")), row.names = FALSE)
utils::write.csv(loo, file.path(outdir, "tables", paste0(prefix, "_leave_one_out.csv")), row.names = FALSE)
ratio_tab <- data.frame(snp = inst$snp, beta_exposure = inst$beta_exposure, se_exposure = inst$se_exposure,
                        beta_outcome = inst$beta_outcome, se_outcome = inst$se_outcome,
                        wald_ratio = inst$beta_outcome / inst$beta_exposure,
                        se_wald_ratio = abs(inst$se_outcome / inst$beta_exposure),
                        f_statistic = fstats$f_statistic, weak_instrument = fstats$weak,
                        stringsAsFactors = FALSE)
utils::write.csv(ratio_tab, file.path(outdir, "tables", paste0(prefix, "_harmonised_instruments.csv")), row.names = FALSE)

writeLines(enc2utf8(render_qc_md(checks, force = force)), file.path(outdir, "qc", paste0(prefix, "_qc.md")), useBytes = TRUE)
utils::write.csv(checks, file.path(outdir, "qc", paste0(prefix, "_qc.csv")), row.names = FALSE)

# ------------------------------------------------------------- draft text ----
msg("[8/8] draft text")
draft <- c(sprintf("# Mendelian randomization draft -- %s", prefix), "",
          "Numbers below are generated from the fitted models. Edit the wording freely, but",
          "re-run rather than retype if any estimate changes.", "")
if (blocked) {
  draft <- c(draft, "## DRAFT WITHHELD", "",
            "MR-01 (weak instruments, mean F < threshold) triggered and --force was not given.",
            "Methods/Results are NOT included below. Address the finding (see qc/*_qc.md), or re-run with --force.")
} else {
  # --force on a triggered MR-01 previously produced Methods/Results text
  # identical to an unblocked run -- the weak-instrument override was
  # recorded in qc/*_qc.md and provenance/, but not in the prose a user
  # would actually paste into a manuscript draft (round-2 acceptance
  # major). Prepend an explicit caveat naming the mean F, the threshold, and
  # the two-sample bias direction whenever the draft exists BECAUSE of
  # --force overriding a blocking finding.
  weak_forced <- force && n_block > 0
  results_block <- if (weak_forced) {
    weak_caveat <- sprintf(paste(
      "**Caveat (MR-01 overridden by --force):** the weak-instrument guardrail triggered for this",
      "run (mean F = %.2f, below the F < %g threshold) and this draft was produced anyway because",
      "--force was given. Two-sample weak-instrument bias is toward the null absent exposure/",
      "outcome sample overlap, and shifts toward the confounded observational estimate as overlap",
      "increases (Burgess, Davies & Thompson 2016; see references/iv-benchmarks.md) -- read the",
      "estimates below as a negative/inconclusive finding rather than a precise causal effect",
      "unless the instrument set is strengthened."),
      mean(fstats$f_statistic), f_threshold)
    c(weak_caveat, "", results_txt)
  } else results_txt
  draft <- c(draft, "## Instrumental-variable assumptions", "",
            sprintf("- %s", iv$relevance), sprintf("- %s", iv$independence), sprintf("- %s", iv$exclusion_restriction), "",
            "## Methods", "", methods_txt, "", "## Results", "", results_block)
  if (identical(lang, "cn") || identical(lang, "both")) {
    draft <- c(draft, "", "## Chinese summary", "", mr_summary_cn(res))
  }
}
# Embed the SAME rendered markdown tables already written to tables/*.md
# (pooled_md_lines/diag_md_lines) instead of a raw capture.output(print(...))
# dump -- the raw dump carried internal schema column names
# (term/analysis_id/ci_low/...) and unformatted scientific-notation P values
# straight into a document meant to be pasted into a manuscript (round-2
# acceptance major).
draft <- c(draft, "", "## MR estimates (Table 1)", "", pooled_md_lines)
draft <- c(draft, "", "## Diagnostics (Table 2)", "", diag_md_lines)
writeLines(enc2utf8(draft), file.path(outdir, "draft", paste0(prefix, "_draft.md")), useBytes = TRUE)

# ------------------------------------------------------------- provenance ----
utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "provenance", "session_info.txt"))
.yaml_sq <- function(s) sprintf("'%s'", gsub("'", "''", s, fixed = TRUE))
settings <- c(
  "# Run settings (human-readable record; this module has no --spec replay yet).",
  sprintf("input_mode: %s", if (harmonized) "exposure_outcome_pair" else "instruments_file"),
  if (have_single) sprintf("instruments: %s", .yaml_sq(normalizePath(opt[["instruments"]], mustWork = FALSE))) else
    c(sprintf("exposure_data: %s", .yaml_sq(normalizePath(opt[["exposure-data"]], mustWork = FALSE))),
      sprintf("outcome_data: %s", .yaml_sq(normalizePath(opt[["outcome-data"]], mustWork = FALSE)))),
  sprintf("exposure_name: %s", .yaml_sq(exposure_label)),
  sprintf("outcome_name: %s", .yaml_sq(outcome_label)),
  sprintf("effect_scale: %s", effect_scale),
  sprintf("n_exposure: %s", if (is.null(n_exposure)) "null" else n_exposure),
  sprintf("n_outcome: %s", if (is.null(n_outcome)) "null" else n_outcome),
  sprintf("f_threshold: %s", f_threshold),
  sprintf("mode_phi: %s", mode_phi),
  sprintf("nboot: %d", nboot),
  sprintf("alpha: %s", alpha),
  sprintf("seed: %d", seed),
  sprintf("force_override_used: %s", force))
writeLines(settings, file.path(outdir, "provenance", paste0(prefix, "_run_settings.yaml")))

# .floor_p(): a P value that underflows double precision (very strongly
# powered data, e.g. a Steiger z far out in the tail) prints as a literal
# "0" through jsonlite's numeric serializer -- P is never exactly zero, and
# HARNESS.md sec 2.0 bans emitting one. Floor at the smallest representable
# positive double and carry an explicit *_p_lt sentinel next to it so a
# downstream reader can tell "floored, true P is below this" from "P really
# is this small" (round-2 acceptance major: rev_results.json's
# "steiger_p": 0 while the same run's rendered Table 2 correctly showed
# "<0.001"; the underflow is reachable for any of the P fields below on
# strongly powered data, not just Steiger's).
.floor_p <- function(p) if (is.na(p)) NA_real_ else max(p, .Machine$double.xmin)
.p_lt <- function(p) if (is.na(p)) NA else isTRUE(p < .Machine$double.xmin)

results_json <- list(
  n_snp = n_snp, exposure = exposure_label, outcome = outcome_label, effect_scale = effect_scale,
  mean_f = mean(fstats$f_statistic), min_f = min(fstats$f_statistic), n_weak_instruments = sum(fstats$weak),
  ivw_beta = ivw$beta, ivw_se = ivw$se, ivw_p = .floor_p(ivw$p_value), ivw_p_underflowed = .p_lt(ivw$p_value),
  ivw_Q = ivw$Q, ivw_Q_df = ivw$Q_df, ivw_Q_p = .floor_p(ivw$Q_p), ivw_I2 = ivw$I2,
  egger_beta = egger$beta, egger_se = egger$se, egger_p = .floor_p(egger$p_value), egger_p_underflowed = .p_lt(egger$p_value),
  egger_intercept = egger$intercept, egger_intercept_p = .floor_p(egger$p_intercept),
  weighted_median_beta = med$beta, weighted_median_se = med$se, weighted_median_p = .floor_p(med$p_value),
  weighted_mode_beta = mode_fit$beta, weighted_mode_se = mode_fit$se, weighted_mode_p = .floor_p(mode_fit$p_value),
  weighted_mode_bandwidth = mode_fit$bandwidth,
  steiger_computed = isTRUE(steiger$computed),
  steiger_correct_direction = if (isTRUE(steiger$computed)) steiger$correct_direction else NA,
  steiger_p = if (isTRUE(steiger$computed)) .floor_p(steiger$p_value) else NA,
  steiger_p_underflowed = if (isTRUE(steiger$computed)) .p_lt(steiger$p_value) else NA,
  qc_triggered = n_trig, qc_blocking_triggered = n_block, draft_blocked = blocked, force_override = force)
if (requireNamespace("jsonlite", quietly = TRUE)) {
  writeLines(jsonlite::toJSON(results_json, auto_unbox = TRUE, digits = 6, pretty = TRUE, null = "null", na = "null"),
            file.path(outdir, paste0(prefix, "_results.json")))
}

msg("")
msg("Done. Wrote files to %s", normalizePath(outdir))
msg("Read draft/%s_draft.md first, and qc/%s_qc.md for the guardrail findings.", prefix, prefix)

ms_content_finish()

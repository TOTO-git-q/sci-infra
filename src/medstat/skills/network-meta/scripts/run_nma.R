#!/usr/bin/env Rscript
# run_nma.R -- frequentist network meta-analysis (medstat / network-meta
# skill). One netmeta() fit feeds every table, figure and prose number
# (P2-network-meta.md's non-negotiable #1). English-only output.
#
# Usage (contrast-level, direct CLI):
#   Rscript run_nma.R --data trials.csv --format contrast \
#     --studlab studlab --treat1 treat1 --treat2 treat2 --te TE --se-te seTE \
#     --sm MD --model random --reference plac --small-values desirable \
#     --labels 'plac=Placebo;rosi=Rosiglitazone' \
#     --order 'plac,sulf,sita,vild,benf,acar,migl,piog,metf,rosi' \
#     --modifiers baseline_hba1c,mean_age --nsim 10000 --seed 20260814 \
#     --outdir out/
#
# Usage (spec.yaml, module-local reader -- see header comment below for why
# this does NOT go through _shared/scripts/spec.R):
#   Rscript run_nma.R --spec spec.yaml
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
  # Load-order note (P2 sec 12.6, same landmine dose-response-meta's
  # run_drmeta.R documents): metafor (netmeta's own Imports) and
  # forestploter (_shared/forest.R) both export a function named forest().
  # nma_core.R's netmeta-native figures NEVER call an unqualified forest() --
  # they call netmeta:::forest.netmeta(...) explicitly (see nma_core.R's
  # fig_forest_vs_reference()) specifically so load order cannot matter here.
  # nma_core.R is still sourced before forest.R purely for tidiness.
  source(file.path(here, "nma_core.R"))
  source(file.path(shared, "effect_table.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(shared, "report_engine.R"))
  source(file.path(shared, "forest.R"))
  source(file.path(here, "nma_report.R"))
  .nma_register_templates()
  library(ggplot2)
}))

.nma_pdf_guard()

# fmt_p() (report_engine.R) is scalar-only (its is.null/length/is.na guard
# uses ||, which errors on a vector p in R >= 4.3 -- "'length = N' in
# coercion to 'logical(1)'"); every table column of P values in this module
# goes through this vectorized wrapper instead of calling fmt_p() directly
# on a vector.
fmt_p_vec <- function(p) vapply(p, fmt_p, character(1))

# NOTE on --spec (mirrors dose-response-meta's run_drmeta.R, same rationale,
# P2 sec 12.8 open_issue #1): _shared/scripts/spec.R's validate_spec() models
# "one individual-level dataset + one exposure + one outcome + Model 1/2/3".
# This module's input is trial-level network data (one row per study per
# comparison, or per study per arm) with no analogue of exposure.var/
# outcome.var -- it needs a `kind: aggregate_meta` branch _shared does not
# have yet (skills/_shared is read-only to this module's author). --spec here
# is therefore a MODULE-LOCAL yaml reader for a top-level `netmeta:` block.
read_nma_spec <- function(path) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    .nma_stop("MS_MISSING_PACKAGE", "package 'yaml' is required to read --spec; install.packages(\"yaml\").")
  }
  if (!file.exists(path)) .nma_stop("MS_FILE_NOT_FOUND", "spec file not found at '%s'.", path)
  raw <- yaml::read_yaml(path)
  if (is.null(raw$netmeta)) .nma_stop("MS_INVALID_SPEC", "spec file '%s' has no top-level 'netmeta:' block.", path)
  nm_spec <- raw$netmeta
  out <- list(data = raw$data)
  for (nm in names(nm_spec)) out[[nm]] <- nm_spec[[nm]]
  out
}

# ------------------------------------------------------------ arg parsing ----
parse_args <- function(argv) {
  out <- list(); i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) { i <- i + 1; next }
    key <- sub("^--", "", a)
    if (grepl("=", key, fixed = TRUE)) {
      kv <- strsplit(key, "=", fixed = TRUE)[[1]]
      out[[kv[1]]] <- paste(kv[-1], collapse = "="); i <- i + 1
    } else if (i < length(argv) && !startsWith(argv[i + 1], "--")) {
      out[[key]] <- argv[i + 1]; i <- i + 2
    } else { out[[key]] <- "TRUE"; i <- i + 1 }
  }
  out
}
csv_list <- function(s) { if (is.null(s) || !nzchar(s)) return(character(0)); trimws(strsplit(s, ",", fixed = TRUE)[[1]]) }

USAGE <- "
Network meta-analysis (medstat / network-meta skill), frequentist (netmeta)

Required (or supply --spec instead)
  --data PATH               input data file (contrast-level or arm-level, see --format)
  --format contrast|arm     no default -- MS_INVALID_PARAMETER if omitted
  --sm OR|RR|HR|IRR|MD|SMD  effect measure -- no default
  --reference CODE          reference treatment code -- no default, MS_MISSING_REFERENCE
  --small-values desirable|undesirable   ranking direction -- no default, MS_MISSING_SMALL_VALUES
  --order 'a,b,c,...'       full treatment ordering for the comparison-adjusted funnel plot -- no default, MS_MISSING_FUNNEL_ORDER
  --order-rationale TEXT    one sentence explaining --order's ordering logic (goes in the figure legend)
  --seed N                  required whenever ranking (P-score/SUCRA) is computed -- no default
  --outdir PATH             output directory

Contrast-level column mapping (--format contrast; defaults match the names below)
  --studlab NAME (studlab) --treat1 NAME (treat1) --treat2 NAME (treat2)
  --te NAME (TE) --se-te NAME (seTE)

Arm-level column mapping (--format arm)
  --treat 'treat1,treat2,treat3'          arm treatment columns (2 or more)
  --event 'event1,event2,event3'          binary: event columns per arm
  --n 'n1,n2,n3'                          binary/continuous: N per arm
  --mean '...'  --sd '...'                continuous outcome
  --time '...'                            rate outcome (paired with --event)
  --arm-studlab NAME                      study id column (default: row index)
  --allstudies                            keep zero-event studies (meta::pairwise allstudies=TRUE; introduces a continuity correction)

Model
  --model random|common|both   default 'random' (common is always computed and tabulated regardless, P2 sec 2.1)
  --tau-method DL|REML|ML      default 'DL' (DerSimonian-Laird, the field's default -- change only for a documented sensitivity run)
  --no-prediction               disable the (default-on) prediction interval

Labels
  --labels 'code=Display;code2=Display2'   or
  --labels-file PATH            csv with columns treatment,label (mutually exclusive with --labels)

Ranking
  --nsim N                  default 10000 (rankogram/SUCRA simulations)

Consistency
  --node-split back-calculation|sidde|none   default 'back-calculation' (sidde is ~1000x slower, opt-in only)

Transitivity
  --modifiers col1,col2,...     study-level effect-modifier columns (a study_meta table is required, see --study-meta)
  --study-meta PATH             one row per study, columns: studlab, then the --modifiers columns (and optionally an N column, see --study-n-col)
  --study-n-col NAME            column in --study-meta holding per-study N, for the transitivity table's n_participants column
  --modifier-labels 'col=Display;col2=Display2'   optional human-readable names for --modifiers columns (unlabelled modifiers use a generic reader-facing name; raw column names stay in CSV/provenance only)

Sparse binary data
  --engine netmeta|netmetabin   default 'netmeta'; netmetabin is the Mantel-Haenszel fallback for zero-event networks netmeta() cannot fit (MS_SPARSE_NETWORK), common-effect only

League table
  --league-order pscore|alpha|input   default 'pscore'

Input via spec.yaml instead of the flags above
  --spec PATH                a module-local yaml reader for a top-level 'netmeta:' block (see this file's header comment)

Output
  --prefix TEXT              filename prefix (default 'nma')
  --lang en                  English only (project convention); flag accepted for CLI-shape consistency
  --force                    proceed past an NM-02/NM-09/NM-16/NM-19/NM-20/NM-21 block; recorded in provenance/
  --debug-inject-ranking-violation   testing hook: appends a banned ranking sentence to draft/results.md before the guardrail scan, to exercise NM-09 end to end
"


# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_cli_finalize <- function(opt) {
  for (key in c("allstudies","debug-inject-ranking-violation","force","no-prediction")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
  opt
}
.ms_public_cli <- function(opt) {
  attr(opt,"medstat_labels") <- opt[["labels"]]
  attr(opt,"medstat_labels_file") <- opt[["labels-file"]]
  if (!is.null(opt[["help"]])) return(opt)
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --allstudies true|false  Explicit value; a bare switch means true.\n  --arm-studlab VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --debug-inject-ranking-violation true|false  Explicit value; a bare switch means true.\n  --engine VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --event VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  Explicit value; a bare switch means true.\n  --format VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --league-order VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --mean VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --model VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --modifier-labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --modifiers VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --n VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --no-prediction true|false  Explicit value; a bare switch means true.\n  --node-split VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --nsim VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --order VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --order-rationale VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --reference VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --sd VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --se-te VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --sm VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --small-values VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --studlab VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --study-meta VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --study-n-col VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --tau-method VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --te VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --treat VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --treat1 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --treat2 VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
opt_cli <- .ms_public_cli(parse_args(argv))
if (length(argv) == 0 || !is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }

opt <- opt_cli
if (!is.null(opt_cli[["spec"]])) {
  spec <- read_nma_spec(opt_cli[["spec"]])
  spec_flat <- list()
  for (nm in names(spec)) {
    v <- spec[[nm]]
    key <- if (identical(nm, "data")) "data" else gsub("_", "-", nm, fixed = TRUE)
    if (identical(nm, "labels") && is.list(v)) {
      spec_flat[["labels"]] <- paste(sprintf("%s=%s", names(v), unlist(v)), collapse = ";")
      next
    }
    spec_flat[[key]] <- if (length(v) > 1) paste(v, collapse = ",") else as.character(v)
  }
  opt <- utils::modifyList(spec_flat, opt_cli)
  opt[["spec"]] <- NULL
}
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)

need <- c("data", "format", "sm", "reference", "small-values", "order", "seed", "outdir")
missing_req <- need[!need %in% names(opt)]
if (length(missing_req)) {
  cat(USAGE)
  if ("reference" %in% missing_req) {
    stop("MS_MISSING_REFERENCE: --reference has no default and must be supplied explicitly (it determines the forest-plot and Results narrative comparator).", call. = FALSE)
  }
  if ("small-values" %in% missing_req) {
    stop("MS_MISSING_SMALL_VALUES: --small-values has no default and must be 'desirable' or 'undesirable'.", call. = FALSE)
  }
  if ("order" %in% missing_req) {
    stop("MS_MISSING_FUNNEL_ORDER: --order has no default and must be supplied for the comparison-adjusted funnel plot.", call. = FALSE)
  }
  stop(sprintf("MS_INVALID_PARAMETER: missing required argument(s): %s", paste0("--", missing_req, collapse = ", ")), call. = FALSE)
}

force <- .ms_cli_bool(opt[["force"]])
outdir <- opt[["outdir"]]
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
for (sub in c("tables", "figures", "draft", "qc", "provenance")) dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
prefix <- opt[["prefix"]] %||% "nma"
ms_run_start(outdir, prefix, module = "network-meta")
source(file.path(here,"..","..","_shared","scripts","content_gate.R"))
ms_content_init(opt,"network-meta",outdir,prefix)
msg <- function(...) cat(sprintf(...), "\n", sep = "")
P <- function(...) file.path(outdir, ...)

format_ <- match.arg(opt[["format"]], c("contrast", "arm"))
sm <- toupper(opt[["sm"]])
model_opt <- match.arg(opt[["model"]] %||% "random", c("random", "common", "both"))
tau_method <- match.arg(opt[["tau-method"]] %||% "DL", c("DL", "REML", "ML"))
prediction_on <- is.null(opt[["no-prediction"]])
reference <- opt[["reference"]]
small_values <- opt[["small-values"]]
## D5: direction words follow --small-values. "desirable" (small = good): values
## below the null favour the intervention / the row treatment; "undesirable"
## (large = good): values ABOVE the null do. Every direction label/legend/
## footnote below is derived from these two, never hard-coded.
dir_word <- if (identical(small_values, "undesirable")) "above" else "below"
seed <- as.numeric(opt[["seed"]])
nsim <- as.integer(opt[["nsim"]] %||% 10000L)
order_trts <- csv_list(opt[["order"]])
order_rationale <- opt[["order-rationale"]] %||% "in the pre-specified order"
node_split_method <- match.arg(opt[["node-split"]] %||% "back-calculation", c("back-calculation", "sidde", "none"))
engine <- match.arg(opt[["engine"]] %||% "netmeta", c("netmeta", "netmetabin"))
league_order_opt <- match.arg(opt[["league-order"]] %||% "pscore", c("pscore", "alpha", "input"))
modifiers <- csv_list(opt[["modifiers"]])

label_map <- parse_labels(opt[["labels"]], opt[["labels-file"]])
label_fn <- make_labeller(label_map)
# --modifier-labels: same 'code=Display;code2=Display2' syntax as --labels,
# but for --modifiers COLUMN NAMES rather than treatment codes. Reader-facing
# artifacts must never expose a raw metadata column name: when a label is not
# supplied, use a generic numbered name. The raw identifier remains confined
# to CSV and provenance artifacts for reproducibility.
modifier_label_map <- parse_labels(opt[["modifier-labels"]], NULL)
modifier_display_map <- stats::setNames(vapply(seq_along(modifiers), function(i) {
  mod <- modifiers[i]
  label <- unname(modifier_label_map[mod])
  if (length(label) && !is.na(label) && nzchar(label)) label else sprintf("Potential effect modifier %d", i)
}, character(1)), modifiers)
modifier_label_fn <- function(x) {
  x <- as.character(x)
  out <- unname(modifier_display_map[x])
  out[is.na(out)] <- "Potential effect modifier"
  out
}

# =============================================================== read data ===
if (format_ == "contrast") {
  dat <- read_nma_contrast(opt[["data"]], studlab = opt[["studlab"]] %||% "studlab",
                            treat1 = opt[["treat1"]] %||% "treat1", treat2 = opt[["treat2"]] %||% "treat2",
                            te = opt[["te"]] %||% "TE", se_te = opt[["se-te"]] %||% "seTE")
  continuity_corrected_studies <- character(0)
  pairwise_obj <- NULL
} else {
  treat_cols <- csv_list(opt[["treat"]])
  # --treat with exactly 1 column is the LONG arm-level shape (one row per
  # study-arm, e.g. Dong2013): see read_nma_arm()'s is_long branch. --treat
  # with 2+ columns is the WIDE shape (one row per study, e.g.
  # smokingcessation). Zero columns is the only invalid case.
  if (length(treat_cols) < 1) .nma_stop("MS_INVALID_PARAMETER", "--format arm needs --treat with 1 column (long, one row per study-arm) or 2+ columns (wide, one row per study).")
  if (length(treat_cols) == 1 && is.null(opt[["arm-studlab"]])) {
    .nma_stop("MS_INVALID_PARAMETER", "--treat with a single (long-format) column needs --arm-studlab to group arms into studies.")
  }
  arm <- read_nma_arm(opt[["data"]], treat_cols = treat_cols,
                       event_cols = if (!is.null(opt[["event"]])) csv_list(opt[["event"]]) else NULL,
                       n_cols = if (!is.null(opt[["n"]])) csv_list(opt[["n"]]) else NULL,
                       mean_cols = if (!is.null(opt[["mean"]])) csv_list(opt[["mean"]]) else NULL,
                       sd_cols = if (!is.null(opt[["sd"]])) csv_list(opt[["sd"]]) else NULL,
                       time_cols = if (!is.null(opt[["time"]])) csv_list(opt[["time"]]) else NULL,
                       sm = sm, studlab_col = opt[["arm-studlab"]], allstudies = .ms_cli_bool(opt[["allstudies"]]))
  dat <- arm$data
  continuity_corrected_studies <- arm$continuity_corrected_studies
  pairwise_obj <- arm$pairwise
}
msg("[ok] loaded %d comparison rows across %d studies (format=%s)", nrow(dat), length(unique(dat$studlab)), format_)

#' Direct-trial count for a treatment pair, order-invariant, counted by
#' unique studlab (never by row -- a duplicate reporting row must not double
#' count a trial). Sourced straight from the input contrast rows, so it is
#' correct for EVERY comparison including ones with no indirect (network)
#' route -- unlike the node-split table (build_node_split_table()), which
#' netmeta's own netsplit() only populates for comparisons informed by BOTH
#' direct and indirect evidence and therefore silently reports 0 direct
#' trials for a leaf comparison that in fact has direct trials (caught in
#' module testing: tables/*_network_estimates.md showed "0" for four
#' treatments that each had 1-3 direct trials against the reference).
n_direct_trials <- function(t1, t2) {
  idx <- (dat$treat1 == t1 & dat$treat2 == t2) | (dat$treat1 == t2 & dat$treat2 == t1)
  length(unique(dat$studlab[idx]))
}

# ------------------------------------------------------------- NM-02 check ---
te_scale <- check_te_scale(dat$TE, sm)
if (isTRUE(te_scale$suspect)) {
  if (!force) {
    .nma_stop("MS_INVALID_TE_SCALE",
              "effect estimates for a ratio measure (%s) must be supplied on the log scale. The supplied TE column looks like it is on the original ratio scale (median %.3f, minimum %.3f). Re-run with --force to proceed anyway (NM-02, recorded in provenance/).",
              sm, te_scale$median, te_scale$min)
  }
  msg("[warn] NM-02: TE column looks like it is on the original %s scale (median %.3f, min %.3f); continuing under --force.", sm, te_scale$median, te_scale$min)
}

# ================================================================ fit ========
engine_sparse_fallback <- FALSE
nm <- NULL; nb <- NULL

if (engine == "netmetabin") {
  if (is.null(pairwise_obj)) {
    .nma_stop("MS_INVALID_PARAMETER", "--engine netmetabin requires --format arm with --event/--n (binary data; Mantel-Haenszel needs raw counts, not just TE/seTE).")
  }
  # Mode/data compatibility (pre-mortem checklist: "engine/mode dispatch that
  # accepts inputs it cannot handle"): Mantel-Haenszel is a binary-outcome
  # method (odds ratio / risk ratio on 2x2 counts); MD/SMD have no such
  # counts to pool and netmetabin() would otherwise fail deep inside with an
  # opaque error rather than this module's own typed refusal.
  if (!sm %in% NMA_RATIO_SM) {
    .nma_stop("MS_INVALID_PARAMETER", "--engine netmetabin (Mantel-Haenszel) only supports a ratio measure on binary event/n data (--sm one of %s); got --sm %s.",
              paste(NMA_RATIO_SM, collapse = "/"), sm)
  }
  nb <- fit_netmetabin(pairwise_obj, sm = sm, reference = reference, small_values = small_values)
  engine_sparse_fallback <- TRUE
  msg("[ok] netmetabin (Mantel-Haenszel) fit: k=%d, n=%d treatments", nb$k, nb$n)
} else {
  fit <- fit_network(dat, sm = sm, reference = reference, small_values = small_values,
                     method_tau = tau_method, prediction = prediction_on, pairwise_obj = pairwise_obj)
  nm <- fit$nm
  msg("[ok] netmeta fit: k=%d, m=%d, n=%d treatments, d=%d designs", nm$k, nm$m, nm$n, nm$d)
  mflags <- nma_multiarm_flags(nm)
  # mflags is length m (comparisons) -- sum(mflags) is a COMPARISON count
  # (e.g. one 3-arm trial contributes 3 pairwise comparisons, all flagged).
  # The number of TRIALS that are multi-arm is a different, smaller number:
  # count distinct studlab among the flagged comparisons (P2 sec 10 landmine
  # #1's own lesson applied one level further -- caught in module testing:
  # draft prose said "3 comparisons across 3 multi-arm trials" for a network
  # with exactly one multi-arm trial contributing 3 comparisons).
  n_multiarm_studies <- length(unique(nm$studlab[mflags]))
  dfcheck <- nma_df_check(nm)
  if (!dfcheck$ok) {
    .nma_stop("MS_MODEL_FIT_FAILED", "df.Q hand-check failed: expected %.4f, netmeta reports %.4f (P2 MUST #4).", dfcheck$expected, dfcheck$actual)
  }
  msg("[ok] df.Q hand-check: sum(narms-1)-(n-1) = %d = nm$df.Q", dfcheck$actual)
}

# =========================================================== netmetabin path =
if (engine == "netmetabin") {
  # Reduced artifact set (P2 sec 9 / MUST #22): no tau2/I2/node-split. This
  # branch is a documented, deliberate scope cut -- see SKILL.md "Known
  # limitations" and open_issues.
  ranking_common <- tryCatch(netmeta::netrank(nb)$ranking.common, error = function(e) NULL)
  trts <- nb$trts
  et <- new_effect_table()
  for (t in setdiff(trts, reference)) {
    est <- nb$TE.common[t, reference]; lo <- nb$lower.common[t, reference]; hi <- nb$upper.common[t, reference]
    pval_t <- tryCatch(nb$pval.common[t, reference], error = function(e) NA_real_)
    if (sm %in% NMA_RATIO_SM) { est <- exp(est); lo <- exp(lo); hi <- exp(hi) }
    et <- add_effect_rows(et, term = t, analysis_id = "nma_common_vs_reference_MH",
                          effect_type = if (sm %in% NMA_RATIO_SM) sm else if (sm == "MD") "mean_diff" else "SMD",
                          estimate = est, ci_low = lo, ci_high = hi, p_value = pval_t,
                          n_unweighted = nb$k.trts[[t]] %||% nb$k,
                          weighted = FALSE, notes = sprintf("netmetabin Mantel-Haenszel common effect vs %s; P-score %s",
                                                            label_fn(reference), if (!is.null(ranking_common)) sprintf("%.4f", ranking_common[[t]]) else "NA"))
  }
  # Reader-facing display copy: et$term stays the RAW code (MUST #19, the
  # .csv companion below) but the .md must never see it un-labelled -- an
  # earlier version of this branch computed `disp <- label_fn(trts)` and
  # never used it, so render_effect_table_md() built its "Term" column
  # straight from et$term and leaked t1/t2/... into tables/*_network_
  # estimates.md even with a full --labels map supplied (caught in module
  # testing, NM-16).
  et_disp <- et
  et_disp$term <- label_fn(et$term)
  render_effect_table_md(et_disp, title = sprintf("Table. Network estimates versus %s (Mantel-Haenszel, common effect only)", label_fn(reference)),
                         footnote = "netmetabin (Mantel-Haenszel) common-effect fallback for a sparse network netmeta() could not fit: no tau-squared, no I-squared, no node-splitting are reported for this run (P2-network-meta.md sec 9).",
                         path = P("tables", paste0(prefix, "_network_estimates.md")))
  ms_flow_effects(et, length(unique(dat$studlab)), "unique studies (not comparison rows or participants)")
utils::write.csv(et, P("tables", paste0(prefix, "_network_estimates.csv")), row.names = FALSE)

  methods_txt <- c("# Methods", "",
    sprintf("Because the evidence network contained zero-event/incomplete comparisons that a standard network meta-analysis could not fit, treatment effects were pooled instead with the Mantel-Haenszel method under a common-effect (fixed-effect) assumption only (netmetabin). Between-study heterogeneity (tau-squared, I-squared) and node-splitting are not reported for this analysis, as neither concept applies to a Mantel-Haenszel common-effect pool."),
    "", fill("nma.methods.ranking", list()))
  writeLines(enc2utf8(methods_txt), P("draft", paste0(prefix, "_methods.md")), useBytes = TRUE)

  # A P-score is displayed in the Notes column above (MUST #8/SKILL.md
  # headline promise: a ranking is never shown without the mandatory,
  # non-removable caution sentence) -- draft/results.md previously did not
  # exist at all on this path, so the caution sentence never appeared and
  # NM-09's scan had nothing to scan (caught in module testing).
  results_txt <- c("# Results", "", fill("nma.results.ranking_caution", list()))
  writeLines(enc2utf8(results_txt), P("draft", paste0(prefix, "_results.md")), useBytes = TRUE)

  scan_targets_mh <- list.files(P("draft"), pattern = "\\.md$", full.names = TRUE)
  scan_targets_mh <- c(scan_targets_mh, list.files(P("tables"), pattern = "\\.md$", full.names = TRUE))
  ranking_hits_mh <- ranking_language_scan(scan_targets_mh)
  p_hits_mh <- p_format_scan(scan_targets_mh)
  code_hits_mh <- raw_code_scan(scan_targets_mh, trts, label_fn)

  qc_ctx <- list(engine_sparse_fallback = TRUE, force = force,
                 ranking_scan_hits = ranking_hits_mh, p_format_hits = p_hits_mh,
                 raw_code_hits = code_hits_mh)
  qc <- build_qc(qc_ctx)
  render_qc_md(qc, P("qc", paste0(prefix, "_qc.md")))
  utils::write.csv(qc, P("qc", paste0(prefix, "_qc.csv")), row.names = FALSE)

  blocking_rows_mh <- qc[qc$blocking, , drop = FALSE]
  if (nrow(blocking_rows_mh) && !force) {
    for (b in seq_len(nrow(blocking_rows_mh))) msg("[BLOCKED] %s: %s", blocking_rows_mh$id[b], blocking_rows_mh$message[b])
    block_stub_mh <- c("# Draft withheld", "",
                       "One or more high-severity QC guardrails triggered on this module's OWN output (not on the underlying data) and the draft was withheld:",
                       paste0("- ", blocking_rows_mh$id, ": ", blocking_rows_mh$message), "",
                       "Re-run with --force to proceed anyway (recorded in provenance/).")
    for (fn in c("methods", "results")) writeLines(enc2utf8(block_stub_mh), P("draft", paste0(prefix, "_", fn, ".md")))
    msg("[note] draft/*.md replaced with a block stub. See qc/%s_qc.md.", prefix)
  } else if (nrow(blocking_rows_mh) && force) {
    msg("[note] %d blocking QC row(s) present but --force given; draft left in place. Recorded in provenance/.", nrow(blocking_rows_mh))
  }

  prov_txt_mh <- c("network-meta run provenance", "============================",
                   sprintf("timestamp: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
                   sprintf("R: %s", R.version.string),
                   sprintf("netmeta: %s", as.character(utils::packageVersion("netmeta"))),
                   sprintf("engine: netmetabin"), sprintf("sm: %s", sm), sprintf("model: common (Mantel-Haenszel only)"),
                   sprintf("reference: %s", reference), sprintf("small_values: %s", small_values),
                   sprintf("seed: %d", as.integer(seed)), sprintf("force: %s", force),
                   sprintf("blocking_qc_rows: %s", paste(blocking_rows_mh$id, collapse = ",")))
  writeLines(enc2utf8(prov_txt_mh), P("provenance", "session_info.txt"), useBytes = TRUE)
  prov <- list(engine = "netmetabin", sm = sm, reference = reference, small_values = small_values,
              seed = as.integer(seed), r_version = R.version.string, netmeta_version = as.character(utils::packageVersion("netmeta")),
              force = force)
  if (requireNamespace("yaml", quietly = TRUE)) yaml::write_yaml(prov, P("provenance", "spec_used.yaml"))

  msg("[ok] netmetabin run complete (reduced artifact set); see qc/%s_qc.md", prefix)
  ms_content_finish()
  quit(status = 0)
}

# ================================================== primary/common quantities =
primary_model <- if (identical(model_opt, "common")) "common" else "random"
trts <- nm$trts
n_treatments <- nm$n

TE_primary <- if (primary_model == "random") nm$TE.random else nm$TE.common
lower_primary <- if (primary_model == "random") nm$lower.random else nm$lower.common
upper_primary <- if (primary_model == "random") nm$upper.random else nm$upper.common
pval_primary <- if (primary_model == "random") nm$pval.random else nm$pval.common

to_display <- function(x) if (sm %in% NMA_RATIO_SM) exp(x) else x
effect_label <- switch(sm, OR = "OR", RR = "RR", HR = "HR", IRR = "IRR", MD = "MD", SMD = "SMD")
effect_type_for_schema <- switch(sm, MD = "mean_diff", SMD = "SMD", sm)

# ------------------------------------------------------------------ ranking --
rk <- compute_ranking(nm, nsim = nsim, seed = seed)
pscore_primary <- if (primary_model == "random") rk$pscore_random else rk$pscore_common
sucra_primary <- if (primary_model == "random") rk$sucra_random else rk$sucra_common

pscore_hand <- pscore_manual(nm$TE.random, nm$seTE.random, small_values = nm$small.values)
pscore_hand_diff <- max(abs(pscore_hand[names(rk$pscore_random)] - rk$pscore_random))
msg("[ok] P-score hand-check vs netrank(): max abs diff = %.3e", pscore_hand_diff)
if (pscore_hand_diff > 1e-8) {
  .nma_stop("MS_MODEL_FIT_FAILED", "P-score hand-check failed: max abs diff %.3e against netrank() (P2 MUST behavioural assertion).", pscore_hand_diff)
}

ranking_order_differs <- FALSE; ranking_order_swap_example <- NULL
if (identical(model_opt, "both")) {
  ord_common <- names(sort(rk$pscore_common, decreasing = TRUE))
  ord_random <- names(sort(rk$pscore_random, decreasing = TRUE))
  ranking_order_differs <- !identical(ord_common, ord_random)
  if (ranking_order_differs) {
    swap_idx <- which(ord_common != ord_random)[1]
    ranking_order_swap_example <- sprintf("%s and %s", label_fn(ord_common[swap_idx]), label_fn(ord_random[swap_idx]))
  }
}

# --------------------------------------------------------------- league table
league <- build_league_table(nm, model = primary_model)
league_order <- switch(league_order_opt,
                       pscore = names(sort(pscore_primary, decreasing = TRUE)),
                       alpha = sort(trts),
                       input = order_trts[order_trts %in% trts])
league_display <- render_league_display(league, league_order, label_fn, digits = 2)

# ---------------------------------------------------------------- consistency
## D3: global test and node-splitting both follow the PRIMARY model.
decomp <- decompose_consistency(nm, model = primary_model)
if (isTRUE(decomp$global_fallback)) msg("[warn] random-effects design-by-treatment interaction test unavailable; the common-effects Q is reported and labelled as such.")
node_split <- if (identical(node_split_method, "none") || isTRUE(decomp$is_star_network)) {
  list(table = NULL, n_splittable = 0L, method = node_split_method, elapsed_sec = 0)
} else {
  build_node_split_table(nm, method = node_split_method, model = primary_model)
}
node_split_p <- if (!is.null(node_split$table)) node_split$table$diff_p else numeric(0)
conflict <- if (isTRUE(decomp$is_star_network)) list(conflict = FALSE) else {
  detect_consistency_conflict(decomp$p_global, node_split_p)
}

node_split_flagged <- list(); node_split_flagged_labels <- character(0); indirect_dominated_labels <- character(0)
if (!is.null(node_split$table)) {
  tb <- node_split$table
  for (i in seq_len(nrow(tb))) {
    cmp <- split_comparison(tb$comparison[i], nm$sep.trts)
    lbl <- sprintf("%s vs %s", label_fn(cmp$treat1), label_fn(cmp$treat2))
    if (isTRUE(tb$diff_p[i] < 0.05)) {
      node_split_flagged_labels <- c(node_split_flagged_labels, lbl)
      node_split_flagged[[length(node_split_flagged) + 1]] <- list(
        label = lbl, k = tb$k[i], prop = tb$prop_direct[i],
        direct_ci = sprintf("%.*f (%.*f to %.*f)", 2, to_display(tb$direct_TE[i]), 2, to_display(tb$direct_lower[i]), 2, to_display(tb$direct_upper[i])),
        indirect_ci = sprintf("%.*f (%.*f to %.*f)", 2, to_display(tb$indirect_TE[i]), 2, to_display(tb$indirect_lower[i]), 2, to_display(tb$indirect_upper[i])),
        network_ci = sprintf("%.*f (%.*f to %.*f)", 2, to_display(tb$network_TE[i]), 2, to_display(tb$network_lower[i]), 2, to_display(tb$network_upper[i])),
        p = tb$diff_p[i])
    }
    if (isTRUE(tb$k[i] <= 1) || isTRUE(tb$prop_direct[i] < 0.2)) {
      indirect_dominated_labels <- c(indirect_dominated_labels, sprintf("%s (%.0f%% direct, k=%d)", lbl, 100 * tb$prop_direct[i], tb$k[i]))
    }
  }
}
# NM-18 supplement: comparisons with ZERO direct trials are, by construction,
# 100% indirect information -- the most extreme case of "rests largely on
# indirect evidence", and exactly the case node_split$table's has_direct &
# has_indirect filter can never see (a comparison with NO direct trials at
# all never enters that table to begin with). A star network's non-adjacent
# pairs are the clearest example: node_split$table is NULL there entirely
# (see the `node_split <-` assignment above), so without this pass NM-18
# printed a false all-clear even though every non-adjacent pair is wholly
# indirect (caught in module testing: a 5-treatment star network with 6
# such pairs).
already_flagged <- sub("\\s*\\(.*$", "", indirect_dominated_labels)
if (n_treatments > 1) {
  for (pr in utils::combn(trts, 2, simplify = FALSE)) {
    if (n_direct_trials(pr[1], pr[2]) == 0) {
      lbl <- sprintf("%s vs %s", label_fn(pr[1]), label_fn(pr[2]))
      if (!lbl %in% already_flagged) {
        indirect_dominated_labels <- c(indirect_dominated_labels, sprintf("%s (0%% direct, k=0)", lbl))
      }
    }
  }
}

# --------------------------------------------------------------- transitivity
study_meta <- NULL
if (!is.null(opt[["study-meta"]])) {
  if (!file.exists(opt[["study-meta"]])) .nma_stop("MS_FILE_NOT_FOUND", "--study-meta not found at '%s'.", opt[["study-meta"]])
  # check.names=FALSE: the default (TRUE) mangles any column name containing
  # a space or other non-syntactic character (e.g. "baseline HbA1c" ->
  # "baseline.HbA1c"), which would then never again match the exact string
  # the user typed in --modifiers, silently dropping that modifier from the
  # transitivity table with no error (caught in module testing).
  study_meta <- utils::read.csv(opt[["study-meta"]], stringsAsFactors = FALSE, check.names = FALSE)
  if (!"studlab" %in% names(study_meta)) .nma_stop("MS_MISSING_COLUMN", "--study-meta must have a 'studlab' column.")
  study_meta$studlab <- as.character(study_meta$studlab)
}
transitivity_tbl <- build_transitivity_table(nm, study_meta = study_meta, modifiers = modifiers, n_col = opt[["study-n-col"]])
transitivity_long <- build_transitivity_long(nm, study_meta, modifiers)
continuous_modifiers <- if (!is.null(study_meta)) modifiers[vapply(modifiers, function(m) m %in% names(study_meta) && is.numeric(study_meta[[m]]), logical(1))] else character(0)

transitivity_uneven <- FALSE; transitivity_uneven_modifier <- NULL; transitivity_uneven_detail <- NULL
if (!is.null(transitivity_long) && length(continuous_modifiers)) {
  for (mod in continuous_modifiers) {
    sub <- transitivity_long[transitivity_long$modifier == mod, ]
    sub$value <- suppressWarnings(as.numeric(sub$value))
    meds <- tapply(sub$value, sub$design, function(x) stats::median(x, na.rm = TRUE))
    meds <- meds[is.finite(meds)]
    if (length(meds) < 2) next
    iqr_all <- stats::IQR(sub$value, na.rm = TRUE)
    spread <- max(meds) - min(meds)
    if (isTRUE(iqr_all > 0 && spread > iqr_all)) {
      transitivity_uneven <- TRUE; transitivity_uneven_modifier <- mod
      transitivity_uneven_detail <- sprintf("design medians ranged %.3g to %.3g, exceeding the overall IQR of %.3g", min(meds), max(meds), iqr_all)
      break
    }
  }
}

# -------------------------------------------------------------------- funnel
funnel_order <- order_trts
funnel_res <- run_funnel_analysis(nm, order = funnel_order, min_points = 10)
if (!isTRUE(funnel_res$skipped)) {
  funnel_res$asymmetry_word <- if (funnel_res$egger$p < 0.05) "clear" else "no clear"
}

# =============================================================== figures =====
figures_failed <- character(0)
floor_bytes <- 5000

fg1 <- fig_network_graph(P('figures', paste0(prefix, '_network_graph.png')), nm,
  labels = label_fn(trts), col = 'grey60', lwd = 2, lwd.min = 0.6,
  ## points = TRUE is required for the node circles to be drawn at all
  ## (col.points alone draws nothing -- 2026-08-22 figure audit); node area
  ## scales with the number of trials involving each treatment, the
  ## convention in published network plots.
  points = TRUE, col.points = '#00798c', bg.points = '#00798c',
  cex.points = 1.5 + 4 * sqrt(nm$k.trts[trts] / max(nm$k.trts)),
  offset = 0.03, cex = 1.1)
if (!fg1$ok || fg1$bytes < floor_bytes) figures_failed <- c(figures_failed, "network_graph")

fg2 <- fig_forest_vs_reference(P('figures', paste0(prefix, '_forest_vs_reference.png')), nm,
  sortvar = -pscore_primary[trts], smlab = sprintf('%s (95%% CI) vs %s', effect_label, label_fn(reference)),
  labels = label_fn(trts),
  # D5: side labels follow --small-values (desirable: effects < null, i.e. left, favour the intervention).
  label.left = if (identical(small_values, "undesirable")) sprintf('Favours %s', label_fn(reference)) else 'Favours intervention',
  label.right = if (identical(small_values, "undesirable")) 'Favours intervention' else sprintf('Favours %s', label_fn(reference)))
if (!fg2$ok || fg2$bytes < floor_bytes) figures_failed <- c(figures_failed, "forest_vs_reference")

rank_labels <- label_fn(trts); names(rank_labels) <- trts
fg3 <- fig_rankogram(P('figures', paste0(prefix, '_rankogram.png')), rk$rankogram, labels = rank_labels)
if (!fg3$ok || fg3$bytes < floor_bytes) figures_failed <- c(figures_failed, "rankogram")

fg4 <- NULL
if (!isTRUE(decomp$is_star_network)) {
  fg4 <- fig_net_heat(P('figures', paste0(prefix, '_net_heat.png')), nm,
    random = (primary_model == 'random'), labels = rank_labels)
  if (!fg4$ok || fg4$bytes < floor_bytes) figures_failed <- c(figures_failed, "net_heat")
}

fg5 <- NULL
if (!isTRUE(funnel_res$skipped)) {
  fg5 <- fig_funnel(P("figures", paste0(prefix, "_funnel_comparison_adjusted.png")), nm, order = funnel_order)
  if (!fg5$ok || fg5$bytes < floor_bytes) figures_failed <- c(figures_failed, "funnel_comparison_adjusted")
}

fg6 <- NULL
if (length(continuous_modifiers) && !is.null(transitivity_long)) {
  # Both axes must be reader-facing: design is relabelled the same way
  # study_characteristics/transitivity are (NM-16 -- raw "acar:sulf"-style
  # codes were reaching the y-axis ticks); modifier is relabelled via
  # --modifier-labels the same way the table header above is.
  transitivity_long_disp <- transitivity_long
  transitivity_long_disp$design <- relabel_design_string(transitivity_long$design, nm$sep.trts, label_fn)
  transitivity_long_disp$modifier <- if(ms_content_p1_active()) vapply(transitivity_long$modifier,ms_content_label,character(1)) else modifier_label_fn(transitivity_long$modifier)
  continuous_modifiers_disp <- if(ms_content_p1_active()) vapply(continuous_modifiers,ms_content_label,character(1)) else modifier_label_fn(continuous_modifiers)
  fg6 <- fig_transitivity_boxplots(P("figures", paste0(prefix, "_transitivity_boxplots.png")), transitivity_long_disp, continuous_modifiers_disp)
  if (!isTRUE(fg6$skipped) && (!fg6$ok || fg6$bytes < floor_bytes)) figures_failed <- c(figures_failed, "transitivity_boxplots")
}

# model_comparison forest (via _shared/forest.R, preset="multi-method") --
# condition: --model both (P2 sec 12.2/12.6). Built from the SAME nm object's
# TE.common/TE.random columns -- never a second fit.
fg7 <- NULL
if (identical(model_opt, "both")) {
  et_mc <- NULL
  for (t in setdiff(trts, reference)) {
    et_mc <- add_effect_rows(et_mc, term = label_fn(t), analysis_id = "model_comparison",
                             effect_type = effect_type_for_schema,
                             estimate = to_display(nm$TE.random[t, reference]), ci_low = to_display(nm$lower.random[t, reference]),
                             ci_high = to_display(nm$upper.random[t, reference]), n_unweighted = nm$k, weighted = FALSE,
                             notes = "Random effects", validate = FALSE)
    et_mc <- add_effect_rows(et_mc, term = label_fn(t), analysis_id = "model_comparison",
                             effect_type = effect_type_for_schema,
                             estimate = to_display(nm$TE.common[t, reference]), ci_low = to_display(nm$lower.common[t, reference]),
                             ci_high = to_display(nm$upper.common[t, reference]), n_unweighted = nm$k, weighted = FALSE,
                             notes = "Common effect", validate = FALSE)
  }
  et_mc$panel <- ifelse(et_mc$notes == "Random effects", "Random effects", "Common effect")
  fplot <- tryCatch(forest_plot(et_mc, preset = 'multi-method', ratio = (sm %in% NMA_RATIO_SM),
    effect_label = sprintf('%s (95%% CI)', effect_label),
    xlab = if(ms_content_p1_active()) sprintf('%s (95%% CI) versus %s',effect_label,label_fn(reference)) else sprintf('%s (95%% CI); dashed line = null', effect_label),
    legend_name = 'Model', legend_position = 'bottom', base_size = 9,
    footnote = 'N = number of studies. CI = confidence interval. The dashed vertical line marks the null/reference value.',
    title = sprintf('Common- vs random-effects estimates versus %s', label_fn(reference))),
    error = function(e) { msg('[warn] model-comparison figure skipped: %s', conditionMessage(e)); NULL })
if (!is.null(fplot)) {
    fp7 <- P("figures", paste0(prefix, "_model_comparison_forest.png"))
    tryCatch(if(ms_content_p1_active()) save_forest(fplot,fp7) else
      ggplot2::ggsave(fp7,plot=fplot$plot,width=fplot$width_in,height=fplot$height_in,
        dpi=300,limitsize=FALSE,bg='white'),
      error = function(e) msg('[warn] white-background forest export failed: %s', conditionMessage(e)))
    # ggsave() receives bg='white' so the grid forest has no transparent alpha.
    fg7 <- list(ok = file.exists(fp7) && file.info(fp7)$size > 0, bytes = if (file.exists(fp7)) file.info(fp7)$size else 0)
    if (!isTRUE(fg7$ok) || fg7$bytes < floor_bytes) figures_failed <- c(figures_failed, "model_comparison_forest")
  }
}

# NM-21's own message claims "no stray Rplots.pdf" as part of its all-clear
# text, but nothing before this point ever actually checked for one -- the
# CLI's own qc-guardrails.md documents run_nma.R as the enforcement site,
# and tests/run_smoke_test.R only ever checks it from the OUTSIDE (its own
# assertions, never this script). .nma_pdf_guard() (nma_core.R) prevents the
# device-count landmine that CREATES a stray Rplots.pdf; this is the
# separate check that one was not nonetheless left behind by some other
# grob-measuring call (caught in module testing: figures_failed was
# populated exclusively from per-figure byte-size checks).
if (file.exists("Rplots.pdf")) figures_failed <- c(figures_failed, "stray_Rplots.pdf_in_launch_dir")
if (file.exists(P("Rplots.pdf"))) figures_failed <- c(figures_failed, "stray_Rplots.pdf_in_outdir")

## figure legends (P2 sec 11.4) -- registered in nma_report.R but, before this
## block, never actually filled anywhere: every legend template existed only
## as dead code, exactly the pre-mortem class "legends/templates describing
## content the figure does not contain" (caught in module testing: worse than
## a mismatch, there were no legends being produced at all). Each legend
## below is gated on the SAME condition that produced its figure, so a
## legend can never describe a figure this run did not actually draw.
fig_n <- 0
legend_lines <- c("# Figure legends", "")
next_fig <- function() { fig_n <<- fig_n + 1; as.character(fig_n) }
legend_lines <- c(legend_lines, fill("nma.legend.netgraph", list(n = next_fig())), "")
legend_lines <- c(legend_lines, fill("nma.legend.forest", list(
  # the legend names the PRIMARY model (was hard-coded "Random-effects")
  n = next_fig(), model_word_cap = if (identical(primary_model, "common")) "Common" else "Random",
  reference_label = label_fn(reference), effect_label = effect_label,
  direction_phrase = if (sm %in% NMA_RATIO_SM) paste(dir_word, "1") else paste(dir_word, "0"))), "")
legend_lines <- c(legend_lines, fill("nma.legend.rankogram", list(n = next_fig())), "")
if (!isTRUE(decomp$is_star_network)) {
  legend_lines <- c(legend_lines, fill("nma.legend.netheat", list(n = next_fig(), model_word = primary_model)), "")
}
if (!isTRUE(funnel_res$skipped)) {
  legend_lines <- c(legend_lines, fill("nma.legend.funnel", list(n = next_fig(), order_rationale = order_rationale)), "")
}
if (!is.null(fg6) && !isTRUE(fg6$skipped)) {
  # ONE legend for the ONE combined boxplot figure (all continuous modifiers
  # share a single PNG, one panel each) -- a per-modifier loop here used to
  # emit three legends (Figures 6/7/8) for that one file, and the figure
  # actually produced two positions later (model_comparison_forest.png) had
  # no legend template filled at all (caught in module testing).
  legend_lines <- c(legend_lines, fill("nma.legend.transitivity", list(n = next_fig(), modifier_list = modifier_label_fn(continuous_modifiers))), "")
}
if (!is.null(fg7)) {
  legend_lines <- c(legend_lines, fill("nma.legend.model_comparison", list(
    n = next_fig(), reference_label = label_fn(reference), effect_label = effect_label,
    direction_phrase = if (sm %in% NMA_RATIO_SM) paste(dir_word, "1") else paste(dir_word, "0"))), "")
}
writeLines(enc2utf8(legend_lines), P("draft", paste0(prefix, "_figure_legends.md")), useBytes = TRUE)

# =============================================================== tables ======

## study_characteristics. nm$design (e.g. "acar:metf:plac") is raw treatment
## codes joined by sep.trts. The .md gets a relabelled display copy and, when
## --study-meta is supplied, the available participant count, modifiers, and
## risk-of-bias field. The .csv keeps raw analysis column names (NM-16).
study_tbl <- data.frame(study = nm$studies, stringsAsFactors = FALSE)
study_tbl$design <- vapply(nm$studies, function(s) unique(nm$design[nm$studies == s])[1], character(1))
if (!is.null(study_meta)) {
  requested_meta <- unique(c(opt[["study-n-col"]], modifiers,
                             intersect(c("rob", "risk_of_bias", "risk_of_bias_assessment"), names(study_meta))))
  requested_meta <- requested_meta[!is.na(requested_meta) & nzchar(requested_meta) & requested_meta %in% names(study_meta)]
  for (col in requested_meta) study_tbl[[col]] <- study_meta[[col]][match(study_tbl$study, study_meta$studlab)]
}
if (length(continuity_corrected_studies)) {
  study_tbl$continuity_corrected <- study_tbl$study %in% continuity_corrected_studies
}
study_tbl_disp <- study_tbl
study_tbl_disp$design <- relabel_design_string(study_tbl$design, nm$sep.trts, label_fn)
names(study_tbl_disp)[names(study_tbl_disp) == "study"] <- "Study"
names(study_tbl_disp)[names(study_tbl_disp) == "design"] <- "Design"
study_n_col <- opt[["study-n-col"]]
if (!is.null(study_n_col) && study_n_col %in% names(study_tbl)) {
  names(study_tbl_disp)[names(study_tbl_disp) == study_n_col] <- "No. of participants"
}
risk_of_bias_columns <- intersect(c("rob", "risk_of_bias", "risk_of_bias_assessment"), names(study_tbl))
for (mod in setdiff(modifiers[modifiers %in% names(study_tbl)], risk_of_bias_columns)) {
  names(study_tbl_disp)[names(study_tbl_disp) == mod] <- modifier_label_fn(mod)
}
for (rob_col in risk_of_bias_columns) {
  names(study_tbl_disp)[names(study_tbl_disp) == rob_col] <- "Risk of bias"
}
render_md_table(study_tbl_disp, title = "Table 1. Characteristics of included trials",
                footnote = c(if (!is.null(study_meta)) "Study-level metadata supplied with --study-meta are shown where available." else NULL,
                             if (length(continuity_corrected_studies)) sprintf("%d/%d trials received a continuity correction of 0.5 (only-zero-cell rule).", length(continuity_corrected_studies), nrow(study_tbl)) else NULL),
                path = P("tables", paste0(prefix, "_study_characteristics.md")))
utils::write.csv(study_tbl, P("tables", paste0(prefix, "_study_characteristics.csv")), row.names = FALSE)

## network_estimates (vs reference). Table shell per P2 sec 11.3: Intervention
## | Trials contributing (direct) | effect (95% CI) | P value | 95% PI | P-score.
## `notes` on the effect_table (.csv only) keeps the RAW reference code, per
## the _shared schema convention (term/notes are machine columns); the
## reader-facing .md is built from a SEPARATE display data.frame that never
## touches et$notes, so a raw code cannot leak into it (NM-16) -- an earlier
## version of this table put a hand-built notes string straight into the
## rendered .md and leaked "vs plac" into reader-facing text even with
## --labels supplied (caught in module testing).
et <- new_effect_table()
primary_rows <- list()
pi_lo_vec <- c(); pi_hi_vec <- c(); k_direct_vec <- c()
for (t in setdiff(trts, reference)) {
  est <- to_display(TE_primary[t, reference]); lo <- to_display(lower_primary[t, reference]); hi <- to_display(upper_primary[t, reference])
  pi_lo <- if (prediction_on) to_display(nm$lower.predict[t, reference]) else NA_real_
  pi_hi <- if (prediction_on) to_display(nm$upper.predict[t, reference]) else NA_real_
  k_direct_t <- n_direct_trials(t, reference)
  et <- add_effect_rows(et, term = t, analysis_id = sprintf("nma_%s_vs_reference", primary_model),
                        effect_type = effect_type_for_schema, estimate = est, ci_low = lo, ci_high = hi,
                        p_value = pval_primary[t, reference], n_unweighted = nm$k,
                        notes = sprintf("network estimate vs %s; P-score %.4f; tau2 %.4f; 95%% PI %s to %s",
                                       reference, pscore_primary[[t]], nm$tau2 %||% NA_real_,
                                       if (is.na(pi_lo)) "NA" else sprintf("%.3f", pi_lo), if (is.na(pi_hi)) "NA" else sprintf("%.3f", pi_hi)))
  primary_rows[[length(primary_rows) + 1]] <- list(label = label_fn(t), estimate = est, ci_low = lo, ci_high = hi)
  pi_lo_vec <- c(pi_lo_vec, pi_lo); pi_hi_vec <- c(pi_hi_vec, pi_hi); k_direct_vec <- c(k_direct_vec, k_direct_t)
}
net_tbl_disp <- data.frame(
  Intervention = label_fn(et$term), `Trials contributing (direct)` = k_direct_vec,
  check.names = FALSE, stringsAsFactors = FALSE)
net_tbl_disp[[sprintf("%s (95%% CI)", effect_label)]] <- format_ci(et$estimate, et$ci_low, et$ci_high, digits = 3)
net_tbl_disp[["P value"]] <- fmt_p_vec(et$p_value)
net_tbl_disp[["95% prediction interval"]] <- if (prediction_on) {
  ifelse(is.na(pi_lo_vec) | is.na(pi_hi_vec), "--", sprintf("%.3f to %.3f", pi_lo_vec, pi_hi_vec))
} else "--"
net_tbl_disp[["P-score"]] <- sprintf("%.4f", pscore_primary[et$term])
net_estimates_footnote <- c(fill("nma.table.network_estimates_footnote", list(
                                model_word = primary_model, reference_label = label_fn(reference),
                                prediction_sentence = if (prediction_on) {
                                  if (identical(primary_model, "common")) "The 95% prediction interval is a random-effects quantity (netmeta computes it from the random-effects model and its tau-squared) and is shown for reference only. " else "The 95% prediction interval gives the range of effects expected in a future comparable trial. "
                                } else "")),
                            "\"Trials contributing (direct)\" counts every head-to-head trial for that comparison, including comparisons with no indirect (network) route to compare it against; only comparisons with BOTH direct and indirect evidence are splittable and appear in the node-split table (if produced for this run).")
render_md_table(net_tbl_disp, title = sprintf("Table 2. Network estimates versus %s (%s effects)", label_fn(reference), primary_model),
                footnote = net_estimates_footnote,
                path = P("tables", paste0(prefix, "_network_estimates.md")))
ms_flow_effects(et, length(unique(dat$studlab)), "unique studies (not comparison rows or participants)")
utils::write.csv(et, P("tables", paste0(prefix, "_network_estimates.csv")), row.names = FALSE)

## league_table
league_display_df <- as.data.frame(league_display, stringsAsFactors = FALSE, check.names = FALSE)
league_display_df <- cbind(data.frame(" " = rownames(league_display_df), check.names = FALSE), league_display_df)
# Only the clause relevant to THIS run's --sm (a reader never sees the
# ratio-scale rule on an MD/SMD run or vice versa); and the "see Table 4"
# cross-reference is dropped entirely when no node-split table is produced
# for this run (e.g. a star network) rather than pointing at a file that
# does not exist (caught in module testing).
effect_direction_sentence <- if (sm %in% NMA_RATIO_SM) {
  sprintf("Values %s 1 (%s) favour the row treatment.", dir_word, sm)
} else {
  sprintf("Values %s 0 (%s) favour the row treatment.", dir_word, sm)
}
has_node_split_table <- !is.null(node_split$table) && nrow(node_split$table) > 0
league_footnote <- if (has_node_split_table) {
  fill("nma.table.league_footnote", list(model_word = primary_model, effect_direction_sentence = effect_direction_sentence, nodesplit_table_no = "4"))
} else {
  fill("nma.table.league_footnote_no_nodesplit", list(model_word = primary_model, effect_direction_sentence = effect_direction_sentence))
}
render_md_table(league_display_df, title = sprintf("Table 3. League table (%s effects, network estimates, ordered by %s)", primary_model, league_order_opt),
                footnote = league_footnote,
                path = P("tables", paste0(prefix, "_league_table.md")))
league_csv <- as.data.frame(league$TE, check.names = FALSE); league_csv <- cbind(treatment = rownames(league_csv), league_csv)
utils::write.csv(league_csv, P("tables", paste0(prefix, "_league_table.csv")), row.names = FALSE)

## ranking. The manuscript table uses the conventional frequentist P-score
## alone; simulation-based SUCRA is retained in a clearly supplementary table.
rank_tbl <- data.frame(Intervention = label_fn(trts),
                       `P-score` = sprintf("%.4f", pscore_primary[trts]), check.names = FALSE, stringsAsFactors = FALSE)
rank_tbl <- rank_tbl[order(-pscore_primary[trts]), ]
render_md_table(rank_tbl, title = sprintf("Table 5. Treatment ranking (%s-effects P-score)", primary_model),
                footnote = "P-scores are the primary frequentist ranking metric and do not constitute a test of superiority. See the mandatory ranking-caution sentence in draft/results.md. Simulation-based SUCRA values are provided separately in Supplementary Table S1.",
                path = P("tables", paste0(prefix, "_ranking.md")))
utils::write.csv(rank_tbl, P("tables", paste0(prefix, "_ranking.csv")), row.names = FALSE)
rank_supp_tbl <- data.frame(Intervention = label_fn(trts), `P-score` = sprintf("%.4f", pscore_primary[trts]),
                            SUCRA = sprintf("%.4f", sucra_primary[trts]), check.names = FALSE, stringsAsFactors = FALSE)
rank_supp_tbl <- rank_supp_tbl[order(-pscore_primary[trts]), ]
sucra_analytic <- identical(rk$sucra_method, "analytic_two_treatment")
render_md_table(rank_supp_tbl,
                title = if (sucra_analytic) sprintf("Supplementary Table S1. SUCRA values (%s-effects model; two-treatment network, closed form)", primary_model)
                        else sprintf("Supplementary Table S1. Simulation-based SUCRA values (%s-effects model; nsim=%d, seed=%d)", primary_model, nsim, seed),
                footnote = paste0("SUCRA is supplementary to the P-score manuscript ranking table. Both measures describe ranking probabilities and do not establish superiority.",
                                  if (sucra_analytic) " With exactly two treatments the rank distribution is determined by the single contrast, so SUCRA equals the probability of ranking first and coincides with the P-score; no simulation was needed." else ""),
                path = P("tables", paste0(prefix, "_ranking_supplement.md")))
utils::write.csv(rank_supp_tbl, P("tables", paste0(prefix, "_ranking_supplement.csv")), row.names = FALSE)

## node_split (conditional: has splittable comparisons)
if (!is.null(node_split$table) && nrow(node_split$table) > 0) {
  ns_disp <- node_split$table
  cmp <- split_comparison(ns_disp$comparison, nm$sep.trts)
  ns_disp$Comparison <- sprintf("%s vs %s", label_fn(cmp$treat1), label_fn(cmp$treat2))
  ns_disp2 <- data.frame(
    Comparison = ns_disp$Comparison, `Trials (direct)` = ns_disp$k,
    `Direct evidence proportion` = sprintf("%.0f%%", 100 * ns_disp$prop_direct),
    `Network estimate (95% CI)` = format_ci(to_display(ns_disp$network_TE), to_display(ns_disp$network_lower), to_display(ns_disp$network_upper), digits = 3),
    `Direct estimate (95% CI)` = format_ci(to_display(ns_disp$direct_TE), to_display(ns_disp$direct_lower), to_display(ns_disp$direct_upper), digits = 3),
    `Indirect estimate (95% CI)` = format_ci(to_display(ns_disp$indirect_TE), to_display(ns_disp$indirect_lower), to_display(ns_disp$indirect_upper), digits = 3),
    Difference = sprintf("%.3f", ns_disp$diff), `P value` = fmt_p_vec(ns_disp$diff_p),
    check.names = FALSE, stringsAsFactors = FALSE)
  render_md_table(ns_disp2, title = sprintf("Table 4. Direct versus indirect evidence (node-splitting, %s, %s effects)", node_split$method, primary_model),
                  path = P("tables", paste0(prefix, "_node_split.md")))
  utils::write.csv(node_split$table, P("tables", paste0(prefix, "_node_split.csv")), row.names = FALSE)
}

## inconsistency_decomposition. Q.het.design/Q.inc.detach's "design" column
## is raw treatment codes (nm$sep.trts-joined); relabel for the .md, keep raw
## in the .csv (NM-16, same pattern as study_characteristics above).
if (isTRUE(decomp$not_decomposable)) {
  inc_lines <- c("**Table 6. Q decomposition (Total / Within designs / Between designs)**", "",
                 sprintf("Not evaluable: %s. Within-trial heterogeneity for the single comparison is summarised by the network Q statistic (Q = %.2f, df = %d) in the structural checks.",
                         decomp$not_decomposable_reason, nm$Q, nm$df.Q))
} else {
  qdecomp_disp <- data.frame(level = rownames(decomp$Q_decomp), Q = sprintf("%.2f", decomp$Q_decomp$Q),
                             df = decomp$Q_decomp$df, `P value` = fmt_p_vec(decomp$Q_decomp$pval), check.names = FALSE, stringsAsFactors = FALSE)
  q_het_disp <- decomp$Q_het_design; q_het_disp$design <- relabel_design_string(q_het_disp$design, nm$sep.trts, label_fn)
  q_inc_disp <- decomp$Q_inc_detach; q_inc_disp$design <- relabel_design_string(q_inc_disp$design, nm$sep.trts, label_fn)
  # D3: this decomposition (and 6b/6c) is the common-effects one; the global
  # test in the Results follows the primary model, so say which is which.
  inc_lines <- render_md_table(qdecomp_disp, title = "Table 6a. Q decomposition (Total / Within designs / Between designs; common-effects)",
                               footnote = sprintf("Tables 6a-6c are common-effects quantities. The global inconsistency test quoted in the Results is the design-by-treatment interaction test under the %s-effects model: Q = %.2f, df = %d, %s.",
                                                  decomp$global_model, decomp$Q_global, decomp$df_global, fmt_p(decomp$p_global)))
  inc_lines <- c(inc_lines, "", render_md_table(q_het_disp, title = "Table 6b. Within-design heterogeneity by design"))
  inc_lines <- c(inc_lines, "", render_md_table(q_inc_disp, title = "Table 6c. Inconsistency after detaching each design (Q.inc.detach)"))
}
writeLines(enc2utf8(inc_lines), P("tables", paste0(prefix, "_inconsistency_decomposition.md")), useBytes = TRUE)
utils::write.csv(decomp$Q_decomp, P("tables", paste0(prefix, "_inconsistency_decomposition.csv")), row.names = FALSE)

## transitivity. "comparison" column is a design label (raw codes); relabel
## for the .md, keep raw in the .csv (NM-16).
transitivity_tbl_disp <- transitivity_tbl
transitivity_tbl_disp$comparison <- relabel_design_string(transitivity_tbl$comparison, nm$sep.trts, label_fn)
mod_cols <- match(modifiers, names(transitivity_tbl_disp))
names(transitivity_tbl_disp)[mod_cols[!is.na(mod_cols)]] <- modifier_label_fn(modifiers[!is.na(mod_cols)])
render_md_table(transitivity_tbl_disp, title = "Table 7. Distribution of potential effect modifiers across direct comparisons",
                footnote = fill("nma.table.transitivity_footnote", list()),
                path = P("tables", paste0(prefix, "_transitivity.md")))
utils::write.csv(transitivity_tbl, P("tables", paste0(prefix, "_transitivity.csv")), row.names = FALSE)
if (!is.null(transitivity_long)) {
  utils::write.csv(transitivity_long, P("tables", paste0(prefix, "_transitivity_by_modifier.csv")), row.names = FALSE)
}

## model_comparison (conditional: --model both)
if (identical(model_opt, "both")) {
  mc_tbl <- data.frame(Intervention = label_fn(setdiff(trts, reference)),
                       `Common (95% CI)` = format_ci(to_display(nm$TE.common[setdiff(trts, reference), reference]),
                                                     to_display(nm$lower.common[setdiff(trts, reference), reference]),
                                                     to_display(nm$upper.common[setdiff(trts, reference), reference]), digits = 3),
                       `Random (95% CI)` = format_ci(to_display(nm$TE.random[setdiff(trts, reference), reference]),
                                                     to_display(nm$lower.random[setdiff(trts, reference), reference]),
                                                     to_display(nm$upper.random[setdiff(trts, reference), reference]), digits = 3),
                       `P-score (common)` = sprintf("%.4f", rk$pscore_common[setdiff(trts, reference)]),
                       `P-score (random)` = sprintf("%.4f", rk$pscore_random[setdiff(trts, reference)]),
                       check.names = FALSE, stringsAsFactors = FALSE)
  render_md_table(mc_tbl, title = sprintf("Table 8. Common- vs random-effects model comparison, versus %s", label_fn(reference)),
                  footnote = if (ranking_order_differs) sprintf("The treatment ranking differs between models (e.g. %s swap places); only the random-effects ranking is used in draft/results.md (NM-11).", ranking_order_swap_example) else "The two models agreed on treatment ranking.",
                  path = P("tables", paste0(prefix, "_model_comparison.md")))
  utils::write.csv(mc_tbl, P("tables", paste0(prefix, "_model_comparison.csv")), row.names = FALSE)
}

## small_study_effects (conditional: n_points >= 10)
if (!isTRUE(funnel_res$skipped)) {
  ss_tbl <- data.frame(Test = c("Egger", "Begg", "Thompson"),
                       Statistic = sprintf("%.4f", c(funnel_res$egger$statistic, funnel_res$begg$statistic, funnel_res$thompson$statistic)),
                       `P value` = fmt_p_vec(c(funnel_res$egger$p, funnel_res$begg$p, funnel_res$thompson$p)),
                       check.names = FALSE, stringsAsFactors = FALSE)
  render_md_table(ss_tbl, title = sprintf("Table 9. Small-study effects (comparison-adjusted, n=%d study-comparisons)", funnel_res$n_points),
                  footnote = "All three tests are applied to the comparison-adjusted estimates (TE.adj = TE - TE.direct), recomputed via metagen()+metabias() because funnel.netmeta() draws these tests but does not return them (P2 sec 8.2). Egger is the primary test.",
                  path = P("tables", paste0(prefix, "_small_study_effects.md")))
  utils::write.csv(ss_tbl, P("tables", paste0(prefix, "_small_study_effects.csv")), row.names = FALSE)
}

# ============================================================= draft prose ===
i2 <- nm$I2; i2_lo <- nm$lower.I2; i2_hi <- nm$upper.I2
ranking_sorted <- sort(pscore_primary, decreasing = TRUE)
top <- names(ranking_sorted)[1]; second <- names(ranking_sorted)[2]
# A two-treatment network has no third-ranked intervention (D-NM-1 follow-up):
# the Results template then switches to its two-treatment variant.
third <- if (length(ranking_sorted) >= 3) names(ranking_sorted)[3] else NA_character_
top_vs_second_est <- to_display(TE_primary[top, second]); top_vs_second_lo <- to_display(lower_primary[top, second]); top_vs_second_hi <- to_display(upper_primary[top, second])
null_val <- if (sm %in% NMA_RATIO_SM) 1 else 0
overlap_clause <- if (top_vs_second_lo <= null_val && top_vs_second_hi >= null_val) "included the null value" else "excluded the null value"

# MUST select the comparisons whose CI excludes the null value for the
# Results narrative (or, when none do, the top three by P-score) -- never
# just the alphabetically-first non-reference treatment, which used to be
# the ENTIRE set of "primary" estimate sentences regardless of significance
# or rank (caught in module testing: Senn2013's own top-ranked treatment,
# Rosiglitazone, never got an estimate sentence because "Acarbose" sorts
# first among setdiff(trts, reference)).
sig_null <- if (sm %in% NMA_RATIO_SM) 1 else 0
sig_idx <- which(et$ci_low > sig_null | et$ci_high < sig_null)
primary_idx <- if (length(sig_idx)) sig_idx else utils::head(order(-pscore_primary[et$term]), min(3L, length(et$term)))

ctx <- list(
  n_treatments = n_treatments, effect_label = effect_label, input_format = format_,
  continuity_corrected_studies = continuity_corrected_studies, multiarm_flags = mflags,
  # n_multiarm is a TRIAL count (distinct studlab), never sum(mflags), which
  # is the larger COMPARISON count -- see n_multiarm_studies's own comment at
  # the fit site (P2 sec 10 landmine #1 applied one level further; caught in
  # module testing: "3 comparisons across 3 multi-arm trials" for a network
  # with exactly ONE multi-arm trial).
  n_multiarm = n_multiarm_studies, modifiers = modifier_label_fn(modifiers), node_split_method_label = node_split$method,
  order_rationale = order_rationale, r_version = paste(R.version$major, R.version$minor, sep = "."), netmeta_version = as.character(utils::packageVersion("netmeta")),
  k = nm$k, m = nm$m, d = nm$d, n_direct = NA_integer_, n_possible = NA_integer_,  # filled in below, after this list is built
  reference_label = label_fn(reference), primary_rows = primary_rows[primary_idx],
  tau2 = nm$tau2, i2 = i2, i2_lo = i2_lo, i2_hi = i2_hi,
  # Prediction-interval example sentence: the top-ranked NON-reference
  # treatment versus the reference (when the reference itself ranks first the
  # old code produced "A versus A was 0.000 to 0.000"), and only when the
  # primary model is random-effects -- the interval is a random-effects
  # quantity and would misdescribe a common-effects primary analysis.
  prediction_example = if (prediction_on && identical(primary_model, "random")) {
    pe_trt <- setdiff(names(ranking_sorted), reference)[1]
    if (is.na(pe_trt)) NULL else list(label = label_fn(pe_trt), pi_lo = to_display(nm$lower.predict[pe_trt, reference]), pi_hi = to_display(nm$upper.predict[pe_trt, reference]))
  } else NULL,
  model_primary = primary_model,
  is_star_network = decomp$is_star_network, consistency_conflict = conflict$conflict,
  consistency_scenario = conflict$scenario %||% NA_character_, n_local_sig = conflict$n_local_sig %||% 0L,
  global_model = decomp$global_model, tau_method = tau_method,
  q_global = decomp$Q_global, df_global = decomp$df_global, p_global = decomp$p_global,
  p_min_split = if (length(node_split_p)) min(node_split_p) else NA_real_, n_splittable = length(node_split_p),
  node_split_flagged = node_split_flagged, transitivity_uneven = transitivity_uneven,
  transitivity_uneven_modifier = modifier_label_fn(transitivity_uneven_modifier), transitivity_uneven_detail = transitivity_uneven_detail,
  transitivity_table_no = "7",
  ranking_top3 = list(top_label = label_fn(top), top_pscore = pscore_primary[[top]],
                      second_label = label_fn(second), second_pscore = pscore_primary[[second]],
                      third_label = if (is.na(third)) NULL else label_fn(third),
                      third_pscore = if (is.na(third)) NULL else pscore_primary[[third]],
                      top_vs_second_ci = sprintf("%.3f to %.3f", top_vs_second_lo, top_vs_second_hi), overlap_clause = overlap_clause),
  funnel = funnel_res
)
# n_direct/n_possible: computed after ctx is built (both derived from `dat`
# and `n_treatments`, already in scope) and folded back in below.
n_possible <- choose(n_treatments, 2)
# Order-invariant pair count: nrow(unique(dat[,c("treat1","treat2")])) counts
# ORDERED pairs, which happens to equal the number of distinct comparisons on
# Senn2013 (no dataset here carries both an A-B and a B-A row) but would
# over-count a dataset that does (caught in module testing).
pair_key <- apply(dat[, c("treat1", "treat2")], 1, function(r) paste(sort(r), collapse = "|"))
n_direct <- length(unique(pair_key))
ctx$n_direct <- n_direct; ctx$n_possible <- n_possible

methods_txt <- build_methods_draft(ctx)
results_txt <- build_results_draft(ctx)
limitations_txt <- build_limitations_draft(ctx)

if (.ms_cli_bool(opt[["debug-inject-ranking-violation"]])) {
  results_txt <- c(results_txt, "", sprintf("%s was the best treatment (P-score 0.99).", label_fn(top)))
}

writeLines(enc2utf8(methods_txt), P("draft", paste0(prefix, "_methods.md")), useBytes = TRUE)
writeLines(enc2utf8(results_txt), P("draft", paste0(prefix, "_results.md")), useBytes = TRUE)
writeLines(enc2utf8(limitations_txt), P("draft", paste0(prefix, "_limitations.md")), useBytes = TRUE)

# ================================================================== scans ====
draft_files <- list.files(P("draft"), pattern = "\\.md$", full.names = TRUE)
table_files <- list.files(P("tables"), pattern = "\\.md$", full.names = TRUE)
scan_targets <- c(draft_files, table_files)

ranking_hits <- ranking_language_scan(scan_targets)
p_hits <- p_format_scan(scan_targets)

# NM-16: a real scan of the text this run actually wrote, not merely "does
# every code have a --labels entry" (setdiff(trts, names(label_map)) cannot
# see a rendering bug that drops a label that DOES exist -- see raw_code_scan()
# in nma_core.R and qc-guardrails.md's NM-16 row for the correction history).
code_hits <- raw_code_scan(scan_targets, trts, label_fn)

league_asym_fail <- !isTRUE(league$symmetric_ok)

# =============================================================== QC assembly =
qc_ctx <- list(force = force, te_scale_suspect = te_scale$suspect, te_scale_median = te_scale$median, te_scale_min = te_scale$min,
              node_split_p = node_split_p, node_split_flagged_labels = node_split_flagged_labels,
              consistency_conflict = conflict$conflict, p_global = decomp$p_global,
              p_min_split = if (length(node_split_p)) min(node_split_p) else NA_real_, i2 = i2, tau2 = nm$tau2,
              ranking_scan_hits = ranking_hits, is_star_network = decomp$is_star_network,
              ranking_order_differs = ranking_order_differs, ranking_order_swap_example = ranking_order_swap_example,
              funnel_n_points = funnel_res$n_points, modifiers = modifier_label_fn(modifiers), raw_code_hits = code_hits,
              engine_sparse_fallback = engine_sparse_fallback, indirect_dominated_labels = indirect_dominated_labels,
              league_asym_fail = league_asym_fail, league_max_asym = max(league$max_asym, league$max_asym_ci),
              p_format_hits = p_hits, figures_failed = figures_failed, node_split_method = node_split$method,
              n_treatments = n_treatments, d = nm$d, sidde_reference_seconds = node_split$elapsed_sec)
qc <- build_qc(qc_ctx)
render_qc_md(qc, P("qc", paste0(prefix, "_qc.md")))
utils::write.csv(qc, P("qc", paste0(prefix, "_qc.csv")), row.names = FALSE)

## inconsistency.md (both levels + conflict verdict, NM-07)
inc_md <- c("# Consistency: global and local", "",
           sprintf("Global (design-by-treatment interaction, %s-effects): Q = %.2f, df = %d, %s", decomp$global_model, decomp$Q_global, decomp$df_global, fmt_p(decomp$p_global)),
           sprintf("Local (node-splitting, %s, %s-effects): %d splittable comparisons, smallest %s",
                   node_split$method, primary_model, length(node_split_p), if (length(node_split_p)) fmt_p(min(node_split_p)) else fmt_p(NA_real_)),
           "",
           if (isTRUE(decomp$is_star_network)) "Verdict: network has no closed loop; consistency is NOT EVALUABLE (not the same as consistent)."
           else if (isTRUE(conflict$conflict)) "Verdict: global and local assessments DISAGREE (NM-07); both are reported, neither overrides the other."
           else "Verdict: global and local assessments do not disagree in the qualifying (all-vs-none) sense.")
writeLines(enc2utf8(inc_md), P("qc", paste0(prefix, "_inconsistency.md")), useBytes = TRUE)

## network_checks.md
nc_md <- c("# Network / model structural checks", "",
          sprintf("netconnection: n.subnets = %d (must be 1)", fit$netconnection$n.subnets),
          sprintf("multiarm index length check: length(nm$multiarm)=%d == length(nm$studlab)=%d: %s", length(mflags), length(nm$studlab), length(mflags) == length(nm$studlab)),
          sprintf("df.Q hand-check: sum(narms-1)-(n-1) = %d, nm$df.Q = %d, match = %s", dfcheck$expected, dfcheck$actual, dfcheck$ok),
          sprintf("league table reflection: max|TE[i,j]+TE[j,i]| = %.3e, max|lower[i,j]+upper[j,i]| = %.3e", league$max_asym, league$max_asym_ci),
          sprintf("Q decomposition additivity: |Within + Between - Total| = %.3e", decomp$additivity_diff),
          sprintf("P-score hand-check vs netrank(): max abs diff = %.3e", pscore_hand_diff))
writeLines(enc2utf8(nc_md), P("qc", paste0(prefix, "_network_checks.md")), useBytes = TRUE)

## ranking_language_scan.md
rl_md <- c("# Ranking-language guardrail scan (NM-09)", "",
          if (nrow(ranking_hits)) paste(sprintf("- %s:%d [%s] \"%s\"", ranking_hits$file, ranking_hits$line, ranking_hits$pattern, ranking_hits$match), collapse = "\n")
          else "No hits.")
writeLines(enc2utf8(rl_md), P("qc", paste0(prefix, "_ranking_language_scan.md")), useBytes = TRUE)

# ============================================================ blocking gate ==
blocking_rows <- qc[qc$blocking, , drop = FALSE]
if (nrow(blocking_rows) && !force) {
  for (b in seq_len(nrow(blocking_rows))) msg("[BLOCKED] %s: %s", blocking_rows$id[b], blocking_rows$message[b])
  block_stub <- c("# Draft withheld", "",
                  "One or more high-severity QC guardrails triggered on this module's OWN output (not on the underlying data) and the draft was withheld:",
                  paste0("- ", blocking_rows$id, ": ", blocking_rows$message), "",
                  "Re-run with --force to proceed anyway (recorded in provenance/).")
  for (fn in c("methods", "results", "limitations")) writeLines(enc2utf8(block_stub), P("draft", paste0(prefix, "_", fn, ".md")))
  msg("[note] draft/*.md replaced with a block stub. See qc/%s_qc.md.", prefix)
} else if (nrow(blocking_rows) && force) {
  msg("[note] %d blocking QC row(s) present but --force given; draft left in place. Recorded in provenance/.", nrow(blocking_rows))
}

# ============================================================== provenance ===
prov_txt <- c("network-meta run provenance", "============================",
             sprintf("timestamp: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
             sprintf("R: %s", R.version.string),
             sprintf("netmeta: %s", as.character(utils::packageVersion("netmeta"))),
             sprintf("meta: %s", as.character(utils::packageVersion("meta"))),
             sprintf("engine: %s", engine), sprintf("sm: %s", sm), sprintf("model: %s (primary=%s)", model_opt, primary_model),
             sprintf("tau_method: %s", tau_method), sprintf("reference: %s", reference), sprintf("small_values: %s", small_values),
             sprintf("nsim: %d", nsim), sprintf("seed: %d", as.integer(seed)),
             sprintf("node_split: %s (%.2fs)", node_split$method, node_split$elapsed_sec),
             sprintf("sep.trts (actual): %s", nm$sep.trts),
             sprintf("league_order: %s", league_order_opt), sprintf("force: %s", force),
             sprintf("blocking_qc_rows: %s", paste(blocking_rows$id, collapse = ",")),
             sprintf("model_spec_hash: %s", digest_spec <- paste(sm, model_opt, tau_method, reference, small_values, sep = "|")))
writeLines(enc2utf8(prov_txt), P("provenance", "session_info.txt"), useBytes = TRUE)

spec_used <- list(data = opt[["data"]], format = format_, sm = sm, model = model_opt, reference = reference,
                  small_values = small_values, order = order_trts, order_rationale = order_rationale,
                  modifiers = modifiers, nsim = nsim, seed = as.integer(seed), node_split = node_split$method,
                  prediction = prediction_on, tau_method = tau_method, engine = engine, league_order = league_order_opt,
                  sep_trts_actual = nm$sep.trts)
if (requireNamespace("yaml", quietly = TRUE)) {
  yaml::write_yaml(spec_used, P("provenance", "spec_used.yaml"))
}

# ============================================================= results.json =
# SKILL.md's own promise ("every number ... traceable back to this file",
# MUST #25) was not previously kept: the treatment-effect estimates/CIs/P
# values/prediction intervals, node-split rows, and Egger/Begg/Thompson
# statistics all quoted in draft/*.md and tables/*.md were absent from this
# JSON (caught in module testing). vs_reference/node_split/
# small_study_effects below are built from the SAME et/node_split$table/
# funnel_res objects the tables and draft prose already used -- never a
# second computation of the same numbers.
vs_reference <- stats::setNames(
  lapply(seq_along(et$term), function(i) list(
    estimate = et$estimate[i], ci_low = et$ci_low[i], ci_high = et$ci_high[i],
    p_value = et$p_value[i], pi_lower = pi_lo_vec[i], pi_upper = pi_hi_vec[i],
    k_direct = k_direct_vec[i])),
  et$term)

results_list <- list(
  k = nm$k, m = nm$m, n_treatments = nm$n, d = nm$d, tau2 = nm$tau2, I2 = nm$I2,
  lower_I2 = nm$lower.I2, upper_I2 = nm$upper.I2, Q = nm$Q, df_Q = nm$df.Q,
  Q_global_inconsistency = decomp$Q_global, df_global_inconsistency = decomp$df_global, p_global_inconsistency = decomp$p_global,
  is_star_network = decomp$is_star_network, consistency_conflict = conflict$conflict,
  n_splittable = length(node_split_p), n_flagged_node_split = length(node_split_flagged_labels),
  reference = reference, small_values = small_values, model_primary = primary_model,
  pscore = as.list(pscore_primary), sucra = as.list(sucra_primary), sucra_method = rk$sucra_method,
  league_max_asymmetry = league$max_asym, funnel_n_points = funnel_res$n_points,
  funnel_skipped = isTRUE(funnel_res$skipped),
  vs_reference = vs_reference,
  node_split = if (!is.null(node_split$table)) node_split$table else NULL,
  small_study_effects = if (!isTRUE(funnel_res$skipped)) list(
    egger = list(statistic = funnel_res$egger$statistic, p = funnel_res$egger$p),
    begg = list(statistic = funnel_res$begg$statistic, p = funnel_res$begg$p),
    thompson = list(statistic = funnel_res$thompson$statistic, p = funnel_res$thompson$p)
  ) else NULL,
  qc_blocking = blocking_rows$id, seed = as.integer(seed), nsim = nsim,
  r_version = R.version.string, netmeta_version = as.character(utils::packageVersion("netmeta"))
)
if (requireNamespace("jsonlite", quietly = TRUE)) {
  writeLines(jsonlite::toJSON(results_list, auto_unbox = TRUE, null = "null", digits = 6),
            P(paste0(prefix, "_results.json")))
} else {
  dput_out <- P(paste0(prefix, "_results.json.txt"))
  cat(capture.output(dput(results_list)), file = dput_out, sep = "\n")
}

msg("[ok] network-meta run complete. See %s/qc/%s_qc.md", outdir, prefix)

ms_content_finish()

#!/usr/bin/env Rscript
# run_hce.R -- one command for hierarchical composite endpoints
# (medstat / hierarchical-endpoints skill).
#
# Three routes, one per --analysis value:
#   win-ratio   generalized pairwise comparison down a declared hierarchy;
#               win ratio, win odds and net benefit are ALWAYS all computed
#   door        desirability of outcome ranking; a probability, not a ratio
#   days-free   days alive and free of an intervention, by median difference
#               or by proportional-odds regression
#
# Contract: acceptance/exemplars/hierarchical-endpoints/PACK.md (frozen S1).
# Scope ruling: the denominator here is a PAIR, not person-time. A win ratio is
# not a hazard ratio, must not be restated as a risk reduction, and must not
# share a forest plot with hazard ratios.
#
# Run with --help for the full option list. ASCII only on purpose.

suppressWarnings(suppressPackageStartupMessages({
  here <- tryCatch({
    a <- commandArgs(trailingOnly = FALSE)
    f <- sub("^--file=", "", a[grep("^--file=", a)])
    if (length(f)) dirname(normalizePath(f)) else getwd()
  }, error = function(e) getwd())
  shared <- normalizePath(file.path(here, "..", "..", "_shared", "scripts"), mustWork = TRUE)
  source(file.path(shared, "run_record.R"))
  source(file.path(shared, "effect_table.R"))
  source(file.path(shared, "render_md.R"))
  source(file.path(here, "hce_core.R"))
  source(file.path(here, "hce_qc.R"))
  source(file.path(here, "hce_plot.R"))
  source(file.path(here, "hce_report.R"))
}))

msg <- function(...) cat(sprintf(...), "\n", sep = "")

USAGE <- "
Hierarchical composite endpoints (medstat / hierarchical-endpoints)

Required
  --analysis WORD          win-ratio | door | days-free   (default win-ratio)
  --input PATH             input CSV
  --outdir PATH            output directory
  --prefix STEM            artifact stem, [A-Za-z0-9][A-Za-z0-9._-]*
  --labels PATH            label map (.yaml/.yml/.json/.csv with key,label). Mandatory:
                           it must name both trial arms and every outcome category
                           that reaches a reader.

Trial arms (participant-level input)
  --arm-col NAME           the randomised-group column
  --treat-level VALUE      the value of --arm-col that is the treatment group
  --control-level VALUE    the value of --arm-col that is the control group
  --id-col NAME            participant identifier; checked to be unique and complete,
                           recorded in provenance, never printed in a reader-facing artifact

Common
  --spec PATH              module-local YAML with an 'hierarchical_endpoints:' block; CLI wins
  --format WORD            participant | counts   (default participant)
  --confidence-level P     default 0.95
  --seed N                 required whenever an interval comes from resampling
  --field WORD             general | cardiology | critical-care | infectious |
                           nephrology | respiratory | oncology. Changes the DEFAULT
                           headline statistic and the wording only -- never the numbers.
  --estimand WORD          win-ratio | win-odds | net-benefit: which of the three is the
                           headline. All three are computed and tabulated regardless.
  --timepoint TEXT         the assessment time, in words, for the drafted text
  --ci-sep WORD            endash (default) | hyphen | to
  --p-style WORD           leading-zero (default) | no-leading-zero
  --digits-win N           decimals for the win statistics (default 2)
  --digits-pct N           decimals for win percentages (default 1)

Win ratio route (--analysis win-ratio)
  --components TEXT        levels separated by ';', fields by ',', e.g.
                           'name=Cardiovascular death,type=tte,time_col=t_cv,status_col=d_cv;
                            name=Change in NT-proBNP,type=continuous,col=dnt,direction=lower-better'
                           types: binary | continuous | tte | ordinal | categorical
                           fields: name,type,col,time_col,status_col,direction,min_diff,bins,order
  --components-file PATH   the same declaration as a CSV, one row per level
  --hierarchy-source WORD  clinical-severity | published-guidance | expert-committee |
                           patient-involvement | other        REQUIRED
  --hierarchy-source-note TEXT   free-text detail attached to the above
  --prespecified BOOL      true | false     REQUIRED; false forces the permutation table
  --tie-break-at-level WORD  time | next-level | tie   REQUIRED; no silent default
  --threshold-rule WORD    strict (default, a difference must exceed the threshold) |
                           inclusive (a difference equal to the threshold already counts)
  --matched BOOL           default false (all-versus-all, the published majority)
  --match-id-col NAME      required when --matched true
  --strata A,B             categorical stratification variables (orthogonal to --matched)
  --stratum-weight WORD    equal | MH-type | wt.stratum1 | wt.stratum2  (required with --strata)
  --censoring WORD         unadjusted (default) | ipcw
  --engine WORD            wins (default) | native
  --ci-method WORD         engine (default) | bootstrap
  --bootstrap-reps N       default 1000
  --hierarchy-sensitivity WORD  auto (default) | on | off
  --missing WORD           tie (default: an unresolvable level is a tie) | fail
  --forest BOOL            F1 win-statistic forest, default true
  --cascade BOOL           F3 win/loss/tie cascade, default true
  --component-forest BOOL  F2 component-effect forest, default true
  --maraca BOOL            F4 maraca plot, default false
  --time-trajectory BOOL   F5 win statistic against follow-up length, default false
  --trajectory-points N    default 8
  --event-composite-forest BOOL  F7 conventional time-to-first-event forest, default false

Counts-only input (--format counts, win-ratio route)
  input CSV columns: level, component, wins_treatment, wins_control[, stratum]
  --n-treatment N          participants in the treatment group     REQUIRED
  --n-control N            participants in the control group       REQUIRED
  (there is no arm column to label here, so the label map must carry the two
   reserved keys 'treatment:' and 'control:')
  --reported-ci LO,HI      the interval the source publication reported, carried through
                           verbatim and labelled as reported rather than recomputed

DOOR route (--analysis door)
  --door-col NAME          the rank column
  --door-levels A,B,C      rank labels from MOST to LEAST desirable   REQUIRED
                           (use '|' as the separator when a label contains a comma)
  --radar BOOL             default false; a RADAR re-ranking carries a mandatory warning
  --radar-col NAME         the secondary ranking variable (lower is better)

Days alive and free route (--analysis days-free)
  --dafx-col NAME          the days-alive-and-free column
  --dafx-method WORD       median-difference | proportional-odds     REQUIRED
  --intervention-label TEXT  what the participant is free OF (e.g. 'mechanical ventilation')
  --death-col NAME         0/1 died on or before the horizon

Testing hooks
  MEDSTAT_HCE_SIMULATE_MISSING=pkg1,pkg2   treat those packages as absent.
  MEDSTAT_HCE_SIMULATE_COUNT_DRIFT=N       shift the pair count published in the machine
                                           result by N; the run must then abort with
                                           MS_RELEASE_BLOCKED and leave nothing behind.
"

KNOWN_KEYS <- c("var-meta", "data", "outdir", "prefix", "seed", "lang", "labels", "labels-file", "spec", "force",
  "help", "analysis", "input", "outdir", "prefix", "labels", "labels-file", "spec", "format",
  "arm-col", "treat-level", "control-level", "id-col",
  "confidence-level", "seed", "field", "estimand", "timepoint",
  "ci-sep", "p-style", "digits-win", "digits-pct",
  "components", "components-file", "hierarchy-source", "hierarchy-source-note",
  "prespecified", "tie-break-at-level", "threshold-rule", "matched", "match-id-col",
  "strata", "stratum-weight", "censoring", "engine", "ci-method", "bootstrap-reps",
  "hierarchy-sensitivity", "missing",
  "forest", "cascade", "component-forest", "maraca", "time-trajectory",
  "trajectory-points", "event-composite-forest",
  "n-treatment", "n-control", "reported-ci",
  "door-col", "door-levels", "radar", "radar-col",
  "dafx-col", "dafx-method", "intervention-label", "death-col")

parse_args <- function(argv) {
  out <- list(); i <- 1
  while (i <= length(argv)) {
    a <- argv[i]
    if (!startsWith(a, "--")) {
      he_stop("MS_INVALID_PARAMETER", "unexpected positional argument '%s'; every option must start with '--'.", a)
    }
    key <- sub("^--", "", a); val <- NULL
    if (grepl("=", key, fixed = TRUE)) {
      pos <- regexpr("=", key, fixed = TRUE)
      val <- substring(key, pos + 1); key <- substring(key, 1, pos - 1); i <- i + 1
    } else if (key %in% c("help", "cascade","component-forest","event-composite-forest","force","forest","maraca","matched","prespecified","radar","time-trajectory") && (i == length(argv) || startsWith(argv[i + 1L], "--"))) {
      val <- "true"; i <- i + 1
    } else if (i < length(argv) && !startsWith(argv[i + 1], "--")) {
      val <- argv[i + 1]; i <- i + 2
    } else {
      he_stop("MS_INVALID_PARAMETER", "option '--%s' was given without a value.", key)
    }
    if (!key %in% KNOWN_KEYS) {
      he_stop("MS_UNKNOWN_OPTION", "unknown option '--%s'. Run with --help for the option list.", key)
    }
    if (!is.null(out[[key]])) {
      he_stop("MS_DUPLICATE_OPTION", "option '--%s' was given more than once.", key)
    }
    out[[key]] <- val
    if ((is.null(val) || !nzchar(val)) &&
        !key %in% c("timepoint", "hierarchy-source-note", "intervention-label")) {
      he_stop("MS_INVALID_PARAMETER", "option '--%s' was given an empty value.", key)
    }
  }
  out
}

read_module_spec <- function(path) {
  # Module-local reader rather than _shared/scripts/spec.R: validate_spec()
  # there is shaped for a single exposure-outcome association and knows nothing
  # about a hierarchy of components. CONVENTIONS.md section 7.1 rules this an
  # accepted permanent pattern.
  if (!file.exists(path)) he_stop("MS_FILE_NOT_FOUND", "--spec file '%s' does not exist.", basename(path))
  if (!he_pkg_available("yaml")) he_stop("MS_PACKAGE_MISSING", "reading --spec requires the 'yaml' package.")
  y <- yaml::read_yaml(path)
  if (is.null(y)) return(list())
  blk <- if (!is.null(y$hierarchical_endpoints)) y$hierarchical_endpoints else y
  if (!is.list(blk)) he_stop("MS_INVALID_PARAMETER", "--spec must contain a mapping.")
  out <- list()
  for (nm in names(blk)) {
    key <- gsub("_", "-", nm, fixed = TRUE)
    if (identical(nm, "components") && is.list(blk[[nm]])) {
      out[["components"]] <- paste(vapply(blk[[nm]], function(lv)
        paste(sprintf("%s=%s", names(lv), vapply(lv, as.character, character(1))), collapse = ","),
        character(1)), collapse = ";")
      next
    }
    if (!key %in% KNOWN_KEYS) he_stop("MS_UNKNOWN_OPTION", "--spec contains unknown key '%s'.", nm)
    v <- blk[[nm]]
    if (is.logical(v)) v <- if (isTRUE(v)) "true" else "false"
    out[[key]] <- paste(as.character(v), collapse = ",")
  }
  out
}


# M-05: module-local public flag aliases; existing parser and defaults retained.
.ms_cli_bool <- function(x) {
  if (is.null(x)) return(FALSE)
  if (length(x) != 1L || !tolower(as.character(x)) %in% c("true", "false", "t", "f", "1", "0", "yes", "no"))
    stop("MS_INVALID_PARAMETER: boolean flags require true|false (or a bare switch).", call. = FALSE)
  tolower(as.character(x)) %in% c("true", "t", "1", "yes")
}
.ms_cli_finalize <- function(opt) {
  for (key in c("force")) {
    if (!is.null(opt[[key]])) opt[[key]] <- if (.ms_cli_bool(opt[[key]])) "TRUE" else NULL
  }
  if (.ms_cli_bool(opt[["force"]])) stop("MS_QC_OVERRIDE_UNSUPPORTED: --force true cannot bypass this module's non-overridable QC rules.", call. = FALSE)
  opt[["force"]] <- NULL
  opt
}
.ms_public_cli <- function(opt) {
  attr(opt,"medstat_labels") <- opt[["labels"]]
  attr(opt,"medstat_labels_file") <- opt[["labels-file"]]
  if (!is.null(opt[["help"]])) return(opt)
  if (!is.null(opt[["data"]])) {
    if (!is.null(opt[["input"]])) stop("MS_INVALID_PARAMETER: use --data or --input, not both.", call. = FALSE)
    opt[["input"]] <- opt[["data"]]; opt[["data"]] <- NULL
  }
  if (!is.null(opt[["lang"]]) && !identical(tolower(opt[["lang"]]), "en"))
    stop("MS_UNSUPPORTED_LANGUAGE: this module currently renders English only; use --lang en.", call. = FALSE)
  opt
}
USAGE <- paste0(USAGE, "\nPublic flag index (one declaration per line; detailed module semantics follow above)\n  --analysis VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --arm-col VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --bootstrap-reps VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --cascade true|false  Explicit value; a bare switch means true.\n  --censoring VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ci-method VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --ci-sep VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --component-forest true|false  Explicit value; a bare switch means true.\n  --components VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --components-file VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --confidence-level VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --control-level VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --dafx-col VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --dafx-method VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --data PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --death-col VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --digits-pct VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --digits-win VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --door-col VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --door-levels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --engine VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --estimand VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --event-composite-forest true|false  Explicit value; a bare switch means true.\n  --field VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --force true|false  false accepted; true refused because QC is non-overridable.\n  --forest true|false  Explicit value; a bare switch means true.\n  --format VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --help VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --hierarchy-sensitivity VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --hierarchy-source VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --hierarchy-source-note VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --id-col VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --input VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --intervention-label VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --labels-file PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --lang en  See module-specific detailed help; aliases preserve existing defaults.\n  --maraca true|false  Explicit value; a bare switch means true.\n  --match-id-col VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --matched true|false  Explicit value; a bare switch means true.\n  --missing VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --n-control VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --n-treatment VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --outdir PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --p-style VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prefix VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --prespecified true|false  Explicit value; a bare switch means true.\n  --radar true|false  Explicit value; a bare switch means true.\n  --radar-col VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --reported-ci VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --seed INT  See module-specific detailed help; aliases preserve existing defaults.\n  --spec PATH  See module-specific detailed help; aliases preserve existing defaults.\n  --strata VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --stratum-weight VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --threshold-rule VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --tie-break-at-level VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --time-trajectory true|false  Explicit value; a bare switch means true.\n  --timepoint VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --trajectory-points VALUE  See module-specific detailed help; aliases preserve existing defaults.\n  --treat-level VALUE  See module-specific detailed help; aliases preserve existing defaults.\n")
USAGE <- paste0(USAGE, "\n  --var-meta JSON|PATH  Original variable label/unit/scale metadata for content gating.\n")
argv <- commandArgs(trailingOnly = TRUE)
if (!length(argv)) { cat(USAGE); quit(status = 0) }
opt_cli <- .ms_public_cli(parse_args(argv))
if (!is.null(opt_cli[["help"]])) { cat(USAGE); quit(status = 0) }
spec_opts <- if (!is.null(opt_cli[["spec"]])) read_module_spec(opt_cli[["spec"]]) else list()
opt <- utils::modifyList(spec_opts, opt_cli)
# Preserve explicit CLI false until YAML precedence has been resolved.
opt <- .ms_cli_finalize(opt)
gv <- function(key, default = NULL) { v <- opt[[key]]; if (is.null(v)) default else v }

# ------------------------------------------------------------- validation ----

family <- gv("analysis", "win-ratio")
if (!family %in% c("win-ratio", "door", "days-free")) {
  he_stop("MS_INVALID_PARAMETER", "--analysis must be win-ratio, door, or days-free; got '%s'.", family)
}
input_path <- gv("input"); outdir <- gv("outdir"); prefix <- gv("prefix")
labels_path <- gv("labels") %||% gv("labels-file")
req <- character(0)
if (is.null(input_path)) req <- c(req, "--input")
if (is.null(outdir)) req <- c(req, "--outdir")
if (is.null(prefix)) req <- c(req, "--prefix")
if (length(req)) { cat(USAGE); he_stop("MS_MISSING_PARAMETER", "missing required argument(s): %s", paste(req, collapse = ", ")) }
if (is.null(labels_path)) {
  he_stop("MS_LABEL_MISSING",
          paste0("HE-02: --labels (or --labels-file) is mandatory. Both trial arms and every outcome ",
                 "category that reaches a reader need an English label, so raw column names and coded ",
                 "levels never appear in a table, figure, or draft."))
}
prefix <- he_safe_prefix(prefix)

fmt_in <- gv("format", "participant")
if (!fmt_in %in% c("participant", "counts")) {
  he_stop("MS_INVALID_PARAMETER", "--format must be participant or counts.")
}
if (identical(fmt_in, "counts") && !identical(family, "win-ratio")) {
  he_stop("MS_INVALID_PARAMETER", "--format counts is only defined for the win-ratio route.")
}

conf_level <- he_as_num(gv("confidence-level", "0.95"), "confidence-level")
if (conf_level <= 0 || conf_level >= 1) he_stop("MS_INVALID_PARAMETER", "--confidence-level must be strictly between 0 and 1.")
conf_pct <- sprintf("%s%%", formatC(round(100 * conf_level), format = "d"))
seed_raw <- gv("seed"); seed <- if (is.null(seed_raw)) NULL else he_as_int(seed_raw, "seed")

field <- gv("field", "general")
if (!field %in% HE_FIELDS) {
  he_stop("MS_INVALID_PARAMETER", "--field must be one of: %s.", paste(HE_FIELDS, collapse = ", "))
}
estimand <- gv("estimand", he_field_default_estimand(field))
if (!estimand %in% c("win-ratio", "win-odds", "net-benefit")) {
  he_stop("MS_INVALID_PARAMETER", "--estimand must be win-ratio, win-odds, or net-benefit.")
}
ci_sep <- he_ci_sep(gv("ci-sep", "endash"))
p_style <- gv("p-style", "leading-zero")
if (!p_style %in% c("leading-zero", "no-leading-zero")) {
  he_stop("MS_INVALID_PARAMETER", "--p-style must be leading-zero or no-leading-zero.")
}
digits_win <- he_as_int(gv("digits-win", "2"), "digits-win")
digits_pct <- he_as_int(gv("digits-pct", "1"), "digits-pct")
if (digits_win < 0 || digits_win > 6) he_stop("MS_INVALID_PARAMETER", "--digits-win must be between 0 and 6.")
if (digits_pct < 0 || digits_pct > 6) he_stop("MS_INVALID_PARAMETER", "--digits-pct must be between 0 and 6.")
timepoint <- gv("timepoint", "the end of follow-up")

labels <- he_read_labels(labels_path)
lab <- function(key, fallback = NULL, what = NULL) he_label(labels, key, fallback, what)

family_label <- switch(family,
  "win-ratio" = "hierarchical composite endpoint analysed by generalized pairwise comparison",
  "door" = "desirability of outcome ranking",
  "days-free" = "days alive and free of an intervention")

# ------------------------------------------------------------------ staging --
outdir_existed <- dir.exists(outdir)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
outdir <- normalizePath(outdir, winslash = "/", mustWork = FALSE)
staging <- file.path(outdir, sprintf(".staging_%s_%d", prefix, Sys.getpid()))
if (dir.exists(staging)) unlink(staging, recursive = TRUE)
dir.create(staging, showWarnings = FALSE, recursive = TRUE)
SUBDIRS <- c("tables", "figures", "report", "qc", "machine", "provenance", "draft", "publication")
for (s in SUBDIRS) dir.create(file.path(staging, s), showWarnings = FALSE)
ms_run_start(staging, prefix, module = "hierarchical-endpoints")
source(file.path(shared,"content_gate.R"))
ms_content_init(opt,"hierarchical-endpoints",staging,prefix,label_map=labels)
cleanup_ok <- FALSE
he_cleanup <- function() {
  if (cleanup_ok) return(invisible(NULL))
  if (dir.exists(staging)) unlink(staging, recursive = TRUE)
  if (!outdir_existed && dir.exists(outdir) &&
      !length(list.files(outdir, all.files = TRUE, no.. = TRUE))) unlink(outdir, recursive = TRUE)
  while (grDevices::dev.cur() > 1L) try(grDevices::dev.off(), silent = TRUE)
  if (file.exists("Rplots.pdf")) unlink("Rplots.pdf")
  invisible(NULL)
}
# A top-level on.exit() does not fire when stop() aborts an Rscript; the error
# option is the handler that actually runs, and it must quit explicitly so the
# exit status stays non-zero.
options(error = function() { he_cleanup(); quit(save = "no", status = 1, runLast = FALSE) })
sp <- function(sub, name) file.path(staging, sub, sprintf("%s_%s", prefix, name))
if (grDevices::dev.cur() == 1L) grDevices::pdf(NULL)

artifacts <- character(0)
write_table <- function(df, name, title, footnote = NULL) {
  csv <- sp("tables", paste0(name, ".csv"))
  md <- sp("tables", paste0(name, ".md"))
  utils::write.csv(df, csv, row.names = FALSE, na = "NA")
  writeLines(render_md_table(df, title = title, footnote = footnote), md, useBytes = TRUE)
  artifacts <<- c(artifacts, csv, md)
  invisible(c(csv, md))
}

dat <- he_read_csv(input_path)
input_sha <- he_sha256(input_path)
n_input_rows <- nrow(dat)
# Participant identity is a route-independent input invariant.  DOOR uses a
# distribution rather than pairwise wins, but duplicate rows still represent a
# participant twice and silently distort rank probabilities.
global_id_col <- gv("id-col")
if (!is.null(global_id_col)) {
  if (!global_id_col %in% names(dat)) he_stop("MS_MISSING_COLUMN", "--id-col '%s' is not a column of the input.", global_id_col)
  global_ids <- as.character(dat[[global_id_col]])
  if (anyNA(global_ids)) he_stop("MS_INVALID_INPUT", "--id-col '%s' has missing values.", global_id_col)
  global_dup <- unique(global_ids[duplicated(global_ids)])
  if (length(global_dup)) he_stop("MS_DUPLICATE_ID", "--id-col '%s' repeats %d identifier(s) (first: '%s'). Every participant must appear exactly once.", global_id_col, length(global_dup), global_dup[1])
}

# ------------------------------------------------------------- arm handling --
arm_col <- gv("arm-col"); treat_level <- gv("treat-level"); control_level <- gv("control-level")
arm <- NULL; trt_label <- NULL; con_label <- NULL
if (identical(fmt_in, "participant")) {
  miss <- c("--arm-col" = is.null(arm_col), "--treat-level" = is.null(treat_level),
            "--control-level" = is.null(control_level))
  if (any(miss)) {
    he_stop("MS_MISSING_PARAMETER", "participant-level input needs %s.", paste(names(miss)[miss], collapse = ", "))
  }
  if (!arm_col %in% names(dat)) he_stop("MS_MISSING_COLUMN", "--arm-col '%s' is not a column of the input.", arm_col)
  arm <- as.character(dat[[arm_col]])
  seen <- unique(arm[!is.na(arm)])
  for (l in c(treat_level, control_level)) {
    if (!l %in% seen) {
      he_stop("MS_INVALID_PARAMETER", "--arm level '%s' does not occur in column '%s' (found: %s).",
              l, arm_col, paste(sprintf("'%s'", utils::head(seen, 5)), collapse = ", "))
    }
  }
  if (identical(treat_level, control_level)) {
    he_stop("MS_INVALID_PARAMETER", "--treat-level and --control-level must differ.")
  }
  keep <- arm %in% c(treat_level, control_level)
  if (!all(keep)) {
    dat <- dat[keep, , drop = FALSE]; arm <- arm[keep]
  }
  trt_label <- lab(treat_level, what = "the treatment arm,")
  con_label <- lab(control_level, what = "the control arm,")
  id_col <- gv("id-col")
  if (!is.null(id_col)) {
    if (!id_col %in% names(dat)) he_stop("MS_MISSING_COLUMN", "--id-col '%s' is not a column of the input.", id_col)
    ids <- as.character(dat[[id_col]])
    if (anyNA(ids)) he_stop("MS_INVALID_INPUT", "--id-col '%s' has missing values.", id_col)
    dup <- unique(ids[duplicated(ids)])
    if (length(dup)) {
      # A repeated identifier means one participant is in the pairing pool more
      # than once, which silently inflates the number of pairs and biases every
      # win proportion. Refuse rather than analyse a population that is not the
      # one the caller thinks it is.
      he_stop("MS_DUPLICATE_ID",
              paste0("--id-col '%s' repeats %d identifier(s) (first: '%s'). Every participant must ",
                     "appear exactly once: a duplicate enters the pairing pool twice and inflates ",
                     "the pairwise comparison count."),
              id_col, length(dup), dup[1])
    }
  }
} else {
  trt_label <- lab("treatment", NULL); con_label <- lab("control", NULL)
}
if (identical(trt_label, con_label)) {
  he_stop("MS_LABEL_MISSING", "HE-02: the two trial arms must have different labels.")
}

packages <- list()
note_pkg <- function(name, role, status) {
  packages[[length(packages) + 1]] <<- list(name = name, version = he_pkg_version(name),
                                            role = role, status = status)
}

result <- list()
table_titles <- character(0); figure_legends <- character(0)
et <- new_effect_table()
analysis_id <- sprintf("hce_%s_%s", gsub("-", "_", family), prefix)

# ============================================================ WIN RATIO ROUTE =
if (identical(family, "win-ratio")) {

  hierarchy_source <- gv("hierarchy-source")
  if (is.null(hierarchy_source)) {
    he_stop("MS_MISSING_PARAMETER",
            paste0("HE-07: --hierarchy-source is required (%s). Four in five published hierarchical ",
                   "composite trials never say how their hierarchy was arrived at; this module does ",
                   "not reproduce that gap."), paste(HE_HIERARCHY_SOURCES, collapse = " | "))
  }
  if (!hierarchy_source %in% HE_HIERARCHY_SOURCES) {
    he_stop("MS_INVALID_PARAMETER", "--hierarchy-source must be one of: %s.",
            paste(HE_HIERARCHY_SOURCES, collapse = ", "))
  }
  hierarchy_note <- gv("hierarchy-source-note", "")
  if (is.null(gv("prespecified"))) {
    he_stop("MS_MISSING_PARAMETER",
            "HE-07: --prespecified true|false is required; a post-hoc hierarchy changes what the estimate means.")
  }
  prespecified <- he_as_bool(gv("prespecified"), "prespecified")
  hierarchy_source_text <- he_hierarchy_source_text(hierarchy_source, hierarchy_note)

  estimand_label <- switch(estimand, "win-ratio" = "Win ratio", "win-odds" = "Win odds",
                           "net-benefit" = "Net benefit")

  if (identical(fmt_in, "counts")) {
    # ---------------------------------------------------- counts-only route --
    n_t <- he_as_int(gv("n-treatment") %||% he_stop("MS_MISSING_PARAMETER", "--n-treatment is required with --format counts."), "n-treatment")
    n_c <- he_as_int(gv("n-control") %||% he_stop("MS_MISSING_PARAMETER", "--n-control is required with --format counts."), "n-control")
    if (n_t < 1 || n_c < 1) he_stop("MS_INVALID_PARAMETER", "--n-treatment and --n-control must be positive.")
    cnt <- he_counts_route(input_path, n_t * n_c)
    components <- cnt$components
    K <- length(components)
    level_wins <- cnt$level_wins; level_losses <- cnt$level_losses
    ties_after <- cnt$ties_after; n_pairs <- cnt$n_pairs
    st <- cnt$pooled
    rep_ci <- gv("reported-ci")
    reported <- if (!is.null(rep_ci)) {
      v <- as.numeric(he_split_csv(rep_ci))
      if (length(v) != 2 || any(is.na(v))) he_stop("MS_INVALID_PARAMETER", "--reported-ci must be two numbers, LO,HI.")
      v
    } else NULL
    est <- list(engine = "counts recomputation", engine_version = HE_SCHEMA_VERSION,
                win_ratio = st$win_ratio, win_ratio_ci = reported %||% c(NA_real_, NA_real_),
                win_odds = st$win_odds, win_odds_ci = c(NA_real_, NA_real_),
                net_benefit = st$net_benefit, net_benefit_ci = c(NA_real_, NA_real_),
                p_win_ratio = NA_real_, p_win_odds = NA_real_, p_net_benefit = NA_real_,
                ci_method = if (is.null(reported)) "withheld (see below)" else "as reported by the source publication")
    interval_withheld <- TRUE
    engine_text <- paste0(
      "The win statistics were recomputed from a published level-by-level count table. No confidence ",
      "interval can be computed from counts alone: an interval needs the correlation between the pairs ",
      "a single participant takes part in, and a table of level totals does not carry it. ",
      if (is.null(reported)) "None is reported here."
      else "The interval shown is the one the source publication reported, carried through verbatim.")
    ci_sentence <- if (is.null(reported)) "no interval (counts input)" else
      "the interval reported by the source publication"
    # No P value can come out of a level-total table, so nothing is claimed
    # about a test. PACK T1 footnote ^b and W1 name the test; naming one that
    # was never run would be worse than saying nothing.
    p_test_sentence <- ""
    p_test_foot <- ""
    preps <- list(); has_tte <- FALSE; matched <- FALSE
    strata_vars <- character(0); stratum_weight <- "unstratified"
    tie_break <- "not applicable (counts input)"
    threshold_rule <- "strict"; threshold_text <- character(0)
    missing_table <- NULL; per_stratum <- NULL
    sens <- NULL; kern <- NULL; boot <- NULL
    engine <- "counts"; censoring <- "unadjusted"; ci_method <- "engine"
    boot_reps <- NA_integer_; missing_policy <- "not applicable"
  } else {
    # ------------------------------------------------- participant-level route
    comps_file <- gv("components-file")
    specs <- if (!is.null(comps_file)) he_read_components_file(comps_file) else he_parse_components(gv("components"))
    K <- length(specs)
    components <- vapply(specs, function(s) s$name, character(1))
    if (anyDuplicated(components)) he_stop("MS_INVALID_PARAMETER", "two components share the name '%s'.",
                                           components[anyDuplicated(components)])
    preps <- lapply(specs, he_prepare_component, data = dat)
    has_tte <- any(vapply(preps, function(p) identical(p$kind, "tte"), logical(1)))

    tie_break <- gv("tie-break-at-level")
    if (is.null(tie_break)) {
      he_stop("MS_MISSING_PARAMETER",
              paste0("HE-08: --tie-break-at-level time|next-level|tie is required. Of the published ",
                     "trials that report what they did, the three choices split 22/21/19 -- there is no ",
                     "majority convention to default to, and 38%% of trials never say. Declare it."))
    }
    if (!tie_break %in% c("time", "next-level", "tie")) {
      he_stop("MS_INVALID_PARAMETER", "--tie-break-at-level must be time, next-level, or tie.")
    }
    if (identical(tie_break, "time") && !has_tte) {
      he_stop("MS_INVALID_PARAMETER",
              paste0("--tie-break-at-level time needs at least one time-to-event component: without an ",
                     "event time there is nothing to compare. Use next-level or tie."))
    }
    threshold_rule <- gv("threshold-rule", "strict")
    if (!threshold_rule %in% c("strict", "inclusive")) {
      he_stop("MS_INVALID_PARAMETER", "--threshold-rule must be strict or inclusive.")
    }
    thr_specs <- Filter(function(s) (s$min_diff %||% 0) > 0, specs)
    threshold_text <- vapply(thr_specs, function(s)
      sprintf("%s (%s %s)", s$name, if (identical(threshold_rule, "inclusive")) "at least" else "more than",
              he_fmt(s$min_diff, 3)), character(1))

    matched <- he_as_bool(gv("matched", "false"), "matched")
    match_col <- gv("match-id-col")
    if (matched && is.null(match_col)) he_stop("MS_MISSING_PARAMETER", "--matched true requires --match-id-col.")
    if (matched && !match_col %in% names(dat)) he_stop("MS_MISSING_COLUMN", "--match-id-col '%s' is not a column.", match_col)

    strata_vars <- he_split_csv(gv("strata"))
    stratum_weight <- gv("stratum-weight", if (length(strata_vars)) NULL else "unstratified")
    if (length(strata_vars) && is.null(stratum_weight)) {
      he_stop("MS_MISSING_PARAMETER",
              paste0("HE-12: --stratum-weight is required with --strata. equal, MH-type, wt.stratum1 and ",
                     "wt.stratum2 are four DIFFERENT estimators, not four roundings of one; the choice ",
                     "cannot be made for you."))
    }
    if (!stratum_weight %in% HE_STRATUM_WEIGHTS) {
      he_stop("MS_INVALID_PARAMETER", "--stratum-weight must be one of: %s.", paste(HE_STRATUM_WEIGHTS, collapse = ", "))
    }
    for (s in strata_vars) {
      if (!s %in% names(dat)) he_stop("MS_MISSING_COLUMN", "--strata variable '%s' is not a column.", s)
      v <- dat[[s]]
      if (is.numeric(v) && length(unique(v[!is.na(v)])) > 10) {
        he_stop("MS_INVALID_PARAMETER",
                paste0("HE-12: --strata accepts categorical variables only; '%s' has %d distinct numeric ",
                       "values. A win ratio can be stratified only by categorical variables -- bin it ",
                       "first and declare the bins."), s, length(unique(v[!is.na(v)])))
      }
    }
    stratum_vec <- if (length(strata_vars)) {
      apply(dat[, strata_vars, drop = FALSE], 1, function(r) paste(as.character(r), collapse = " | "))
    } else rep("all", nrow(dat))
    group_key <- if (matched) paste(stratum_vec, as.character(dat[[match_col]]), sep = " :: ") else stratum_vec
    idx <- seq_len(nrow(dat))
    pair_groups <- split(idx, group_key)
    stratum_of_group <- as.list(stats::setNames(
      vapply(names(pair_groups), function(g) stratum_vec[pair_groups[[g]][1]], character(1)),
      names(pair_groups)))

    missing_policy <- gv("missing", "tie")
    if (!missing_policy %in% c("tie", "fail")) he_stop("MS_INVALID_PARAMETER", "--missing must be tie or fail.")
    missing_table <- do.call(rbind, lapply(seq_len(K), function(k) {
      m <- preps[[k]]$missing
      data.frame(level = k, component = components[k],
                 missing_treatment = sum(m & arm == treat_level),
                 missing_control = sum(m & arm == control_level),
                 missing_percent = 100 * mean(m), stringsAsFactors = FALSE)
    }))
    if (identical(missing_policy, "fail") && any(missing_table$missing_percent > 0)) {
      he_stop("MS_MISSING_VALUE",
              "HE-11: --missing fail was requested and %s of component values are missing.",
              sprintf("%s%%", he_fmt(max(missing_table$missing_percent), 1)))
    }

    kern <- he_run_kernel(dat, preps, arm, treat_level, control_level,
                          pair_groups, stratum_of_group, stratum_weight, threshold_rule, tie_break)
    he_assert_chain(kern)
    level_wins <- kern$level_wins; level_losses <- kern$level_losses
    ties_after <- kern$ties_after; n_pairs <- kern$n_pairs
    n_t <- kern$n_t; n_c <- kern$n_c
    st <- kern$pooled
    per_stratum <- kern$per_stratum

    engine <- gv("engine", "wins")
    if (!engine %in% c("wins", "native")) he_stop("MS_INVALID_PARAMETER", "--engine must be wins or native.")
    censoring <- gv("censoring", "unadjusted")
    if (!censoring %in% c("unadjusted", "ipcw")) he_stop("MS_INVALID_PARAMETER", "--censoring must be unadjusted or ipcw.")
    ci_method <- gv("ci-method", "engine")
    if (!ci_method %in% c("engine", "bootstrap")) he_stop("MS_INVALID_PARAMETER", "--ci-method must be engine or bootstrap.")
    boot_reps <- he_as_int(gv("bootstrap-reps", "1000"), "bootstrap-reps")
    if (boot_reps < 100) he_stop("MS_INVALID_PARAMETER", "--bootstrap-reps must be at least 100.")

    # WINS drops any participant with an incomplete record ("All the data
    # entered of these objects will be removed due to incomplete/missing
    # data"), which changes the analysed population without saying so. The
    # module's own kernel instead ties the pair at the level it cannot resolve
    # and keeps everyone, so the two genuinely disagree here and the caller has
    # to choose rather than be handed one silently.
    if (identical(engine, "wins") && any(missing_table$missing_percent > 0)) {
      he_stop("MS_ENGINE_NOT_APPLICABLE",
              paste0("HE-11: %s of component values are missing, and the WINS engine handles that by ",
                     "deleting every participant with an incomplete record -- a silent change to the ",
                     "analysed population. Choose explicitly: --missing fail to stop here, or ",
                     "--engine native, whose kernel records the pair as tied at the level it cannot ",
                     "resolve and keeps every participant."),
              sprintf("%s%%", he_fmt(max(missing_table$missing_percent), 1)))
    }
    blockers <- he_wins_representable(preps, tie_break, threshold_rule, matched)
    if (identical(engine, "wins") && length(blockers)) {
      he_stop("MS_ENGINE_NOT_APPLICABLE",
              paste0("--engine wins cannot express this analysis: %s. Rerun with --engine native, whose ",
                     "interval comes from a participant bootstrap instead."),
              paste(blockers, collapse = "; "))
    }
    if (identical(engine, "native") && identical(censoring, "ipcw")) {
      he_stop("MS_ENGINE_NOT_APPLICABLE",
              paste0("inverse-probability-of-censoring weighting is not reimplemented in this module's ",
                     "kernel; use --engine wins for --censoring ipcw."))
    }

    boot <- NULL
    # The PACK slot is "the {stratified }Finkelstein-Schoenfeld test": the word
    # is present exactly when the analysis was stratified.
    strat_word <- if (length(strata_vars)) "stratified " else ""
    if (identical(engine, "wins") && identical(ci_method, "engine")) {
      w <- he_engine_wins(preps, arm, treat_level, control_level,
                          if (length(strata_vars)) stratum_vec else NULL,
                          stratum_weight, conf_level, censoring)
      note_pkg("WINS", "win statistics and their intervals", "used")
      # The kernel and the engine must agree on the counting, to the last pair.
      # Only for the unadjusted, unstratified case: inverse-probability-of-
      # censoring weighting reweights the pairs, so its win proportions are
      # deliberately NOT the raw counts, and a stratum weighting pools them.
      #
      # The tolerance is expressed in PAIRS, because that is the unit the two
      # implementations disagree in: every win proportion is a whole number of
      # pairs over n_pairs, so a discrepancy of k pairs is a discrepancy of
      # k/n_pairs in the proportion. A --min-diff threshold on a column with a
      # decimal scale puts pairs exactly ON the boundary; the kernel and WINS
      # form the difference in a different order, so the last bit of those
      # boundary pairs can fall either way. A handful of pairs out of hundreds
      # of thousands is floating-point arithmetic, not an engine disagreement,
      # and the old fixed 1e-8 turned it into a hard stop on a usage PACK V7
      # explicitly sanctions (a prespecified minimum difference, EMPULSE-style).
      #
      # Allowance: at most 1 pair in 10,000, and never fewer than 4 pairs.
      # A real disagreement -- a different tie-break rule, a different walk of
      # the hierarchy, a swapped arm -- moves the win proportion by whole
      # percentage points, two to four orders of magnitude above this, so it is
      # still stopped.
      pair_tol <- max(4, 1e-4 * st$n_pairs)
      prop_tol <- max(1e-8, pair_tol / st$n_pairs)
      # Test hook, same shape as MEDSTAT_HCE_SIMULATE_COUNT_DRIFT: nudge the
      # engine's win proportion so the smoke test can prove this check still
      # fires above the allowance and stays quiet below it. Unset in every real
      # run, and it only ever moves a local copy used for the comparison.
      eng_drift <- suppressWarnings(as.numeric(Sys.getenv("MEDSTAT_HCE_SIMULATE_ENGINE_DRIFT", unset = "0")))
      if (!is.finite(eng_drift)) eng_drift <- 0
      if (identical(censoring, "unadjusted") && identical(stratum_weight, "unstratified") &&
          any(abs(c(w$p_treatment[1] + eng_drift - st$p_treatment,
                    w$p_control[1] - st$p_control)) > prop_tol)) {
        he_stop("MS_ENGINE_DISAGREEMENT",
                paste0("HE-15: the module kernel and WINS disagree on the win proportions (%.10f vs %.10f), ",
                       "by more than the %.0f pair(s) of boundary rounding this check allows out of %s."),
                st$p_treatment, w$p_treatment[1] + eng_drift, pair_tol, he_fmt_count(st$n_pairs))
      }
      est <- w
      est$engine <- "WINS"
      interval_withheld <- FALSE
      engine_text <- sprintf(paste0("Point estimates, %s confidence intervals and two-sided P values come ",
                                    "from WINS %s (%s). The level-by-level decomposition comes from this ",
                                    "module's own pairwise kernel, which reproduces the engine's win ",
                                    "proportions exactly."),
                             conf_pct, he_pkg_version("WINS"), est$ci_method)
      ci_sentence <- sprintf("the asymptotic U-statistic variance implemented in the WINS package (version %s)",
                             he_pkg_version("WINS"))
      # PACK T1 footnote ^b and W1 both require the P value's test to be named.
      # The Finkelstein-Schoenfeld test scores every pair by the same
      # hierarchical walk and tests the total score against zero; WINS carries
      # that out in its large-sample form, referring the win statistic to the
      # asymptotic U-statistic variance instead of to a permutation
      # distribution. Naming the test and saying which form was used is the
      # honest version of the PACK slot -- the two agree on the null and on the
      # score, and differ only in where the variance comes from.
      p_test_sentence <- sprintf(paste0("The P value was derived from the %sFinkelstein-Schoenfeld test, ",
                                        "evaluated in its large-sample form: the win statistic referred to ",
                                        "the asymptotic U-statistic variance."),
                                 strat_word)
      p_test_foot <- sprintf(paste0("P value from the %sFinkelstein-Schoenfeld test, in the large-sample ",
                                    "form implemented in WINS: the win statistic referred to the asymptotic ",
                                    "U-statistic variance rather than to a permutation distribution."),
                             strat_word)
    } else {
      resample <- function() {
        newg <- lapply(pair_groups, function(ix) {
          it <- ix[arm[ix] == treat_level]; ic <- ix[arm[ix] == control_level]
          if (!length(it) || !length(ic)) return(ix)
          c(sample(it, length(it), replace = TRUE), sample(ic, length(ic), replace = TRUE))
        })
        names(newg) <- names(pair_groups)
        k <- he_run_kernel(dat, preps, arm, treat_level, control_level, newg,
                           stratum_of_group, stratum_weight, threshold_rule, tie_break)
        k$pooled
      }
      boot <- he_bootstrap(boot_reps, seed, resample, conf_level)
      # C12: P is read off the bootstrap distribution (null 1 for the ratios, 0 for
      # the net benefit), so it agrees with the percentile interval reported
      # beside it; a Wald z from the bootstrap SD could disagree near the
      # threshold. he_boot_p() uses the quantile definition of the CI.
      zp <- function(v, null_value, log_scale) {
        d <- boot$draws[, v]; d <- d[is.finite(d)]
        if (length(d) < 20) return(NA_real_)
        if (stats::sd(d) <= 0) return(NA_real_)
        he_boot_p(d, null_value)
      }
      est <- list(engine = "medstat kernel", engine_version = HE_SCHEMA_VERSION,
                  win_ratio = st$win_ratio, win_ratio_ci = boot$ci[, "win_ratio"],
                  win_odds = st$win_odds, win_odds_ci = boot$ci[, "win_odds"],
                  net_benefit = st$net_benefit, net_benefit_ci = boot$ci[, "net_benefit"],
                  p_win_ratio = zp("win_ratio", 1, TRUE),
                  p_win_odds = zp("win_odds", 1, TRUE),
                  p_net_benefit = zp("net_benefit", 0, FALSE),
                  p_treatment = st$p_treatment, p_control = st$p_control,
                  ci_method = sprintf("percentile bootstrap over participants, %d resamples", boot_reps))
      interval_withheld <- FALSE
      engine_text <- sprintf(paste0("Point estimates come from this module's own pairwise kernel; the %s ",
                                    "intervals are percentile bootstrap intervals over %d resamples of ",
                                    "participants within arm and stratum (seed %s)."),
                             conf_pct, boot_reps, as.character(seed))
      ci_sentence <- sprintf("a percentile bootstrap over %d resamples of participants within arm and stratum",
                             boot_reps)
      # Not the Finkelstein-Schoenfeld test: the null hypothesis and the
      # hierarchical pairwise score are the same, but the variance comes from
      # the participant bootstrap rather than from that test's asymptotic
      # form. R-2's repair constraint is explicit that a P value which is not
      # the F-S test must say so and state its relation to it.
      p_test_sentence <- sprintf(paste0("The P value tests the same null hypothesis as the %sFinkelstein-",
                                        "Schoenfeld test -- no difference in the hierarchical pairwise ",
                                        "comparison -- but is derived from the participant bootstrap ",
                                        "distribution (twice the smaller tail of the resamples beyond the null) ",
                                        "rather than from that test's asymptotic variance, so it agrees with the ",
                                        "percentile bootstrap interval."),
                                 strat_word)
      p_test_foot <- sprintf(paste0("Percentile bootstrap CI; P from the bootstrap distribution. The P value ",
                                    "is two-sided, twice the smaller tail of the bootstrap resamples beyond ",
                                    "the null. It tests the same null hypothesis as the %sFinkelstein-",
                                    "Schoenfeld test, with the bootstrap distribution in place of that test's ",
                                    "asymptotic variance."),
                             strat_word)
    }

    # ------------------------------------------------ hierarchy sensitivity --
    sens_mode <- gv("hierarchy-sensitivity", "auto")
    if (!sens_mode %in% c("auto", "on", "off")) he_stop("MS_INVALID_PARAMETER", "--hierarchy-sensitivity must be auto, on, or off.")
    do_sens <- switch(sens_mode, "on" = TRUE, "off" = FALSE, "auto" = !prespecified)
    if (!prespecified && identical(sens_mode, "off")) {
      he_stop("MS_INVALID_PARAMETER",
              paste0("HE-07: --hierarchy-sensitivity off is refused when --prespecified false. A hierarchy ",
                     "chosen after the data were seen has to be shown to be robust to its own ordering."))
    }
    sens <- NULL
    if (do_sens && K >= 2) {
      variants <- he_hierarchy_variants(K)
      rows <- lapply(names(variants), function(nm) {
        ord <- variants[[nm]]
        kk <- he_run_kernel(dat, preps[ord], arm, treat_level, control_level, pair_groups,
                            stratum_of_group, stratum_weight, threshold_rule, tie_break)
        p <- kk$pooled
        data.frame(analysis = nm,
                   hierarchy = paste(components[ord], collapse = " > "),
                   win_ratio = p$win_ratio, win_odds = p$win_odds, net_benefit = p$net_benefit,
                   treatment_wins_percent = 100 * p$p_treatment,
                   control_wins_percent = 100 * p$p_control,
                   ties_percent = 100 * p$p_tie, stringsAsFactors = FALSE)
      })
      sens <- do.call(rbind, c(list(data.frame(
        analysis = "Main analysis", hierarchy = paste(components, collapse = " > "),
        win_ratio = st$win_ratio, win_odds = st$win_odds, net_benefit = st$net_benefit,
        treatment_wins_percent = 100 * st$p_treatment,
        control_wins_percent = 100 * st$p_control,
        ties_percent = 100 * st$p_tie, stringsAsFactors = FALSE)), rows))
    }
  }

  result <- list(components = components, level_wins = level_wins, level_losses = level_losses,
                 ties_after = ties_after, n_pairs = n_pairs, stats = st, est = est,
                 sens = sens, n_t = n_t, n_c = n_c)
}

# ================================================================ DOOR ROUTE ==
if (identical(family, "door")) {
  door_col <- gv("door-col")
  if (is.null(door_col)) he_stop("MS_MISSING_PARAMETER", "--door-col is required for the DOOR route.")
  if (!door_col %in% names(dat)) he_stop("MS_MISSING_COLUMN", "--door-col '%s' is not a column.", door_col)
  door_levels <- he_split_labels(gv("door-levels"))
  if (length(door_levels) < 2) {
    he_stop("MS_MISSING_PARAMETER",
            paste0("--door-levels is required and needs at least two categories, listed from MOST to ",
                   "LEAST desirable. A ranking has no natural direction and this module never guesses one."))
  }
  raw <- as.character(dat[[door_col]])
  unseen <- setdiff(unique(raw[!is.na(raw)]), door_levels)
  if (length(unseen)) {
    he_stop("MS_INVALID_INPUT", "--door-col contains value(s) not listed in --door-levels: %s.",
            paste(sprintf("'%s'", utils::head(unseen, 4)), collapse = ", "))
  }
  if (any(is.na(raw))) he_stop("MS_MISSING_VALUE", "HE-11: %d participant(s) have no DOOR rank.", sum(is.na(raw)))
  rk <- match(raw, door_levels)
  radar <- he_as_bool(gv("radar", "false"), "radar")
  if (radar) {
    rcol <- gv("radar-col")
    if (is.null(rcol)) he_stop("MS_MISSING_PARAMETER", "--radar true requires --radar-col.")
    if (!rcol %in% names(dat)) he_stop("MS_MISSING_COLUMN", "--radar-col '%s' is not a column.", rcol)
    rv <- suppressWarnings(as.numeric(dat[[rcol]]))
    if (any(is.na(rv))) he_stop("MS_INVALID_INPUT", "--radar-col must be numeric with no missing values.")
    # RADAR breaks ties within a DOOR rank by the secondary variable, lower
    # being better; the composite key keeps the DOOR rank dominant.
    rk <- rk + rank(rv, ties.method = "average") / (length(rv) + 1)
  }
  door <- he_door(rk[arm == treat_level], rk[arm == control_level], conf_level)
  # Name the rank, not just the missing key: with five ordered categories the
  # reader has to be told WHICH one has no label.
  rank_labels <- vapply(seq_along(door_levels),
                        function(i) lab(door_levels[i], what = sprintf("DOOR rank %d,", i)),
                        character(1))
  n_by <- function(a) vapply(door_levels, function(l) sum(raw == l & arm == a), numeric(1))
  result <- list(door = door, rank_labels = unname(rank_labels), door_levels = door_levels,
                 n_t_by = n_by(treat_level), n_c_by = n_by(control_level),
                 n_t = door$n_t, n_c = door$n_c)
  interval_withheld <- FALSE
  engine_text <- sprintf(paste0("The probability and its %s interval come from this module's own kernel: ",
                                "a Mann-Whitney probability index with DeLong's variance, transformed to ",
                                "the logit scale so the bounds stay inside 0 and 100 percent."), conf_pct)
  ci_sentence <- "DeLong's variance for a probability index with ties, on the logit scale"
  st <- NULL; preps <- list(); has_tte <- FALSE; matched <- FALSE
  strata_vars <- character(0); stratum_weight <- "unstratified"
  tie_break <- "not applicable (DOOR route)"; missing_table <- NULL
  prespecified <- TRUE; hierarchy_source_text <- "given by the declared DOOR rank definitions"
  sens <- NULL
}

# =========================================================== DAYS-FREE ROUTE ==
if (identical(family, "days-free")) {
  dafx_col <- gv("dafx-col")
  if (is.null(dafx_col)) he_stop("MS_MISSING_PARAMETER", "--dafx-col is required for the days-free route.")
  if (!dafx_col %in% names(dat)) he_stop("MS_MISSING_COLUMN", "--dafx-col '%s' is not a column.", dafx_col)
  dafx_method <- gv("dafx-method")
  if (is.null(dafx_method)) {
    he_stop("MS_MISSING_PARAMETER",
            paste0("HE-14: --dafx-method median-difference|proportional-odds is required. The two routes ",
                   "estimate different things and the published literature uses both; the choice has to ",
                   "be declared, not defaulted."))
  }
  if (!dafx_method %in% c("median-difference", "proportional-odds")) {
    he_stop("MS_INVALID_PARAMETER", "--dafx-method must be median-difference or proportional-odds.")
  }
  v <- suppressWarnings(as.numeric(dat[[dafx_col]]))
  if (any(is.na(v))) he_stop("MS_MISSING_VALUE", "HE-11: %d participant(s) have no days-alive-and-free value.", sum(is.na(v)))
  if (any(v < 0)) he_stop("MS_INVALID_INPUT", "--dafx-col has negative values.")
  death_col <- gv("death-col")
  n_dead <- c(NA_real_, NA_real_)
  if (!is.null(death_col)) {
    if (!death_col %in% names(dat)) he_stop("MS_MISSING_COLUMN", "--death-col '%s' is not a column.", death_col)
    dv <- suppressWarnings(as.numeric(dat[[death_col]]))
    if (any(!dv %in% c(0, 1))) he_stop("MS_INVALID_INPUT", "--death-col must be coded 0/1.")
    bad <- dv == 1 & v != 0
    if (any(bad)) {
      he_stop("MS_INVALID_INPUT",
              paste0("HE-14: %d participant(s) are marked as having died yet carry a non-zero number of ",
                     "days alive and free. Death must be coded as 0 days before this analysis."), sum(bad))
    }
    n_dead <- c(sum(dv == 1 & arm == treat_level), sum(dv == 1 & arm == control_level))
  }
  covf <- NULL
  df_res <- he_days_free(v[arm == treat_level], v[arm == control_level], dafx_method,
                         conf_level, seed, 2000, covf, NULL)
  if (identical(dafx_method, "proportional-odds")) note_pkg("MASS", "proportional-odds regression", "used")
  result <- list(dafx = df_res, n_dead = n_dead,
                 n_t = df_res$n_t, n_c = df_res$n_c)
  interval_withheld <- FALSE
  engine_text <- sprintf("Analysis route: %s. Interval: %s.", dafx_method, df_res$ci_method)
  ci_sentence <- df_res$ci_method
  st <- NULL; preps <- list(); has_tte <- FALSE; matched <- FALSE
  strata_vars <- character(0); stratum_weight <- "unstratified"
  tie_break <- "not applicable (days-free route)"; missing_table <- NULL
  prespecified <- TRUE; hierarchy_source_text <- "not applicable to this route"
  sens <- NULL
}

# hce_render.R is the CONTINUATION of this script, not a library: it is sourced
# into this environment and finishes the run (tables, figures, drafts, machine
# result, provenance, release scan, promotion). It lives in its own file only
# because a single 1500-line command script is worse to maintain than two.
source(file.path(here, "hce_render.R"))

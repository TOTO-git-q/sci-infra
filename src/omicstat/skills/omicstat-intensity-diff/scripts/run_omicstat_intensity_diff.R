# run_omicstat_intensity_diff.R -- two-group differential abundance on an intensity matrix (limma or Welch).
# 1 locate shared | 2 parse | 3 validate | 4 input | 5 compute | 6 render | 7 QC | 8 provenance | 9 closing line.
options(error = function() { cat(geterrmessage(), file = stderr()); quit(status = 1, save = "no") })
.this <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
.module <- dirname(dirname(.this))
.shared <- normalizePath(file.path(.module, "..", "_shared", "scripts"))
for (f in c("args.R", "engine_run.R", "module_kit.R", "feature_table.R", "handoff.R", "fig_all.R")) source(file.path(.shared, f))
for (f in c("omicstat_intensity_diff_core.R", "omicstat_intensity_diff_qc.R", "omicstat_intensity_diff_report.R")) source(file.path(dirname(.this), f))
SPEC <- os_arg_spec(
  usage = "Rscript run_omicstat_intensity_diff.R --matrix <file> --samples <file> --reference <level> --target <level> --log2-transform <yes|no> --outdir <dir> [options]",
  description = "Two-group differential abundance on a feature-by-sample intensity matrix with limma-trend moderated t or Welch t and BH adjustment.",
  flags = list(
    os_flag("matrix", "path", required = TRUE, must_exist = TRUE, help = "feature-by-sample intensity CSV/TSV (first column feature ID); NA marks a missing value"),
    os_flag("samples", "path", required = TRUE, must_exist = TRUE, help = "sample table with the sample ID column and the condition column"),
    os_flag("sample-col", "string", default = "sample", help = "sample ID column of the sample table"),
    os_flag("condition", "string", default = "condition", help = "column holding the two compared groups"),
    os_flag("reference", "string", required = TRUE, help = "reference (denominator) group"),
    os_flag("target", "string", required = TRUE, help = "target (numerator) group; positive log2 fold change means higher here"),
    os_flag("log2-transform", "enum", required = TRUE, values = c("yes", "no"), help = "yes: the matrix holds linear intensities and log2 is applied; no: it is already log2; never inferred"),
    os_flag("zero-as-missing", "bool", help = "with --log2-transform yes: treat zero intensities as missing instead of refusing them"),
    os_flag("test", "enum", default = "limma", values = c("limma", "welch"), help = "limma-trend moderated t, or Welch two-sample t per feature"),
    os_flag("min-valid", "int", default = 2L, range = c(2, 100000), help = "minimum observed values per group for a feature to be tested"),
    os_flag("features", "path", must_exist = TRUE, help = "optional feature annotation CSV with feature_id and the --class-col column"),
    os_flag("class-col", "string", requires = "features", help = "optional feature-annotation column naming the feature class (per-class summary)"),
    os_flag("alpha", "num", default = 0.05, range = c(0.000001, 0.5), help = "BH threshold for the reported calls"),
    os_flag("top-n", "int", default = 30L, range = c(2, 500), help = "maximum features in the top heatmap"),
    os_flag("pca-ntop", "int", default = 500L, range = c(2, 100000), help = "most variable complete features used by the PCA"),
    os_flag("label-n", "int", default = 5L, range = c(0, 30), help = "labelled features per direction in the volcano plot"),
    os_flag("outdir", "path", required = TRUE, help = "output directory"),
    os_flag("spec", "path", must_exist = TRUE, help = "replay a resolved spec"),
    os_flag("seed", "int", default = 20260925L, help = "recorded random seed"),
    os_flag("journal", "enum", default = "nature", values = c("nature", "cell", "science", "generic"), help = "figure preset")))
a <- os_parse_args(SPEC, os_spec_argv(commandArgs(trailingOnly = TRUE)))
if (isTRUE(a$help)) { os_print_help(SPEC); quit(status = 0) }
argv <- os_canonical_argv(SPEC, a)
set.seed(a$seed)
options(omicstat.journal = a$journal)
dir.create(a$outdir, recursive = TRUE, showWarnings = FALSE)
outdir <- normalizePath(a$outdir, winslash = "/")
elog <- os_engine_log_new(outdir)
prep <- os_engine_capture(oid_prepare(a), "input", elog)
res <- os_engine_capture(oid_compute(prep, a), "compute", elog)
qc <- os_engine_capture(omicstat_intensity_diff_report(res, prep, a, outdir, argv, .module, basename(.this)), "render", elog)
cat(sprintf("%d of %d rules triggered; read %s first\n", qc$n_triggered, qc$n_rules, qc$read_first))

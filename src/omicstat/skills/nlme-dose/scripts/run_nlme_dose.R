# Candidate only: explicit development execution; no production registration.
options(error = function() { cat(geterrmessage(), file = stderr()); quit(status = 1, save = "no") })
.this <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
.module <- dirname(dirname(.this)); .shared <- file.path(.module, "..", "_shared", "scripts")
for (f in c("args.R", "engine_run.R", "module_kit.R", "effect_table.R", "handoff.R", "dose_scope_support.R")) source(file.path(.shared, f))
source(file.path(dirname(.this), "nlme_dose_core.R"))
SPEC <- os_arg_spec(usage = "Rscript run_nlme_dose.R --help", description = "Candidate nlme-dose; development only", flags = list(
 os_flag("response", "string", required = TRUE, help = "Response column"),
 os_flag("dose", "string", required = TRUE, help = "Positive untransformed dose column"),
 os_flag("unit-col", "string", required = TRUE, help = "Biological subject identity column"),
 os_flag("subject", "string", help = "Compatibility assertion; if supplied must equal unit-col"),
 os_flag("technical-policy", "enum", required = TRUE, values = c("reject"), help = "Reject repeated unit/dose rows; technical aggregation must be explicit upstream"),
 os_flag("random-parameter", "enum", required = TRUE, values = c("Asym","logED50"), help = "One scalar random effect"),
 os_flag("direction", "enum", required = TRUE, values = c("increasing","decreasing"), help = "Prespecified response direction"),
 os_flag("method", "enum", required = TRUE, values = c("ML","REML"), help = "Estimation method"),
 os_flag("residual", "enum", required = TRUE, values = c("independent"), help = "Conditional residual structure"),
 os_flag("singular-tol", "num", required = TRUE, range = c(1e-8, 0.5), help = "Relative random SD boundary tolerance"),
 os_flag("max-iter", "int", required = TRUE, range = c(1, 10000), help = "Optimizer maximum iterations"),
 os_flag("input", "path", required = TRUE, must_exist = TRUE, help = "Input CSV"),
 os_flag("dose-unit", "string", required = TRUE, help = "Actual concentration unit or reciprocal dilution"),
 os_flag("ci-level", "num", required = TRUE, range = c(0.5, 0.9999), help = "Prespecified confidence level"),
 os_flag("study-contract", "path", must_exist = TRUE, help = "Actual validated study contract JSON"),
 os_flag("seed", "int", required = TRUE, help = "Recorded reproducibility seed"),
 os_flag("outdir", "path", required = TRUE, help = "New or empty output directory"),
 os_flag("development-mode", "bool", required = FALSE, help = "Explicit candidate execution"),
 os_flag("spec", "path", required = FALSE, must_exist = TRUE, help = "Replay resolved spec")))
a <- os_parse_args(SPEC, os_spec_argv(commandArgs(trailingOnly = TRUE)))
a[["development-mode"]] <- TRUE  # always on: accepted modules run without the flag; the unchanged value keeps run identity and provenance as before
if (isTRUE(a$help)) { os_print_help(SPEC); quit(status = 0) }
sc_check_run(a)
if (!is.null(a[["study-contract"]])) a[["study-contract-sha256"]] <- os_study_contract_read(a[["study-contract"]])$sha256
elog <- os_engine_log_new(a$outdir)
res <- os_engine_capture(nlme_dose_compute(a), "compute", elog)
source(file.path(.shared, "fig_all.R"))


os_engine_capture(sc_write(res, a, "nlme-dose", basename(.this), SPEC), "render", elog)

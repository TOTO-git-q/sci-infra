#!/usr/bin/env Rscript
# Pure synthetic tests. No original study data, external downloads, or installs.
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L]))
root <- dirname(dirname(script))
source(file.path(root, "scripts", "descdist_core.R"))
source(file.path(root, "scripts", "descdist_cli.R"))
source(file.path(root, "tests", "test_harness.R"))
harness <- dd_test_harness()
check <- harness$check
same <- function(a, b, tol = 1e-10) stopifnot(isTRUE(all.equal(a, b, tolerance = tol, check.attributes = FALSE)))
fails <- function(expr, code) {
  caught <- tryCatch({force(expr); NULL}, error = function(e) e)
  stopifnot(inherits(caught, "descdist_error"), identical(caught$code, code))
}
none <- list(method = "none")
base_spec <- function(analysis = "distribution_comparison") list(
  spec_version = "descdist.v1", analysis = analysis, id = "person", outcome = "value",
  group = "arm", group_levels = c("A", "B"), reference_group = "A",
  quantile_grid = c(0.1, 0.5, 0.9), inference = none, make_figures = FALSE)
synthetic <- data.frame(person = sprintf("synthetic_%04d", 1:400),
  arm = rep(c("A", "B"), each = 200), value = c(1:200, (1:200) + 2), stringsAsFactors = FALSE)
metric <- function(result, statistic, group = "B") result$metrics[
  result$metrics$statistic == statistic & result$metrics$group == group, , drop = FALSE]

check("inverse empirical quantile preserves ties", {
  z <- dd_weighted(c(0, 0, 2, 2, 2, 9, 9, 10), rep(1, 8), c(.25, .5, .75))
  same(z$quantile, c(0, 2, 9))
})
check("weighted inverse is not averaging adjacent values", {
  z <- dd_weighted(c(0, 100), c(.5, .5), c(.5, .5001), c(-1, 0, 99, 100))
  same(z$quantile, c(0, 100)); same(z$cdf, c(0, .5, .5, 1))
})
check("global weight rescaling is invariant", {
  a <- dd_weighted(c(1, 2, 3), c(1, 2, 3), c(.2, .5, .9))
  b <- dd_weighted(c(1, 2, 3), c(1, 2, 3) * 1e200, c(.2, .5, .9))
  same(a, b)
})
check("zero weights have no contribution", {
  same(dd_weighted(c(1, 999), c(1, 0), .5)$quantile, 1)
  fails(dd_weighted(c(1, 2), c(0, 0)), "INVALID_WEIGHTS")
})
check("shifted distributions recover all fixed contrasts", {
  r <- dd_analyze(synthetic, base_spec())
  same(metric(r, "mean_difference")$estimate, 2)
  same(metric(r, "quantile_difference")$estimate, c(2, 2, 2))
  same(metric(r, "smd")$estimate, 2 / sd(1:200))
})
check("difference sign follows explicit reference", {
  s <- base_spec(); s$reference_group <- "B"
  same(metric(dd_analyze(synthetic, s), "mean_difference", "A")$estimate, -2)
})
check("row order does not change descriptive results", {
  same(dd_analyze(synthetic, base_spec())$metrics,
       dd_analyze(synthetic[400:1, ], base_spec())$metrics)
})
check("no probability endpoint or data-dependent grid", {
  s <- base_spec(); s$quantile_grid <- c(0, .5, 1)
  fails(dd_analyze(synthetic, s), "INVALID_SPEC")
  s$quantile_grid <- c(.5, .5); fails(dd_analyze(synthetic, s), "INVALID_SPEC")
})
check("unknown parameters and invalid scalars fail", {
  s <- base_spec(); s$automatic_cutoff <- TRUE
  fails(dd_analyze(synthetic, s), "INVALID_SPEC")
  s <- base_spec(); s$min_cell_n <- 9
  fails(dd_analyze(synthetic, s), "INVALID_SPEC")
  s <- base_spec(); s$inference <- list(method = "none", seed = TRUE)
  fails(dd_analyze(synthetic, s), "INVALID_SPEC")
})
check("IDs checked before complete case filtering", {
  d <- synthetic; d$person[2] <- d$person[1]; d$value[2] <- NA
  fails(dd_analyze(d, base_spec()), "NON_UNIQUE_PERSON")
})
check("confirmed internal row_key is the default identifier", {
  d <- synthetic; names(d)[names(d) == "person"] <- "row_key"
  s <- base_spec(); s$id <- NULL
  same(metric(dd_analyze(d, s), "mean_difference")$estimate, 2)
})
check("unknown group is not silently dropped", {
  d <- synthetic; d$arm[1] <- "unplanned"
  fails(dd_analyze(d, base_spec()), "UNDECLARED_GROUP")
})
check("nonfinite or censored numeric values rejected", {
  for (bad in c("<5", "Inf", "NaN", "word")) {
    d <- synthetic; d$value <- as.character(d$value); d$value[1] <- bad
    fails(dd_analyze(d, base_spec()), "INVALID_COLUMN")
  }
})
check("complete cases are explicit", {
  d <- synthetic; d$value[1] <- NA
  r <- dd_analyze(d, base_spec())
  stopifnot("COMPLETE_CASE_EXCLUSIONS" %in% unlist(r$guardrails$warnings))
  same(metric(r, "mean", "A")$n, 199)
})
check("small group suppresses counts and derived contrasts", {
  d <- synthetic[c(1:9, 201:400), ]
  r <- dd_analyze(d, base_spec())
  stopifnot(all(is.na(metric(r, "mean", "A")$n)), all(is.na(metric(r, "mean_difference")$estimate)),
            all(is.na(metric(r, "quantile_difference")$estimate)))
})
check("declared empty group is retained as inestimable, not replaced", {
  r <- dd_analyze(synthetic[synthetic$arm == "A", ], base_spec())
  stopifnot(is.na(metric(r, "mean", "B")$estimate), is.na(metric(r, "mean", "B")$n),
            is.na(metric(r, "mean_difference")$estimate), is.na(metric(r, "smd")$estimate))
})
check("a clean run has no findings and no blocking count", {
  g <- dd_analyze(synthetic, base_spec())$guardrails
  stopifnot(identical(g$status, "completed"), length(g$findings) == 0L, identical(g$blocking, 0L))
})
check("every suppression code is explained by a finding naming code, message and group", {
  r <- dd_analyze(synthetic[c(1:9, 201:400), ], base_spec())
  g <- r$guardrails; stopifnot(identical(g$status, "completed_with_suppression"), length(g$findings) > 0L)
  codes <- vapply(g$findings, function(z) z$code, character(1))
  warned <- unique(unlist(strsplit(unlist(g$warnings), ";", fixed = TRUE)))
  stopifnot(all(warned %in% codes), "GROUP_N_BELOW_MINIMUM" %in% codes)
  hit <- g$findings[[which(codes == "GROUP_N_BELOW_MINIMUM" & vapply(g$findings, function(z) identical(z$group, "A"), logical(1)))[1L]]]
  stopifnot(nzchar(hit$message), !isTRUE(hit$blocking), "mean" %in% unlist(hit$statistics), 0.5 %in% unlist(hit$grid))
  # every withheld metric row is covered by a finding for its group and one of its codes
  w <- r$metrics[nzchar(r$metrics$suppression), , drop = FALSE]
  for (k in seq_len(nrow(w))) {
    cs <- strsplit(w$suppression[k], ";", fixed = TRUE)[[1L]]
    stopifnot(any(vapply(g$findings, function(z) z$code %in% cs && identical(z$group, w$group[k]), logical(1))))
  }
  # findings never carry counts or numeric person-level values
  txt <- paste(unlist(lapply(g$findings, function(z) z$message)), collapse = " ")
  stopifnot(!grepl("[0-9]", txt))
})
check("wholly suppressed result carries a blocking finding", {
  r <- dd_analyze(synthetic[c(1:5, 201:205), ], base_spec())
  g <- r$guardrails
  codes <- vapply(g$findings, function(z) z$code, character(1))
  stopifnot("NO_RELEASABLE_ESTIMATES" %in% codes, identical(g$blocking, 1L),
            isTRUE(g$findings[[which(codes == "NO_RELEASABLE_ESTIMATES")]]$blocking))
})
check("nonstandard fixed labels retain exact reference and ordering", {
  d <- synthetic; d$arm <- ifelse(d$arm == "A", "reference|F:1", "comparaison 空格")
  s <- base_spec(); s$group_levels <- c("reference|F:1", "comparaison 空格"); s$reference_group <- s$group_levels[1]
  r <- dd_analyze(d, s)
  same(metric(r, "mean_difference", "comparaison 空格")$estimate, 2)
})
check("quantile tails have additional support guard", {
  d <- synthetic[c(1:20, 201:220), ]
  r <- dd_analyze(d, base_spec())
  z <- metric(r, "quantile", "A")
  stopifnot(is.na(z$estimate[1]), is.finite(z$estimate[2]), is.na(z$estimate[3]))
})
check("neighboring released quantiles cannot isolate rare positive increments", {
  s <- base_spec(); s$quantile_grid <- c(.1, .105, .15)
  r <- dd_analyze(synthetic, s)
  z <- metric(r, "quantile", "A")
  stopifnot(is.finite(z$estimate[1]), is.na(z$estimate[2]), is.finite(z$estimate[3]))
})

std_data <- expand.grid(arm = c("A", "B"), age = c("young", "old"), sex = c("F", "M"),
                       replicate = 1:40, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
std_data$person <- paste0("synthetic_standard_", seq_len(nrow(std_data)))
std_data$value <- ifelse(std_data$age == "young", 10, 30) + ifelse(std_data$arm == "B", 5, 0)
target <- list(list(age = "young", sex = "F", weight = .35), list(age = "young", sex = "M", weight = .35),
               list(age = "old", sex = "F", weight = .15), list(age = "old", sex = "M", weight = .15))
std_spec <- function(analysis = "direct_standardization") {
  s <- base_spec(analysis); s$strata <- c("age", "sex"); s$standard_population <- target; s
}
check("direct standardization uses fixed common weights", {
  r <- dd_analyze(std_data, std_spec())
  same(metric(r, "mean", "A")$estimate, 16)
  same(metric(r, "mean", "B")$estimate, 21)
  same(metric(r, "mean_difference")$estimate, 5)
})
check("missing positive target cell never triggers renormalization", {
  d <- std_data[!(std_data$arm == "B" & std_data$age == "old" & std_data$sex == "F"), ]
  r <- dd_analyze(d, std_spec())
  stopifnot(is.na(metric(r, "mean", "B")$estimate), is.na(metric(r, "mean_difference")$estimate))
  same(metric(r, "mean", "A")$estimate, 16)
})
check("one small target cell suppresses entire standardized group", {
  bad <- which(std_data$arm == "B" & std_data$age == "old" & std_data$sex == "F")
  r <- dd_analyze(std_data[-bad[10:40], ], std_spec())
  stopifnot(is.na(metric(r, "mean", "B")$estimate), is.na(metric(r, "mean", "B")$effective_n))
})
check("target weights cannot be silently renormalized", {
  s <- std_spec(); s$standard_population[[1]]$weight <- .4
  fails(dd_analyze(std_data, s), "INVALID_WEIGHTS")
})
check("duplicate target cells rejected", {
  s <- std_spec(); s$standard_population[[2]] <- s$standard_population[[1]]
  fails(dd_analyze(std_data, s), "DUPLICATE_TARGET_CELL")
})
check("joint distribution means mixing CDFs not quantiles", {
  r <- dd_analyze(std_data, std_spec("joint_standardization"))
  same(metric(r, "quantile", "A")$estimate, c(10, 10, 30))
  stopifnot(metric(r, "quantile", "A")$estimate[2] != 16)
})
check("joint mode requires multiple stratifiers", {
  s <- std_spec("joint_standardization"); s$strata <- "age"
  fails(dd_analyze(std_data, s), "INVALID_SPEC")
})
check("reserved internal column names cannot overwrite measurements", {
  s <- std_spec(); s$strata <- c(".y", "sex")
  fails(dd_analyze(std_data, s), "INVALID_SPEC")
  s <- base_spec(); s$id <- s$outcome
  fails(dd_analyze(synthetic, s), "INVALID_SPEC")
})
check("stratum key separator collision is impossible", {
  d <- data.frame(a = c("x|y", "x"), b = c("z", "y|z"))
  stopifnot(length(unique(dd_cell_key(d, c("a", "b")))) == 2)
})
check("binary rates are proportions with event/complement privacy", {
  d <- std_data; d$value <- as.numeric(d$replicate <= 20)
  s <- std_spec(); s$estimand <- "proportion"
  r <- dd_analyze(d, s); same(metric(r, "proportion", "A")$estimate, .5)
  d$value <- as.numeric(d$replicate <= 9)
  stopifnot(is.na(metric(dd_analyze(d, s), "proportion", "A")$estimate))
})
check("binary mode rejects nonbinary values", {
  s <- std_spec(); s$estimand <- "proportion"
  fails(dd_analyze(std_data, s), "INVALID_BINARY_OUTCOME")
})

w_spec <- list(spec_version = "descdist.v1", analysis = "weighted_quantiles", id = "person", outcome = "value",
               weight = "w", quantile_grid = c(.1, .5, .9), cdf_grid = c(20, 100, 180), inference = none, make_figures = FALSE)
w_data <- synthetic[1:200, ]; w_data$w <- 1
check("weighted quantiles and fixed CDF grid", {
  r <- dd_analyze(w_data, w_spec)
  same(metric(r, "quantile", "all")$estimate, c(20, 100, 180))
  same(metric(r, "cdf", "all")$estimate, c(.1, .5, .9))
})
check("CDF cannot isolate a rare increment between released nodes", {
  s <- w_spec; s$cdf_grid <- c(20, 21, 30)
  z <- metric(dd_analyze(w_data, s), "cdf", "all")
  stopifnot(is.na(z$estimate[2])); same(z$estimate[c(1, 3)], c(.1, .15))
})
check("CDF tail with rare complement is suppressed", {
  s <- w_spec; s$cdf_grid <- c(1, 100, 199, 200)
  z <- metric(dd_analyze(w_data, s), "cdf", "all")
  stopifnot(is.na(z$estimate[1]), is.finite(z$estimate[2]), all(is.na(z$estimate[3:4])))
})
check("dominant weights cannot masquerade as large support", {
  d <- w_data; d$w[1] <- 10000
  r <- dd_analyze(d, w_spec)
  stopifnot(all(is.na(r$metrics$estimate)))
})
check("weights missing, zero and negative handled explicitly", {
  d <- w_data; d$w[1] <- -1
  fails(dd_analyze(d, w_spec), "INVALID_WEIGHTS")
  d$w[1] <- NA; d$w[2] <- 0
  r <- dd_analyze(d, w_spec)
  stopifnot(all(c("COMPLETE_CASE_EXCLUSIONS", "ZERO_WEIGHT_EXCLUSIONS") %in% unlist(r$guardrails$warnings)))
})
check("no pretend survey interval", {
  s <- w_spec; s$inference <- list(method = "iid_stratified_bootstrap")
  fails(dd_analyze(w_data, s), "UNSUPPORTED_INFERENCE")
})

boot <- base_spec(); boot$inference <- list(method = "iid_stratified_bootstrap", replicates = 200L, seed = 104729L)
check("seeded bootstrap is reproducible and preserves caller RNG", {
  set.seed(19); before <- .Random.seed
  a <- dd_analyze(synthetic, boot)
  stopifnot(identical(before, .Random.seed))
  b <- dd_analyze(synthetic[400:1, ], boot)
  same(a$metrics, b$metrics)
  z <- metric(a, "mean_difference")
  stopifnot(z$ci_lower < z$ci_upper, z$bootstrap_valid == 200, z$ci_status == "pointwise_percentile_95")
})
check("constant resamples do not claim guaranteed precision", {
  d <- synthetic; d$value <- ifelse(d$arm == "A", 1, 2)
  r <- dd_analyze(d, boot)
  z <- metric(r, "mean_difference")
  stopifnot(is.na(z$ci_lower), z$ci_status == "degenerate_resamples_no_precision_claim",
            is.na(metric(r, "smd")$estimate))
})
check("bootstrap keeps stable metric identity with an empty comparison group", {
  r <- dd_analyze(synthetic[synthetic$arm == "A", ], boot)
  stopifnot(is.na(metric(r, "mean_difference")$ci_lower), is.na(metric(r, "smd")$estimate))
})
check("core return contains only aggregate result material", {
  r <- dd_analyze(synthetic, base_spec())
  stopifnot(!any(c("data", "draws", "ids") %in% names(r)), !any(grepl("synthetic_", unlist(r$metrics))))
  count <- r$metrics$n; stopifnot(all(is.na(count) | count >= 10))
})

check("test harness collects multiple errors and continues", {
  h <- dd_test_harness(quiet = TRUE)
  h$check("first failure", stop("one"))
  h$check("success after failure", stopifnot(TRUE))
  h$check("second failure", stop("two"))
  z <- h$summary(print = FALSE)
  stopifnot(z$total == 3L, z$passed == 1L, z$failed == 2L, z$exit_status == 1L,
    identical(vapply(z$failures, function(f) f$name, character(1)), c("first failure", "second failure")))
})
check("ungrouped weighted mode does not partially match group_levels", {
  old <- options(warnPartialMatchDollar = TRUE)
  tryCatch({
    r <- withCallingHandlers(dd_analyze(w_data, w_spec), warning = function(w) stop(w))
    same(metric(r, "mean", "all")$estimate, 100.5)
    stopifnot(is.null(r$spec[["group"]]), identical(r$spec$group_levels, "all"))
  }, finally = options(old))
})
check("ungrouped direct standardization stays ungrouped", {
  s <- std_spec(); s$group <- NULL; s$group_levels <- NULL; s$reference_group <- NULL
  r <- dd_analyze(std_data, s)
  same(metric(r, "mean", "all")$estimate, 18.5)
  stopifnot(!any(grepl("difference", r$metrics$statistic)))
})
check("ungrouped joint standardization stays ungrouped", {
  s <- std_spec("joint_standardization"); s$group <- NULL; s$group_levels <- NULL; s$reference_group <- NULL
  r <- dd_analyze(std_data, s)
  same(metric(r, "mean", "all")$estimate, 18.5)
  same(metric(r, "quantile", "all")$estimate, c(10, 15, 35))
})
check("group metadata without a group is rejected by exact lookup", {
  s <- w_spec; s$group_levels <- "all"
  fails(dd_analyze(w_data, s), "INVALID_SPEC")
})
check("interval columns are ordered lower then upper", {
  cols <- names(dd_analyze(synthetic, base_spec())$metrics)
  stopifnot(match("ci_lower", cols) + 1L == match("ci_upper", cols))
})
check("CLI parser accepts alias equals and underscore options", {
  a <- dd_parse_cli(c("--data=x.csv", "--out=y", "--analysis=weighted_quantiles", "--cdf_grid=1,2"))
  stopifnot(a$outdir == "y", is.null(a[["out"]]), a$cdf_grid == "1,2")
  fails(dd_parse_cli(c("--data", "x", "--out", "y", "--outdir", "z")), "INVALID_CLI")
  fails(dd_parse_cli(c("--data", "x", "--outdir", "y", "--prefix", "../escape")), "INVALID_CLI")
  fails(dd_parse_cli(c("--data", "x", "--outdir", "y", "--mystery", "z")), "INVALID_CLI")
})

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  harness$skip("CLI/JSON integration tests: jsonlite unavailable")
} else {
  temporary <- tempfile("descdist_synthetic_tests_"); dir.create(temporary)
  data_path <- file.path(temporary, "data.csv"); spec_path <- file.path(temporary, "spec.json")
  utils::write.csv(synthetic, data_path, row.names = FALSE)
  cli_spec <- base_spec(); cli_spec$make_figures <- TRUE
  jsonlite::write_json(cli_spec, spec_path, auto_unbox = TRUE, pretty = TRUE)
  runner <- file.path(root, "scripts", "run_descdist.R")
  prefix <- "review_v2"
  out_file <- function(out, suffix, subdir = "") file.path(out, subdir, paste0(prefix, "_", suffix))
  new_out <- function() tempfile("out-", tmpdir = temporary)
  invoke <- function(args) {
    log <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
      c(shQuote(runner), vapply(args, shQuote, character(1))), stdout = TRUE, stderr = TRUE))
    list(log = log, status = attr(log, "status") %||% 0L)
  }
  run_cli <- function(out, spec = spec_path, flag = "--outdir", extra = character())
    invoke(c("--data", data_path, "--spec", spec, flag, out, "--prefix", prefix, extra))
  read_json <- function(path) jsonlite::fromJSON(path, simplifyVector = FALSE)
  fingerprint <- function(out) {
    files <- sort(list.files(out, recursive = TRUE, full.names = TRUE, all.files = TRUE, no.. = TRUE))
    files <- files[!dir.exists(files)]
    setNames(unname(tools::md5sum(files)), substring(files, nchar(out) + 2L))
  }
  failure_path <- function(log) sub("^FAILURE_GUARDRAILS: ", "", grep("^FAILURE_GUARDRAILS: ", log, value = TRUE))
  check("CLI help lists every supported parameter without analysis", {
    z <- invoke("--help"); help <- paste(z$log, collapse = "\n")
    stopifnot(z$status == 0L)
    for (flag in c("--outdir", "--out PATH", "--prefix", "--spec", "--analysis", "--inference", "--make-figures"))
      stopifnot(grepl(flag, help, fixed = TRUE))
  })
  check("CLI creates prefixed aggregate artifacts and shared records", {
    out <- new_out(); z <- run_cli(out)
    stopifnot(z$status == 0L, file.exists(out_file(out, "manifest.json")))
    m <- read_json(out_file(out, "manifest.json"))
    stopifnot(m$module == "descriptive-distribution", m$module_version == "0.2.0", m$no_patient_rows_exported)
    rows <- utils::read.csv(out_file(out, "estimates.csv", "tables"), stringsAsFactors = FALSE)
    stopifnot(!any(grepl("synthetic_", unlist(rows))),
      match("ci_lower", names(rows)) < match("ci_upper", names(rows)))
    stopifnot(file.exists(out_file(out, "conditions.csv", "qc")), file.exists(out_file(out, "case_flow.csv", "tables")))
    files <- list.files(out, recursive = TRUE)
    stopifnot(all(startsWith(basename(files), paste0(prefix, "_"))))
    declared <- c(paste0(prefix, "_manifest.json"),
      vapply(m$tables, function(x) x$path, character(1)), vapply(m$figures, function(x) x$path, character(1)), unlist(m$ancillary))
    stopifnot(setequal(files, declared))
    if (capabilities("png")) {
      types <- vapply(m$figures, function(x) x$figure_type, character(1))
      stopifnot(all(types %in% c("quantile_grid_curve", "grouped_bar")))
      for (f in m$figures) stopifnot(identical(readBin(file.path(out, f$path), "raw", n = 8),
        as.raw(c(137, 80, 78, 71, 13, 10, 26, 10))))
    }
    for (f in files[grepl("\\.(json|csv)$", files)]) {
      text <- paste(readLines(file.path(out, f), warn = FALSE), collapse = "\n")
      stopifnot(!grepl("synthetic_|row_key|--data|--spec", text))
    }
  })
  check("legacy out alias retains a working CLI", {
    out <- new_out(); z <- run_cli(out, flag = "--out")
    stopifnot(z$status == 0L, file.exists(out_file(out, "manifest.json")))
  })
  check("inline and file JSON have equal estimates and spec hashes", {
    a <- new_out(); b <- new_out()
    text <- as.character(jsonlite::toJSON(cli_spec, auto_unbox = TRUE))
    stopifnot(run_cli(a)$status == 0L, run_cli(b, spec = text)$status == 0L)
    same(read_json(out_file(a, "manifest.json"))$spec_md5, read_json(out_file(b, "manifest.json"))$spec_md5)
    same(unname(tools::md5sum(out_file(a, "estimates.csv", "tables"))), unname(tools::md5sum(out_file(b, "estimates.csv", "tables"))))
  })
  check("flat CLI matches nested JSON with inference object", {
    out <- new_out()
    z <- invoke(c("--data", data_path, "--outdir", out, "--prefix", prefix,
      "--analysis", "distribution_comparison", "--id", "person", "--outcome", "value",
      "--group", "arm", "--group-levels", '["A","B"]', "--reference-group", "A",
      "--quantile-grid", "0.1,0.5,0.9", "--inference", '{"method":"none"}', "--make-figures", "false"))
    stopifnot(z$status == 0L)
    actual <- utils::read.csv(out_file(out, "estimates.csv", "tables"), stringsAsFactors = FALSE)
    expected <- dd_analyze(synthetic, base_spec())$metrics
    same(actual$estimate, expected$estimate)
    stopifnot(read_json(out_file(out, "manifest.json"))$inference$method == "none")
  })
  check("flat CLI supports standard population arrays and numeric flags", {
    local_data <- file.path(temporary, "standard.csv")
    utils::write.csv(std_data, local_data, row.names = FALSE)
    out <- new_out()
    z <- invoke(c("--data", local_data, "--outdir", out, "--prefix", prefix,
      "--analysis", "direct_standardization", "--id", "person", "--outcome", "value",
      "--strata", "age,sex", "--standard-population", as.character(jsonlite::toJSON(target, auto_unbox = TRUE)),
      "--inference-method", "none", "--seed", "123", "--replicates", "200", "--min-cell-n", "10", "--make-figures", "false"))
    stopifnot(z$status == 0L)
    actual <- utils::read.csv(out_file(out, "estimates.csv", "tables"), stringsAsFactors = FALSE)
    same(actual$estimate[actual$statistic == "mean"], 18.5)
  })
  check("CLI reused directory writes sidecar without altering any old file", {
    out <- new_out(); stopifnot(run_cli(out)$status == 0L)
    before <- fingerprint(out); z <- run_cli(out)
    stopifnot(z$status != 0L); same(before, fingerprint(out))
    f <- failure_path(z$log)
    stopifnot(length(f) == 1L, file.exists(f), !startsWith(normalizePath(f), paste0(normalizePath(out), "/")))
    stopifnot(read_json(f)$code == "OUTPUT_EXISTS")
    first <- unname(tools::md5sum(f)); again <- run_cli(out)
    second <- failure_path(again$log)
    stopifnot(again$status != 0L, second != f, read_json(second)$code == "OUTPUT_EXISTS")
    same(first, unname(tools::md5sum(f))); same(before, fingerprint(out))
    trailing <- run_cli(paste0(out, "/")); third <- failure_path(trailing$log)
    stopifnot(trailing$status != 0L, length(third) == 1L,
      !startsWith(normalizePath(third, winslash = "/"), paste0(normalizePath(out, winslash = "/"), "/")))
    same(before, fingerprint(out))
  })
  check("CLI output file collision is preserved and reported", {
    out <- new_out(); writeLines("existing bytes", out)
    before <- tools::md5sum(out); z <- run_cli(out)
    stopifnot(z$status != 0L); same(before, tools::md5sum(out))
    f <- failure_path(z$log); stopifnot(length(f) == 1L, read_json(f)$code == "OUTPUT_EXISTS")
  })
  check("CLI reports invalid specification without row values", {
    s <- base_spec(); s$min_cell_n <- 1
    out <- new_out(); z <- run_cli(out, as.character(jsonlite::toJSON(s, auto_unbox = TRUE)))
    stopifnot(z$status != 0L, !file.exists(out_file(out, "manifest.json")))
    g <- read_json(out_file(out, "guardrails.json"))
    stopifnot(g$status == "failed", g$code == "INVALID_SPEC")
    stopifnot(length(g$findings) == 1L, g$findings[[1L]]$code == "INVALID_SPEC", isTRUE(g$findings[[1L]]$blocking),
              nzchar(g$findings[[1L]]$message), g$blocking == 1L)
    c <- utils::read.csv(out_file(out, "conditions.csv", "qc"), stringsAsFactors = FALSE)
    stopifnot(nrow(c) >= 1L, all(c$call == "" | is.na(c$call)), any(c$ms_code == "MS_DESCDIST_INVALID_SPEC"))
  })
  check("spec JSON and flat values cannot be mixed", {
    out <- new_out(); z <- run_cli(out, extra = c("--outcome", "other"))
    stopifnot(z$status != 0L, read_json(out_file(out, "guardrails.json"))$code == "INVALID_CLI")
  })
  check("remote spec strings are rejected without attempting downloads", {
    out <- new_out(); z <- run_cli(out, "https://invalid.example/spec.json")
    stopifnot(z$status != 0L, read_json(out_file(out, "guardrails.json"))$code == "INVALID_SPEC")
  })
  check("JSON helper and shared helper never replace core null semantics", {
    before <- get("%||%")
    record <- dd_run_record(file.path(root, "..", "_shared", "scripts", "run_record.R"))
    stopifnot(identical(before, get("%||%")), identical(NA_real_ %||% 99, NA_real_))
    record$ms_run_stop()
  })
  check("shared condition record removes sensitive original messages and calls", {
    record <- dd_run_record(file.path(root, "..", "_shared", "scripts", "run_record.R"))
    out <- new_out()
    caught <- suppressWarnings(tryCatch(record$ms_capture({
      stopifnot(record$ms_run_start(out, prefix, module = "descriptive-distribution"))
      warning("synthetic_SECRET_row_value file=/private/input.csv")
      stop("synthetic_SECRET_error", call. = TRUE)
    }), error = function(e) e))
    stopifnot(inherits(caught, "error"))
    rows <- record$ms_conditions()
    record$ms_run_stop()
    stopifnot(nrow(rows) >= 1L, !any(grepl("synthetic_SECRET|/private|input.csv", unlist(rows))),
      all(rows$call == "" | is.na(rows$call)))
  })
  check("case flow adds no raw counts for suppressed groups or rare exclusions", {
    d <- synthetic[c(1:9, 201:400), ]; d$value[10] <- NA
    r <- dd_analyze(d, base_spec())
    record <- dd_run_record(file.path(root, "..", "_shared", "scripts", "run_record.R"))
    out <- new_out()
    record$ms_capture({
      stopifnot(record$ms_run_start(out, prefix, module = "descriptive-distribution"))
      dd_release_case_flow(record, r)
    })
    f <- record$ms_case_flow(); record$ms_run_stop()
    stopifnot(nrow(f) == 1L, f$n == 199, f$n_remaining == 199, is.na(f$n_events), f$stage == "analysed")
  })
  check("wholly suppressed case flow is a header-only table", {
    d <- synthetic[c(1:9, 201:209), ]; r <- dd_analyze(d, base_spec())
    record <- dd_run_record(file.path(root, "..", "_shared", "scripts", "run_record.R"))
    out <- new_out()
    record$ms_capture({
      stopifnot(record$ms_run_start(out, prefix, module = "descriptive-distribution"))
      dd_release_case_flow(record, r)
    })
    record$ms_run_stop()
    stopifnot(nrow(utils::read.csv(out_file(out, "case_flow.csv", "tables"))) == 0L)
  })
  check("malformed input does not export parser data or local file paths", {
    broken <- file.path(temporary, "synthetic_SECRET_input.csv")
    # Duplicate IDs fail even if excluded later; the raw ID must not escape.
    d <- synthetic; d$person[2] <- d$person[1]
    utils::write.csv(d, broken, row.names = FALSE)
    out <- new_out()
    z <- invoke(c("--data", broken, "--outdir", out, "--prefix", prefix, "--spec", spec_path))
    stopifnot(z$status != 0L)
    for (f in list.files(out, recursive = TRUE, full.names = TRUE)) {
      text <- paste(readLines(f, warn = FALSE), collapse = "\n")
      stopifnot(!grepl("synthetic_|row_key|--data|--spec", text))
    }
  })
  check("remote data strings are rejected without attempting downloads", {
    out <- new_out()
    z <- invoke(c("--data", "https://invalid.example/data.csv", "--outdir", out,
      "--prefix", prefix, "--spec", spec_path))
    stopifnot(z$status != 0L, read_json(out_file(out, "guardrails.json"))$code == "INVALID_DATA_PATH")
  })
  example_data <- expand.grid(group = c("reference", "comparison"), age_band = c("60s", "70s"),
    sex = c("F", "M"), replicate = 1:40, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  example_data$row_key <- paste0("synthetic_example_", seq_len(nrow(example_data)))
  example_data$score <- 2 * example_data$replicate + ifelse(example_data$group == "comparison", 3, 0)
  example_data$fixed_weight <- 1
  example_csv <- file.path(temporary, "example_data.csv")
  utils::write.csv(example_data, example_csv, row.names = FALSE)
  run_example <- function(mode) {
    out <- new_out()
    z <- invoke(c("--data", example_csv, "--outdir", out, "--prefix", prefix,
      "--spec", file.path(root, "references", "examples", paste0(mode, ".spec.json"))))
    stopifnot(z$status == 0L, read_json(out_file(out, "manifest.json"))$analysis == mode)
    for (f in list.files(out, pattern = "\\.(json|csv)$", recursive = TRUE, full.names = TRUE)) {
      text <- paste(readLines(f, warn = FALSE), collapse = "\n")
      stopifnot(!grepl("synthetic_example_|row_key", text))
    }
  }
  check("published distribution comparison example CLI", run_example("distribution_comparison"))
  check("published direct standardization example CLI", run_example("direct_standardization"))
  check("published joint standardization example CLI", run_example("joint_standardization"))
  check("published weighted quantiles example CLI", run_example("weighted_quantiles"))
  # Cleanup contains only test-created synthetic artifacts and failure sidecars.
  unlink(temporary, recursive = TRUE)
}
summary <- harness$summary()
quit(status = summary$exit_status)

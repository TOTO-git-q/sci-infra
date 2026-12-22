# run_smoke_test.R -- module omicstat-intensity-diff. ASCII only on purpose.
# requires: limma ggplot2 jsonlite digest
# Checks: call registry, default drift, flag docs, lint, direct limma and Welch replays,
# log2 transform, contrast sign, --min-valid, --class-col, zero handling, figures,
# handoff, --spec replay, refusals.csv, anchors.json, golden baseline.
# OMICSTAT_WRITE_GOLDEN=1 rewrites tests/golden_manifest.csv from this run.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
module_dir <- dirname(here)
suite <- normalizePath(file.path(module_dir, "..", ".."))
shared <- file.path(suite, "skills", "_shared", "scripts")
for (f in c("calls_check.R", "module_kit.R", "feature_table.R", "handoff.R")) source(file.path(shared, f))
failures <- character(0)
check <- function(cond, msg) { if (isTRUE(cond)) cat("PASS:", msg, "\n") else { cat("FAIL:", msg, "\n"); failures <<- c(failures, msg) } }
sha <- function(p) digest::digest(file = p, algo = "sha256")
tmp <- file.path(Sys.getenv("OMICSTAT_TEST_TMP", tempdir()), "omicstat-intensity-diff-smoke")
unlink(tmp, recursive = TRUE); dir.create(tmp, recursive = TRUE)
entry <- file.path(module_dir, "scripts", "run_omicstat_intensity_diff.R")
rscript <- file.path(R.home("bin"), "Rscript")
run <- function(args) {
  out <- suppressWarnings(system2(rscript, c(shQuote(entry), args), stdout = TRUE, stderr = TRUE))
  list(status = attr(out, "status") %||% 0L, out = out)
}
read_full <- function(d) utils::read.csv(file.path(d, "tables", "intensity_full.csv"), stringsAsFactors = FALSE)
read_ft <- function(d) utils::read.csv(file.path(d, "tables", "feature_table.csv"), stringsAsFactors = FALSE)

# ---- static checks ------------------------------------------------------------
scripts <- list.files(file.path(module_dir, "scripts"), pattern = "[.]R$", full.names = TRUE)
reg <- file.path(module_dir, "scripts", "calls_registry.json")
cc <- check_calls(scripts, reg); check(cc$ok, paste("call registry consistent", paste(cc$problems, collapse = "; ")))
dd <- check_default_drift(reg); check(dd$ok, paste("no default drift", paste(dd$problems, collapse = "; ")))
py <- Sys.which("python3")
if (nzchar(py)) for (tool in c("check_defaults.py", "check_flag_docs.py", "lint_r.py")) {
  arg <- if (tool == "lint_r.py") file.path(module_dir, "scripts") else module_dir
  o <- suppressWarnings(system2(py, c(shQuote(file.path(suite, "tools", tool)), shQuote(arg)), stdout = TRUE, stderr = TRUE))
  check((attr(o, "status") %||% 0L) == 0L, paste(tool, paste(o, collapse = " | ")))
}

# ---- synthetic fixture: 120 features x 12 samples, 15 truly shifted, 40 random NA ----
set.seed(20260925)
nf <- 120L; ns <- 12L
ids <- sprintf("F%03d", seq_len(nf)); sid <- sprintf("S%02d", seq_len(ns))
grp <- rep(c("ctrl", "trt"), each = ns / 2)
x <- matrix(stats::rnorm(nf * ns, mean = 20, sd = 1.2), nf, ns, dimnames = list(ids, sid))
x[1:15, grp == "trt"] <- x[1:15, grp == "trt"] + 2.5
x[sample.int(nf * ns, 40)] <- NA
x[100:104, -c(6, 12)] <- NA          # one observed value per group: untested at --min-valid 2
write_m <- function(m, path) utils::write.csv(data.frame(feature_id = rownames(m), m, check.names = FALSE), path, row.names = FALSE, na = "")
fx <- file.path(tmp, "fixtures"); dir.create(fx)
write_m(x, file.path(fx, "m_log2.csv")); write_m(2^x, file.path(fx, "m_linear.csv"))
utils::write.csv(data.frame(sample = sid, condition = grp), file.path(fx, "samples.csv"), row.names = FALSE)
cls <- rep(c("alpha", "beta", "gamma"), length.out = nf)
utils::write.csv(data.frame(feature_id = ids, cls = cls), file.path(fx, "features.csv"), row.names = FALSE)
xz <- 2^x; xz[110, 1] <- 0; xz[111, 2] <- 0
write_m(xz, file.path(fx, "m_zero.csv"))
xn <- 2^x; xn[1, 1] <- -1; write_m(xn, file.path(fx, "m_negative.csv"))
utils::write.csv(data.frame(sample = sid, condition = rep(c("ctrl", "trt", "other"), each = 4)), file.path(fx, "samples_three.csv"), row.names = FALSE)
utils::write.csv(data.frame(sample = sid, condition = c("ctrl", rep("trt", 11))), file.path(fx, "samples_single.csv"), row.names = FALSE)
utils::write.csv(data.frame(sample = sid[-1], condition = grp[-1]), file.path(fx, "samples_short.csv"), row.names = FALSE)
base <- c("--matrix", shQuote(file.path(fx, "m_log2.csv")), "--samples", shQuote(file.path(fx, "samples.csv")),
          "--reference", "ctrl", "--target", "trt", "--log2-transform", "no")
tested <- rowSums(!is.na(x[, grp == "ctrl"])) >= 2L & rowSums(!is.na(x[, grp == "trt"])) >= 2L
check(sum(tested) == 115L, sprintf("fixture: %d of %d features testable at the default --min-valid", sum(tested), nf))

# ---- limma on log2 input: replay of a direct limma call (anchor idf-01) ----------
a1 <- file.path(tmp, "limma"); r <- run(c(base, "--outdir", shQuote(a1)))
check(r$status == 0, paste("limma run", paste(utils::tail(r$out, 1), collapse = "")))
anchors <- jsonlite::fromJSON(file.path(here, "anchors.json"))
if (r$status == 0) {
  d <- stats::model.matrix(~ factor(grp, levels = c("ctrl", "trt")))
  tt <- limma::topTable(limma::eBayes(limma::lmFit(x[tested, ], d), trend = TRUE), coef = 2, number = Inf, sort.by = "none")
  full <- read_full(a1); m <- match(rownames(tt), full$feature_id)
  dif <- max(abs(full$log2fc[m] - tt$logFC), abs(full$pvalue[m] - tt$P.Value), abs(full$padj[m] - tt$adj.P.Val))
  check(!anyNA(m) && dif <= anchors$tolerance[anchors$id == "idf-01"], sprintf("anchor idf-01: module equals direct limma (max |diff| %.2e)", dif))
  ft <- read_ft(a1)
  check(nrow(ft) == sum(tested) && !any(is.na(ft$padj)) && isTRUE(all.equal(ft$padj, stats::p.adjust(ft$pvalue, "BH"), tolerance = 1e-4)) &&
          isTRUE(all.equal(full$padj[match(ft$feature_id, full$feature_id)], stats::p.adjust(full$pvalue[match(ft$feature_id, full$feature_id)], "BH"), tolerance = 1e-12)),
        "feature table: tested features only, padj is BH over exactly these features")
  unt <- full[!full$feature_id %in% rownames(tt), ]
  check(nrow(unt) == nf - sum(tested) && all(unt$filtered_reason == "too_few_values") && all(is.na(unt$padj)),
        "untested features stay in intensity_full.csv with the reason and no P value")
  check(sum(ft$padj < 0.05) >= 10L && all(ft$log2fc[ft$feature_id %in% ids[1:15] & ft$padj < 0.05] > 0), "the 15 shifted features are found, positive for trt vs ctrl")
  js <- jsonlite::fromJSON(file.path(a1, "results", "omicstat_intensity_diff_results.json"))
  check(js$n_tested == sum(tested) && js$n_untested == nf - sum(tested) && identical(js$test, "limma") && js$n_significant == sum(ft$padj < 0.05), "results JSON counts agree with the tables")
  check(isTRUE(js$limma_trend) && "mean_log2_intensity" %in% names(full) && !"mean_log2_all" %in% names(full) &&
          isTRUE(all.equal(ft$base_mean, full$mean_log2_intensity[match(ft$feature_id, full$feature_id)])) && all(ft$method == "limma-trend moderated t"),
        "limma-trend recorded; base_mean is the mean log2 intensity (mean_log2_intensity)")
  dr <- paste(readLines(file.path(a1, "draft", "methods_results.md"), warn = FALSE), collapse = "\n")
  check(grepl("Benjamini-Hochberg", dr, fixed = TRUE) && grepl("limma", dr, fixed = TRUE) && grepl("used as supplied", dr, fixed = TRUE) &&
          grepl("trend = TRUE", dr, fixed = TRUE) && grepl("not a linear-scale mean", dr, fixed = TRUE),
        "Methods name the test (limma-trend), the BH family, the input scale and what base_mean is")
  for (fg in c("volcano", "pca", "top_heatmap")) check(file.exists(file.path(a1, "figures", paste0(fg, ".png"))) && file.exists(file.path(a1, "figures", paste0(fg, ".figure_spec.json"))), paste("figure", fg))
  h <- read_handoff(a1, expect = list(feature_table = "feature_table", sample_table = "sample_table"))
  check(identical(h$module, "omicstat-intensity-diff"), "typed handoff readable (feature_table, sample_table)")
  rp <- file.path(tmp, "replay"); z <- run(c("--spec", shQuote(file.path(a1, "provenance", "resolved_spec.json")), "--outdir", shQuote(rp)))
  check(z$status == 0 && sha(file.path(a1, "tables", "feature_table.csv")) == sha(file.path(rp, "tables", "feature_table.csv")), "--spec replay gives a byte-identical feature table")
  gold <- c("tables/feature_table.csv", "tables/intensity_full.csv", "results/omicstat_intensity_diff_results.json", "figures/volcano.figure_spec.json")
  if (nzchar(Sys.getenv("OMICSTAT_WRITE_GOLDEN"))) { os_golden_write(module_dir, a1, gold); cat("golden manifest written\n") }
  gc <- os_golden_check(module_dir, a1)
  if (gc$status == "SKIP") cat("SKIP: golden baseline --", gc$reason, "\n") else check(gc$status == "PASS", paste("golden baseline", paste(gc$problems, collapse = ", ")))
  # contrast sign
  rv <- file.path(tmp, "reverse")
  z <- run(c("--matrix", shQuote(file.path(fx, "m_log2.csv")), "--samples", shQuote(file.path(fx, "samples.csv")), "--reference", "trt", "--target", "ctrl", "--log2-transform", "no", "--outdir", shQuote(rv)))
  fr <- read_full(rv); mm <- match(full$feature_id, fr$feature_id)
  check(z$status == 0 && max(abs(fr$log2fc[mm] + full$log2fc), na.rm = TRUE) < 1e-10 && max(abs(fr$pvalue[mm] - full$pvalue), na.rm = TRUE) < 1e-10, "swapping reference and target flips log2fc and keeps P")
  # log2 transform of linear intensities
  ln <- file.path(tmp, "linear")
  z <- run(c("--matrix", shQuote(file.path(fx, "m_linear.csv")), "--samples", shQuote(file.path(fx, "samples.csv")), "--reference", "ctrl", "--target", "trt", "--log2-transform", "yes", "--outdir", shQuote(ln)))
  fl <- read_full(ln)
  check(z$status == 0 && max(abs(fl$log2fc - full$log2fc), na.rm = TRUE) < 1e-8 && max(abs(fl$pvalue - full$pvalue), na.rm = TRUE) < 1e-8, "--log2-transform yes on 2^x reproduces the log2 run")
  # IDF-09: the same linear matrix declared log2 is a blocker; the log2 matrix is not
  q0 <- utils::read.csv(file.path(a1, "qc", "qc_results.csv"), stringsAsFactors = FALSE)
  check(identical(as.logical(q0$triggered[q0$id == "IDF-09"]), FALSE), "IDF-09 stays silent on a log2 matrix")
  lw <- file.path(tmp, "linear_as_log2")
  z <- run(c("--matrix", shQuote(file.path(fx, "m_linear.csv")), "--samples", shQuote(file.path(fx, "samples.csv")), "--reference", "ctrl", "--target", "trt", "--log2-transform", "no", "--outdir", shQuote(lw)))
  q9 <- if (z$status == 0) utils::read.csv(file.path(lw, "qc", "qc_results.csv"), stringsAsFactors = FALSE) else NULL
  check(!is.null(q9) && identical(q9$severity[q9$id == "IDF-09"], "blocker") && isTRUE(as.logical(q9$blocking[q9$id == "IDF-09"])),
        paste("IDF-09 blocks a linear matrix declared log2:", if (is.null(q9)) paste(utils::tail(z$out, 1), collapse = "") else q9$evidence[q9$id == "IDF-09"]))
  # --min-valid
  mv <- file.path(tmp, "minvalid")
  z <- run(c(base, "--min-valid", "5", "--outdir", shQuote(mv)))
  t5 <- rowSums(!is.na(x[, grp == "ctrl"])) >= 5L & rowSums(!is.na(x[, grp == "trt"])) >= 5L
  check(z$status == 0 && nrow(read_ft(mv)) == sum(t5) && sum(t5) < sum(tested), sprintf("--min-valid 5 tests %d features and shrinks the BH family", sum(t5)))
  # --class-col
  cl <- file.path(tmp, "class")
  z <- run(c(base, "--features", shQuote(file.path(fx, "features.csv")), "--class-col", "cls", "--outdir", shQuote(cl)))
  if (z$status == 0) {
    cs <- utils::read.csv(file.path(cl, "tables", "class_summary.csv"), stringsAsFactors = FALSE)
    fc <- read_full(cl); okc <- fc$filtered_reason != "too_few_values"
    want <- vapply(c("alpha", "beta", "gamma"), function(k) sum(okc & fc$feature_class == k & !is.na(fc$padj) & fc$padj < 0.05), 0L)
    check(identical(cs$feature_class, c("alpha", "beta", "gamma")) && identical(as.integer(cs$n_significant), unname(as.integer(want))) && sum(cs$n_features) == nf, "--class-col: per-class summary equals a direct count")
  } else check(FALSE, paste("--class-col run", paste(utils::tail(z$out, 1), collapse = "")))
}

# ---- Welch on log2 input: replay of a direct t.test per feature (anchor idf-02) -----
w1 <- file.path(tmp, "welch"); r <- run(c(base, "--test", "welch", "--outdir", shQuote(w1)))
check(r$status == 0, paste("welch run", paste(utils::tail(r$out, 1), collapse = "")))
if (r$status == 0) {
  fw <- read_full(w1); idx <- which(tested)
  p <- vapply(idx, function(i) stats::t.test(x[i, grp == "trt"], x[i, grp == "ctrl"])$p.value, 0)
  est <- vapply(idx, function(i) unname(diff(rev(stats::t.test(x[i, grp == "trt"], x[i, grp == "ctrl"])$estimate))), 0)
  m <- match(ids[idx], fw$feature_id)
  dif <- max(abs(fw$pvalue[m] - p), abs(fw$log2fc[m] - est), abs(fw$padj[m] - stats::p.adjust(p, "BH")))
  check(dif <= anchors$tolerance[anchors$id == "idf-02"], sprintf("anchor idf-02: module equals direct Welch t.test (max |diff| %.2e)", dif))
  check(all(read_ft(w1)$method == "Welch two-sample t"), "Welch feature table names its method")
}

# ---- zeros: refused by default, missing with --zero-as-missing -----------------------
zb <- c("--matrix", shQuote(file.path(fx, "m_zero.csv")), "--samples", shQuote(file.path(fx, "samples.csv")), "--reference", "ctrl", "--target", "trt", "--log2-transform", "yes")
z <- run(c(zb, "--outdir", shQuote(file.path(tmp, "zero_refused"))))
check(z$status != 0 && any(grepl("OS_INVALID_INPUT", z$out)), "linear zeros are refused without --zero-as-missing")
zo <- file.path(tmp, "zero_ok"); z <- run(c(zb, "--zero-as-missing", "--outdir", shQuote(zo)))
check(z$status == 0 && jsonlite::fromJSON(file.path(zo, "results", "omicstat_intensity_diff_results.json"))$n_zero_missing == 2L, "--zero-as-missing sets the zeros to missing and counts them")

# ---- refusals.csv ------------------------------------------------------------------
rf <- utils::read.csv(file.path(here, "refusals.csv"), stringsAsFactors = FALSE)
check(nrow(rf) >= 8L, sprintf("%d refusal cases declared", nrow(rf)))
for (i in seq_len(nrow(rf))) {
  argv <- gsub("{fixtures}", fx, jsonlite::fromJSON(rf$argv[i]), fixed = TRUE)
  o <- run(c(shQuote(argv), "--outdir", shQuote(file.path(tmp, paste0("refusal_", i)))))
  check(o$status != 0 && any(grepl(rf$expected_code[i], o$out, fixed = TRUE)), sprintf("refusal %s -> %s", rf$case[i], rf$expected_code[i]))
}
check(!file.exists(file.path(tmp, "Rplots.pdf")) && !file.exists(file.path(module_dir, "Rplots.pdf")), "no Rplots.pdf device leak")
if (length(failures)) { cat(length(failures), "check(s) FAILED\n"); quit(status = 1) } else cat("SMOKE PASSED\n")

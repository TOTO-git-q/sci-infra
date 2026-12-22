# ASCII only. Synthetic cell counts, independently solved odds and risk ratios.
local({
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  test_dir <- dirname(normalizePath(sub("^--file=", "", arg[1])))
  runner <- normalizePath(file.path(test_dir, "..", "scripts", "run_interaction.R"))
  work <- tempfile("interaction_scale_"); dir.create(work)
  cell <- function(a, b, events) data.frame(a = a, b = b, y = c(rep(1, events), rep(0, 100 - events)))
  dat <- rbind(cell(0, 0, 10), cell(1, 0, 20), cell(0, 1, 30), cell(1, 1, 50))
  csv <- file.path(work, "synthetic.csv"); write.csv(dat, csv, row.names = FALSE)
  out <- file.path(work, "out")
  args <- c(runner, "--data", csv, "--exposure-a", "a", "--exposure-b", "b", "--outcome", "y",
            "--model", "logistic", "--mode", "em", "--scale", "rr", "--outdir", out)
  log <- system2(file.path(R.home("bin"), "Rscript"), shQuote(args), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(log, "status")) && attr(log, "status") != 0) cat(paste(log, collapse = "\n"), "\n")
  stopifnot(is.null(attr(log, "status")) || attr(log, "status") == 0)
  tab <- read.csv(file.path(out, "tables", "int_scale_sensitivity.csv"))
  p <- c(.1, .2, .3, .5)
  odds <- p / (1 - p)
  oracle_or <- odds[4]/odds[1] - odds[2]/odds[1] - odds[3]/odds[1] + 1
  oracle_rr <- p[4]/p[1] - p[2]/p[1] - p[3]/p[1] + 1
  cat(sprintf("RERI: reported=[%.12f, %.12f] hand=[%.12f, %.12f]\n",
              tab$RERI[1], tab$RERI[2], oracle_or, oracle_rr))
  stopifnot(abs(tab$RERI[1] - oracle_or) < 1e-6, abs(tab$RERI[2] - oracle_rr) < 1e-6)
  prose <- paste(readLines(file.path(out, "draft", "int_methods.md")), collapse = " ")
  cat(sprintf("primary OR RERI=%.8f; sensitivity RR RERI=%.8f\n", tab$RERI[1], tab$RERI[2]))
  stopifnot(grepl("Primary additive-scale measures were computed from odds ratios", prose, fixed = TRUE),
            grepl("sensitivity analysis", prose, fixed = TRUE),
            !grepl("Additive-scale measures were computed on the rate-ratio scale", prose, fixed = TRUE))
  cat("PASS 6 / FAIL 0: requested RR sensitivity does not relabel the primary OR analysis\n")
})

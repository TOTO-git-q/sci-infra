# ASCII only. Confidence labels and interval endpoints must describe the same level.
local({
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  test_dir <- dirname(normalizePath(sub("^--file=", "", arg[1])))
  runner <- normalizePath(file.path(test_dir, "..", "scripts", "run_interaction.R"))
  work <- tempfile("interaction_ci_"); dir.create(work)
  cell <- function(a, b, events) data.frame(a = a, b = b, y = c(rep(1, events), rep(0, 100 - events)))
  dat <- rbind(cell(0, 0, 10), cell(1, 0, 20), cell(0, 1, 30), cell(1, 1, 50))
  csv <- file.path(work, "synthetic.csv"); write.csv(dat, csv, row.names = FALSE)
  for (alpha in c(0.10, 0.025)) {
    out <- file.path(work, paste0("alpha_", alpha))
    args <- c(runner, "--data", csv, "--exposure-a", "a", "--exposure-b", "b", "--outcome", "y",
              "--model", "logistic", "--mode", "em", "--scale", "or", "--ci-method", "both",
              "--alpha", alpha, "--outdir", out)
    log <- system2(file.path(R.home("bin"), "Rscript"), shQuote(args), stdout = TRUE, stderr = TRUE)
    if (!is.null(attr(log, "status")) && attr(log, "status") != 0) cat(paste(log, collapse = "\n"), "\n")
    stopifnot(is.null(attr(log, "status")) || attr(log, "status") == 0)
    cells <- read.csv(file.path(out, "tables", "int_knol_cells.csv"))
    row <- cells[cells$a_level == 1 & cells$b_level == 0, ]
    expected <- exp(log(2.25) + c(-1, 1) * qnorm(1 - alpha / 2) * sqrt(1/20 + 1/80 + 1/10 + 1/90))
    cat(sprintf("alpha=%g: reported=[%.8f, %.8f], hand=[%.8f, %.8f]\n",
                alpha, row$ci_low, row$ci_high, expected[1], expected[2]))
    # glm's final working weights differ slightly from the exact cell formula.
    stopifnot(max(abs(c(row$ci_low, row$ci_high) / expected - 1)) < 1e-4)
    label <- paste0(format(100 * (1 - alpha), trim = TRUE), "% CI")
    for (file in c("tables/int_knol_table.md", "draft/int_results.md")) {
      prose <- paste(readLines(file.path(out, file)), collapse = " ")
      cat(sprintf("alpha=%g: expected label %s in %s; interval=[%.8f, %.8f]\n",
                  alpha, label, file, row$ci_low, row$ci_high))
      stopifnot(grepl(label, prose, fixed = TRUE), !grepl("95% CI", prose, fixed = TRUE))
    }
  }
  cat("PASS 12 / FAIL 0: interaction CI endpoints and labels agree\n")
})

# ASCII only. Synthetic regression for the breakpoint confidence level.
local({
  arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  test_dir <- dirname(normalizePath(sub("^--file=", "", arg[1])))
  source(file.path(test_dir, "..", "scripts", "trend_core.R"), local = TRUE)
  yr <- 1981:2020
  set.seed(104)
  y <- exp(2 + 0.08 * (yr - 1981) - 0.13 * pmax(yr - 2001, 0) + rnorm(40, 0, 0.025))
  fits <- lapply(c(0.05, 0.10, 0.01), function(a) {
    set.seed(904)
    run_joinpoint(yr, y, 0.02 * y, kmax = 1, alpha = a)
  })
  stopifnot(all(vapply(fits, function(x) identical(x$n_breaks, 1L), logical(1))))
  for (i in seq_along(fits)) {
    a <- c(0.05, 0.10, 0.01)[i]
    jp <- fits[[i]]
    # Independent package call, not the module's CI extraction.
    oracle <- stats::confint(jp$fit, level = 1 - a)
    got <- unlist(jp$breakpoints[1, c("ci_low", "ci_high")], use.names = FALSE)
    expected <- as.numeric(oracle[1, 2:3])
    cat(sprintf("alpha=%.2f reported=[%.8f, %.8f] oracle=[%.8f, %.8f]\n",
                a, got[1], got[2], expected[1], expected[2]))
    stopifnot(isTRUE(all.equal(got, expected, tolerance = 1e-10)))
  }
  stopifnot(identical(fits[[1]]$breakpoints$year, fits[[2]]$breakpoints$year),
            identical(fits[[1]]$segments$slope, fits[[2]]$segments$slope))
  cat("PASS 6 / FAIL 0: joinpoint confidence-level regression\n")
})

#!/usr/bin/env Rscript
a <- commandArgs(FALSE); me <- sub("^--file=", "", a[grep("^--file=", a)][1])
shared <- normalizePath(file.path(dirname(me), "..", "scripts"))
source(file.path(shared, "survey_design.R")); source(file.path(shared, "mi_existing.R"))
bad <- function(expr) stopifnot(inherits(try(force(expr), silent = TRUE), "try-error"))
d <- data.frame(x = rep(1:2, 5) + rep(0:4, each = 2), w = 1, m = rep(1:5, each = 2))
mi <- ms_mi_sets(d, "m", weights = "w")
stopifnot(inherits(mi, "imputationList"), inherits(mi$designs, "svyimputationList"),
          mi$n_unweighted == 2L, identical(unname(mi$n_by_imputation), rep(2L, 5)),
          all(vapply(mi$imputations, function(x) !"m" %in% names(x), logical(1))))
q <- lapply(mi$imputations, function(d) c(mean = mean(d$x)))
u <- lapply(mi$imputations, function(d) matrix(var(d$x)/nrow(d), 1, 1))
p <- ms_mi_pool(q, u, rep(1, 5))
ref <- mitools::MIcombine(q, variances = u, df.complete = 1)
stopifnot(p$table$estimate == mean(vapply(q, `[`, numeric(1), 1)), p$table$estimate == 3.5,
          p$table$within_variance == .25, p$table$between_variance == 2.5,
          p$table$total_variance == 3.25, p$table$total_variance > p$table$within_variance,
          isTRUE(all.equal(unname(p$table$design_df), unname(ref$df))))
# Same values / zero between component still receive finite small-sample df.
z <- ms_mi_pool(rep(list(c(x = 2)), 5), rep(list(matrix(.5, 1, 1)), 5), 12)
stopifnot(z$table$between_variance == 0, is.finite(z$table$design_df), z$table$design_df < 12)
z0 <- ms_mi_pool(rep(list(c(x = 0)), 5), rep(list(matrix(0, 1, 1)), 5), 12)
stopifnot(z0$table$estimate == 0, z0$table$ci_low == 0, z0$table$ci_high == 0, is.na(z0$table$p_value))
bad(ms_mi_sets(d, "absent")); bad(ms_mi_sets(d[d$m == 1, ], "m"))
d0 <- d; d0$m[1] <- 0; bad(ms_mi_sets(d0, "m"))
d0$m[1] <- NA; bad(ms_mi_sets(d0, "m"))
stopifnot(is.na(ms_mi_sets(d[-1, ], "m")$n_unweighted))
bad(ms_mi_pool(q, u, Inf)); bad(ms_mi_pool(q, u, 0))
qbad <- q; names(qbad[[2]]) <- "different"; bad(ms_mi_pool(qbad, u, 10))
ubad <- u; ubad[[2]][1,1] <- -1; bad(ms_mi_pool(q, ubad, 10))
cat("PASS: two people x five sets, exact Rubin components, finite Barnard-Rubin df, full survey designs and failure boundaries\n")

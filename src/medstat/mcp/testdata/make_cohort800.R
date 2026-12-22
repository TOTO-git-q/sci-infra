#!/usr/bin/env Rscript
# Deterministic runtime fixture for the real MCP stdio smoke.  It is not a
# scientific reference dataset and is intentionally generated in the caller's
# isolated scratch directory.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("usage: make_cohort800.R OUTPUT.csv")
set.seed(20260905)
n <- 800L
bmi <- pmin(pmax(rnorm(n, 27, 4), 16), 45)
age <- rnorm(n, 55, 12)
male <- rbinom(n, 1, 0.48)
smoke <- rbinom(n, 1, plogis(-0.2 + 0.01 * (age - 55)))
prob <- plogis(-7 + 0.10 * bmi + 0.025 * age + 0.4 * male + 0.3 * smoke)
event <- rbinom(n, 1, prob)
utils::write.csv(data.frame(bmi = bmi, age = age, male = male, smoke = smoke, event = event),
                 args[[1]], row.names = FALSE)

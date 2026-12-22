#!/usr/bin/env Rscript
# run_verified.R -- cross-software verified cases for the medstat `agreement` module.
#
# Runs the module's real entry script (scripts/run_agreement.R) on published
# worked-example data into a temporary directory, reads the written tables,
# and compares them with values taken from the cited source or recomputed
# here from closed-form formulas that do not call vcd, irr or psych (the
# packages the engine uses). See REFERENCE.md for citations and tolerances.
#
# Output: one line per check
#   VERIFIED <case_id> <quantity> ok|FAIL got=<x> expected=<y> tol=<t>
# Exit status is non-zero if any check fails. ASCII only on purpose.

here <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
}, error = function(e) getwd())
ENGINE <- normalizePath(file.path(here, "..", "..", "scripts", "run_agreement.R"), winslash = "/", mustWork = TRUE)
RSCRIPT <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
WS <- file.path(tempdir(), sprintf("agreement_verified_%d", Sys.getpid()))
unlink(WS, recursive = TRUE); dir.create(WS, recursive = TRUE)
on.exit(unlink(WS, recursive = TRUE), add = TRUE)
p <- function(...) file.path(WS, ...)

N_FAIL <- 0L
fmt <- function(x) if (length(x) != 1 || is.na(x)) "NA" else formatC(x, digits = 7, format = "g")
check <- function(case, qty, got, expected, tol) {
  good <- length(got) == 1 && is.finite(got) && abs(got - expected) <= tol
  if (!good) N_FAIL <<- N_FAIL + 1L
  cat(sprintf("VERIFIED %s %s %s got=%s expected=%s tol=%s\n", case, qty,
              if (good) "ok" else "FAIL", fmt(got), fmt(expected), fmt(tol)))
}
run_engine <- function(case, args) {
  out <- suppressWarnings(system2(RSCRIPT, c(shQuote(ENGINE), vapply(args, shQuote, character(1))),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(out, "status"); if (is.null(status)) status <- 0L
  if (status != 0L) {
    cat(paste(tail(out, 30), collapse = "\n"), "\n")
    check(case, "engine_exit_status", as.numeric(status), 0, 0)
  }
  status == 0L
}
eff <- function(dir, prefix) utils::read.csv(file.path(dir, "tables", paste0(prefix, "_effects.csv")),
                                             stringsAsFactors = FALSE, check.names = FALSE)

# ============================================================================
# Case 1: sas_freq_skin -- SAS PROC FREQ "Agreement Study" (SkinCondition).
# Published: simple kappa 0.3449, ASE 0.0724, 95% CL 0.2030-0.4868.
# Weighted kappas recomputed from the Fleiss-Cohen-Everitt (1969) formulas.
# ============================================================================
lv <- c("terrible", "poor", "marginal", "clear")
skin <- data.frame(derm1 = rep(lv, each = 4), derm2 = rep(lv, times = 4),
                   n = c(10, 4, 1, 0,  5, 10, 12, 2,  2, 4, 12, 5,  0, 2, 6, 13))
utils::write.csv(skin, p("skin.csv"), row.names = FALSE)
writeLines(c('derm1: "Dermatologist 1"', 'derm2: "Dermatologist 2"',
             'terrible: "Terrible"', 'poor: "Poor"', 'marginal: "Marginal"', 'clear: "Clear"',
             'population: "the dermatology sample"', 'measurement: "skin condition rating"'),
           p("labels_skin.yaml"))

# Closed-form kappa and Fleiss-Cohen-Everitt (1969) large-sample ASE, written
# from the SAS/STAT FREQ "Tests and Measures of Agreement" formulas.
fce_kappa <- function(counts, w) {
  n <- sum(counts); pij <- counts / n; k <- nrow(pij)
  pr <- rowSums(pij); pc <- colSums(pij)
  po <- sum(w * pij); pe <- sum(w * outer(pr, pc))
  kap <- (po - pe) / (1 - pe)
  wbar_i <- as.vector(w %*% pc)          # sum_j p.j w_ij
  wbar_j <- as.vector(t(w) %*% pr)       # sum_i p_i. w_ij
  term <- 0
  for (i in 1:k) for (j in 1:k)
    term <- term + pij[i, j] * (w[i, j] - (wbar_i[i] + wbar_j[j]) * (1 - kap))^2
  var <- (term - (kap - pe * (1 - kap))^2) / ((1 - pe)^2 * n)
  list(kappa = kap, ase = sqrt(var))
}
tab <- matrix(skin$n, 4, 4, byrow = TRUE)
idx <- outer(1:4, 1:4, function(i, j) abs(i - j))
w_none <- diag(4)
w_lin <- 1 - idx / 3
w_quad <- 1 - idx^2 / 9
z <- stats::qnorm(0.975)
ref_none <- fce_kappa(tab, w_none)
ref_lin <- fce_kappa(tab, w_lin)
ref_quad <- fce_kappa(tab, w_quad)

case <- "sas_freq_skin"
if (run_engine(case, c("--analysis", "kappa", "--input", p("skin.csv"), "--format", "counts",
                       "--rater-cols", "derm1,derm2", "--count-col", "n", "--scale", "ordinal",
                       "--levels", paste(lv, collapse = ","), "--weights", "both",
                       "--outdir", p("out1"), "--prefix", "skin", "--labels", p("labels_skin.yaml")))) {
  e <- eff(p("out1"), "skin")
  row <- function(id) e[e$analysis_id == id, , drop = FALSE]
  un <- row("kappa_none"); li <- row("kappa_linear"); qu <- row("kappa_quadratic")
  # Published SAS values (4 decimals) -> tolerance 5e-5 of rounding plus 1e-5.
  check(case, "simple_kappa_vs_SAS", un$estimate, 0.3449, 6e-5)
  check(case, "simple_kappa_lcl_vs_SAS", un$ci_low, 0.2030, 6e-5 * 3)
  check(case, "simple_kappa_ucl_vs_SAS", un$ci_high, 0.4868, 6e-5 * 3)
  # Closed-form recomputation (tight).
  check(case, "simple_kappa_closed_form", un$estimate, ref_none$kappa, 1e-8)
  check(case, "simple_kappa_lcl_closed_form", un$ci_low, ref_none$kappa - z * ref_none$ase, 1e-6)
  check(case, "linear_weighted_kappa_closed_form", li$estimate, ref_lin$kappa, 1e-8)
  check(case, "linear_weighted_kappa_lcl_closed_form", li$ci_low, ref_lin$kappa - z * ref_lin$ase, 1e-6)
  check(case, "linear_weighted_kappa_ucl_closed_form", li$ci_high, ref_lin$kappa + z * ref_lin$ase, 1e-6)
  check(case, "quadratic_weighted_kappa_closed_form", qu$estimate, ref_quad$kappa, 1e-8)
  check(case, "quadratic_weighted_kappa_lcl_closed_form", qu$ci_low, ref_quad$kappa - z * ref_quad$ase, 1e-6)
}

# ============================================================================
# Case 2: bland_altman_1986_pefr -- Bland & Altman (1986) Lancet, Table 1,
# first Wright and first mini-Wright reading, 17 subjects, difference
# Wright minus mini-Wright. Published: mean difference -2.1 l/min, SD 38.8,
# 95% CI of the bias -22.0 to 17.8 l/min.
# ============================================================================
wright <- c(494, 395, 516, 434, 476, 557, 413, 442, 650, 433, 417, 656, 267, 478, 178, 423, 427)
mini   <- c(512, 430, 520, 428, 500, 600, 364, 380, 658, 445, 432, 626, 260, 477, 259, 350, 451)
pefr <- data.frame(subject = sprintf("S%02d", 1:17), wright = wright, mini = mini)
utils::write.csv(pefr, p("pefr.csv"), row.names = FALSE)
writeLines(c('wright: "Wright peak flow meter"', 'mini: "Mini Wright peak flow meter"',
             'population: "the Bland-Altman PEFR sample"',
             'measurement: "peak expiratory flow rate"'), p("labels_pefr.yaml"))
d <- wright - mini; n <- length(d); s <- stats::sd(d); tq <- stats::qt(0.975, n - 1)
se_loa_1999 <- s * sqrt(1 / n + 1.96^2 / (2 * (n - 1)))   # Bland & Altman 1999, section 3
case <- "bland_altman_1986_pefr"
if (run_engine(case, c("--analysis", "bland-altman", "--input", p("pefr.csv"), "--id-col", "subject",
                       "--method-a-col", "wright", "--method-b-col", "mini", "--difference", "a-minus-b",
                       "--units", "l/min", "--outdir", p("out2"), "--prefix", "pefr",
                       "--labels", p("labels_pefr.yaml")))) {
  ba <- utils::read.csv(p("out2", "tables", "pefr_bland_altman.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  e <- eff(p("out2"), "pefr")
  getv <- function(pattern) {
    hit <- ba[grepl(pattern, ba[[1]], ignore.case = TRUE), , drop = FALSE]
    if (nrow(hit) == 0) return(NA_real_)
    suppressWarnings(as.numeric(hit[1, 2]))
  }
  bias_row <- e[grepl("bias", e$analysis_id, ignore.case = TRUE), , drop = FALSE][1, ]
  lo_row <- e[grepl("lower", e$analysis_id, ignore.case = TRUE), , drop = FALSE][1, ]
  up_row <- e[grepl("upper", e$analysis_id, ignore.case = TRUE), , drop = FALSE][1, ]
  # Published values (1 decimal) -> tolerance 0.05 + float slack.
  check(case, "bias_vs_paper", bias_row$estimate, -2.1, 0.051)
  check(case, "bias_ci_lower_vs_paper", bias_row$ci_low, -22.0, 0.051 + 0.1)  # paper rounds SE to 9.4 first
  check(case, "bias_ci_upper_vs_paper", bias_row$ci_high, 17.8, 0.051 + 0.1)
  # Closed-form recomputation (tight).
  check(case, "bias_closed_form", bias_row$estimate, mean(d), 1e-8)
  check(case, "bias_ci_lower_closed_form", bias_row$ci_low, mean(d) - tq * s / sqrt(n), 1e-6)
  check(case, "loa_lower_closed_form", lo_row$estimate, mean(d) - 1.96 * s, 1e-6)
  check(case, "loa_upper_closed_form", up_row$estimate, mean(d) + 1.96 * s, 1e-6)
  check(case, "loa_lower_ci_lower_closed_form", lo_row$ci_low, mean(d) - 1.96 * s - tq * se_loa_1999, 1e-6)
  check(case, "loa_upper_ci_upper_closed_form", up_row$ci_high, mean(d) + 1.96 * s + tq * se_loa_1999, 1e-6)
}

# ============================================================================
# Case 3: shrout_fleiss_1979 -- Shrout & Fleiss (1979) Table 2 (6 targets x
# 4 judges). Published (Table 4): ICC(2,1) = .29, ICC(3,1) = .71.
# Closed-form two-way ANOVA mean squares + Shrout-Fleiss / McGraw-Wong F
# interval for ICC(3,1), written here from the formulas (no irr/psych call).
# ============================================================================
sf <- matrix(c(9, 2, 5, 8,  6, 1, 3, 2,  8, 4, 6, 8,  7, 1, 2, 6,  10, 5, 6, 9,  6, 2, 4, 7),
             ncol = 4, byrow = TRUE)
sfd <- data.frame(target = sprintf("T%d", 1:6), j1 = sf[, 1], j2 = sf[, 2], j3 = sf[, 3], j4 = sf[, 4])
utils::write.csv(sfd, p("sf.csv"), row.names = FALSE)
writeLines(c('j1: "Judge 1"', 'j2: "Judge 2"', 'j3: "Judge 3"', 'j4: "Judge 4"',
             'population: "the Shrout-Fleiss targets"', 'measurement: "rating"'), p("labels_sf.yaml"))
ns <- nrow(sf); k <- ncol(sf); gm <- mean(sf)
ss_r <- k * sum((rowMeans(sf) - gm)^2); ss_c <- ns * sum((colMeans(sf) - gm)^2)
ss_t <- sum((sf - gm)^2); ss_e <- ss_t - ss_r - ss_c
bms <- ss_r / (ns - 1); jms <- ss_c / (k - 1); ems <- ss_e / ((ns - 1) * (k - 1))
icc21 <- (bms - ems) / (bms + (k - 1) * ems + k * (jms - ems) / ns)
icc31 <- (bms - ems) / (bms + (k - 1) * ems)
f31 <- bms / ems
fl <- f31 / stats::qf(0.975, ns - 1, (ns - 1) * (k - 1))
fu <- f31 * stats::qf(0.975, (ns - 1) * (k - 1), ns - 1)
icc31_lo <- (fl - 1) / (fl + k - 1); icc31_hi <- (fu - 1) / (fu + k - 1)
sf_args <- function(out, pop, def) c("--analysis", "icc", "--input", p("sf.csv"), "--id-col", "target",
  "--rater-cols", "j1,j2,j3,j4", "--icc-model", "auto", "--same-raters", "true",
  "--rater-population", pop, "--icc-definition", def, "--icc-unit", "single",
  "--outdir", p(out), "--prefix", "sf", "--labels", p("labels_sf.yaml"))
case <- "shrout_fleiss_1979"
if (run_engine(case, sf_args("out3a", "random", "agreement"))) {
  e <- eff(p("out3a"), "sf")[1, ]
  check(case, "icc_2_1_vs_paper", e$estimate, 0.29, 0.0051)
  check(case, "icc_2_1_closed_form", e$estimate, icc21, 1e-8)
}
if (run_engine(case, sf_args("out3b", "fixed", "consistency"))) {
  e <- eff(p("out3b"), "sf")[1, ]
  check(case, "icc_3_1_vs_paper", e$estimate, 0.71, 0.0051)
  check(case, "icc_3_1_closed_form", e$estimate, icc31, 1e-8)
  check(case, "icc_3_1_ci_lower_closed_form", e$ci_low, icc31_lo, 1e-6)
  check(case, "icc_3_1_ci_upper_closed_form", e$ci_high, icc31_hi, 1e-6)
}

cat(sprintf("verified agreement: %d failure(s)\n", N_FAIL))
quit(status = if (N_FAIL > 0L) 1L else 0L, save = "no")

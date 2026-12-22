# ps_core.R -- core statistical engine for propensity-score. ASCII only on
# purpose (Windows R under a GBK locale mangles UTF-8 source; see
# _shared/docs/CONVENTIONS.md rule 2).
#
# Implements research/phase2/P2-propensity-score.md: a propensity-score
# model built once (with a design-matrix condition-number guard and a
# converged-glm guard), a pre-method-choice overlap diagnostic, three
# effect estimators run side by side (1:1 nearest-neighbour matching on the
# logit(PS) with a correctly-scaled caliper, inverse-probability-of-
# treatment weighting, and overlap weighting), a pooled-SD / std-binary
# cobalt balance table with SMD + variance ratio + KS (P values banned from
# the post-match/post-weight table), a combined Love plot, method-specific
# variance (cluster-robust for matching, HC0/svyglm for weighting), an
# exact-balance self-check for overlap weighting, and an unadjusted +
# multivariable-regression reference pair (Elze 2017's "PS is not always
# better than covariate adjustment" argument).
#
# This file assumes _shared/scripts/survey_design.R, effect_table.R and
# forest.R have already been source()'d by the caller (run_ps.R does this
# once, in that order) -- it does not source them itself so it stays
# testable/sourceable on its own for anyone who already has those loaded
# under a different working-directory convention (same convention as
# assoc-workflow/scripts/assoc_core.R).

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

.ps_stop <- function(code, msg) stop(sprintf("%s: %s", code, msg), call. = FALSE)
.ps_warn <- function(code, msg) warning(sprintf("%s: %s", code, msg), call. = FALSE)

#' Ensure a PNG has an opaque white background, including plots rendered by a
#' shared helper that does not expose a background argument. Keep this local so
#' the module remains responsible for every PNG it emits.
make_png_opaque <- function(path) {
  if (requireNamespace("png", quietly = TRUE)) {
    image <- png::readPNG(path)
    if (length(dim(image)) == 3L && dim(image)[3] == 4L) {
      alpha <- image[, , 4]
      rgb <- image[, , 1:3, drop = FALSE]
      for (channel in seq_len(3L)) rgb[, , channel] <- rgb[, , channel] * alpha + (1 - alpha)
      png::writePNG(rgb, target = path)
    }
    return(invisible(path))
  }
  if (requireNamespace("magick", quietly = TRUE)) {
    image <- magick::image_read(path)
    magick::image_write(magick::image_background(image, "white", flatten = TRUE), path = path, format = "png")
    return(invisible(path))
  }
  .ps_stop("MS_MISSING_PACKAGE", "png or magick is required to guarantee opaque PNG figures")
}

csv_list <- function(v) {
  if (is.null(v) || !nzchar(v)) return(character(0))
  p <- trimws(strsplit(v, ",", fixed = TRUE)[[1]])
  p[nzchar(p)]
}

#' apply_var_labels(): map raw column names to reader-facing display names.
#' Reader-facing text must never fall back to a machine column name: callers
#' supply the appropriate generic phrase when --labels has no entry.
apply_var_labels <- function(x, var_labels, fallback = "the variable") {
  if (!length(x)) return(x)
  x <- as.character(x)
  hit <- !is.na(x) & !is.null(var_labels) & length(var_labels) & x %in% names(var_labels)
  if (any(hit)) x[hit] <- unname(var_labels[x[hit]])
  x[!is.na(x) & !hit] <- fallback
  x
}

#' Convert cobalt/model-matrix names to reader-facing names. An expanded
#' factor is linked back to its labelled parent (Race: Black), and an
#' unlabelled variable gets a generic phrase rather than a raw name.
reader_balance_labels <- function(x, var_labels = NULL) {
  x <- as.character(x)
  out <- apply_var_labels(x, var_labels, fallback = "Covariate")
  if (is.null(var_labels) || !length(var_labels)) return(out)
  parents <- names(var_labels)[order(nchar(names(var_labels)), decreasing = TRUE)]
  for (i in seq_along(x)) {
    if (x[i] %in% names(var_labels)) next
    parent <- parents[startsWith(x[i], paste0(parents, "_"))][1]
    if (!is.na(parent) && length(parent)) {
      level <- substring(x[i], nchar(parent) + 2L)
      if (tolower(level) == "hispan") level <- "Hispanic"
      out[i] <- sprintf("%s: %s", var_labels[[parent]], tools::toTitleCase(gsub("[_]+", " ", level)))
    }
  }
  out
}
# =========================================================== 0. utilities ===

#' Kish's effective sample size: (sum w)^2 / sum(w^2). Reduces to n when all
#' weights are equal.
ess <- function(w) {
  w <- w[!is.na(w)]
  if (!length(w)) return(NA_real_)
  (sum(w))^2 / sum(w^2)
}

#' A short, stable hash of the covariate set + complete-case N behind an
#' estimate, so effects_by_method.csv rows and figures can be auto-checked
#' as coming from the same PS model spec (same mechanism as
#' P0-assoc-workflow.md sec 7's model_spec_hash, reused here rather than
#' reinvented).
model_spec_hash <- function(treatment, confounders, n_cc) {
  s <- paste(c(treatment, sort(confounders), as.character(n_cc)), collapse = "|")
  .ps_djb2_hash(s)
}
#' No hashing package is a hard dependency of this suite; this is a simple,
#' deterministic, dependency-free string hash (djb2) -- adequate for "did
#' the covariate set/N change between two runs", not a security hash.
#' Arithmetic is kept in double precision (R doubles carry 53 bits, well
#' clear of the values %% 2147483647 produces at every step) specifically
#' to avoid integer-overflow NAs: h*33L as INTEGER arithmetic overflows
#' silently to NA (with a warning) once h exceeds .Machine$integer.max/33,
#' which happens within the first few characters of any non-trivial
#' string -- verified while building this file (every model_spec_hash
#' came out "NA" until this was switched to double arithmetic).
.ps_djb2_hash <- function(s) {
  h <- 5381
  for (ch in utf8ToInt(s)) h <- (h * 33 + ch) %% 2147483647
  sprintf("%08x", as.integer(h))
}

# ==================================================== 1. data preparation ===

#' Validate and coerce the treatment column to 0/1, erroring on anything
#' that is not exactly two levels (PS methods are a binary-exposure
#' technique -- P2-propensity-score.md sec 12.3, PS-11 in this engine's own
#' numbering: continuous exposures belong in rcs-analysis).
#'
#' Which level counts as "treated" defaults to sort(unique(x))[2] (so a
#' plain 0/1 column always treats 1 as treated), but this is a silent guess
#' for anything else (a string- or 1/2-coded column) -- `treated_level`
#' lets the caller (--treated-level) pin it explicitly instead. Either way
#' the choice is reported by run_ps.R via PS-TRTLVL, never left implicit.
coerce_binary_treatment <- function(x, treatment_name, treated_level = NULL) {
  ux <- sort(unique(x[!is.na(x)]))
  if (length(ux) != 2) {
    .ps_stop("MS_INVALID_TREATMENT", sprintf(
      "'%s' has %d non-missing level(s) (%s); propensity-score methods require exactly 2 (binary exposure). If this is a continuous exposure that was dichotomised, use rcs-analysis for the dose-response shape instead (P2-propensity-score.md sec 12.3, rule PS-11).",
      treatment_name, length(ux), paste(utils::head(as.character(ux), 5), collapse = ", ")))
  }
  ux_chr <- as.character(ux)
  explicit <- !is.null(treated_level) && nzchar(treated_level)
  if (explicit) {
    if (!as.character(treated_level) %in% ux_chr) {
      .ps_stop("MS_INVALID_PARAMETER", sprintf(
        "--treated-level '%s' is not one of the 2 observed levels of '%s' (%s).",
        treated_level, treatment_name, paste(ux_chr, collapse = ", ")))
    }
    treated_val <- ux[ux_chr == as.character(treated_level)][1]
  } else {
    treated_val <- ux[2]
  }
  control_val <- ux[ux != treated_val][1]
  out <- as.integer(x == treated_val)
  list(x = out, level0 = as.character(control_val), level1 = as.character(treated_val),
      treated_level_explicit = explicit)
}

#' Build the analysis set every method in this run shares: complete cases
#' on treatment + outcome (+ time) + PS-model covariates (confounders +
#' any kept exposure_only vars), mirroring assoc-workflow's prep_analysis()
#' but PS-specific (no survey design is built here -- the PS model itself
#' is never fit on a svydesign object; see fit_ps_model()'s s_weights
#' argument for how sampling weights enter instead, per PS-10).
prep_ps_data <- function(data, treatment, outcome_var, time_var, confounders,
                          exposure_only_kept = character(0), weights_col = NULL,
                          id_col = NULL, treated_level = NULL) {
  needed <- unique(c(treatment, outcome_var, time_var, confounders, exposure_only_kept, weights_col, id_col))
  needed <- needed[!is.na(needed) & nzchar(needed)]
  miss <- setdiff(needed, names(data))
  if (length(miss)) .ps_stop("MS_MISSING_COLUMNS", paste(miss, collapse = ", "))

  blank <- character(0)
  for (cn in needed) {
    if (is.character(data[[cn]]) && any(!is.na(data[[cn]]) & !nzchar(data[[cn]]))) blank <- c(blank, cn)
  }
  if (length(blank)) {
    .ps_stop("MS_BLANK_STRING_LEVEL", sprintf(
      "column(s) %s contain an empty-string value (\"\"), treated as missing, not a real category. Recode to NA before running.",
      paste(blank, collapse = ", ")))
  }

  # Per-column missing counts among the columns THIS run actually needs, so
  # the complete-case restriction below is not invisible (STROBE item 13):
  # which variable(s) drove the drop, not just how many rows disappeared.
  na_counts <- vapply(needed, function(cn) sum(is.na(data[[cn]])), integer(1))
  missing_by_var <- na_counts[na_counts > 0]

  cc <- stats::complete.cases(data[, needed, drop = FALSE])
  d <- data[cc, , drop = FALSE]
  tr <- coerce_binary_treatment(d[[treatment]], treatment, treated_level = treated_level)
  d[[treatment]] <- tr$x

  list(data = d, n_total = nrow(data), n_cc = nrow(d), n_dropped = nrow(data) - nrow(d),
      needed = needed, level0 = tr$level0, level1 = tr$level1,
      treated_level_explicit = tr$treated_level_explicit, missing_by_var = missing_by_var,
      # WP-D1: positions of the analysis rows in the FULL input frame, so a
      # survey design can be built on all sampled rows and restricted to
      # these rows as a domain (see build_ps_domain_design()).
      row_index = which(cc))
}

#' build_ps_domain_design() (WP-D1): the design-based outcome-analysis
#' object for any row-restricted analysis set (complete cases, matched
#' units, trimmed units) -- a SUBPOPULATION (domain) of the design built on
#' ALL sampled rows, never a design rebuilt on the surviving rows.
#'
#' Deleting rows and then calling svydesign() drops every PSU/stratum that
#' lost all of its analysis rows from the variance calculation (and shrinks a
#' stratum's PSU count), which misstates the linearised SE; the domain route
#' keeps those PSUs on the books (West, Berglund & Heeringa, Stata J 2008,
#' Stata Journal 2008;8(4):520-531 (not PubMed-indexed); Lumley 2010,
#' subset.survey.design;
#' _shared/docs/survey_design.md sec 1/2.2). For matching, matched units form
#' the domain and their survey weights carry into the outcome model (Austin,
#' Jembere & Chiu, Stat Methods Med Res 2018;27:1240-1257, PMID 27460539;
#' Lenis et al., Biostatistics 2019;20:147-163, PMID 29293896); the product
#' weight for IPTW/overlap follows DuGoff, Schuler & Stuart, Health Serv Res
#' 2014;49:284-303, PMID 23855598. Trimming defines a domain, not a deletion.
#'
#' `rows` = positions of the domain rows in `full` (the complete input frame);
#' `w_dom` = the analysis weight of those rows (PS/matching weight x sampling
#' weight); `trt_dom` = their 0/1 treatment. Out-of-domain rows keep their
#' ORIGINAL sampling weight: they contribute zero to the domain estimating
#' equations, so the value cannot move a point estimate, but keeping them keeps
#' their PSU/stratum in the variance. The only rows removed before the design
#' is built are out-of-domain rows with a missing weight/stratum/PSU (they
#' carry no PSU information, and svydesign() cannot hold them); a domain row
#' with a missing design variable still fails in build_design() exactly as
#' before. Needs build_design()/safe_domain() from _shared/survey_design.R.
build_ps_domain_design <- function(full, rows, w_dom, trt_dom, treatment, weights_col,
                                   svy_strata, svy_psu, svy_nest = TRUE, label = NULL) {
  n <- nrow(full)
  if (length(rows) != length(w_dom) || length(rows) != length(trt_dom) ||
      anyNA(rows) || any(rows < 1L | rows > n) || anyDuplicated(rows)) {
    .ps_stop("MS_MODEL_FAILED", "internal: the survey domain rows, weights and treatment vector are not aligned with the full data.")
  }
  in_dom <- rep(FALSE, n); in_dom[rows] <- TRUE
  w_all <- as.numeric(full[[weights_col]]); w_all[rows] <- w_dom
  tv <- rep(NA_integer_, n); tv[rows] <- as.integer(trt_dom)
  usable <- stats::complete.cases(full[, unique(c(weights_col, svy_strata, svy_psu)), drop = FALSE])
  keep <- usable | in_dom
  fv <- full[keep, , drop = FALSE]
  fv[[".ps_w_dom"]] <- w_all[keep]
  fv[[".ps_in_domain"]] <- in_dom[keep]
  fv[[treatment]] <- tv[keep]
  des <- build_design(fv, weights = ".ps_w_dom", svy_strata = svy_strata, svy_psu = svy_psu, svy_nest = svy_nest)
  safe_domain(des, expr = ".ps_in_domain", label = label %||% "propensity-score analysis domain")
}

# ===================================================== 2. PS model fitting ==

#' Fit the propensity-score model once. Applies, in order:
#'   (a) PS-10: any sampling weight is normalised to mean 1 before it is
#'       used anywhere in PS estimation (raw NHANES-scale weights blow up
#'       glm.fit's coefficients and silently detune the caliper -- see
#'       P2-propensity-score.md sec 8.1). The RAW (non-normalised) weight is
#'       kept separately for the final outcome-model survey design.
#'   (b) PS-11: kappa(model.matrix(...)) is computed; kappa > 1000 triggers
#'       automatic z-standardisation of continuous (>2-level numeric)
#'       confounders for every PS-based step in this run (matching,
#'       weighting, balance formula) -- verified in the source report to
#'       leave the fitted PS numerically unchanged (P2-propensity-score.md
#'       sec 7.2), it only stabilises glm.fit's own IRLS.
#'   (c) captures glm()$converged; FALSE is a hard stop (PS-10).
fit_ps_model <- function(data_cc, treatment, confounders, s_weights_col = NULL) {
  s_weights_raw <- if (!is.null(s_weights_col)) data_cc[[s_weights_col]] else rep(1, nrow(data_cc))
  s_weights_norm <- s_weights_raw / mean(s_weights_raw)
  s_weights_range <- if (!is.null(s_weights_col)) range(s_weights_raw) else NULL

  is_cont <- function(v) is.numeric(v) && length(unique(v)) > 2
  cont_vars <- confounders[vapply(confounders, function(cn) is_cont(data_cc[[cn]]), logical(1))]

  fml0 <- stats::as.formula(paste(treatment, "~", paste(confounders, collapse = " + ")))
  mm0 <- stats::model.matrix(fml0, data = data_cc)
  kappa0 <- tryCatch(kappa(mm0), error = function(e) NA_real_)

  standardized <- FALSE
  data_fit <- data_cc
  fml <- fml0
  if (!is.na(kappa0) && kappa0 > 1000 && length(cont_vars)) {
    standardized <- TRUE
    for (cn in cont_vars) data_fit[[cn]] <- as.numeric(scale(data_cc[[cn]]))
  }

  ps_glm <- stats::glm(fml, data = data_fit, family = stats::binomial(link = "logit"),
                       weights = s_weights_norm)
  if (!isTRUE(ps_glm$converged)) {
    .ps_stop("MS_PS_NOT_CONVERGED", sprintf(
      "the propensity-score model (%s) did not converge (glm()$converged == FALSE). This is frequently caused by an un-normalised sampling weight entering the PS model at survey scale -- see P2-propensity-score.md sec 8.1.",
      deparse(fml)))
  }
  ps <- stats::fitted(ps_glm)

  list(ps = ps, glm = ps_glm, formula = fml, data_fit = data_fit,
      kappa = kappa0, standardized = standardized, cont_vars_standardized = if (standardized) cont_vars else character(0),
      s_weights_raw = s_weights_raw, s_weights_norm = s_weights_norm, s_weights_range = s_weights_range,
      has_survey_weight = !is.null(s_weights_col))
}

# ================================================ 3. overlap / positivity ===

#' PS-06: overlap diagnostics computed BEFORE any method is chosen. Returns
#' a one-row summary data.frame plus a severity tier that downstream code
#' uses to decide whether IPTW-ATE is admissible as a primary analysis.
overlap_diagnostics <- function(ps, treatment01) {
  ps1 <- ps[treatment01 == 1]; ps0 <- ps[treatment01 == 0]
  cs_lo <- max(min(ps1), min(ps0)); cs_hi <- min(max(ps1), max(ps0))
  in_cs <- ps >= cs_lo & ps <= cs_hi
  coverage_pct <- 100 * mean(in_cs)
  n_t_outside <- sum(ps1 < cs_lo | ps1 > cs_hi)
  n_c_outside <- sum(ps0 < cs_lo | ps0 > cs_hi)
  summary_df <- data.frame(
    stat = c("ps_min_treated", "ps_max_treated", "ps_min_control", "ps_max_control",
            "common_support_low", "common_support_high", "coverage_pct",
            "n_treated_outside_common_support", "n_control_outside_common_support",
            "n_ps_below_0.01", "n_ps_above_0.99", "n_ps_outside_0.05_0.95"),
    value = c(min(ps1), max(ps1), min(ps0), max(ps0), cs_lo, cs_hi, coverage_pct,
             n_t_outside, n_c_outside, sum(ps < 0.01), sum(ps > 0.99),
             sum(ps < 0.05 | ps > 0.95)),
    stringsAsFactors = FALSE)
  tier <- if (coverage_pct >= 95) "normal" else if (coverage_pct >= 80) "warn" else "high"
  msg <- switch(tier,
    normal = sprintf("Common support covers %.1f%% of the analytic sample; overlap is adequate.", coverage_pct),
    warn = sprintf("Common support covers only %.1f%% of the analytic sample (80-95%% band). Overlap is limited; overlap weighting is recommended as the primary analysis.", coverage_pct),
    high = sprintf("Common support covers only %.1f%% of the analytic sample (<80%%). IPTW-ATE is not admissible as a primary analysis on this sample -- consider ATT (matching/IPTW-ATT) or ATO (overlap weighting) instead, or reconsider the research question per Hashimoto & Yasunaga 2025 (PMID 40697798).", coverage_pct))
  list(summary = summary_df, tier = tier, message = msg, common_support = c(cs_lo, cs_hi))
}

#' figures/ps_overlap.{png,pdf}: mirrored histogram (treated up, control
#' down) + density overlay, common-support band shaded. invisible(g) return
#' per the graphics-hygiene house rule (CONVENTIONS.md).
make_overlap_figure <- function(ps, treatment01, common_support, path_png, path_pdf = NULL) {
  d <- data.frame(ps = ps, group = ifelse(treatment01 == 1, "Treated", "Control"))
  d$signed <- ifelse(d$group == "Treated", 1, -1)
  g <- ggplot2::ggplot(d, ggplot2::aes(x = ps, weight = abs(.data$signed))) +
    ggplot2::annotate("rect", xmin = common_support[1], xmax = common_support[2], ymin = -Inf, ymax = Inf,
                      fill = "grey85", alpha = 0.6) +
    ggplot2::geom_histogram(data = d[d$group == "Treated", ],
                            ggplot2::aes(y = ggplot2::after_stat(count), fill = .data$group),
                            bins = 30, alpha = 0.75, boundary = 0) +
    ggplot2::geom_histogram(data = d[d$group == "Control", ],
                            ggplot2::aes(y = -ggplot2::after_stat(count), fill = .data$group),
                            bins = 30, alpha = 0.75, boundary = 0) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey30") +
    ggplot2::scale_fill_manual(name = "Group", values = c(Treated = "#1b7a6f", Control = "#b23a48")) +
    ggplot2::labs(x = "Estimated propensity score", y = "Count (treated up / control down)",
                 title = "Propensity-score overlap",
                 subtitle = "Shaded band = common support region") +
    ggplot2::theme_minimal(base_size = 11)
  if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE) }
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path_png, g, width = 7, height = 4.2, dpi = 300, bg = "white")
  make_png_opaque(path_png)
  if (!is.null(path_pdf)) (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path_pdf, g, width = 7, height = 4.2)
  invisible(g)
}

# ============================================================ 4. matching ===

#' PS-02: matching MUST use distance="glm", link="linear.logit" (the
#' logit-scale PS), never the default link="logit" (probability-scale PS,
#' which silently rescales the caliper by ~6x on the lalonde reference data
#' -- P2-propensity-score.md sec 3.2). After fitting, asserts that the
#' returned $distance is NOT bounded to [0,1] (a structural sanity check
#' that would fail immediately if a future edit dropped link=) and that its
#' SD matches an independent qlogis(ps) computed from ps_fit -- these two
#' checks make MS_INVALID_CALIPER a real tripwire, not a comment.
run_psm <- function(data_fit, treatment, confounders, ps_fit, caliper = 0.2, ratio = 1,
                     replace = FALSE, match_method = "nearest", s_weights_norm = NULL) {
  if (!requireNamespace("MatchIt", quietly = TRUE)) .ps_stop("MS_MISSING_PACKAGE", "MatchIt")
  fml <- stats::as.formula(paste(treatment, "~", paste(confounders, collapse = " + ")))
  # s_weights_norm, when given, MUST be the same (already-normalised-to-
  # mean-1, PS-10) sampling weight fit_ps_model() used -- otherwise
  # MatchIt's own internal glm() (which this function does not otherwise
  # control) fits a numerically different PS than ps_fit, and the
  # caliper-scale sanity check below fails on a false alarm (verified while
  # building this file: an un-normalised or missing s.weights here made
  # sd(m$distance) disagree with sd(qlogis(ps_fit)) by ~2%, enough to trip
  # MS_INVALID_CALIPER even though the true caliper scale was fine).
  m <- if (!is.null(s_weights_norm)) {
    data_fit$.ps_s_weights_norm <- s_weights_norm
    MatchIt::matchit(fml, data = data_fit, method = match_method, distance = "glm",
                     link = "linear.logit", caliper = caliper, std.caliper = TRUE,
                     ratio = ratio, replace = replace, estimand = "ATT", s.weights = ".ps_s_weights_norm")
  } else {
    MatchIt::matchit(fml, data = data_fit, method = match_method, distance = "glm",
                     link = "linear.logit", caliper = caliper, std.caliper = TRUE,
                     ratio = ratio, replace = replace, estimand = "ATT")
  }

  dist_is_prob_scale <- all(m$distance >= 0 & m$distance <= 1, na.rm = TRUE)
  indep_logit_sd <- stats::sd(stats::qlogis(ps_fit))
  sd_mismatch <- abs(stats::sd(m$distance) - indep_logit_sd) > 1e-3 * max(1, indep_logit_sd)
  if (dist_is_prob_scale || sd_mismatch) {
    .ps_stop("MS_INVALID_CALIPER", sprintf(
      "matchit()'s internal distance does not look like logit(PS) (probability-scale check: %s; SD mismatch vs independently-fit PS: %s, sd(distance)=%.5f vs sd(qlogis(ps))=%.5f). This means the caliper is not being applied on the logit(PS) SD scale Austin 2011 (PMID 20925139) specifies -- link='linear.logit' must be passed to matchit(). Refusing to report a matched analysis with an unverifiable caliper scale.",
      dist_is_prob_scale, sd_mismatch, stats::sd(m$distance), indep_logit_sd))
  }
  effective_caliper <- caliper * stats::sd(m$distance)

  md <- MatchIt::match.data(m)
  list(match_obj = m, match_data = md, n_matched = nrow(md),
      n_treated_matched = sum(md[[treatment]] == 1), effective_caliper = effective_caliper,
      logit_ps_sd = stats::sd(m$distance))
}

#' Refit PSM at caliper in {0.1, 0.2, 0.3, 0.5} (Austin 2011's own
#' MSE-minimising interval is 0.20-0.55) -- P2-propensity-score.md sec 3.1.
#' outcome_fn(match_data) -> list(estimate, ci_low, ci_high, p_value).
caliper_sensitivity_table <- function(data_fit, treatment, confounders, ps_fit, ratio, replace,
                                       match_method, outcome_fn,
                                       calipers = c(0.1, 0.2, 0.3, 0.5), s_weights_norm = NULL) {
  rows <- lapply(calipers, function(cal) {
    r <- tryCatch(run_psm(data_fit, treatment, confounders, ps_fit, caliper = cal, ratio = ratio,
                          replace = replace, match_method = match_method, s_weights_norm = s_weights_norm),
                 error = function(e) NULL)
    if (is.null(r)) return(data.frame(caliper = cal, n_matched = NA_integer_, n_treated_matched = NA_integer_,
                                      estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
                                      p_value = NA_real_, max_abs_smd = NA_real_, stringsAsFactors = FALSE))
    bt <- cobalt::bal.tab(r$match_obj, binary = "std", s.d.denom = "pooled",
                          stats = "mean.diffs", un = FALSE)$Balance
    bt <- bt[rownames(bt) != "distance", , drop = FALSE]
    max_smd <- suppressWarnings(max(abs(bt$Diff.Adj), na.rm = TRUE))
    oc <- outcome_fn(r$match_data)
    data.frame(caliper = cal, n_matched = r$n_matched, n_treated_matched = r$n_treated_matched,
              estimate = oc$estimate, ci_low = oc$ci_low, ci_high = oc$ci_high, p_value = oc$p_value,
              max_abs_smd = max_smd, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# ============================================================ 5. weighting ==

#' WeightIt-based IPTW / overlap weighting. `s_weights_norm` is passed as
#' WeightIt's own s.weights (which the source report found already
#' internally normalises -- P2-propensity-score.md sec 7.1/8.1 -- unlike
#' MatchIt, so passing the *raw* sampling weight here is technically safe,
#' but this engine passes the pre-normalised copy for one less
#' scale-dependent code path to reason about).
run_weighting <- function(data_fit, treatment, confounders, estimand = c("ATE", "ATT", "ATO"),
                          stabilize = FALSE, s_weights_norm = NULL) {
  estimand <- match.arg(estimand)
  if (!requireNamespace("WeightIt", quietly = TRUE)) .ps_stop("MS_MISSING_PACKAGE", "WeightIt")
  fml <- stats::as.formula(paste(treatment, "~", paste(confounders, collapse = " + ")))
  w <- WeightIt::weightit(fml, data = data_fit, method = "glm", estimand = estimand,
                          stabilize = stabilize, s.weights = s_weights_norm)
  list(weightit_obj = w, weights = w$weights, estimand = estimand)
}

#' PS-05: after overlap weighting, assert weighted-mean balance on every PS
#' covariate. The check is RELATIVE to each covariate's own SD (the source
#' report's own worked numbers on lalonde -- re74 diff = -1.645e-05 against
#' sd(re74) on the order of a few thousand -- are ~2e-9 in relative terms
#' but would fail an absolute-scale "<1e-6" test for a dollar-valued
#' covariate; the intent (an early-detection tripwire for "PS was not
#' logistic" or "s.weights leaked in wrong") only survives as a
#' scale-invariant check). Hard error, per P2-propensity-score.md sec 5.3
#' MUST rule 9 -- this assertion is not optional.
assert_overlap_balance <- function(data_fit, treatment, confounders, weights, tol = 1e-6) {
  bad <- character(0); worst <- 0
  for (cn in confounders) {
    v <- data_fit[[cn]]
    if (!is.numeric(v)) v <- as.numeric(as.factor(v)) - 1
    wm1 <- stats::weighted.mean(v[data_fit[[treatment]] == 1], w = weights[data_fit[[treatment]] == 1])
    wm0 <- stats::weighted.mean(v[data_fit[[treatment]] == 0], w = weights[data_fit[[treatment]] == 0])
    sdv <- stats::sd(v, na.rm = TRUE)
    rel <- abs(wm1 - wm0) / (sdv + 1e-8)
    worst <- max(worst, rel)
    if (rel > tol) bad <- c(bad, sprintf("%s (relative diff %.3g)", cn, rel))
  }
  if (length(bad)) {
    .ps_stop("MS_OW_BALANCE_ASSERT", sprintf(
      "overlap weighting's exact-balance property (Zeng/Li/Wang/Li 2021, PMID 33174296) failed for: %s. This is a strong signal that the PS model is not a plain logistic regression, or that a sampling weight leaked into the model unnormalised -- see P2-propensity-score.md sec 5.3/7.2.",
      paste(bad, collapse = "; ")))
  }
  invisible(worst)
}

#' Four trimming rules on the ATE-scale propensity score (only meaningful
#' for IPTW-ATE; produces a sensitivity table, never the default handling
#' of extreme weights -- overlap weighting is the default answer to
#' extreme weights, per P2-propensity-score.md sec 5.2).
trim_sensitivity_table <- function(data_fit, treatment, confounders, ps_fit, s_weights_norm,
                                   stabilize, outcome_fn) {
  tr <- data_fit[[treatment]]
  # The 4th rule ("percentile") trims on the 1st/99th percentile of the
  # ATE WEIGHT distribution, not the PS distribution -- a materially
  # different rule from crump/symmetric/sturmer (which are all PS-scale
  # rules per Crump 2009/Sturmer 2010), per P2-propensity-score.md sec 5.2
  # citing the 2025 review: "The 1st and 99th percentiles of the weights
  # are often used as the cut-off". Needs its own full-sample ATE weight
  # fit to know what those weights are before it can trim on them.
  w_full <- tryCatch(run_weighting(data_fit, treatment, confounders, estimand = "ATE",
                                   stabilize = stabilize, s_weights_norm = s_weights_norm)$weights,
                     error = function(e) NULL)
  rules <- list(
    crump = ps_fit >= 0.1 & ps_fit <= 0.9,
    symmetric = ps_fit >= 0.05 & ps_fit <= 0.95,
    sturmer = {
      p5_t <- stats::quantile(ps_fit[tr == 1], 0.05); p95_c <- stats::quantile(ps_fit[tr == 0], 0.95)
      ps_fit >= p5_t & ps_fit <= p95_c
    },
    percentile = if (is.null(w_full)) rep(TRUE, length(ps_fit)) else {
      lo <- stats::quantile(w_full, 0.01); hi <- stats::quantile(w_full, 0.99)
      w_full >= lo & w_full <= hi
    })
  rows <- lapply(names(rules), function(rule) {
    keep <- rules[[rule]]
    d2 <- data_fit[keep, , drop = FALSE]
    sw2 <- if (!is.null(s_weights_norm)) s_weights_norm[keep] else NULL
    r <- tryCatch(run_weighting(d2, treatment, confounders, estimand = "ATE",
                                stabilize = stabilize, s_weights_norm = sw2),
                 error = function(e) NULL)
    if (is.null(r)) return(data.frame(rule = rule, n_kept = sum(keep), pct_kept = 100 * mean(keep),
                                      estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
                                      max_abs_smd = NA_real_, stringsAsFactors = FALSE))
    # B9: pass the logical kept-row index as a 3rd argument when outcome_fn
    # accepts one (survey mode needs it to pick the matching sampling
    # weights); two-argument outcome_fn callers keep working unchanged.
    oc <- if (length(formals(outcome_fn)) >= 3L || "..." %in% names(formals(outcome_fn))) {
      outcome_fn(d2, r$weights, keep)
    } else outcome_fn(d2, r$weights)
    # build spec sec 13 (Table 5) lists max|SMD| as a column of this table,
    # same as caliper_sensitivity_table()'s own max_abs_smd column above --
    # previously absent here (minor in the acceptance report).
    max_smd <- tryCatch({
      bt <- cobalt::bal.tab(r$weightit_obj, binary = "std", s.d.denom = "pooled",
                            stats = "mean.diffs", un = FALSE)$Balance
      bt <- bt[!(rownames(bt) %in% c("distance", "prop.score")), , drop = FALSE]
      suppressWarnings(max(abs(bt$Diff.Adj), na.rm = TRUE))
    }, error = function(e) NA_real_)
    data.frame(rule = rule, n_kept = sum(keep), pct_kept = round(100 * mean(keep), 1),
              estimate = oc$estimate, ci_low = oc$ci_low, ci_high = oc$ci_high,
              max_abs_smd = max_smd, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# ==================================================== 6. balance / Love plot =

#' tables/balance.csv (long format): one row per covariate x method, with
#' SMD (binary="std", s.d.denom="pooled" -- never cobalt's raw/treated-SD
#' defaults, P2-propensity-score.md sec 4.1/4.2), variance ratio and KS
#' (Austin 2009: mean-balance is not distribution-balance, sec 4.6). The
#' `distance`/`prop.score` row is dropped from every table AND excluded
#' from max|SMD| (it is the PS itself, not a covariate).
balance_table <- function(psm_obj = NULL, iptw_obj = NULL, overlap_obj = NULL) {
  one <- function(obj, label) {
    if (is.null(obj)) return(NULL)
    bt <- cobalt::bal.tab(obj, binary = "std", s.d.denom = "pooled",
                          stats = c("mean.diffs", "variance.ratios", "ks.statistics"), un = TRUE)$Balance
    bt <- bt[!(rownames(bt) %in% c("distance", "prop.score")), , drop = FALSE]
    data.frame(covariate = rownames(bt), method = label,
              smd = bt$Diff.Adj, variance_ratio = bt$V.Ratio.Adj, ks = bt$KS.Adj,
              stringsAsFactors = FALSE)
  }
  un_src <- psm_obj %||% iptw_obj %||% overlap_obj
  un <- if (!is.null(un_src)) {
    bt <- cobalt::bal.tab(un_src, binary = "std", s.d.denom = "pooled",
                          stats = c("mean.diffs", "variance.ratios", "ks.statistics"), un = TRUE)$Balance
    bt <- bt[!(rownames(bt) %in% c("distance", "prop.score")), , drop = FALSE]
    data.frame(covariate = rownames(bt), method = "Unadjusted",
              smd = bt$Diff.Un, variance_ratio = bt$V.Ratio.Un, ks = bt$KS.Un, stringsAsFactors = FALSE)
  } else NULL
  out <- do.call(rbind, list(un, one(psm_obj, "PSM"), one(iptw_obj, "IPTW"), one(overlap_obj, "Overlap weighting")))
  rownames(out) <- NULL
  out
}

#' Per-method balance verdict used to decide primary-analysis eligibility
#' (P2-propensity-score.md sec 4.3): every covariate < 0.1 -> pass; some in
#' [0.1, 0.25] -> warn; any > 0.25 -> high (excluded from primary-analysis
#' eligibility, still reported).
balance_verdict <- function(balance_df, method, smd_threshold = 0.1, smd_acceptable = 0.25) {
  sub <- balance_df[balance_df$method == method, , drop = FALSE]
  if (!nrow(sub)) return(list(tier = "unknown", max_smd = NA_real_))
  mx <- suppressWarnings(max(abs(sub$smd), na.rm = TRUE))
  tier <- if (is.na(mx)) "unknown" else if (mx > smd_acceptable) "high" else if (mx > smd_threshold) "warn" else "pass"
  list(tier = tier, max_smd = mx)
}

#' figures/love_plot.{png,pdf}: unadjusted + every fitted method, one plot,
#' 0.1 reference line, sorted by unadjusted |SMD| (P2-propensity-score.md
#' sec 4.5). psm_obj is the matchit primary object; iptw_obj/overlap_obj
#' (weightit objects) go through cobalt's `weights=` list argument.
#' var_labels, when given, is passed to cobalt::love.plot(var.names=) so the
#' y-axis reads the same reader-facing display names --labels puts in the
#' Methods prose and the balance-table markdown, rather than the raw column
#' names cobalt derives from the PS-model formula (M5 in the acceptance
#' report: --labels previously never reached this figure).
make_love_plot <- function(psm_obj, iptw_obj, overlap_obj, path_png, path_pdf = NULL, var_labels = NULL) {
  primary <- psm_obj %||% iptw_obj %||% overlap_obj
  wlist <- list()
  if (!is.null(psm_obj) && !identical(primary, psm_obj)) wlist[["PSM"]] <- psm_obj
  if (!is.null(iptw_obj) && !identical(primary, iptw_obj)) wlist[["IPTW"]] <- iptw_obj
  if (!is.null(overlap_obj) && !identical(primary, overlap_obj)) wlist[["Overlap weighting"]] <- overlap_obj
  primary_name <- if (identical(primary, psm_obj)) "PSM" else if (identical(primary, iptw_obj)) "IPTW" else "Overlap weighting"
  sample_names <- c("Unadjusted", primary_name, names(wlist))
  var_names_df <- NULL
  bt0 <- cobalt::bal.tab(primary, binary = "std", s.d.denom = "pooled", un = TRUE)$Balance
  raw_names <- rownames(bt0)
  raw_names <- raw_names[!raw_names %in% c("distance", "prop.score")]
  if (length(raw_names)) {
    var_names_df <- data.frame(old = raw_names, new = reader_balance_labels(raw_names, var_labels),
                               stringsAsFactors = FALSE)
  }
  # With no caller labels, preserve a unique raw display for the fail-closed
  # M09 report instead of crashing cobalt on duplicate generic placeholders.
  if(exists(".ms_content_state") && !isTRUE(.ms_content_state$supplied)) var_names_df <- NULL
  if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE) }
  lp <- if (length(wlist)) {
    cobalt::love.plot(primary, weights = wlist, binary = "std", s.d.denom = "pooled", abs = TRUE,
                      var.order = "unadjusted", thresholds = c(m = 0.1), drop.distance = TRUE,
                      var.names = var_names_df,
                      sample.names = sample_names, title = "Covariate balance before/after adjustment")
  } else {
    cobalt::love.plot(primary, binary = "std", s.d.denom = "pooled", abs = TRUE,
                      var.order = "unadjusted", thresholds = c(m = 0.1), drop.distance = TRUE,
                      var.names = var_names_df,
                      sample.names = c("Unadjusted", primary_name),
                      title = "Covariate balance before/after adjustment")
  }
  for (i in seq_along(lp$layers)) {
    if (inherits(lp$layers[[i]]$geom, "GeomPoint")) lp$layers[[i]]$aes_params$size <- 2.6
  }
  lp <- lp +
    ggplot2::labs(x = "Absolute standardized mean difference", y = "Covariates",
                  colour = "Method",
                  caption = "Solid line: zero difference; dashed line: balance threshold (absolute SMD = 0.10).") +
    ggplot2::theme(plot.title = ggplot2::element_text(size = 13, face = "bold"),
                   plot.margin = ggplot2::margin(5.5, 18, 5.5, 24))
  love_height <- max(4, 0.35 * nlevels(factor(lp$data$var)) + 2)
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path_png, lp, width = 8.5, height = love_height, dpi = 300, bg = "white")
  make_png_opaque(path_png)
  if (!is.null(path_pdf)) (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path_pdf, lp, width = 8.5, height = love_height)
  invisible(lp)
}

#' Reader-facing Table 1: group summaries before and after PS adjustment.
#' The long cobalt diagnostics remain separate QC artifacts. Continuous
#' covariates are mean (SD); binary/categorical covariates are n (%). Factor
#' levels are rendered as "<parent label>: <level>" rather than cobalt's
#' machine dummy names (for example, "Race: Black", never "race_black").
baseline_characteristics_table <- function(data, treatment, confounders, balance_df,
                                           adjustments, var_labels = NULL) {
  fmt_num <- function(x) if (is.finite(x)) sprintf("%.2f", x) else "--"
  fmt_smd <- function(x) if (is.finite(x)) sprintf("%.3f", x) else "--"
  weighted_sd <- function(x, w) {
    mu <- stats::weighted.mean(x, w)
    sqrt(sum(w * (x - mu)^2) / sum(w))
  }
  summary_cell <- function(x, treatment_values, arm, w, categorical) {
    keep <- treatment_values == arm
    xx <- x[keep]; ww <- w[keep]
    if (categorical) {
      n <- sum(ww * xx, na.rm = TRUE); den <- sum(ww, na.rm = TRUE)
      return(sprintf("%s (%.1f%%)", format(round(n, 1), trim = TRUE), 100 * n / den))
    }
    sprintf("%s (%s)", fmt_num(stats::weighted.mean(xx, ww)), fmt_num(weighted_sd(xx, ww)))
  }
  lookup_smd <- function(method, candidates) {
    row <- balance_df[balance_df$method == method & balance_df$covariate %in% candidates, , drop = FALSE]
    if (!nrow(row)) NA_real_ else row$smd[1]
  }
  level_label <- function(x) tools::toTitleCase(gsub("[_]+", " ", as.character(x)))
  parent_label <- function(cn) apply_var_labels(cn, var_labels, fallback = "Characteristic")
  arms <- sort(unique(data[[treatment]]))
  if (length(arms) != 2L) stop("MS_INVALID_TREATMENT: baseline table requires binary treatment.", call. = FALSE)
  rows <- list()
  add_row <- function(label, values, candidates) {
    out <- list(Characteristic = label)
    for (nm in names(adjustments)) {
      a <- adjustments[[nm]]; w <- a$weights
      if (is.null(w)) w <- rep(1, nrow(a$data))
      x <- values(a$data)
      categorical <- isTRUE(attr(x, "ps_categorical"))
      attr(x, "ps_categorical") <- NULL
      out[[paste0(nm, ": treated")]] <- summary_cell(x, a$data[[treatment]], arms[2], w, categorical)
      out[[paste0(nm, ": control")]] <- summary_cell(x, a$data[[treatment]], arms[1], w, categorical)
      out[[paste0(nm, ": SMD")]] <- fmt_smd(lookup_smd(a$balance_method, candidates))
    }
    rows[[length(rows) + 1L]] <<- as.data.frame(out, check.names = FALSE, stringsAsFactors = FALSE)
  }
  for (cn in confounders) {
    v <- data[[cn]]
    if (is.numeric(v) && length(unique(v[!is.na(v)])) > 2L) {
      add_row(parent_label(cn), function(d) d[[cn]], cn)
    } else if (is.numeric(v) || is.logical(v)) {
      add_row(parent_label(cn), function(d) structure(as.numeric(d[[cn]]) == 1, ps_categorical = TRUE), cn)
    } else {
      lev <- sort(unique(as.character(v[!is.na(v)])))
      for (lv in lev) {
        candidates <- c(paste0(cn, "_", make.names(lv)), cn)
        add_row(sprintf("%s: %s", parent_label(cn), level_label(lv)),
                function(d) structure(as.character(d[[cn]]) == lv, ps_categorical = TRUE), candidates)
      }
    }
  }
  do.call(rbind, rows)
}
#' figures/weight_distribution.{png,pdf}: histogram of IPTW/overlap weights
#' by treatment group, ESS annotated per group.
make_weight_distribution_figure <- function(treatment01, iptw_weights = NULL, overlap_weights = NULL,
                                            path_png, path_pdf = NULL) {
  parts <- list()
  if (!is.null(iptw_weights)) parts[["IPTW"]] <- iptw_weights
  if (!is.null(overlap_weights)) parts[["Overlap weighting"]] <- overlap_weights
  if (!length(parts)) return(invisible(NULL))
  d <- do.call(rbind, lapply(names(parts), function(nm) {
    data.frame(method = nm, weight = parts[[nm]],
              group = ifelse(treatment01 == 1, "Treated", "Control"), stringsAsFactors = FALSE)
  }))
  ess_lab <- do.call(rbind, lapply(names(parts), function(nm) {
    w <- parts[[nm]]
    data.frame(method = nm,
              label = sprintf("Effective sample size: treated=%.1f, control=%.1f", ess(w[treatment01 == 1]), ess(w[treatment01 == 0])),
              stringsAsFactors = FALSE)
  }))
  g <- ggplot2::ggplot(d, ggplot2::aes(x = .data$weight, fill = .data$group)) +
    ggplot2::geom_histogram(position = "identity", alpha = 0.6, bins = 40) +
    ggplot2::facet_wrap(~method, scales = "free", ncol = 1) +
    ggplot2::scale_fill_manual(values = c(Treated = "#1b7a6f", Control = "#b23a48")) +
    ggplot2::labs(x = "Weight", y = "Count", fill = NULL, title = "Weight distribution and effective sample size") +
    ggplot2::theme_minimal(base_size = 11)
  if (exists("ms_content_p1_active",mode="function") && ms_content_p1_active()) {
    attr(g,"content_caption_details") <- paste0(ess_lab$method, ": ", ess_lab$label)
  } else g <- g + ggplot2::geom_text(data = ess_lab, ggplot2::aes(x = Inf, y = Inf, label = .data$label),
                       inherit.aes = FALSE, hjust = 1.05, vjust = 1.5, size = 3)
  if (grDevices::dev.cur() == 1L) { grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE) }
  (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path_png, g, width = 7, height = 3 * length(parts) + 1, dpi = 300, bg = "white")
  make_png_opaque(path_png)
  if (!is.null(path_pdf)) (if (exists("ms_content_ggsave",mode="function")) ms_content_ggsave else ggplot2::ggsave)(path_pdf, g, width = 7, height = 3 * length(parts) + 1)
  invisible(g)
}

# ==================================================== 7. outcome estimation =

#' Generic outcome fitter. `data`, `treatment`, `outcome_var`/`time_var`,
#' `outcome_type` (linear|logistic|poisson|cox) are always given.
#'   weights_vec + cluster_vec (matched: cluster-robust by subclass)
#'   weights_vec alone, no svy_design (weighted, no survey: HC0)
#'   svy_design (weighted, complex survey: svyglm/svycoxph)
#'   neither (unadjusted / regression-adjusted: HC0 for cross-check parity
#'     with PS-09, still called "HC0" not "naive" in notes)
#' extra_covars: character vector added to the RHS (regression-adjusted row).
#' Returns natural-scale estimate + CI + P + n + n_events + se + test_name.
fit_outcome_effect <- function(data, treatment, outcome_var, outcome_type, time_var = NULL,
                               extra_covars = character(0), weights_vec = NULL, cluster_vec = NULL,
                               svy_design = NULL, alpha = 0.05) {
  rhs <- paste(c(treatment, extra_covars), collapse = " + ")

  if (!is.null(svy_design)) {
    fml <- if (outcome_type == "cox") stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time_var, outcome_var, rhs))
    else stats::as.formula(sprintf("%s ~ %s", outcome_var, rhs))
    old <- getOption("survey.lonely.psu"); on.exit(options(survey.lonely.psu = old), add = TRUE)
    options(survey.lonely.psu = attr(svy_design, "ms_lonely_psu_default") %||% "adjust")
    # Design df drives the critical value below (a t quantile, not a normal
    # one -- the same convention assoc-workflow's assoc_core.R:217 uses):
    # a CI built from qnorm() under a declared complex survey design is
    # systematically too narrow (4-11% on this module's own worked probe)
    # and disagrees with the P value in the SAME row, which summary.svyglm/
    # summary.svycoxph already compute against this design t reference.
    design_df <- tryCatch(survey::degf(svy_design), error = function(e) NA_real_)
    df_ok <- is.finite(design_df) && design_df > 0
    crit <- if (df_ok) stats::qt(1 - alpha / 2, df = design_df) else stats::qnorm(1 - alpha / 2)
    # B1 fix: the P value is computed from the SAME reference distribution as
    # the CI (design-df t, normal fallback) so the CI and P in one row agree.
    p_from <- function(b, se) if (df_ok) 2 * stats::pt(-abs(b / se), df = design_df) else 2 * stats::pnorm(-abs(b / se))
    if (outcome_type == "cox") {
      fit <- survey::svycoxph(fml, design = svy_design)
      # B1 fix (defect: naive SE read from summary(svycoxph)): under
      # survey 4.5 / survival 3.8.6 summary(svycoxph) prints BOTH "se(coef)"
      # (the naive model-based SE) and "robust se"; the design-based
      # (linearised) SE is sqrt(diag(vcov(fit))) == "robust se". Read it
      # from vcov() directly so no summary column layout is relied upon.
      b <- unname(stats::coef(fit)[treatment])
      se <- sqrt(unname(stats::vcov(fit)[treatment, treatment]))
      if (!is.finite(b) || !is.finite(se)) {
        .ps_stop("MS_UNEXPECTED_MODEL_OUTPUT", sprintf(
          "svycoxph returned a non-finite coefficient/variance for '%s'; refusing to report an estimate.", treatment))
      }
      est <- exp(b)
      lo <- exp(b - crit * se); hi <- exp(b + crit * se)
      p <- p_from(b, se)
      n_events <- fit$nevent
      test_name <- "svycoxph"
    } else {
      fam <- switch(outcome_type, linear = stats::gaussian(), logistic = stats::quasibinomial(), poisson = stats::quasipoisson())
      fit <- survey::svyglm(fml, design = svy_design, family = fam)
      cf <- summary(fit)$coefficients
      b <- cf[treatment, "Estimate"]; se <- cf[treatment, "Std. Error"]
      ratio <- outcome_type != "linear"
      est <- if (ratio) exp(b) else b
      lo <- if (ratio) exp(b - crit * se) else b - crit * se
      hi <- if (ratio) exp(b + crit * se) else b + crit * se
      # B1 fix: P from the design-df t used for the CI (summary.svyglm uses
      # df.residual, a different reference distribution than the CI above).
      p <- p_from(b, se)
      n_events <- if (outcome_type == "logistic") sum(svy_design$variables[[outcome_var]] == 1, na.rm = TRUE) else NA_integer_
      test_name <- "svyglm"
    }
    n <- nrow(svy_design$variables)
    if(exists("ms_content_fitted_levels",mode="function")) ms_content_fitted_levels(fit)
    return(list(estimate = est, ci_low = lo, ci_high = hi, p_value = p, n = n, n_events = n_events,
               se = se, test_name = test_name, design_df = design_df, weighted = TRUE))
  }

  z <- stats::qnorm(1 - alpha / 2)
  if (outcome_type == "cox") {
    fml <- stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time_var, outcome_var, rhs))
    fit <- if (!is.null(cluster_vec)) {
      survival::coxph(fml, data = data, weights = weights_vec %||% rep(1, nrow(data)),
                      cluster = cluster_vec, robust = TRUE)
    } else if (!is.null(weights_vec)) {
      survival::coxph(fml, data = data, weights = weights_vec, robust = TRUE)
    } else {
      survival::coxph(fml, data = data, robust = TRUE)
    }
    s <- summary(fit)
    expected_cols <- c("coef", "robust se", "Pr(>|z|)")
    missing_cols <- setdiff(expected_cols, colnames(s$coefficients))
    if (length(missing_cols)) {
      .ps_stop("MS_UNEXPECTED_MODEL_OUTPUT", sprintf(
        "summary(coxph(..., robust=TRUE))$coefficients is missing expected column(s) %s (got: %s) -- a survival package change may have altered its shape; refusing to silently fall back to a different column.",
        paste(missing_cols, collapse = ", "), paste(colnames(s$coefficients), collapse = ", ")))
    }
    p <- s$coefficients[treatment, "Pr(>|z|)"]
    # MUST-use "robust se", never the naive model-based "se(coef)" column
    # (present alongside it whenever robust=TRUE, which this engine always
    # passes) -- both for the CI (so --alpha is honoured: summary()$conf.int
    # is hard-wired to 95% regardless of alpha) and for the SE this function
    # returns (so PS-09's cross-check audits the SE that actually produced
    # the reported CI, not a different, naive one).
    se <- s$coefficients[treatment, "robust se"]
    est <- exp(s$coefficients[treatment, "coef"])
    lo <- exp(log(est) - z * se); hi <- exp(log(est) + z * se)
    list(estimate = unname(est), ci_low = unname(lo), ci_high = unname(hi),
        p_value = unname(p), n = fit$n, n_events = fit$nevent, se = unname(se), test_name = "coxph",
        design_df = NA_real_, weighted = !is.null(weights_vec))
  } else {
    fam <- switch(outcome_type, linear = stats::gaussian(), logistic = stats::binomial(), poisson = stats::poisson())
    fml <- stats::as.formula(sprintf("%s ~ %s", outcome_var, rhs))
    fit <- if (!is.null(weights_vec)) stats::glm(fml, data = data, family = fam, weights = weights_vec) else
      stats::glm(fml, data = data, family = fam)
    vc <- if (!is.null(cluster_vec)) sandwich::vcovCL(fit, cluster = cluster_vec) else sandwich::vcovHC(fit, type = "HC0")
    ct <- lmtest::coeftest(fit, vcov. = vc)
    b <- ct[treatment, "Estimate"]; se <- ct[treatment, "Std. Error"]
    ratio <- outcome_type != "linear"
    est <- if (ratio) exp(b) else b
    lo <- if (ratio) exp(b - z * se) else b - z * se
    hi <- if (ratio) exp(b + z * se) else b + z * se
    p <- ct[treatment, ncol(ct)]
    n_events <- if (outcome_type == "logistic") sum(data[[outcome_var]] == 1, na.rm = TRUE) else NA_integer_
    test_name <- if (!is.null(cluster_vec)) "glm+vcovCL" else "glm+vcovHC0"
    if(exists("ms_content_fitted_levels",mode="function")) ms_content_fitted_levels(fit)
    list(estimate = est, ci_low = lo, ci_high = hi, p_value = p, n = nrow(data), n_events = n_events,
        se = se, test_name = test_name, design_df = NA_real_, weighted = !is.null(weights_vec) && is.null(cluster_vec))
  }
}

#' PS-09: any SE this engine produces must be within [0.2, 5] of a cheap
#' lm/glm + HC0 reference fit on the SAME rows the SE came from (matched
#' subset for PSM, full complete-case set for IPTW/overlap). Returns the
#' ratio and a logical flag; never silently skipped.
#'
#' For Cox this fits a PLAIN coxph() with no `weights=`, no `cluster=`, and
#' no `robust=` -- deliberately a different (naive, model-based) estimator
#' from whatever fit_outcome_effect() used to produce the SE being audited
#' (which, since it always fits with robust=TRUE, always returns "robust
#' se"; see that function). The two must stay different estimators for
#' PS-09 to be a real cross-check rather than the same number compared to
#' itself -- for a matched PSM row with all-1 matching weights, the naive
#' se(coef) here differs from the cluster-robust SE fit_outcome_effect()
#' returns precisely because of the cluster=subclass robust-variance
#' adjustment, not because of the (in that case, no-op) weights.
ps09_reference_se <- function(data, treatment, outcome_var, outcome_type, time_var = NULL) {
  rhs <- treatment
  if (outcome_type == "cox") {
    fit <- survival::coxph(stats::as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time_var, outcome_var, rhs)), data = data)
    return(summary(fit)$coefficients[treatment, "se(coef)"])
  }
  fam <- switch(outcome_type, linear = stats::gaussian(), logistic = stats::binomial(), poisson = stats::poisson())
  fit <- stats::glm(stats::as.formula(sprintf("%s ~ %s", outcome_var, rhs)), data = data, family = fam)
  vc <- sandwich::vcovHC(fit, type = "HC0")
  sqrt(diag(vc))[treatment]
}

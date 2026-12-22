# its_core.R -- interrupted time series (Bernal 2017 segmented regression)
# engine: time index construction, level/slope design, family dispatch
# (gaussian/poisson/quasipoisson/negbin), autocorrelation diagnostics, four
# parallel standard-error routes (OLS/HAC/Prais-Winsten/GLS-AR1-REML),
# contrast-based horizon effects, and the offset-safe counterfactual
# predictor. ASCII only on purpose (CONVENTIONS.md sec 2 -- Windows R under a
# non-UTF8 locale mangles non-ASCII source).
#
# Method basis: research/phase2/P2-its-analysis.md (this module's own spec).
# Every "landmine"/"MUST"/"NEVER" comment below cites that report's section.
# Loaded by run_its.R.

suppressWarnings(suppressPackageStartupMessages({
  library(sandwich)
  library(lmtest)
  library(nlme)
  library(MASS)
  library(prais)
  library(tsModel)
  library(AER)
}))

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

Z975 <- 1.959963984540054

.its_stop <- function(code, msg, ...) stop(sprintf("%s: %s", code, sprintf(msg, ...)), call. = FALSE)
.its_warn <- function(code, msg, ...) warning(sprintf("%s: %s", code, sprintf(msg, ...)), call. = FALSE)

#' Dependency-free deterministic fingerprint (FNV-1a, mod 2^31-1) -- same
#' construction dose-response-meta/rcs-analysis use (no _shared/utils.R yet,
#' CONVENTIONS.md sec 5; this module is designed to source() standalone).
model_spec_hash <- function(...) {
  parts <- unlist(lapply(list(...), function(x) paste(sort(as.character(x)), collapse = ",")))
  txt <- paste(parts, collapse = "|")
  bytes <- as.integer(charToRaw(enc2utf8(txt)))
  MOD <- 2147483647
  h <- 84696351
  for (b in bytes) { h <- bitwXor(as.integer(h), as.integer(b)); h <- (h * 16777619) %% MOD }
  sprintf("%08x", as.integer(h))
}

# =============================================================================
# 1. Time index construction (P2 sec 1.1 landmine B / MUST-01)
# =============================================================================

#' Parse a time-column value into a comparable numeric scale.
#'   "2005-01" (YYYY-MM)      -> year*12 + month,  unit = "month"
#'   parseable as.Date()      -> numeric day count, unit = "day"
#'   plain numeric            -> as-is,             unit = "period"
#' Never used as the model's own `time` regressor (MUST-01 forbids that) --
#' only to ORDER rows and to detect gaps/duplicates/the intervention index.
parse_time_labels <- function(x) {
  x <- as.character(x)
  ym <- grepl("^[0-9]{4}-[0-9]{1,2}$", trimws(x))
  if (all(ym)) {
    parts <- strsplit(trimws(x), "-", fixed = TRUE)
    yr <- as.integer(vapply(parts, `[`, character(1), 1))
    mo <- as.integer(vapply(parts, `[`, character(1), 2))
    if (any(mo < 1 | mo > 12)) .its_stop("MS_INVALID_TIME_COLUMN", "time value(s) look like YYYY-MM but month is out of range: %s", paste(x[mo < 1 | mo > 12], collapse = ", "))
    return(list(numeric = yr * 12L + mo, unit = "month"))
  }
  dt <- suppressWarnings(as.Date(x))
  if (!any(is.na(dt))) return(list(numeric = as.numeric(dt), unit = "day"))
  num <- suppressWarnings(as.numeric(x))
  if (!any(is.na(num))) return(list(numeric = num, unit = "period"))
  .its_stop("MS_INVALID_TIME_COLUMN", "could not parse time value(s) as YYYY-MM, a date, or a plain number: %s",
            paste(utils::head(x[is.na(num)], 5), collapse = ", "))
}

#' Build the engine's own sequential `time = seq_len(n)` counter from a
#' sorted time column (MUST-01: never use a raw date/period number as the
#' model's `time` regressor). Returns the reordered data.frame plus the
#' provenance the QC report needs (modal interval, gap list, duplicates).
build_time_index <- function(df, time_var) {
  if (!time_var %in% names(df)) .its_stop("MS_INVALID_PARAMETER", "time column '%s' not found in data.", time_var)
  parsed <- parse_time_labels(df[[time_var]])
  ord <- order(parsed$numeric)
  df2 <- df[ord, , drop = FALSE]
  raw_numeric <- parsed$numeric[ord]
  raw_label <- as.character(df[[time_var]])[ord]
  n <- nrow(df2)
  df2$time <- seq_len(n)
  d <- diff(raw_numeric)
  modal_interval <- if (length(d)) as.numeric(names(sort(table(d), decreasing = TRUE))[1]) else NA_real_
  gap_positions <- if (length(d)) which(d != modal_interval) else integer(0)
  gap_list <- if (length(gap_positions)) sprintf("%s->%s (interval %s)", raw_label[gap_positions],
                                                  raw_label[gap_positions + 1L], d[gap_positions]) else character(0)
  n_dup <- sum(duplicated(raw_numeric))
  list(df = df2, n = n, time = df2$time, raw_numeric = raw_numeric, raw_label = raw_label,
       unit = parsed$unit, modal_interval = modal_interval, gap_list = gap_list, n_gaps = length(gap_list),
       n_dup = n_dup, time_min = min(df2$time), time_max = max(df2$time))
}

#' Resolve the intervention time (a raw label, same format as the time
#' column) to `tp` (the last PRE-intervention index; level = time > tp).
#' at_period = "first-post" (default): the labelled period is itself the
#' last pre-intervention observation, effect begins the next one.
#' at_period = "same-period": the labelled period is itself the first
#' post-intervention observation (tp is one earlier).
resolve_intervention_tp <- function(time_index, intervention_time_raw, at_period = "first-post") {
  iv <- parse_time_labels(intervention_time_raw)$numeric
  idx_le <- sum(time_index$raw_numeric <= iv)
  tp0 <- idx_le
  tp <- if (identical(at_period, "first-post")) tp0 else tp0 - 1L
  n <- time_index$n
  if (!is.finite(tp) || tp <= 0L || tp >= n) {
    .its_stop("MS_INVALID_INTERVENTION_TIME",
              "the intervention time lies outside the observed series (%s to %s) or leaves one side with 0 observations (resolved tp=%s of n=%s).",
              time_index$raw_label[1], time_index$raw_label[n], tp, n)
  }
  list(tp = tp, tp0 = tp0, at_period = at_period)
}

# =============================================================================
# 2. Design matrix: level / slope (P2 sec 1.1 MUST-02)
# =============================================================================

#' Hard-coded per MUST-02: level = as.integer(time > tp); slope = pmax(0,
#' time - tp - lag). washout marks rows in (tp, tp+washout] to be EXCLUDED
#' from the fit (still plotted -- P2 sec 6.1) while slope's own origin moves
#' to tp+washout for the remaining post-period rows.
build_design <- function(time, tp, lag = 0L, washout = 0L) {
  level <- as.integer(time > tp)
  slope <- pmax(0L, time - tp - lag - washout)
  exclude <- (time > tp) & (time <= tp + washout)
  list(level = level, slope = slope, exclude = exclude)
}

# =============================================================================
# 3. Seasonality formula terms (P2 sec 4 landmine E)
# =============================================================================

#' Never interpret harmonic()'s columns by position (P2 landmine E: nfreq=1
#' is [sin,cos]; nfreq=2 is [sin1,sin2,cos1,cos2]; colnames() is NULL) --
#' this only ever emits an OPAQUE inline formula term, never a hand-built
#' cbind() with guessed names.
season_formula_term <- function(kind, k = 2L, period = 12L, colname = "season") {
  switch(kind,
    none = "",
    harmonic = sprintf(" + tsModel::harmonic(%s, %d, %d)", colname, k, period),
    dummies = sprintf(" + factor(%s)", colname),
    .its_stop("MS_INVALID_PARAMETER", "unknown seasonality kind '%s'.", kind))
}

#' MUST-11: recommend a default (not user-chosen) seasonality kind from how
#' many complete cycles the series spans (P2 sec 4's own decision table).
default_seasonality <- function(n, period) {
  n_cycles <- n / period
  if (n_cycles >= 2 && period >= 4) "harmonic" else "none"
}

# =============================================================================
# 4. Formula assembly + family dispatch
# =============================================================================

build_formula <- function(impact_model = "level+slope", season_term = "", offset_term = "") {
  base <- switch(impact_model,
    "level+slope" = "time + level + slope",
    "level" = "time + level",
    "slope" = "time + slope",
    .its_stop("MS_INVALID_PARAMETER", "--impact-model must be one of level+slope/level/slope, got '%s'.", impact_model))
  stats::as.formula(paste0("y ~ ", base, season_term, offset_term))
}

#' Fit the primary model. family: gaussian (lm) / poisson / quasipoisson /
#' negbin (MASS::glm.nb). `md` must already carry columns time/level/slope/y
#' (+ season/denom as referenced by `formula`).
fit_its <- function(md, formula, family = "gaussian") {
  switch(family,
    gaussian = stats::lm(formula, data = md),
    poisson = stats::glm(formula, data = md, family = stats::poisson()),
    quasipoisson = stats::glm(formula, data = md, family = stats::quasipoisson()),
    negbin = MASS::glm.nb(formula, data = md, control = MASS::glm.control(maxit = 200)),
    .its_stop("MS_INVALID_PARAMETER", "unknown family '%s'.", family))
}

is_gaussian_fit <- function(fit) inherits(fit, "lm") && !inherits(fit, "glm")

#' Pearson chi-square / residual df (MUST-05, NEVER-10: never deviance/df).
dispersion_pearson <- function(fit) {
  if (is_gaussian_fit(fit)) return(NA_real_)
  pr <- stats::residuals(fit, type = "pearson")
  sum(pr^2) / stats::df.residual(fit)
}

# =============================================================================
# 5. Autocorrelation diagnostics (P2 sec 3.1, MUST-10)
# =============================================================================

diag_resid <- function(fit) {
  if (is_gaussian_fit(fit)) stats::residuals(fit) else stats::residuals(fit, type = "pearson")
}

autocorrelation_diagnostics <- function(fit, n, period = 12L) {
  resid <- diag_resid(fit)
  dw <- tryCatch(lmtest::dwtest(fit), error = function(e) NULL)
  max_lag <- max(2L, min(2L * period, n - 3L))
  bg1 <- tryCatch(lmtest::bgtest(fit, order = 1), error = function(e) NULL)
  bgP <- tryCatch(lmtest::bgtest(fit, order = min(period, n - 3L)), error = function(e) NULL)
  acf_obj <- stats::acf(resid, plot = FALSE, lag.max = max_lag, na.action = stats::na.pass)
  acf_vals <- as.numeric(acf_obj$acf)[-1]
  bartlett <- 1.96 / sqrt(n)
  list(dw_stat = if (!is.null(dw)) unname(dw$statistic) else NA_real_,
       dw_p = if (!is.null(dw)) dw$p.value else NA_real_,
       bg1_p = if (!is.null(bg1)) bg1$p.value else NA_real_,
       bgP_p = if (!is.null(bgP)) bgP$p.value else NA_real_,
       bgP_order = min(period, n - 3L),
       acf = data.frame(lag = seq_along(acf_vals), acf = acf_vals, bartlett_bound = bartlett),
       rho1 = if (length(acf_vals)) acf_vals[1] else NA_real_,
       max_lag = max_lag, bartlett_bound = bartlett)
}

#' IT-07: autocorrelation "present" verdict from the three-way rule (never
#' DW alone -- Turner 2021/M16 PMID 34454418: "should not be relied upon").
autocorrelation_present <- function(diag) {
  dw_bad <- is.finite(diag$dw_stat) && (diag$dw_stat < 1.5 || diag$dw_stat > 2.5)
  acf_bad <- any(abs(diag$acf$acf[diag$acf$lag <= diag$max_lag / 2]) > diag$bartlett_bound, na.rm = TRUE)
  bg_bad <- is.finite(diag$bgP_p) && diag$bgP_p < 0.05
  isTRUE(dw_bad) || isTRUE(acf_bad) || isTRUE(bg_bad)
}

# =============================================================================
# 6. Standard-error routes: HAC / Prais-Winsten / GLS-AR(1) (P2 sec 3.2-3.4)
# =============================================================================

#' MUST-09: the Newey-West rule-of-thumb lag, NEVER an automatic bandwidth
#' function (P2 landmine C: bwNeweyWest() gave floor()==0 on the report's own
#' test series -- a "robust" SE that silently applies no correction at all).
hac_lag_default <- function(n) floor(4 * (n / 100)^(2 / 9))

#' NEVER-04/MUST-09: prewhite=FALSE, adjust=FALSE always (the report's hand
#' verification against a from-scratch Bartlett-kernel HAC matched this
#' exact call, and only this call, to 1e-14).
hac_vcov <- function(fit, lag) sandwich::NeweyWest(fit, lag = lag, prewhite = FALSE, adjust = FALSE)

#' Prais-Winsten. MUST-20: prais_winsten() prints "Iteration k: rho = ..."
#' to stdout -- always capture.output() it and hand the captured lines back
#' for qc/*_fit_log.txt, never let it reach the CLI's own stdout.
fit_prais <- function(md, formula) {
  log_lines <- character(0)
  pw <- tryCatch({
    log_lines <- utils::capture.output({
      out <- prais::prais_winsten(formula, data = md, index = "time")
    })
    out
  }, error = function(e) { log_lines <<- c(log_lines, sprintf("prais_winsten failed: %s", conditionMessage(e))); NULL })
  if (is.null(pw)) return(list(ok = FALSE, log = log_lines))
  s <- summary(pw)
  V <- (s$sigma^2) * s$cov.unscaled
  list(ok = TRUE, coef = stats::coef(pw), V = V, rho = utils::tail(as.numeric(pw$rho), 1), log = log_lines)
}

#' GLS-AR(1)-REML. NEVER-13: corAR1() MUST carry form = ~ time, or it
#' silently treats the row order as a gapless series (P2 sec 3.3: a
#' 2-observation gap changed both phi and the level coefficient with zero
#' warning under the bare corAR1()).
fit_gls <- function(md, formula, method = "REML") {
  g <- tryCatch(nlme::gls(formula, data = md, correlation = nlme::corAR1(form = ~ time), method = method),
                error = function(e) NULL)
  if (is.null(g)) return(list(ok = FALSE))
  list(ok = TRUE, coef = stats::coef(g), V = as.matrix(stats::vcov(g)),
       phi = stats::coef(g$modelStruct$corStruct, unconstrained = FALSE))
}

# =============================================================================
# 7. Contrast-based effects (MUST-04: delta method, never "CIs overlap?")
# =============================================================================

#' k = 0 everywhere except the named terms; est = k'beta; se = sqrt(k'Vk).
#' ratio = TRUE exponentiates (log-link families) for a rate-ratio scale.
#' Landmine H (found in this module's own gate review): silently treating a
#' requested-but-absent coefficient as "contributes 0" makes a contrast like
#' list(slope = 1) evaluate to exp(0) = 1.000000 with se = 0 and p = NaN --
#' reading as "no change, extremely precisely estimated" for a term the model
#' never actually fit (e.g. requesting the slope contrast when --impact-model
#' level was used). Any term named in `term_map` that is not one of the
#' fitted coefficients returns NA across the board instead, so the caller's
#' table renders "--" rather than a fabricated point estimate.
#'
#' D12 (audit): `df` is the residual degrees of freedom for GAUSSIAN fits
#' (n_fit - p; Bernal 2017 / lmtest::coeftest(lm, vcov = NeweyWest) use the t
#' distribution on residual df). The default Inf keeps the normal
#' approximation, which stays in force for Poisson / quasi-Poisson / NB.
contrast_effect <- function(coef_vec, V, term_map, ratio = FALSE, ci_level = 0.95, df = Inf) {
  missing_terms <- setdiff(names(term_map), names(coef_vec))
  if (length(missing_terms)) {
    return(list(estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p_value = NA_real_, se = NA_real_, log_scale = NA_real_))
  }
  k <- stats::setNames(rep(0, length(coef_vec)), names(coef_vec))
  for (nm in names(term_map)) if (nm %in% names(k)) k[nm] <- term_map[[nm]]
  est <- sum(k * coef_vec)
  se <- sqrt(as.numeric(t(k) %*% V %*% k))
  use_t <- is.finite(df) && df > 0
  z <- if (use_t) stats::qt(1 - (1 - ci_level) / 2, df) else stats::qnorm(1 - (1 - ci_level) / 2)  # D12
  lo <- est - z * se; hi <- est + z * se
  p <- if (use_t) 2 * stats::pt(-abs(est / se), df) else 2 * stats::pnorm(-abs(est / se))
  if (isTRUE(ratio)) {
    list(estimate = exp(est), ci_low = exp(lo), ci_high = exp(hi), p_value = p, se = se, log_scale = est)
  } else {
    list(estimate = est, ci_low = lo, ci_high = hi, p_value = p, se = se, log_scale = NA_real_)
  }
}

#' Landmine G (found in this module's own testing, not in the spec's list):
#' tsModel::harmonic()'s internal `apply(outer(x, k), 2, sin)` silently
#' collapses to the WRONG shape whenever x (the season vector passed to
#' model.matrix()'s implied newdata) has exactly 1 row -- apply() drops to a
#' plain length-nfreq vector instead of a 1-row matrix when MARGIN=2 and the
#' input has 1 row, so a single-row prediction (e.g. one horizon time point)
#' silently reads back a 2-row matrix built from nfreq, not from x, and
#' model.matrix() then throws "variable lengths differ" (or, worse, would
#' silently misassign rows if ncol happened to match). Never build a
#' model.matrix() directly on 1-row newdata when the formula may contain an
#' inline harmonic() term -- pad to >=2 rows (duplicate), compute, then keep
#' row 1. Harmless for plain lm()/glm() terms with no harmonic() term.
#' `xlev` (normally `fit$xlevels`) must be passed through whenever the
#' formula may contain a `factor(...)` term (--seasonality dummies):
#' padding a 1-row prediction frame to 2 rows by duplicating the same row
#' (the Landmine G workaround above) means every factor column in that
#' padded frame has exactly ONE level present, which model.matrix() cannot
#' build contrasts for ("contrasts can be applied only to factors with 2 or
#' more levels") even though the ORIGINAL fit had all `period` levels. Passing
#' the fit's own recorded xlevels tells model.matrix() the full level set
#' regardless of what the (possibly single-row, possibly padded) newdata
#' happens to contain -- this module's own gate testing found --seasonality
#' dummies crashed on every run, on both outcome branches, without it.
.its_safe_model_matrix <- function(term_obj, data, xlev = NULL) {
  n0 <- nrow(data)
  if (n0 >= 2) return(stats::model.matrix(term_obj, data = data, xlev = xlev))
  X <- stats::model.matrix(term_obj, data = rbind(data, data), xlev = xlev)
  X[1, , drop = FALSE]
}

# =============================================================================
# 8. Counterfactual prediction (P2 sec 5.2, MUST-06, NEVER-06)
# =============================================================================

#' .its_band_crit(): critical value of a prediction-band half-width, mirroring
#' contrast_effect(): t on `df` when a finite positive df is supplied
#' (Gaussian branch), the normal z otherwise (count/rate branch, df = Inf).
.its_band_crit <- function(ci_level, df = Inf) {
  p <- 1 - (1 - ci_level) / 2
  if (is.finite(df) && df > 0) stats::qt(p, df) else stats::qnorm(p)
}

#' NEVER-06: model.matrix(delete.response(terms(fit))) drops the offset
#' column entirely -- the report's own test showed a 559.389 error on the
#' predicted scale until the offset is added back to the linear predictor by
#' hand. Only `level`/`slope` are zeroed; time and any season term are left
#' at their observed values (the counterfactual is "what the PRE-INTERVENTION
#' trend would have predicted here", not "what a generic time-1 row predicts").
#'
#' WP-F3.7 (`df`): the band's critical value is the SAME one contrast_effect()
#' uses for the same fit. Gaussian fits (OLS / HAC / Prais-Winsten / GLS) pass
#' df = n_fit - p and get qt(1 - alpha/2, df), so a prediction band and the
#' b1/b2/b3 intervals printed beside it share one reference distribution.
#' Count/rate fits (Poisson / quasi-Poisson / NB) keep df = Inf, i.e. the
#' normal z: their covariance is a dispersion-scaled / sandwich Wald matrix
#' whose asymptotic reference is the normal, as in contrast_effect().
counterfactual_predict <- function(fit, md, coef_vec, V, offset_col = NULL, ratio = FALSE, ci_level = 0.95, df = Inf) {
  nd <- md; nd$level <- 0L; nd$slope <- 0L
  Xc <- .its_safe_model_matrix(stats::delete.response(stats::terms(fit)), nd, xlev = fit$xlevels)
  # coef_vec/V may come from a sensitivity fit (prais/gls) whose model.matrix
  # column names match fit's terms() exactly (same formula) -- align defensively.
  common <- intersect(colnames(Xc), names(coef_vec))
  eta <- as.vector(Xc[, common, drop = FALSE] %*% coef_vec[common])
  if (!is.null(offset_col)) eta <- eta + log(nd[[offset_col]])
  Vc <- V[common, common, drop = FALSE]
  se <- sqrt(rowSums((Xc[, common, drop = FALSE] %*% Vc) * Xc[, common, drop = FALSE]))
  z <- .its_band_crit(ci_level, df)
  lo <- eta - z * se; hi <- eta + z * se
  if (isTRUE(ratio)) {
    data.frame(time = nd$time, cf = exp(eta), cf_lo = exp(lo), cf_hi = exp(hi), cf_se_link = se)
  } else {
    data.frame(time = nd$time, cf = eta, cf_lo = lo, cf_hi = hi, cf_se_link = se)
  }
}

#' Observed-scale fitted values for the SAME model object/coef/V used
#' everywhere else (MUST-07: one fitted object feeds every output).
fitted_predict <- function(fit, md, coef_vec, V, offset_col = NULL, ratio = FALSE, ci_level = 0.95, df = Inf) {
  Xf <- .its_safe_model_matrix(stats::delete.response(stats::terms(fit)), md, xlev = fit$xlevels)
  common <- intersect(colnames(Xf), names(coef_vec))
  eta <- as.vector(Xf[, common, drop = FALSE] %*% coef_vec[common])
  if (!is.null(offset_col)) eta <- eta + log(md[[offset_col]])
  Vc <- V[common, common, drop = FALSE]
  se <- sqrt(rowSums((Xf[, common, drop = FALSE] %*% Vc) * Xf[, common, drop = FALSE]))
  z <- .its_band_crit(ci_level, df)
  lo <- eta - z * se; hi <- eta + z * se
  if (isTRUE(ratio)) {
    data.frame(time = md$time, fitted = exp(eta), fitted_lo = exp(lo), fitted_hi = exp(hi))
  } else {
    data.frame(time = md$time, fitted = eta, fitted_lo = lo, fitted_hi = hi)
  }
}

# =============================================================================
# 9. Primary SE-route resolution (MUST-07: one V feeds every output)
# =============================================================================

#' Returns coef/V for whichever --se-method is primary, PLUS the full
#' four-route comparison table (MUST-08) computed once and reused for both
#' tables/*_autocorrelation.* and any IT-10 disagreement check.
#'
#' Prais-Winsten/GLS-AR(1) are Gaussian-only methods (P2 sec 3.4's own text:
#' only HAC is valid on both outcome branches). On the count/rate branch those two rows are
#' reported as structurally not-applicable (NA + a note), rather than fit on
#' a non-Gaussian response, which the spec never actually claims is valid --
#' see this module's SKILL.md "known limitations" for this documented choice.
resolve_se_routes <- function(fit, md, formula, se_method, hac_lag, gaussian) {
  base_coef <- stats::coef(fit)
  base_V <- stats::vcov(fit)
  hac_V <- hac_vcov(fit, hac_lag)
  pw <- if (gaussian) fit_prais(md, formula) else list(ok = FALSE, note = "not applicable: Prais-Winsten is a Gaussian-only method (P2 sec 3.4); this run's outcome is count/rate.")
  gl <- if (gaussian) fit_gls(md, formula, method = "REML") else list(ok = FALSE, note = "not applicable: GLS-AR(1) is a Gaussian-only method (P2 sec 3.4); this run's outcome is count/rate.")
  primary <- switch(se_method,
    ols = list(coef = base_coef, V = base_V, label = "OLS/model-native"),
    hac = list(coef = base_coef, V = hac_V, label = "Newey-West HAC"),
    prais = if (isTRUE(pw$ok)) list(coef = pw$coef, V = pw$V, label = "Prais-Winsten") else .its_stop("MS_INVALID_PARAMETER", "--se-method prais requested but Prais-Winsten is not applicable to this outcome type/data."),
    gls = if (isTRUE(gl$ok)) list(coef = gl$coef, V = gl$V, label = "GLS-AR(1)-REML") else .its_stop("MS_INVALID_PARAMETER", "--se-method gls requested but GLS-AR(1) did not converge or is not applicable."),
    .its_stop("MS_INVALID_PARAMETER", "--se-method must be one of ols/hac/prais/gls, got '%s'.", se_method))
  list(primary = primary, ols = list(coef = base_coef, V = base_V), hac = list(coef = base_coef, V = hac_V),
       prais = pw, gls = gl)
}

#' Route a SENSITIVITY refit's coefficient/variance through the SAME
#' --se-method as the primary analysis (MUST-07 extended: this module's own
#' gate review found the season/washout/impact-model sensitivity tables
#' silently used the fit's raw stats::vcov() -- OLS-native, i.e. the "ols"
#' route -- while the lag/placebo sensitivity tables used hac_vcov(), so the
#' SAME primary term (e.g. washout=0, which refits the identical model the
#' primary analysis used) could print two different 95% CIs and P values
#' with no footnote naming either. Falls back to the fit's own vcov() if
#' Prais-Winsten/GLS does not converge on this particular variant (matching
#' resolve_se_routes()'s own fallback discipline) -- a less robust interval,
#' never a silently wrong one.
sensitivity_route <- function(fit_v, md_v, formula_v, se_method, hac_lag, gaussian) {
  base_coef <- stats::coef(fit_v); base_V <- stats::vcov(fit_v)
  # A rank-deficient variant (e.g. --seasonality dummies on a very short
  # sensitivity segment, where factor(season) alone can out-number the
  # observations) leaves aliased coefficients as NA entries that
  # stats::vcov.lm() still sizes to match length(coef()) exactly -- but
  # sandwich::NeweyWest()/Prais-Winsten/GLS build their variance from the
  # model matrix's ESTIMABLE columns only, a smaller matrix that no longer
  # lines up with contrast_effect()'s k vector (length(coef_vec)) and would
  # otherwise crash with "non-conformable arguments". Any route whose V does
  # not match base_coef's length falls back to the fit's own vcov() -- a
  # less robust interval on this one degenerate variant, never a crash.
  conformable <- function(V) !is.null(V) && is.matrix(V) && nrow(V) == length(base_coef) && ncol(V) == length(base_coef)
  switch(se_method,
    hac = {
      V_hac <- tryCatch(hac_vcov(fit_v, hac_lag), error = function(e) NULL)
      if (conformable(V_hac)) list(coef = base_coef, V = V_hac) else list(coef = base_coef, V = base_V)
    },
    prais = {
      pw <- if (gaussian) tryCatch(fit_prais(md_v, formula_v), error = function(e) list(ok = FALSE)) else list(ok = FALSE)
      if (isTRUE(pw$ok) && conformable(pw$V) && length(pw$coef) == length(base_coef)) list(coef = pw$coef, V = pw$V) else list(coef = base_coef, V = base_V)
    },
    gls = {
      gl <- if (gaussian) tryCatch(fit_gls(md_v, formula_v, method = "REML"), error = function(e) list(ok = FALSE)) else list(ok = FALSE)
      if (isTRUE(gl$ok) && conformable(gl$V) && length(gl$coef) == length(base_coef)) list(coef = gl$coef, V = gl$V) else list(coef = base_coef, V = base_V)
    },
    list(coef = base_coef, V = base_V))  # "ols" (and any unrecognised value): the fit's own vcov()
}

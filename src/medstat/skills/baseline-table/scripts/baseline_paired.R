# baseline_paired.R -- paired / pre-post comparison route of baseline-table
# (--paired-by ID --time-var T [--time-levels a,b]  |  --paired-wide pre=post;...).
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# Why a separate route and not a switch inside build_table1(): a pre/post table
# has no comparison GROUPS at all -- every participant is both "groups" -- so the
# independent-groups machinery (strata, SMD, gtsummary add_p()) does not apply.
# This file therefore builds its own one-row-per-variable table
#   Characteristic | n pairs | Pre | Post | Difference (95% CI) | P | Test
# but keeps the module's routing philosophy: the summary statistic and the test
# are decided together, from the same decision, so they can never disagree.
#
#   continuous, |skewness| of the paired DIFFERENCES <= 1  mean (SD) in both columns;
#       paired t test; Difference = mean difference (post - pre) with t CI
#   continuous, skewed (or fewer than 20 pairs)            median (Q1, Q3);
#       Wilcoxon signed-rank test (normal approximation, continuity correction);
#       Difference = Hodges-Lehmann median of the paired differences with its CI
#   binary                                                 n (%) of the shown level;
#       McNemar's test (continuity-corrected chi-square, or the exact binomial
#       test on the discordant pairs when either discordant count is below 10);
#       Difference = post - pre risk difference in percentage points, Wald CI
#       from the discordant pairs
#   categorical, > 2 levels                                n (%) per level;
#       Bowker's test of symmetry on the k x k table (no single difference exists)
# Every statistic is base R (stats::t.test, wilcox.test, mcnemar.test,
# binom.test); Bowker's statistic is computed here because stats::mcnemar.test()
# returns NaN as soon as ONE symmetric pair of cells is both empty (checked), and
# no installed package supplies it (DescTools 0.99.60 has no BowkerTest).
#
# QC for this route (own family, not BT-01..BT-23 -- those are independent-group
# rules): BT-24 (BLOCKING unless --force) fewer than 10 complete pairs for a
# variable; BT-25 (warning) more than 10% of the participants dropped for lack
# of a complete pair on a variable.
#
# Depends on (source before this file): var_typing.R, render_md.R, report_engine.R;
# baseline_table.R (.bt_pick_level, .bt_apply_level_labels).

.BT_PAIRED_MIN_PAIRS <- 10L
.BT_PAIRED_DROP_PCT  <- 10
.BT_MCNEMAR_EXACT_BELOW <- 10L

.bt_p_stop <- function(code, msg) stop(sprintf("%s: %s", code, msg), call. = FALSE)

# ------------------------------------------------------------- argument ----

# bt_paired_spec(): turn the CLI options into a validated spec list.
bt_paired_spec <- function(opt, dat, csv_list) {
  by <- opt[["paired-by"]]; tv <- opt[["time-var"]]; wide <- opt[["paired-wide"]]
  if (!is.null(by) && !is.null(wide)) .bt_p_stop("MS_INVALID_PARAMETER", "--paired-by/--time-var (long format) and --paired-wide (wide format) are mutually exclusive.")
  if (!is.null(wide)) {
    if (!is.null(opt[["time-var"]]) || !is.null(opt[["time-levels"]]) || !is.null(opt[["vars"]]))
      .bt_p_stop("MS_INVALID_PARAMETER", "--paired-wide defines the variables itself; --time-var, --time-levels and --vars are for the long format only.")
    w <- trimws(wide)
    pr <- if (grepl("=", w, fixed = TRUE)) {
      parts <- trimws(strsplit(w, ";", fixed = TRUE)[[1]]); parts <- parts[nzchar(parts)]
      lapply(parts, function(p) {
        kv <- strsplit(p, "=", fixed = TRUE)[[1]]
        if (length(kv) != 2L || !nzchar(trimws(kv[1])) || !nzchar(trimws(kv[2])))
          .bt_p_stop("MS_INVALID_PARAMETER", sprintf("--paired-wide: could not parse '%s' as pre_column=post_column.", p))
        trimws(kv)
      })
    } else {
      kv <- trimws(strsplit(w, ",", fixed = TRUE)[[1]])
      if (length(kv) != 2L) .bt_p_stop("MS_INVALID_PARAMETER", "--paired-wide takes 'pre_col=post_col;pre_col2=post_col2' (or a single 'pre_col,post_col').")
      list(kv)
    }
    miss <- setdiff(unlist(pr), names(dat))
    if (length(miss)) .bt_p_stop("MS_MISSING_COLUMNS", sprintf("--paired-wide column(s) not found in data: %s", paste(miss, collapse = ", ")))
    if (any(vapply(pr, function(p) identical(p[1], p[2]), logical(1)))) .bt_p_stop("MS_INVALID_PARAMETER", "--paired-wide: the pre and post column of a pair must differ.")
    keys <- vapply(pr, `[`, "", 1)
    if (anyDuplicated(keys)) .bt_p_stop("MS_INVALID_PARAMETER", "--paired-wide: a pre column is listed twice.")
    return(list(format = "wide", pairs = pr, vars = keys, id = NULL, time_var = NULL, levels = NULL))
  }
  if (is.null(by) || is.null(tv))
    .bt_p_stop("MS_INVALID_PARAMETER", "the long paired format needs both --paired-by ID and --time-var T.")
  miss <- setdiff(c(by, tv), names(dat))
  if (length(miss)) .bt_p_stop("MS_MISSING_COLUMNS", sprintf("column(s) not found in data: %s", paste(miss, collapse = ", ")))
  if (identical(by, tv)) .bt_p_stop("MS_INVALID_PARAMETER", "--paired-by and --time-var must be different columns.")
  lv <- csv_list(opt[["time-levels"]])
  tvals <- unique(as.character(dat[[tv]][!is.na(dat[[tv]])]))
  if (is.null(lv)) {
    if (length(tvals) != 2L)
      .bt_p_stop("MS_INVALID_PARAMETER", sprintf("--time-var '%s' has %d distinct value(s); a pre/post table needs exactly 2 (or name them with --time-levels pre,post). For more than two time points use longitudinal-change.", tv, length(tvals)))
    lv <- if (is.factor(dat[[tv]])) intersect(levels(dat[[tv]]), tvals) else sort(tvals)
    if (is.numeric(dat[[tv]])) lv <- as.character(sort(unique(dat[[tv]][!is.na(dat[[tv]])])))
  }
  if (length(lv) != 2L || anyDuplicated(lv)) .bt_p_stop("MS_INVALID_PARAMETER", "--time-levels needs exactly two distinct values, the first is 'pre' and the second 'post'.")
  if (!all(lv %in% tvals)) .bt_p_stop("MS_INVALID_PARAMETER", sprintf("--time-levels value(s) not present in '%s': %s", tv, paste(setdiff(lv, tvals), collapse = ", ")))
  if (any(is.na(dat[[by]]))) .bt_p_stop("MS_INVALID_PARAMETER", sprintf("the participant identifier '%s' has missing values; every row needs an id to be paired.", by))
  if (any(is.na(dat[[tv]]))) .bt_p_stop("MS_INVALID_PARAMETER", sprintf("the time variable '%s' has missing values; every row needs a time point to be paired.", tv))
  vars <- csv_list(opt[["vars"]])
  if (is.null(vars)) vars <- setdiff(names(dat), c(by, tv))
  miss <- setdiff(vars, names(dat))
  if (length(miss)) .bt_p_stop("MS_MISSING_COLUMNS", sprintf("analysis variable(s) not found in data: %s", paste(miss, collapse = ", ")))
  if (any(vars %in% c(by, tv))) .bt_p_stop("MS_INVALID_PARAMETER", "the id and time columns cannot also be analysis variables.")
  list(format = "long", pairs = NULL, vars = vars, id = by, time_var = tv, levels = lv)
}

# bt_paired_data(): the aligned pre/post vectors per variable plus the counts
# BT-24/25 need. Returns list(vars = list(var -> list(pre, post)), n_ids,
# n_rows_other, pre_label, post_label).
bt_paired_data <- function(dat, spec) {
  out <- list(); n_other <- 0L
  if (identical(spec$format, "wide")) {
    n_ids <- nrow(dat)
    for (p in spec$pairs) out[[p[1]]] <- list(pre = dat[[p[1]]], post = dat[[p[2]]], post_col = p[2])
    pre_lab <- "Pre"; post_lab <- "Post"
  } else {
    tv <- as.character(dat[[spec$time_var]]); idv <- as.character(dat[[spec$id]])
    in_lv <- tv %in% spec$levels
    n_other <- sum(!in_lv)
    d <- dat[in_lv, , drop = FALSE]; tv <- tv[in_lv]; idv <- idv[in_lv]
    if (anyDuplicated(paste(idv, tv, sep = "\r")))
      .bt_p_stop("MS_INVALID_PARAMETER", sprintf("%d participant/time combination(s) occur more than once; a pre/post table needs exactly one row per participant per time point (collapse repeated measurements first).",
                                                 sum(duplicated(paste(idv, tv, sep = "\r")))))
    ids <- unique(idv); n_ids <- length(ids)
    i_pre <- match(ids, idv[tv == spec$levels[1]]); i_post <- match(ids, idv[tv == spec$levels[2]])
    for (v in spec$vars) {
      xv <- d[[v]]
      pre <- xv[tv == spec$levels[1]][i_pre]; post <- xv[tv == spec$levels[2]][i_post]
      out[[v]] <- list(pre = pre, post = post, post_col = v)
    }
    pre_lab <- spec$levels[1]; post_lab <- spec$levels[2]
  }
  list(vars = out, n_ids = n_ids, n_rows_other = n_other, pre_label = pre_lab, post_label = post_lab)
}

# ---------------------------------------------------------------- tests -----

# Bowker's test of symmetry for a k x k paired table. Statistic
# sum_{i<j, n_ij + n_ji > 0} (n_ij - n_ji)^2 / (n_ij + n_ji) on as many df as
# there are non-empty symmetric pairs. For k = 2 this is McNemar's statistic
# without the continuity correction.
bt_bowker_test <- function(tab) {
  tab <- as.matrix(tab)
  ut <- upper.tri(tab)
  a <- tab[ut]; b <- t(tab)[ut]
  keep <- (a + b) > 0
  df <- sum(keep)
  if (df == 0L) return(list(stat = 0, df = 0L, p = 1, note = "no off-diagonal pairs: the table is perfectly symmetric."))
  st <- sum((a[keep] - b[keep])^2 / (a[keep] + b[keep]))
  list(stat = st, df = df, p = stats::pchisq(st, df, lower.tail = FALSE), note = "")
}

# bt_mcnemar(): b = pre-negative -> post-positive, c = the reverse.
bt_mcnemar <- function(b, cc, n, alpha = 0.05) {
  disc <- b + cc
  rd <- (b - cc) / n
  se <- sqrt(max(disc - (b - cc)^2 / n, 0)) / n
  z <- stats::qnorm(1 - alpha / 2)
  ci <- pmax(pmin(c(rd - z * se, rd + z * se), 1), -1)
  if (disc == 0) {
    return(list(test = "mcnemar_none", p = 1, stat = NA_real_, rd = rd, ci = ci,
                note = "no discordant pairs: P = 1 by definition."))
  }
  exact <- b < .BT_MCNEMAR_EXACT_BELOW || cc < .BT_MCNEMAR_EXACT_BELOW
  if (exact) {
    p <- stats::binom.test(b, disc, 0.5)$p.value
    list(test = "mcnemar_exact", p = p, stat = NA_real_, rd = rd, ci = ci,
         note = sprintf("exact binomial test on the %d discordant pairs (a discordant count is below %d).", disc, .BT_MCNEMAR_EXACT_BELOW))
  } else {
    st <- (abs(b - cc) - 1)^2 / disc
    list(test = "mcnemar", p = stats::pchisq(st, 1, lower.tail = FALSE), stat = st, rd = rd, ci = ci, note = "")
  }
}

.BT_PAIRED_TEST_NAME <- c(
  paired_t = "Paired t test", signed_rank = "Wilcoxon signed-rank test",
  mcnemar = "McNemar's test", mcnemar_exact = "McNemar's exact test",
  mcnemar_none = "McNemar's test", bowker = "Bowker's test of symmetry")
.BT_PAIRED_TEST_WORDS <- c(
  paired_t = "the paired t test", signed_rank = "the Wilcoxon signed-rank test",
  mcnemar = "McNemar's test", mcnemar_exact = "McNemar's exact test",
  mcnemar_none = "McNemar's test", bowker = "Bowker's test of symmetry")
.BT_PAIRED_RCALL <- c(
  paired_t = "stats::t.test(post, pre, paired = TRUE, conf.level = 1 - alpha)",
  signed_rank = "stats::wilcox.test(post, pre, paired = TRUE, exact = FALSE, correct = TRUE, conf.int = TRUE, conf.level = 1 - alpha)",
  mcnemar = "stats::mcnemar.test(tab, correct = TRUE)  # equals (|b - c| - 1)^2 / (b + c) on 1 df",
  mcnemar_exact = "stats::binom.test(b, b + c, 0.5)  # exact McNemar",
  mcnemar_none = "no discordant pairs",
  bowker = "sum((n_ij - n_ji)^2 / (n_ij + n_ji)) over non-empty symmetric pairs, chi-square on that many df")

# ------------------------------------------------------- one variable ------

.bt_p_dec <- function(x) {
  s <- stats::sd(x[is.finite(x)])
  if (!is.finite(s) || s == 0) s <- max(abs(x[is.finite(x)]), 1)
  if (s >= 100) 0L else if (s >= 10) 1L else if (s >= 1) 2L else 3L
}
.bt_p_f <- function(x, dec) formatC(x, format = "f", digits = dec)

# bt_paired_one(): analyse one variable. Returns list(row = log data.frame row,
# display = display data.frame (1 row, or 1 + k rows for a k-level variable)).
bt_paired_one <- function(var, pre, post, n_ids, label, factor_forced, level_map, alpha, style) {
  if (!is.null(level_map) && length(level_map)) {
    both <- .bt_apply_level_labels(c(as.character(pre), as.character(post)), level_map)
    pre <- both[seq_along(pre)]; post <- both[length(pre) + seq_along(post)]
  }
  cmp <- !is.na(pre) & !is.na(post)
  n_pairs <- sum(cmp)
  pre_c <- pre[cmp]; post_c <- post[cmp]
  pooled <- if (is.factor(pre_c) || is.factor(post_c)) factor(c(as.character(pre_c), as.character(post_c)),
              levels = if (is.factor(pre_c)) levels(pre_c) else NULL) else c(pre_c, post_c)
  cls <- tryCatch(classify_variable(pooled, var_name = var, force_type = if (factor_forced) "categorical" else NULL),
                  error = function(e) NULL)
  ci_sep <- ci_separator(style)
  conf <- 1 - alpha
  na_row <- function(type, note) data.frame(variable = var, label = label, var_type = type, summary_stat = NA_character_,
      test = NA_character_, test_name = NA_character_, test_r_call = NA_character_, n_ids = n_ids, n_pairs = n_pairs,
      n_dropped = n_ids - n_pairs, pct_dropped = 100 * (n_ids - n_pairs) / n_ids,
      estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_, statistic = NA_real_, p_value = NA_real_,
      normal_diff = NA, skewness_diff = NA_real_, notes = note, stringsAsFactors = FALSE)
  empty_disp <- data.frame(Characteristic = label, `n pairs` = as.character(n_pairs), Pre = "--", Post = "--",
                           Difference = "--", P = "", Test = "--", check.names = FALSE, stringsAsFactors = FALSE)
  if (is.null(cls) || n_pairs == 0L) {
    return(list(row = na_row(if (is.null(cls)) "unsupported" else "none", "no complete pair or unsupported vector type; nothing tested."),
                display = empty_disp, p_failed = FALSE))
  }
  type <- cls$type
  notes <- cls$notes
  if (type == "constant") {
    r <- na_row("constant", "constant variable (one distinct value across pre and post): no paired comparison is possible.")
    return(list(row = r, display = empty_disp, p_failed = FALSE))
  }
  nlev <- length(unique(c(as.character(pre_c), as.character(post_c))))
  ci_fmt <- function(est, lo, hi, dec) sprintf("%s (%s%s%s)", .bt_p_f(est, dec), .bt_p_f(lo, dec), ci_sep, .bt_p_f(hi, dec))

  if (type == "continuous") {
    pre_n <- as.numeric(as.character(pre_c)); post_n <- as.numeric(as.character(post_c))
    d <- post_n - pre_n
    cd <- classify_variable(d, var_name = paste0(var, "_diff"), force_type = "continuous")
    normal <- isTRUE(cd$normal)
    notes <- c(notes, cd$notes)
    dec <- .bt_p_dec(c(pre_n, post_n))
    caught <- character(0)
    wh <- function(expr) withCallingHandlers(expr, warning = function(w) {
      caught <<- c(caught, conditionMessage(w)); invokeRestart("muffleWarning") })
    if (normal) {
      tt <- tryCatch(wh(stats::t.test(post_n, pre_n, paired = TRUE, conf.level = conf)), error = function(e) e)
      test <- "paired_t"; stat_kind <- "mean_sd"
      if (inherits(tt, "error")) { est <- lo <- hi <- p <- st <- NA_real_; notes <- c(notes, paste("paired t test failed:", conditionMessage(tt))) }
      else { est <- unname(tt$estimate); lo <- tt$conf.int[1]; hi <- tt$conf.int[2]; p <- tt$p.value; st <- unname(tt$statistic) }
      pre_s <- sprintf("%s (%s)", .bt_p_f(mean(pre_n), dec), .bt_p_f(stats::sd(pre_n), dec))
      post_s <- sprintf("%s (%s)", .bt_p_f(mean(post_n), dec), .bt_p_f(stats::sd(post_n), dec))
    } else {
      tt <- tryCatch(wh(stats::wilcox.test(post_n, pre_n, paired = TRUE, exact = FALSE, correct = TRUE,
                                           conf.int = TRUE, conf.level = conf)), error = function(e) e)
      test <- "signed_rank"; stat_kind <- "median_iqr"
      if (inherits(tt, "error")) { est <- lo <- hi <- p <- st <- NA_real_; notes <- c(notes, paste("Wilcoxon signed-rank test failed:", conditionMessage(tt))) }
      else { est <- unname(tt$estimate); lo <- tt$conf.int[1]; hi <- tt$conf.int[2]; p <- tt$p.value; st <- unname(tt$statistic) }
      q <- function(x) stats::quantile(x, c(.25, .5, .75), names = FALSE)
      qa <- q(pre_n); qb <- q(post_n)
      pre_s <- sprintf("%s (%s, %s)", .bt_p_f(qa[2], dec), .bt_p_f(qa[1], dec), .bt_p_f(qa[3], dec))
      post_s <- sprintf("%s (%s, %s)", .bt_p_f(qb[2], dec), .bt_p_f(qb[1], dec), .bt_p_f(qb[3], dec))
      n0 <- sum(d == 0)
      if (n0 > 0) notes <- c(notes, sprintf("%d zero difference(s) are dropped by the signed-rank test.", n0))
    }
    if (length(caught)) notes <- c(notes, paste("R warning(s):", paste(unique(gsub("\\s+", " ", caught)), collapse = " / ")))
    diff_s <- if (is.finite(est) && is.finite(lo) && is.finite(hi)) ci_fmt(est, lo, hi, dec) else if (is.finite(est)) .bt_p_f(est, dec) else "--"
    row <- na_row("continuous", paste(notes, collapse = " | "))
    row$summary_stat <- stat_kind; row$test <- test; row$test_name <- .BT_PAIRED_TEST_NAME[[test]]
    row$test_r_call <- .BT_PAIRED_RCALL[[test]]
    row$estimate <- est; row$ci_low <- lo; row$ci_high <- hi; row$statistic <- st; row$p_value <- p
    row$normal_diff <- normal; row$skewness_diff <- cd$skewness
    disp <- data.frame(Characteristic = label, `n pairs` = as.character(n_pairs), Pre = pre_s, Post = post_s,
                       Difference = diff_s, P = if (is.finite(p)) format_p(p, style = style) else "NC",
                       Test = .BT_PAIRED_TEST_NAME[[test]], check.names = FALSE, stringsAsFactors = FALSE)
    return(list(row = row, display = disp, p_failed = !is.finite(p)))
  }

  # ---- binary / categorical
  if (nlev == 2L) {
    lvl <- .bt_pick_level(pooled)
    ev_pre <- as.character(pre_c) == lvl; ev_post <- as.character(post_c) == lvl
    b <- sum(!ev_pre & ev_post); cc <- sum(ev_pre & !ev_post)
    mc <- bt_mcnemar(b, cc, n_pairs, alpha)
    if (nzchar(mc$note)) notes <- c(notes, mc$note)
    notes <- c(notes, sprintf("binary: level shown is '%s'; discordant pairs b (not '%s' -> '%s') = %d, c (reverse) = %d.", lvl, lvl, lvl, b, cc))
    if (identical(mc$test, "mcnemar")) {
      tab <- matrix(c(sum(ev_pre & ev_post), cc, b, sum(!ev_pre & !ev_post)), 2)
      ref <- stats::mcnemar.test(tab, correct = TRUE)
      mc$p <- ref$p.value; mc$stat <- unname(ref$statistic)
    }
    pf <- function(x) sprintf("%d (%s%%)", sum(x), formatC(100 * mean(x), format = "f", digits = 1))
    row <- na_row("binary", paste(notes, collapse = " | "))
    row$summary_stat <- "n_pct"; row$test <- mc$test; row$test_name <- .BT_PAIRED_TEST_NAME[[mc$test]]
    row$test_r_call <- .BT_PAIRED_RCALL[[mc$test]]
    row$estimate <- 100 * mc$rd; row$ci_low <- 100 * mc$ci[1]; row$ci_high <- 100 * mc$ci[2]
    row$statistic <- mc$stat; row$p_value <- mc$p
    disp <- data.frame(Characteristic = sprintf("%s: %s", label, lvl), `n pairs` = as.character(n_pairs),
                       Pre = pf(ev_pre), Post = pf(ev_post),
                       Difference = ci_fmt(100 * mc$rd, 100 * mc$ci[1], 100 * mc$ci[2], 1L),
                       P = format_p(mc$p, style = style), Test = .BT_PAIRED_TEST_NAME[[mc$test]],
                       check.names = FALSE, stringsAsFactors = FALSE)
    return(list(row = row, display = disp, p_failed = FALSE))
  }
  # > 2 levels: Bowker
  L <- if (is.factor(pooled)) levels(droplevels(pooled)) else levels(factor(pooled))
  tab <- table(factor(as.character(pre_c), levels = L), factor(as.character(post_c), levels = L))
  bw <- bt_bowker_test(tab)
  if (nzchar(bw$note)) notes <- c(notes, bw$note)
  notes <- c(notes, sprintf("%d levels (%s); Bowker df = %d (non-empty symmetric pairs).", length(L), paste(L, collapse = " / "), bw$df))
  row <- na_row(type, paste(notes, collapse = " | "))
  row$summary_stat <- "n_pct"; row$test <- "bowker"; row$test_name <- .BT_PAIRED_TEST_NAME[["bowker"]]
  row$test_r_call <- .BT_PAIRED_RCALL[["bowker"]]; row$statistic <- bw$stat; row$p_value <- bw$p
  head <- data.frame(Characteristic = label, `n pairs` = as.character(n_pairs), Pre = "--", Post = "--",
                     Difference = "--", P = format_p(bw$p, style = style), Test = .BT_PAIRED_TEST_NAME[["bowker"]],
                     check.names = FALSE, stringsAsFactors = FALSE)
  lv_rows <- do.call(rbind, lapply(seq_along(L), function(i) data.frame(
    Characteristic = paste0("  ", L[i]), `n pairs` = "",
    Pre = sprintf("%d (%s%%)", rowSums(tab)[i], formatC(100 * rowSums(tab)[i] / n_pairs, format = "f", digits = 1)),
    Post = sprintf("%d (%s%%)", colSums(tab)[i], formatC(100 * colSums(tab)[i] / n_pairs, format = "f", digits = 1)),
    Difference = "", P = "", Test = "", check.names = FALSE, stringsAsFactors = FALSE)))
  list(row = row, display = rbind(head, lv_rows), p_failed = FALSE)
}

# ---------------------------------------------------------------- QC -------

bt_qc_paired <- function(log, force = FALSE, n_ids = NA_integer_) {
  few <- log[log$n_pairs < .BT_PAIRED_MIN_PAIRS, , drop = FALSE]
  b24 <- nrow(few) > 0
  msg24 <- if (b24) sprintf("%s ha%s fewer than %d complete pre/post pairs (%s). A paired comparison on so few pairs is not interpretable and its confidence interval is unreliable.%s",
      paste(few$variable, collapse = ", "), if (nrow(few) == 1) "s" else "ve", .BT_PAIRED_MIN_PAIRS,
      paste(sprintf("%s: %d", few$variable, few$n_pairs), collapse = "; "),
      if (force) " --force was given: the run continued and this table must be read with that caveat." else " The run is BLOCKED; collect more pairs, drop the variable, or re-run with --force to accept the risk.") else
    sprintf("Not triggered: every variable has at least %d complete pairs.", .BT_PAIRED_MIN_PAIRS)
  hi <- log[is.finite(log$pct_dropped) & log$pct_dropped > .BT_PAIRED_DROP_PCT, , drop = FALSE]
  b25 <- nrow(hi) > 0
  msg25 <- if (b25) sprintf("More than %d%% of the participants lack a complete pair on %s (%s). The pairs analysed are a subset of the participants measured; state the exclusion in the participant-flow text and consider whether missingness is informative.",
      .BT_PAIRED_DROP_PCT, paste(hi$variable, collapse = ", "),
      paste(sprintf("%s: %d of %d dropped, %s%%", hi$variable, hi$n_dropped, hi$n_ids, formatC(hi$pct_dropped, format = "f", digits = 1)), collapse = "; ")) else
    sprintf("Not triggered: no variable lost more than %d%% of the participants for lack of a complete pair.", .BT_PAIRED_DROP_PCT)
  data.frame(id = c("BT-24", "BT-25"), severity = c("high", "medium"), triggered = c(b24, b25),
             blocking = c(b24, FALSE), message = c(msg24, msg25), stringsAsFactors = FALSE)
}

bt_qc_paired_md <- function(checks, prefix = "table1") {
  lines <- c("# QC guardrail report (paired route: BT-24 .. BT-25)", "",
    "The independent-group rules BT-01 .. BT-23 do not apply to a pre/post table (there are no",
    "comparison groups, no SMD and no between-group test); this route has its own two rules.",
    "BT-24 BLOCKS the run unless --force is given; BT-25 is a warning.", "",
    sprintf("Triggered: %d of %d rule(s).", sum(checks$triggered), nrow(checks)), "")
  for (i in seq_len(nrow(checks))) {
    mark <- if (checks$triggered[i]) (if (checks$blocking[i]) "TRIGGERED, BLOCKING" else "TRIGGERED") else "pass"
    lines <- c(lines, sprintf("- [%s] **%s** (%s): %s", mark, checks$id[i], checks$severity[i], checks$message[i]))
  }
  c(lines, "", sprintf("Machine-readable form: `%s_qc.csv` (id, severity, triggered, blocking, message).", prefix))
}

# ----------------------------------------------------------- prose pieces ---

bt_paired_footnote <- function(log, pre_lab, post_lab, alpha, style) {
  fn <- c(sprintf("Paired comparison of %s and %s measurements; only participants with both measurements of a variable contribute to that variable's row (column 'n pairs'). Difference = %s minus %s.",
                  pre_lab, post_lab, post_lab, pre_lab))
  pct <- function(x) 100 * (1 - x)
  used <- unique(stats::na.omit(log$test))
  parts <- character(0)
  if ("paired_t" %in% used) parts <- c(parts, "continuous variables with approximately normal paired differences (|skewness| <= 1, at least 20 pairs) are shown as mean (SD) and the difference is the mean difference with a t-based confidence interval")
  if ("signed_rank" %in% used) parts <- c(parts, "continuous variables with skewed paired differences (or fewer than 20 pairs) are shown as median (Q1, Q3), tested by the Wilcoxon signed-rank test (normal approximation with continuity correction), and the difference is the Hodges-Lehmann median difference with its confidence interval")
  if (any(c("mcnemar", "mcnemar_exact", "mcnemar_none") %in% used)) parts <- c(parts, "binary variables are shown as n (%) of the level named in the row, tested by McNemar's test (exact binomial test when either discordant count is below 10), and the difference is the percentage-point difference in the proportion with a Wald confidence interval from the discordant pairs")
  if ("bowker" %in% used) parts <- c(parts, "categorical variables with more than two levels are shown as n (%) per level and tested by Bowker's test of symmetry (no single difference is defined)")
  if (length(parts)) fn <- c(fn, paste0(ucfirst(paste(parts, collapse = "; ")), "."))
  fn <- c(fn, sprintf("Confidence intervals are %g%%; %s values are two-sided.", 100 * (1 - alpha), p_label(style)$header))
  if (any(is.na(log$p_value) & !is.na(log$test))) fn <- c(fn, "NC = P value could not be computed (see the test log).")
  c(fn, "-- = not applicable/not computed at this row.")
}

bt_paired_methods <- function(log, data_info, alpha, pre_lab, post_lab, n_total) {
  used <- unique(stats::na.omit(log$test))
  s <- character(0)
  rng <- range(log$n_pairs)
  s <- c(s, sprintf("Paired comparisons of the %s and %s measurements were made among %s participants (complete pairs per variable: %s); a participant contributed to a variable only when both measurements were available.",
    pre_lab, post_lab, format(data_info$n_ids, big.mark = ","),
    if (rng[1] == rng[2]) sprintf("%d", rng[1]) else sprintf("%d to %d", rng[1], rng[2])))
  if (any(c("paired_t", "signed_rank") %in% used)) s <- c(s,
    "For continuous variables the distribution of the paired differences (post minus pre) was assessed by skewness (|skewness| > 1 indicating a skewed distribution; fewer than 20 pairs were treated as skewed).")
  if ("paired_t" %in% used) s <- c(s, "Approximately normal differences were summarised as mean (SD) and compared with the paired t test, reporting the mean difference and its confidence interval.")
  if ("signed_rank" %in% used) s <- c(s, "Skewed differences were summarised as median (Q1, Q3) and compared with the Wilcoxon signed-rank test (normal approximation with continuity correction), reporting the Hodges-Lehmann median difference and its confidence interval.")
  if (any(c("mcnemar", "mcnemar_exact", "mcnemar_none") %in% used)) s <- c(s, "Binary variables were summarised as n (%) and compared with McNemar's test (the exact binomial test on the discordant pairs when either discordant count was below 10); the difference in proportions (post minus pre) is reported in percentage points with a Wald confidence interval computed from the discordant pairs.")
  if ("bowker" %in% used) s <- c(s, "Categorical variables with more than two levels were compared with Bowker's test of symmetry.")
  s <- c(s, sprintf("Confidence intervals are %g%% and all tests are two-sided.", 100 * (1 - alpha)))
  paste(s, collapse = " ")
}

# ------------------------------------------------------------- the driver ---

# bt_paired_run(): the whole paired route. Called by run_table1.R after the
# options, labels and the data are read; writes every artifact and returns
# invisibly. Throws MS_* errors for refusals.
bt_paired_run <- function(dat, opt, outdir, prefix, journal, alpha, var_labels, level_labels,
                          factor_vars, force, docx, msg, csv_list) {
  spec <- bt_paired_spec(opt, dat, csv_list)
  pd <- bt_paired_data(dat, spec)
  tl <- opt[["time-labels"]]
  pre_lab <- pd$pre_label; post_lab <- pd$post_label
  if (!is.null(tl)) {
    tls <- csv_list(tl)
    if (length(tls) != 2L) .bt_p_stop("MS_INVALID_PARAMETER", "--time-labels needs exactly two comma-separated names, e.g. Baseline,Follow-up.")
    pre_lab <- tls[1]; post_lab <- tls[2]
  }
  msg("[1/4] pairing %d participant(s), %d variable(s) (%s format)", pd$n_ids, length(spec$vars), spec$format)
  res <- lapply(spec$vars, function(v) {
    dv <- pd$vars[[v]]
    lab <- if (!is.null(var_labels) && v %in% names(var_labels)) unname(var_labels[[v]]) else v
    lm <- if (!is.null(level_labels) && v %in% names(level_labels)) level_labels[[v]] else NULL
    bt_paired_one(v, dv$pre, dv$post, pd$n_ids, lab, v %in% factor_vars, lm, alpha, journal)
  })
  log <- do.call(rbind, lapply(res, `[[`, "row"))
  qc <- bt_qc_paired(log, force = force)
  w_csv <- function(x, f) utils::write.csv(x, file.path(outdir, paste0(prefix, f)), row.names = FALSE)
  if (qc$blocking[qc$id == "BT-24"] && !isTRUE(force)) {
    w_csv(qc, "_qc.csv")
    writeLines(enc2utf8(bt_qc_paired_md(qc, prefix)), file.path(outdir, paste0(prefix, "_qc.md")), useBytes = TRUE)
    .bt_p_stop("MS_QC_BLOCKED", sprintf("BT-24: %s", qc$message[qc$id == "BT-24"]))
  }
  msg("[2/4] table")
  disp <- do.call(rbind, lapply(res, `[[`, "display"))
  pl <- p_label(journal)
  ci_pct <- sprintf("%g%%", 100 * (1 - alpha))
  names(disp) <- c("Characteristic", "n pairs", pre_lab, post_lab, sprintf("Difference (%s CI)", ci_pct), pl$header, "Test")
  title <- sprintf("Table 1. Paired comparison, %s versus %s.", pre_lab, post_lab)
  footnote <- bt_paired_footnote(log, pre_lab, post_lab, alpha, journal)
  render_md_table(disp, title = title, footnote = footnote, path = file.path(outdir, paste0(prefix, "_table1.md")))
  if (isTRUE(docx)) {
    dd <- disp; names(dd) <- gsub("^\\*(.+)\\*$", "\\1", names(dd))
    render_docx_table(dd, title = title, footnote = footnote, path = file.path(outdir, paste0(prefix, "_table1.docx")))
  }
  msg("[3/4] test log and Methods draft")
  w_csv(log, "_test_log.csv")
  any_pair <- Reduce(`|`, lapply(spec$vars, function(v) !is.na(pd$vars[[v]]$pre) & !is.na(pd$vars[[v]]$post)))
  ms_flow_input(pd$n_ids)
  ms_flow_exclude(sum(!any_pair), "No complete pre/post pair on any analysed variable")
  ms_flow_analysed(sum(any_pair))
  meth <- c("# Table 1 (paired) -- draft Methods text", "",
            "Numbers below are generated from the fitted table. Edit the wording freely, but",
            "re-run rather than retype if the data or options change.", "", "## Methods", "",
            paste(bt_paired_methods(log, pd, alpha, pre_lab, post_lab, nrow(dat)),
                  software_statement(c("stats"), alpha = alpha)))
  writeLines(enc2utf8(meth), file.path(outdir, paste0(prefix, "_methods_snippet.md")), useBytes = TRUE)
  writeLines(enc2utf8(c(title, "", footnote)), file.path(outdir, paste0(prefix, "_footnote.md")), useBytes = TRUE)
  msg("[4/4] qc")
  w_csv(qc, "_qc.csv")
  writeLines(enc2utf8(bt_qc_paired_md(qc, prefix)), file.path(outdir, paste0(prefix, "_qc.md")), useBytes = TRUE)
  utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "session_info.txt"))
  msg("      %d of %d paired rule(s) triggered%s", sum(qc$triggered), nrow(qc),
      if (any(qc$triggered)) sprintf(": %s", paste(qc$id[qc$triggered], collapse = ", ")) else "")
  msg("")
  msg("Done. Wrote %d files to %s", length(list.files(outdir)), normalizePath(outdir))
  invisible(list(log = log, display = disp, qc = qc))
}

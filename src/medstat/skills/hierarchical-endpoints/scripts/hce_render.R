#!/usr/bin/env Rscript
# hce_render.R -- CONTINUATION of run_hce.R (sourced into its environment, not
# a library). Everything from here on turns the computed result object into
# tables, figures, drafted English, the machine result, provenance, and the
# release scan that has to pass before anything is promoted out of staging.
#
# ASCII only on purpose.

gvar <- function(nm, default = NULL) if (exists(nm, inherits = TRUE)) get(nm, inherits = TRUE) else default

# Table and figure numbers are allocated in the order the artifacts are
# actually produced, so an optional table that was not produced never leaves a
# hole in the numbering the caller has to explain to a copy editor.
.tbl_no <- 0L; .fig_no <- 0L
tnum <- function(txt) { .tbl_no <<- .tbl_no + 1L; sprintf("Table %d. %s", .tbl_no, txt) }
fnum <- function(txt) { .fig_no <<- .fig_no + 1L; sprintf("Figure %d. %s", .fig_no, txt) }
fcur <- function(txt) sprintf("Figure %d. %s", .fig_no, txt)

fmt_stat <- function(e, lo, hi) he_fmt_ci(e, lo, hi, digits_win, ci_sep)
fmt_pctv <- function(x) he_fmt(x, digits_pct)
pct_of_pairs <- function(n) sprintf("%s (%s)", he_fmt_count(n), fmt_pctv(100 * n / result$n_pairs))

FOOT_PAIRS <- paste0(
  "Percentages for wins and ties are of the total number of pairwise comparisons, not of the ",
  "number of participants.")
FOOT_LOWER <- paste0(
  "Wins at levels below the first arise only among pairs tied on all higher-priority components ",
  "and therefore should not be interpreted as component-specific treatment effects.")

# ================================================================== TABLES ====

if (identical(family, "win-ratio")) {
  K <- length(result$components)
  # Raw shares of all pairwise comparisons. result$stats$wins / losses / ties
  # are always the unweighted totals even under a stratum weighting; only
  # $p_treatment / $p_control / $p_tie carry the weights. Every percentage that
  # a reader can add down a column comes from these three.
  raw_pt <- result$stats$wins / result$n_pairs
  raw_pc <- result$stats$losses / result$n_pairs
  raw_ptie <- result$stats$ties / result$n_pairs
  # TRUE when the estimator's win proportions are not the raw shares, so the
  # two have to be told apart in print.
  props_weighted <- !identical(stratum_weight, "unstratified") &&
    !isTRUE(all.equal(c(result$stats$p_treatment, result$stats$p_control),
                      c(raw_pt, raw_pc), tolerance = 1e-12))
  weighted_note <- if (props_weighted) {
    sprintf(paste0("The win statistics are computed from %s-weighted win proportions (%s%% for %s, %s%% ",
                   "for %s, %s%% tied); the percentages in this table are of the raw pairwise ",
                   "comparisons and therefore add up down each column."),
            stratum_weight,
            fmt_pctv(100 * result$stats$p_treatment), trt_label,
            fmt_pctv(100 * result$stats$p_control), con_label,
            fmt_pctv(100 * result$stats$p_tie))
  } else ""
  trt_head <- sprintf("%s (n = %s)", trt_label, he_fmt_count(result$n_t))
  con_head <- sprintf("%s (n = %s)", con_label, he_fmt_count(result$n_c))

  rows <- list()
  addrow <- function(label, a = "", b = "", o = "") {
    rows[[length(rows) + 1]] <<- data.frame(x = label, t = a, c = b, o = o, stringsAsFactors = FALSE)
  }
  addrow("Total pairwise comparisons, No.", "", "", he_fmt_count(result$n_pairs))
  for (k in seq_len(K)) {
    addrow(sprintf("%d. %s", k, result$components[k]))
    if (length(preps) >= k) {
      p <- preps[[k]]
      if (identical(p$kind, "tte") || identical(p$spec$type, "binary")) {
        ev <- if (identical(p$kind, "tte")) (p$status == 1 & !p$missing) else (p$value %in% 0 & !p$missing)
        et_n <- sum(ev & arm == treat_level); ec_n <- sum(ev & arm == control_level)
        addrow("  Events, No. (%)",
               sprintf("%s (%s)", he_fmt_count(et_n), fmt_pctv(100 * et_n / result$n_t)),
               sprintf("%s (%s)", he_fmt_count(ec_n), fmt_pctv(100 * ec_n / result$n_c)))
      } else {
        v <- p$value
        if (identical(p$spec$direction, "lower-better")) v <- -v
        qq <- function(a) {
          z <- v[arm == a & !p$missing]
          if (!length(z)) return("--")
          q <- stats::quantile(z, c(0.25, 0.5, 0.75), names = FALSE)
          sprintf("%s (%s to %s)", he_fmt(q[2], digits_win), he_fmt(q[1], digits_win), he_fmt(q[3], digits_win))
        }
        addrow("  Value, median (IQR)", qq(treat_level), qq(control_level))
      }
    }
    addrow("  Wins at this level, No. (%)",
           pct_of_pairs(result$level_wins[k]), pct_of_pairs(result$level_losses[k]))
  }
  addrow("Total wins, No. (%)",
         pct_of_pairs(result$stats$wins), pct_of_pairs(result$stats$losses))
  addrow("Unresolved ties, No. (%)", "", "", pct_of_pairs(result$stats$ties))
  addrow("Win ratio (95% CI)", "", "",
         fmt_stat(result$est$win_ratio, result$est$win_ratio_ci[1], result$est$win_ratio_ci[2]))
  addrow("Win odds (95% CI)", "", "",
         fmt_stat(result$est$win_odds, result$est$win_odds_ci[1], result$est$win_odds_ci[2]))
  addrow("Net benefit (win difference), percentage points (95% CI)", "", "",
         he_fmt_ci(100 * result$est$net_benefit, 100 * result$est$net_benefit_ci[1],
                   100 * result$est$net_benefit_ci[2], digits_pct, ci_sep))
  addrow("P value", "", "", he_fmt_p(result$est$p_win_ratio, p_style))
  t1 <- do.call(rbind, rows)
  names(t1) <- c("Hierarchical component (in priority order)", trt_head, con_head, "Overall")
  names(t1)[4] <- "Overall"
  t1_title <- tnum("Primary hierarchical composite outcome")
  write_table(t1, "hierarchical_composite", t1_title,
              footnote = paste(FOOT_PAIRS, FOOT_LOWER,
                               sprintf("Pairing: %s. %s",
                                       if (isTRUE(matched)) "matched sets" else "unmatched, all versus all",
                                       if (length(strata_vars))
                                         sprintf("Stratified by %s using %s weights.",
                                                 paste(strata_vars, collapse = ", "), stratum_weight)
                                       else "Unstratified."),
                               # A stratified analysis has two different, both
                               # correct, percentages: the raw share of all
                               # pairs (every table body) and the
                               # stratum-weighted win proportion the estimator
                               # uses. Saying which is which is what stops a
                               # reader taking the small gap between them for
                               # an error.
                               weighted_note,
                               # PACK T1 footnote ^b: the P value's test has to
                               # be named on the table itself, not only in the
                               # Methods draft.
                               gvar("p_test_foot", ""),
                               gvar("engine_text", ""), sep = " "))
  table_titles <- c(table_titles, t1_title)

  # ---------------------------------------------------------- T2 contribution
  # A stratified run carries TWO correct win proportions: the raw share of all
  # pairwise comparisons, and the stratum-weighted proportion the estimator is
  # built on. PACK section 1 (T2 self-consistency) and anchor D both require
  # that the level rows of this table add up to the All row, which only the raw
  # share does -- so the raw share is the one denominator used in every
  # reader-facing percentage of pairs, and the weighted proportions are
  # labelled as such wherever they appear (Table 5's footnote, and the
  # Results paragraph that quotes the win statistics).
  resolved <- result$level_wins + result$level_losses
  t2 <- data.frame(
    Level = c(as.character(seq_len(K)), "--", "All"),
    Component = c(result$components, "Unresolved", "Overall"),
    a = c(sprintf("%s (%s)", he_fmt_count(result$level_wins), fmt_pctv(100 * result$level_wins / result$n_pairs)),
          "--", sprintf("%s (%s)", he_fmt_count(result$stats$wins), fmt_pctv(100 * raw_pt))),
    b = c(sprintf("%s (%s)", he_fmt_count(result$level_losses), fmt_pctv(100 * result$level_losses / result$n_pairs)),
          "--", sprintf("%s (%s)", he_fmt_count(result$stats$losses), fmt_pctv(100 * raw_pc))),
    d = c(sprintf("%s (%s)", he_fmt_count(result$ties_after), fmt_pctv(100 * result$ties_after / result$n_pairs)),
          sprintf("%s (%s)", he_fmt_count(result$stats$ties), fmt_pctv(100 * raw_ptie)),
          sprintf("%s (%s)", he_fmt_count(result$stats$ties), fmt_pctv(100 * raw_ptie))),
    e = c(fmt_pctv(100 * resolved / result$n_pairs), "--",
          fmt_pctv(100 * (raw_pt + raw_pc))),
    stringsAsFactors = FALSE)
  names(t2) <- c("Level", "Component", sprintf("%s wins, No. (%%)", trt_label),
                 sprintf("%s wins, No. (%%)", con_label),
                 "Ties remaining after this level, No. (%)", "Pairs resolved at this level, % of all pairs")
  t2_title <- tnum("Contribution of each hierarchical level to the overall win statistics")
  write_table(t2, "level_contribution", t2_title,
              footnote = paste("Pairs resolved at this level = (wins by either group at this level) / all pairs.",
                               FOOT_LOWER, weighted_note, sep = " "))
  table_titles <- c(table_titles, t2_title)

  # ------------------------------------------------------------------ T5 ----
  t5 <- data.frame(
    Statistic = c("Win ratio", "Win odds", "Net benefit (win difference), percentage points",
                  "Probability of winning in an untied pair, %"),
    Estimate = c(fmt_stat(result$est$win_ratio, result$est$win_ratio_ci[1], result$est$win_ratio_ci[2]),
                 fmt_stat(result$est$win_odds, result$est$win_odds_ci[1], result$est$win_odds_ci[2]),
                 he_fmt_ci(100 * result$est$net_benefit, 100 * result$est$net_benefit_ci[1],
                           100 * result$est$net_benefit_ci[2], digits_pct, ci_sep),
                 fmt_pctv(100 * result$stats$p_win_given_untied)),
    P = c(he_fmt_p(result$est$p_win_ratio, p_style), he_fmt_p(result$est$p_win_odds, p_style),
          he_fmt_p(result$est$p_net_benefit, p_style), "--"),
    Scale = c("Relative; ignores ties", "Relative; ties split evenly", "Absolute", "Descriptive"),
    Primary = ifelse(c("win-ratio", "win-odds", "net-benefit", "") == estimand, "Yes", ""),
    stringsAsFactors = FALSE)
  names(t5) <- c("Statistic", sprintf("Estimate (%s CI)", conf_pct), "P value",
                 "Interpretation scale", "Headline statistic")
  t5_title <- tnum("Win statistics for the hierarchical composite endpoint")
  write_table(t5, "win_statistics", t5_title,
              footnote = paste(
                # These ARE the estimator's proportions, so they stay weighted
                # here -- the win ratio in the row above is Pt/Pc of exactly
                # these numbers. The label says so.
                sprintf("Win proportions%s: %s %s%%, %s %s%%, ties %s%%.",
                        if (props_weighted) sprintf(" (%s-weighted)", stratum_weight) else "",
                        trt_label, fmt_pctv(100 * result$stats$p_treatment),
                        con_label, fmt_pctv(100 * result$stats$p_control),
                        fmt_pctv(100 * result$stats$p_tie)),
                if (props_weighted)
                  sprintf(paste0("Of the raw pairwise comparisons, %s%% were won by %s, %s%% by %s and ",
                                 "%s%% were tied."),
                          fmt_pctv(100 * raw_pt), trt_label, fmt_pctv(100 * raw_pc), con_label,
                          fmt_pctv(100 * raw_ptie))
                else "",
                "Win ratio = Pt/Pc; net benefit = Pt - Pc; win odds = (Pt + 0.5 x Ptie)/(Pc + 0.5 x Ptie).",
                gvar("engine_text", ""), sep = " "))
  table_titles <- c(table_titles, t5_title)

  # ------------------------------------------------------- T4 sensitivity ----
  if (!is.null(result$sens)) {
    s <- result$sens
    t4 <- data.frame(
      Analysis = s$analysis, Hierarchy = s$hierarchy,
      WR = he_fmt(s$win_ratio, digits_win), WO = he_fmt(s$win_odds, digits_win),
      NB = he_fmt(100 * s$net_benefit, digits_pct),
      TW = fmt_pctv(s$treatment_wins_percent), CW = fmt_pctv(s$control_wins_percent),
      TI = fmt_pctv(s$ties_percent), stringsAsFactors = FALSE)
    names(t4) <- c("Analysis", "Hierarchy used", "Win ratio", "Win odds",
                   "Net benefit, percentage points",
                   sprintf("%s wins, %%", trt_label), sprintf("%s wins, %%", con_label), "Ties, %")
    t4_title <- tnum("Sensitivity analyses of the hierarchy")
    write_table(t4, "hierarchy_sensitivity", t4_title,
                footnote = paste0(
                  "Each row re-runs the same pairwise comparison with the components in a different ",
                  "priority order. Only rearrangements derivable from the declared components are shown; ",
                  "splitting a component or re-expressing two levels as one time-to-event outcome would ",
                  "require components that were not declared. Point estimates only: these rows share the ",
                  "data with the main analysis and their intervals would not be independent of it."))
    table_titles <- c(table_titles, t4_title)
  }

  # ------------------------------------------------------ missing-data table -
  if (!is.null(missing_table)) {
    mt <- data.frame(Level = missing_table$level, Component = missing_table$component,
                     a = he_fmt_count(missing_table$missing_treatment),
                     b = he_fmt_count(missing_table$missing_control),
                     c = fmt_pctv(missing_table$missing_percent), stringsAsFactors = FALSE)
    names(mt) <- c("Level", "Component", sprintf("Missing in %s, No.", trt_label),
                   sprintf("Missing in %s, No.", con_label), "Missing overall, %")
    mt_title <- tnum("Missing values by hierarchical component")
    write_table(mt, "component_missing", mt_title,
                footnote = paste0("A pair that cannot be separated at a level because a value is missing ",
                                  "is carried down as tied at that level; no values were imputed."))
    table_titles <- c(table_titles, mt_title)
  }

  # -------------------------------------------------- component-level effects
  comp_eff <- NULL
  if (length(preps)) {
    comp_eff <- do.call(rbind, lapply(seq_len(K), function(k) {
      p <- preps[[k]]
      it <- arm == treat_level; ic <- arm == control_level
      if (identical(p$kind, "tte")) {
        if (!he_pkg_available("survival")) return(NULL)
        d <- data.frame(time = p$time, status = p$status,
                        a = factor(ifelse(it, "treatment", "control"), levels = c("control", "treatment")))
        d <- d[!p$missing, , drop = FALSE]
        fit <- tryCatch(survival::coxph(survival::Surv(time, status) ~ a, data = d), error = function(e) NULL)
        if (is.null(fit)) return(NULL)
        s <- summary(fit)
        data.frame(level = k, component = p$spec$name, measure = "Hazard ratio",
                   estimate = unname(s$conf.int[1, 1]), ci_low = unname(s$conf.int[1, 3]),
                   ci_high = unname(s$conf.int[1, 4]), p_value = unname(s$coefficients[1, 5]),
                   test_name = "Cox proportional hazards, Wald test",
                   n_t = sum(p$status == 1 & it & !p$missing), n_c = sum(p$status == 1 & ic & !p$missing),
                   stringsAsFactors = FALSE)
      } else if (identical(p$spec$type, "binary")) {
        ev <- p$value %in% 0 & !p$missing
        tab <- matrix(c(sum(ev & it), sum(!ev & it & !p$missing),
                        sum(ev & ic), sum(!ev & ic & !p$missing)), nrow = 2)
        ft <- tryCatch(stats::fisher.test(tab), error = function(e) NULL)
        if (is.null(ft)) return(NULL)
        data.frame(level = k, component = p$spec$name, measure = "Odds ratio",
                   estimate = unname(ft$estimate), ci_low = ft$conf.int[1], ci_high = ft$conf.int[2],
                   p_value = ft$p.value, test_name = "Fisher exact test, two-sided",
                   n_t = sum(ev & it), n_c = sum(ev & ic), stringsAsFactors = FALSE)
      } else {
        d <- he_door(-p$value[it & !p$missing], -p$value[ic & !p$missing], conf_level)
        # Reported as CONTROL versus treatment so that every row of this table
        # and figure points the same way: below 1 favours the treatment group,
        # exactly like the odds and hazard ratios for the unfavourable events
        # above it. Plotting a treatment-versus-control ratio next to
        # control-versus-treatment ratios on one axis is how a forest plot
        # ends up meaning two opposite things at once.
        odds_c <- function(q) (1 - q) / q
        data.frame(level = k, component = p$spec$name,
                   measure = "Win odds, control vs treatment (component alone)",
                   estimate = odds_c(d$probability), ci_low = odds_c(d$ci[2]), ci_high = odds_c(d$ci[1]),
                   p_value = NA_real_, test_name = "Mann-Whitney probability index, DeLong variance",
                   n_t = sum(it & !p$missing), n_c = sum(ic & !p$missing), stringsAsFactors = FALSE)
      }
    }))
  }
  if (!is.null(comp_eff) && nrow(comp_eff)) {
    ce <- data.frame(Level = comp_eff$level, Component = comp_eff$component,
                     Measure = comp_eff$measure,
                     Effect = mapply(fmt_stat, comp_eff$estimate, comp_eff$ci_low, comp_eff$ci_high),
                     P = vapply(comp_eff$p_value, he_fmt_p, character(1), style = p_style),
                     Test = comp_eff$test_name, stringsAsFactors = FALSE)
    names(ce) <- c("Level", "Component", "Measure", sprintf("Effect (%s CI)", conf_pct), "P value", "Test")
    ce_title <- tnum("Component-level effects, analysed separately from the hierarchy")
    write_table(ce, "component_summary", ce_title,
                footnote = paste0(
                  "These are ordinary component-by-component analyses of the whole randomised population, ",
                  "not decompositions of the win ratio. They use participants as the denominator, whereas ",
                  "every win statistic uses pairs. Every measure is oriented so that a value below 1 ",
                  "favours ", trt_label, ". ", FOOT_LOWER))
    table_titles <- c(table_titles, ce_title)
  }
}

if (identical(family, "door")) {
  K <- length(result$rank_labels)
  d <- result$door
  t3 <- data.frame(
    # PACK T3's summary row names the outcome and both arms, so the direction
    # of the comparison is readable from the row label alone.
    Rank = c(as.character(seq_len(K)),
             sprintf("Probability of a more desirable DOOR with %s vs %s, %% (%s CI)",
                     trt_label, con_label, conf_pct)),
    Definition = c(result$rank_labels, ""),
    a = c(sprintf("%s (%s)", he_fmt_count(result$n_t_by), fmt_pctv(100 * result$n_t_by / result$n_t)),
          # The row label already carries "% (95% CI)", as PACK T3 writes it,
          # so the cell is the bare estimate and interval.
          sprintf("%s (%s%s%s)", fmt_pctv(100 * d$probability),
                  fmt_pctv(100 * d$ci[1]), ci_sep, fmt_pctv(100 * d$ci[2]))),
    b = c(sprintf("%s (%s)", he_fmt_count(result$n_c_by), fmt_pctv(100 * result$n_c_by / result$n_c)), ""),
    stringsAsFactors = FALSE)
  names(t3) <- c("DOOR rank (1 = most desirable)", "Definition",
                 sprintf("%s, No. (%%) (n = %s)", trt_label, he_fmt_count(result$n_t)),
                 sprintf("%s, No. (%%) (n = %s)", con_label, he_fmt_count(result$n_c)))
  t3_title <- tnum(sprintf("Desirability of outcome ranking at %s", timepoint))
  write_table(t3, "door", t3_title,
              footnote = paste0(
                "Superiority was prespecified as the lower limit of the ", conf_pct,
                " confidence interval for the probability exceeding 50%. Ties (identical DOOR rank) ",
                "contribute 0.5 to the probability. ", gvar("engine_text", "")))
  table_titles <- c(table_titles, t3_title)
}

if (identical(family, "days-free")) {
  x <- result$dafx
  iv <- gv("intervention-label", "the intervention")
  eff <- if (identical(x$effect_type, "median_difference")) {
    sprintf("Difference in medians, %s (%s CI, %s%s%s)", he_fmt(x$estimate, 1), conf_pct,
            he_fmt(x$ci[1], 1), ci_sep, he_fmt(x$ci[2], 1))
  } else {
    sprintf("Proportional odds ratio, %s (%s CI, %s%s%s)", he_fmt(x$estimate, digits_win), conf_pct,
            he_fmt(x$ci[1], digits_win), ci_sep, he_fmt(x$ci[2], digits_win))
  }
  # PACK T6's death row is "Died by day {D}, No. (%)": the count alone leaves
  # the reader to divide by an arm size that is only in the column header.
  dead_cell <- function(i, n) {
    if (!is.finite(result$n_dead[i])) return("--")
    sprintf("%s (%s)", he_fmt_count(result$n_dead[i]), fmt_pctv(100 * result$n_dead[i] / n))
  }
  t6 <- data.frame(
    Outcome = c(sprintf("Days alive and free of %s, median (IQR)", iv),
                sprintf("Died by %s, No. (%%)", timepoint)),
    a = c(sprintf("%s (%s%s%s)", he_fmt(x$median_t, 1), he_fmt(x$iqr_t[1], 1), ci_sep, he_fmt(x$iqr_t[2], 1)),
          dead_cell(1, result$n_t)),
    b = c(sprintf("%s (%s%s%s)", he_fmt(x$median_c, 1), he_fmt(x$iqr_c[1], 1), ci_sep, he_fmt(x$iqr_c[2], 1)),
          dead_cell(2, result$n_c)),
    e = c(eff, "--"), stringsAsFactors = FALSE)
  names(t6) <- c("Outcome", sprintf("%s (n = %s)", trt_label, he_fmt_count(result$n_t)),
                 sprintf("%s (n = %s)", con_label, he_fmt_count(result$n_c)),
                 sprintf("Effect estimate (%s CI)", conf_pct))
  t6_title <- tnum(sprintf("Days alive and free of %s through %s", iv, timepoint))
  write_table(t6, "days_alive_and_free", t6_title,
              footnote = paste0(
                "Participants who died on or before ", timepoint, " were assigned 0 days alive and free of ",
                iv, ". ", gvar("engine_text", "")))
  table_titles <- c(table_titles, t6_title)
}

# ============================================================ EFFECT TABLE ====
estimand_hash <- substr(digest_or_na <- (if (he_pkg_available("digest"))
  digest::digest(list(family, result$components %||% NA, estimand, gvar("tie_break"), gvar("threshold_rule"),
                      strata_vars, stratum_weight, conf_level), algo = "sha256") else NA_character_), 1, 16)

if (identical(family, "win-ratio")) {
  add3 <- function(et, term, type, e, ci, p, role) {
    add_effect_rows(et, term = term, analysis_id = analysis_id, effect_type = type,
                    estimate = e, ci_low = ci[1], ci_high = ci[2], ci_level = conf_level,
                    p_value = p, n_unweighted = as.integer(result$n_t + result$n_c),
                    n_events = NA_integer_,
                    stratum_var = if (length(strata_vars)) paste(strata_vars, collapse = ", ") else NA_character_,
                    test_name = gvar("ci_sentence", NA_character_),
                    model_spec_hash = estimand_hash,
                    notes = sprintf("%s; n_events unavailable for this composite; n_pairs records pairwise comparisons%s",
                                    role, if (isTRUE(gvar("interval_withheld", FALSE)))
                                      "; interval withheld (counts-only input)" else ""),
                    validate = FALSE)
  }
  et <- add3(et, "Win ratio", "win_ratio", result$est$win_ratio, result$est$win_ratio_ci,
             result$est$p_win_ratio, if (estimand == "win-ratio") "headline statistic" else "companion statistic")
  et <- add3(et, "Win odds", "win_odds", result$est$win_odds, result$est$win_odds_ci,
             result$est$p_win_odds, if (estimand == "win-odds") "headline statistic" else "companion statistic")
  et <- add3(et, "Net benefit", "net_benefit", result$est$net_benefit, result$est$net_benefit_ci,
             result$est$p_net_benefit, if (estimand == "net-benefit") "headline statistic" else "companion statistic")
} else if (identical(family, "door")) {
  et <- add_effect_rows(et, term = "DOOR probability", analysis_id = analysis_id,
                        effect_type = "probability", estimate = result$door$probability,
                        ci_low = result$door$ci[1], ci_high = result$door$ci[2], ci_level = conf_level,
                        n_unweighted = as.integer(result$n_t + result$n_c),
                        n_events = NA_integer_,
                        test_name = "Mann-Whitney probability index, DeLong variance",
                        model_spec_hash = estimand_hash,
                        notes = "headline statistic; n_events unavailable for DOOR ranks; n_pairs records pairwise comparisons",
                        validate = FALSE)
} else {
  x <- result$dafx
  et <- add_effect_rows(et, term = "Days alive and free", analysis_id = analysis_id,
                        effect_type = if (identical(x$effect_type, "median_difference")) "median_diff" else "OR",
                        estimate = x$estimate, ci_low = x$ci[1], ci_high = x$ci[2], ci_level = conf_level,
                        p_value = x$p_value, n_unweighted = as.integer(result$n_t + result$n_c),
                        test_name = x$test_name, model_spec_hash = estimand_hash,
                        notes = "headline statistic", validate = FALSE)
}
# Pairwise comparisons are not participant events. Keep their full count in
# a distinct supplementary column, without changing any fitted estimate.
if (family %in% c("win-ratio", "door")) {
  et$n_pairs <- if (identical(family, "door")) as.numeric(result$door$n_pairs) else as.numeric(result$n_pairs)
}
ms_flow_effects(et, n_input_rows, "participants")
et_csv <- sp("tables", "effects.csv"); et_md <- sp("tables", "effects.md")
utils::write.csv(et, et_csv, row.names = FALSE, na = "NA")
writeLines(render_md_table(
  data.frame(Term = et$term, Estimate = he_fmt(et$estimate, digits_win),
             CI = mapply(function(a, b) sprintf("%s%s%s", he_fmt(a, digits_win), ci_sep, he_fmt(b, digits_win)),
                         et$ci_low, et$ci_high),
             P = vapply(et$p_value, he_fmt_p, character(1), style = p_style),
             stringsAsFactors = FALSE),
  title = "Effect estimates (shared suite schema)",
  footnote = if (family %in% c("win-ratio", "door"))
    "n_unweighted counts participants; n_pairs counts pairwise comparisons. n_events is unavailable for the composite estimand."
  else "n_unweighted counts participants; n_events is unavailable for this estimand."),
  et_md, useBytes = TRUE)
artifacts <- c(artifacts, et_csv, et_md)

# ================================================================= FIGURES ====
figure_paths <- character(0)
add_fig <- function(paths, legend) {
  artifacts <<- c(artifacts, paths); figure_paths <<- c(figure_paths, paths)
  figure_legends <<- c(figure_legends, legend)
}

if (identical(family, "win-ratio")) {
  want <- function(k, d) he_as_bool(gv(k, d), k)
  head_stat <- switch(estimand, "win-ratio" = "win_ratio", "win-odds" = "win_odds", "net-benefit" = "net_benefit")
  head_label <- switch(estimand, "win-ratio" = "Win ratio", "win-odds" = "Win odds",
                       "net-benefit" = "Net benefit")
  is_ratio <- estimand != "net-benefit"
  head_e <- result$est[[head_stat]]
  head_ci <- result$est[[paste0(head_stat, "_ci")]]
  head_p <- result$est[[switch(estimand, "win-ratio" = "p_win_ratio", "win-odds" = "p_win_odds",
                               "net-benefit" = "p_net_benefit")]]

  if (want("forest", "true")) {
    fr <- data.frame(
      label = "Main analysis", left1 = he_fmt_count(result$stats$wins),
      left2 = he_fmt_count(result$stats$losses),
      estimate = head_e, ci_low = head_ci[1], ci_high = head_ci[2],
      effect_text = fmt_stat(head_e, head_ci[1], head_ci[2]),
      p_text = he_fmt_p(head_p, p_style), is_summary = TRUE, stringsAsFactors = FALSE)
    if (!is.null(gvar("per_stratum")) && length(per_stratum) > 1) {
      for (s in per_stratum) {
        ss <- he_win_stats(s$wins, s$losses, s$npairs)
        fr <- rbind(fr, data.frame(
          label = sprintf("  Stratum: %s", s$stratum),
          left1 = he_fmt_count(s$wins), left2 = he_fmt_count(s$losses),
          estimate = ss[[head_stat]], ci_low = NA_real_, ci_high = NA_real_,
          effect_text = he_fmt(ss[[head_stat]], digits_win), p_text = "",
          is_summary = FALSE, stringsAsFactors = FALSE))
      }
    }
    if (!is.null(result$sens) && nrow(result$sens) > 1) {
      s <- result$sens[-1, , drop = FALSE]
      fr <- rbind(fr, data.frame(
        label = paste0("  ", s$analysis),
        left1 = he_fmt_count(round(s$treatment_wins_percent / 100 * result$n_pairs)),
        left2 = he_fmt_count(round(s$control_wins_percent / 100 * result$n_pairs)),
        estimate = s[[head_stat]], ci_low = NA_real_, ci_high = NA_real_,
        effect_text = he_fmt(s[[head_stat]], digits_win), p_text = "",
        is_summary = FALSE, stringsAsFactors = FALSE))
    }
    g <- he_forest_panel(fr, xlab = sprintf("%s%s", head_label, if (is_ratio) " (log scale)" else ""),
                         label_header = "Analysis",
                         left1_header = sprintf("%s wins, No.", trt_label),
                         left2_header = sprintf("%s wins, No.", con_label),
                         effect_header = sprintf("%s (%s CI)", head_label, conf_pct),
                         favours_left = sprintf("Favours %s", con_label),
                         favours_right = sprintf("Favours %s", trt_label),
                         title = fnum(sprintf("%s for the hierarchical composite endpoint", head_label)),
                         caption = paste0("Denominator is the pairwise comparison, not the participant. ",
                                          "Rows without an interval are point estimates only."),
                         ratio = is_ratio, ref = if (is_ratio) 1 else 0)
    add_fig(he_save_plot(g, sp("figures", "win_statistic_forest"), width = 10,
                         height = max(3.2, 1.6 + 0.34 * nrow(fr))),
            fcur(sprintf(paste0("%s for the hierarchical composite endpoint, with the number of ",
                                "winning pairs in each group. The denominator throughout is the pairwise ",
                                "comparison (%s), not the participant."),
                         head_label, he_fmt_count(result$n_pairs))))
  }

  if (want("cascade", "true")) {
    g <- he_plot_cascade(result$components, result$level_wins, result$level_losses, result$ties_after,
                         result$n_pairs, trt_label, con_label,
                         # The bars are raw shares of all pairs, so the caption
                         # figure has to be the raw tie share too.
                         headline = sprintf("%s %s; %s%% of pairs unresolved", head_label,
                                            fmt_stat(head_e, head_ci[1], head_ci[2]),
                                            fmt_pctv(100 * raw_ptie)),
                         title = fnum("Where the hierarchy resolved the pairwise comparisons"),
                         caption = FOOT_LOWER)
    add_fig(he_save_plot(g, sp("figures", "win_loss_tie_cascade"), width = 9,
                         height = 5.4),
            fcur(paste0("Percentage of all pairwise comparisons won by each group at each level of ",
                        "the hierarchy, and the percentage left unresolved. ", FOOT_LOWER)))
  }

  if (want("component-forest", "true") && !is.null(gvar("comp_eff")) && nrow(comp_eff)) {
    fr2 <- data.frame(
      label = sprintf("%d. %s", comp_eff$level, comp_eff$component),
      left1 = he_fmt_count(comp_eff$n_t), left2 = he_fmt_count(comp_eff$n_c),
      estimate = comp_eff$estimate, ci_low = comp_eff$ci_low, ci_high = comp_eff$ci_high,
      effect_text = mapply(fmt_stat, comp_eff$estimate, comp_eff$ci_low, comp_eff$ci_high),
      p_text = vapply(comp_eff$p_value, he_fmt_p, character(1), style = p_style),
      is_summary = FALSE, stringsAsFactors = FALSE)
    g <- he_forest_panel(fr2, xlab = "Component effect (log scale)", label_header = "Component",
                         left1_header = sprintf("%s, No.", trt_label),
                         left2_header = sprintf("%s, No.", con_label),
                         effect_header = sprintf("Effect (%s CI)", conf_pct),
                         favours_left = sprintf("Favours %s", trt_label),
                         favours_right = sprintf("Favours %s", con_label),
                         title = fnum("Component-level effects, analysed separately"),
                         caption = paste0(sprintf("Measures differ by component type and are named in %s; ",
                                                  sub("[.].*$", "", ce_title)),
                                          sprintf("all are oriented so that a value below 1 favours %s. ", trt_label),
                                          "The denominator here is the participant, not the pair, so these ",
                                          "estimates are not on the same scale as the win statistics and ",
                                          "must not be plotted with them."),
                         ratio = TRUE, ref = 1)
    add_fig(he_save_plot(g, sp("figures", "component_effect_forest"), width = 10,
                         height = max(3.2, 1.6 + 0.36 * nrow(fr2))),
            fcur(paste0("Component-level effects estimated separately from the hierarchy. ",
                        "Counts to the left are events (binary and time-to-event components) or analysed ",
                        "participants (continuous components).")))
  }

  if (want("maraca", "false")) {
    horizon <- suppressWarnings(max(unlist(lapply(preps, function(p)
      if (identical(p$kind, "tte")) p$time else NULL)), na.rm = TRUE))
    # maraca matches the arm column against arm_levels literally, so it is
    # handed the reader-facing labels rather than the raw randomisation codes.
    mf <- he_maraca_frame(preps, ifelse(arm == treat_level, trt_label, con_label),
                          trt_label, con_label, horizon)
    step_names <- vapply(preps[-length(preps)], function(p) p$spec$name, character(1))
    mm <- he_plot_maraca(mf, step_names, preps[[length(preps)]]$spec$name, trt_label, con_label,
                         horizon, title = fnum("Maraca plot of the hierarchical composite endpoint"))
    note_pkg("maraca", "maraca figure and its win odds annotation", "used")
    result$maraca_win_odds <- as.numeric(mm$win_odds)
    add_fig(he_save_plot(mm$plot, sp("figures", "maraca"), width = 10, height = 6),
            fcur(sprintf(paste0("Maraca plot. The width given to each time-to-event component is its ",
                                "share of the population; the final panel shows the distribution of the ",
                                "continuous component. Win odds annotated by the maraca package: %s."),
                         he_fmt(as.numeric(mm$win_odds)[1], 3))))
  }

  if (want("time-trajectory", "false")) {
    if (!has_tte) {
      he_stop("MS_FIGURE_NOT_APPLICABLE",
              "the follow-up trajectory figure needs at least one time-to-event component.")
    }
    npts <- he_as_int(gv("trajectory-points", "8"), "trajectory-points")
    tmax <- max(unlist(lapply(preps, function(p) if (identical(p$kind, "tte")) p$time else NULL)), na.rm = TRUE)
    grid_t <- seq(tmax / npts, tmax, length.out = npts)
    traj <- do.call(rbind, lapply(grid_t, function(ct) {
      pp <- lapply(preps, function(p) {
        if (!identical(p$kind, "tte")) return(p)
        p$status <- ifelse(p$time > ct, 0, p$status); p$time <- pmin(p$time, ct); p
      })
      kk <- he_run_kernel(dat, pp, arm, treat_level, control_level, pair_groups, stratum_of_group,
                          stratum_weight, threshold_rule, tie_break)
      data.frame(time = ct, estimate = kk$pooled[[head_stat]],
                 ci_low = NA_real_, ci_high = NA_real_, stringsAsFactors = FALSE)
    }))
    g <- he_plot_trajectory(traj, head_label,
                            title = fnum("Win statistic against the length of follow-up"),
                            caption = paste0("Win statistics depend on the censoring distribution and the ",
                                             "length of follow-up; this is why an estimate is not ",
                                             "comparable across studies with different follow-up."),
                            ref = if (is_ratio) 1 else 0)
    add_fig(he_save_plot(g, sp("figures", "win_statistic_over_time"), width = 8, height = 5),
            fcur(paste0(head_label, " recomputed at a series of administrative censoring times.")))
  }

  if (want("event-composite-forest", "false")) {
    if (!has_tte || !he_pkg_available("survival")) {
      he_stop("MS_FIGURE_NOT_APPLICABLE",
              "the conventional event-composite forest needs at least one time-to-event component and the 'survival' package.")
    }
    tte_k <- which(vapply(preps, function(p) identical(p$kind, "tte"), logical(1)))
    rows <- lapply(seq_along(tte_k), function(j) {
      ks <- tte_k[seq_len(j)]
      tm <- do.call(pmin, lapply(ks, function(k) ifelse(preps[[k]]$status == 1, preps[[k]]$time, Inf)))
      cens <- do.call(pmax, lapply(ks, function(k) preps[[k]]$time))
      status <- as.integer(is.finite(tm))
      tm <- ifelse(is.finite(tm), tm, cens)
      d <- data.frame(time = tm, status = status,
                      a = factor(ifelse(arm == treat_level, "treatment", "control"),
                                 levels = c("control", "treatment")))
      fit <- survival::coxph(survival::Surv(time, status) ~ a, data = d)
      s <- summary(fit)
      data.frame(label = paste(vapply(preps[ks], function(p) p$spec$name, character(1)), collapse = " or "),
                 n_t = sum(status == 1 & arm == treat_level), n_c = sum(status == 1 & arm == control_level),
                 estimate = unname(s$conf.int[1, 1]), ci_low = unname(s$conf.int[1, 3]),
                 ci_high = unname(s$conf.int[1, 4]), p = unname(s$coefficients[1, 5]),
                 stringsAsFactors = FALSE)
    })
    ev <- do.call(rbind, rows)
    fr3 <- data.frame(label = ev$label, left1 = he_fmt_count(ev$n_t), left2 = he_fmt_count(ev$n_c),
                      estimate = ev$estimate, ci_low = ev$ci_low, ci_high = ev$ci_high,
                      effect_text = mapply(fmt_stat, ev$estimate, ev$ci_low, ev$ci_high),
                      p_text = vapply(ev$p, he_fmt_p, character(1), style = p_style),
                      is_summary = FALSE, stringsAsFactors = FALSE)
    g <- he_forest_panel(fr3, xlab = "Hazard ratio (log scale)", label_header = "Time-to-first-event composite",
                         left1_header = sprintf("%s events, No.", trt_label),
                         left2_header = sprintf("%s events, No.", con_label),
                         effect_header = sprintf("Hazard ratio (%s CI)", conf_pct),
                         favours_left = sprintf("Favours %s", trt_label),
                         favours_right = sprintf("Favours %s", con_label),
                         title = fnum("Conventional time-to-first-event composites"),
                         caption = paste0("A companion analysis on the conventional scale. Hazard ratios ",
                                          "use person-time as the denominator and are deliberately kept on ",
                                          "a separate figure from the win statistics."),
                         ratio = TRUE, ref = 1)
    add_fig(he_save_plot(g, sp("figures", "event_composite_forest"), width = 10,
                         height = max(3.2, 1.6 + 0.36 * nrow(fr3))),
            fcur("Time-to-first-event composites of the time-to-event components, on the hazard scale."))
  }
}

if (identical(family, "door")) {
  g <- he_plot_door(result$rank_labels, result$n_t_by, result$n_c_by, trt_label, con_label,
                    result$door$probability, result$door$ci,
                    title = fnum("Distribution of the desirability of outcome ranking"),
                    caption = paste0("Superiority is judged by the lower confidence limit exceeding 50%, ",
                                     "not by a P value."))
  add_fig(he_save_plot(g, sp("figures", "door_distribution"), width = 8, height = 5.4),
          fcur("Distribution of DOOR ranks in each group, with the probability of a more desirable outcome."))
}

if (identical(family, "days-free")) {
  he_need_ggplot()
  v <- suppressWarnings(as.numeric(dat[[gv("dafx-col")]]))
  dd <- data.frame(days = v, arm = factor(ifelse(arm == treat_level, trt_label, con_label),
                                          levels = c(trt_label, con_label)))
  g <- ggplot2::ggplot(dd, ggplot2::aes(x = arm, y = days, fill = arm)) +
    ggplot2::geom_violin(width = 0.85, alpha = 0.35, colour = NA) +
    ggplot2::geom_boxplot(width = 0.18, outlier.size = 0.7, fill = "white") +
    ggplot2::scale_fill_manual(values = stats::setNames(c(HE_COL_TRT, HE_COL_CON), c(trt_label, con_label)),
                               guide = "none") +
    ggplot2::labs(x = NULL, y = sprintf("Days alive and free of %s", gv("intervention-label", "the intervention")),
                  title = fnum(sprintf("Days alive and free of %s", gv("intervention-label", "the intervention"))),
                  caption = "Participants who died on or before the horizon contribute 0 days.") +
    .he_theme() + ggplot2::theme(panel.grid.major.y = ggplot2::element_line(colour = "grey92"))
  add_fig(he_save_plot(g, sp("figures", "days_alive_and_free"), width = 7, height = 5),
          fcur("Distribution of days alive and free of the intervention in each group."))
}

# ====================================================================== QC ====
qc_ctx <- list(
  analysis = family,
  chain_ok = TRUE,
  n_levels = length(result$components %||% 1),
  n_pairs = result$n_pairs %||% (result$n_t * result$n_c),
  n_labels = length(labels),
  multilevel = length(result$components %||% 1) > 1,
  # Raw share of unresolved pairs, the same number the tables and the drafts
  # print (see the raw/weighted note at the top of the win-ratio table block).
  p_tie = if (!is.null(result$stats)) gvar("raw_ptie", result$stats$p_tie) else NA_real_,
  pairing_text = if (isTRUE(matched)) "matched sets" else "unmatched, all versus all",
  strata_text = if (length(strata_vars)) paste(strata_vars, collapse = ", ") else "none",
  weight_text = stratum_weight,
  prespecified = prespecified,
  hierarchy_source_text = hierarchy_source_text,
  tie_break = tie_break,
  has_tte = has_tte,
  missing_table = missing_table,
  strata_rule_text = if (length(strata_vars))
    sprintf(paste0("Stratified by %s, all categorical, combined with %s weights. The four weighting ",
                   "schemes are different estimators, so the choice is recorded with the estimate."),
            paste(strata_vars, collapse = ", "), stratum_weight)
  else "No stratification was requested; only categorical variables would be accepted.",
  radar = isTRUE(gvar("radar", FALSE)),
  dafx_method = gvar("dafx_method", "not applicable"),
  interval_withheld = isTRUE(gvar("interval_withheld", FALSE)),
  engine_text = gvar("engine_text", ""),
  identity_checks = if (!is.null(result$stats) && isTRUE(result$stats$identities_apply %||% TRUE))
    he_identity_checks(result$stats) else NULL)
qc <- he_qc_build(qc_ctx)
qc_csv <- sp("qc", "warnings.csv"); qc_md <- sp("qc", "warnings.md")
utils::write.csv(qc, qc_csv, row.names = FALSE, na = "NA")
writeLines(he_qc_render_md(qc, analysis_id, family_label), qc_md, useBytes = TRUE)
artifacts <- c(artifacts, qc_csv, qc_md)

if (!is.null(result$stats)) {
  ic <- he_identity_checks(result$stats)
  applies <- result$stats$identities_apply %||% TRUE
  ic$enforced <- applies
  icp <- sp("qc", "identity_checks.csv")
  utils::write.csv(ic, icp, row.names = FALSE)
  artifacts <- c(artifacts, icp)
  worst <- suppressWarnings(max(ic$discrepancy, na.rm = TRUE))
  # wt.stratum1 and wt.stratum2 average the stratum-specific STATISTICS rather
  # than the counts, so the identities linking the three statistics are not
  # expected to hold there and are recorded rather than enforced.
  if (isTRUE(applies) && is.finite(worst) && worst > 1e-9) {
    he_stop("MS_IDENTITY_VIOLATED",
            "HE-01: the algebraic identities between the win statistics do not hold (worst discrepancy %s).",
            format(worst, scientific = TRUE))
  }
}

# ================================================================= REPORTS ====
software <- {
  pk <- vapply(packages, function(p) sprintf("%s %s", p$name, p$version %||% "?"), character(1))
  sprintf("%s%s", R.version.string, if (length(pk)) sprintf(" with %s", paste(unique(pk), collapse = ", ")) else "")
}

if (identical(family, "win-ratio")) {
  mx <- list(components = result$components, timepoint = timepoint,
             prespecified = prespecified, hierarchy_source_text = hierarchy_source_text,
             trt = trt_label, con = con_label, matched = matched,
             n_t = result$n_t, n_c = result$n_c, n_pairs = result$n_pairs,
             tie_break = if (tie_break %in% c("time", "next-level", "tie")) tie_break else "next-level",
             has_tte = has_tte, threshold_text = gvar("threshold_text", character(0)),
             threshold_rule = gvar("threshold_rule", "strict"),
             strata_join = if (length(strata_vars)) paste(strata_vars, collapse = " and ") else "",
             weight_word = stratum_weight,
             any_missing = !is.null(missing_table) && any(missing_table$missing_percent > 0),
             ci_sentence = gvar("ci_sentence", "the analysis engine"),
             p_test_sentence = gvar("p_test_sentence", ""), software = software)
  methods_body <- he_methods_win_ratio(mx)
  rx <- c(mx, list(
    wins = result$stats$wins, losses = result$stats$losses, ties = result$stats$ties,
    # The counts in the first Results sentence are the raw pair counts, so the
    # percentages beside them have to be the raw shares: PACK W4's
    # "{W_t} wins ({pct_W_t}%)" is one number written two ways. The weighted
    # proportions the estimator uses are quoted separately, and labelled.
    p_treatment = raw_pt, p_control = raw_pc, p_tie = raw_ptie,
    props_weighted = props_weighted,
    weighted_p_treatment = result$stats$p_treatment,
    weighted_p_control = result$stats$p_control,
    p_win_given_untied = result$stats$p_win_given_untied,
    level_p_t = result$level_wins / result$n_pairs, level_p_c = result$level_losses / result$n_pairs,
    win_ratio = result$est$win_ratio, win_ratio_ci = result$est$win_ratio_ci,
    win_odds = result$est$win_odds, win_odds_ci = result$est$win_odds_ci,
    net_benefit = result$est$net_benefit, net_benefit_ci = result$est$net_benefit_ci,
    p_value = result$est$p_win_ratio, conf_pct = conf_pct, ci_sep = ci_sep,
    digits_win = digits_win, digits_pct = digits_pct, p_style = p_style, sens = result$sens))
  results_body <- c(
    sprintf("The prespecified headline summary measure was the %s; %s.",
            switch(estimand, "win-ratio" = "win ratio", "win-odds" = "win odds",
                   "net-benefit" = "net benefit"), he_field_note(field)),
    "", he_results_win_ratio(rx))
  sensitivity_body <- he_results_sensitivity(rx)
  limitations <- he_limitations(rx)
} else if (identical(family, "door")) {
  mx <- list(timepoint = timepoint, rank_labels = result$rank_labels, trt = trt_label, con = con_label,
             conf_pct = conf_pct, ci_sentence = gvar("ci_sentence", ""), software = software)
  methods_body <- he_methods_door(mx)
  results_body <- he_results_door(c(mx, list(probability = result$door$probability, ci = result$door$ci,
                                             ci_sep = ci_sep, digits_pct = digits_pct)))
  sensitivity_body <- character(0)
  limitations <- c(
    paste0("First, the DOOR probability summarises an ordering, not a magnitude: two treatments can ",
           "differ in the probability of a more desirable rank without differing in how much better ",
           "that rank is."),
    paste0("Second, the ranking itself embeds a value judgement about which outcomes matter more, and a ",
           "different ranking would give a different probability."))
} else {
  iv <- gv("intervention-label", "the intervention")
  mx <- list(intervention = iv, timepoint = timepoint, dafx_method = gvar("dafx_method"),
             conf_pct = conf_pct, trt = trt_label, con = con_label, software = software)
  methods_body <- he_methods_days_free(mx)
  x <- result$dafx
  results_body <- he_results_days_free(c(mx, list(
    median_t = x$median_t, iqr_t = x$iqr_t, median_c = x$median_c, iqr_c = x$iqr_c,
    estimate = x$estimate, ci = x$ci, ci_sep = ci_sep, digits_win = digits_win)))
  sensitivity_body <- character(0)
  limitations <- c(
    paste0("First, days alive and free of an intervention combines mortality and duration of exposure ",
           "into one number, so a treatment that shortens exposure and a treatment that prevents death ",
           "move it in the same direction."),
    paste0("Second, participants who died were assigned zero days, which is a convention rather than a ",
           "measurement, and it makes the outcome sensitive to the mortality difference between groups."))
}

ctx <- list(family_label = family_label, has_hierarchy = identical(family, "win-ratio"),
            methods_body = methods_body, results_body = results_body,
            sensitivity_body = sensitivity_body, limitations = limitations,
            table_titles = paste0("- ", table_titles),
            figure_legends = if (length(figure_legends)) paste0("- ", figure_legends) else "- (no figure produced)",
            analysis_id = analysis_id, r_version = R.version.string)
m_path <- sp("report", "methods.md"); r_path <- sp("report", "results.md")
writeLines(he_methods_md(ctx), m_path, useBytes = TRUE)
writeLines(he_results_md(ctx), r_path, useBytes = TRUE)
artifacts <- c(artifacts, m_path, r_path)

# ========================================================== MACHINE RESULT ====
drift <- suppressWarnings(as.numeric(Sys.getenv("MEDSTAT_HCE_SIMULATE_COUNT_DRIFT", unset = "0")))
if (!is.finite(drift)) drift <- 0
published_pairs <- (result$n_pairs %||% (result$n_t * result$n_c)) + drift

machine <- list(
  schema_version = HE_SCHEMA_VERSION, analysis_id = analysis_id, analysis_family = family,
  estimand = estimand, estimand_hash = estimand_hash,
  input = list(file = basename(input_path), sha256 = input_sha, rows_read = n_input_rows,
               format = fmt_in, participants_analysed = result$n_t + result$n_c,
               pairwise_comparisons = published_pairs),
  design = list(pairing = qc_ctx$pairing_text, strata = strata_vars, stratum_weight = stratum_weight,
                tie_break_at_level = tie_break, threshold_rule = gvar("threshold_rule", NA_character_),
                prespecified = prespecified, hierarchy_source = gv("hierarchy-source", NA_character_),
                field = field, engine = gvar("engine", "kernel"),
                censoring = gvar("censoring", NA_character_)),
  components = result$components %||% NULL,
  level_wins = result$level_wins %||% NULL, level_losses = result$level_losses %||% NULL,
  ties_after = result$ties_after %||% NULL,
  win_statistics = if (!is.null(result$stats)) list(
    p_treatment = result$stats$p_treatment, p_control = result$stats$p_control,
    p_tie = result$stats$p_tie, wins = result$stats$wins, losses = result$stats$losses,
    ties = result$stats$ties,
    # p_treatment / p_control / p_tie above are the estimator's proportions and
    # carry the stratum weighting; these three are the raw shares of all pairs,
    # which is what every table and draft prints. Under an unstratified run the
    # two sets are identical.
    raw_p_treatment = gvar("raw_pt", result$stats$p_treatment),
    raw_p_control = gvar("raw_pc", result$stats$p_control),
    raw_p_tie = gvar("raw_ptie", result$stats$p_tie),
    win_ratio = result$est$win_ratio, win_ratio_ci = result$est$win_ratio_ci,
    win_odds = result$est$win_odds, win_odds_ci = result$est$win_odds_ci,
    net_benefit = result$est$net_benefit, net_benefit_ci = result$est$net_benefit_ci,
    p_values = list(win_ratio = result$est$p_win_ratio, win_odds = result$est$p_win_odds,
                    net_benefit = result$est$p_net_benefit),
    p_win_given_untied = result$stats$p_win_given_untied) else NULL,
  door = if (identical(family, "door")) list(probability = result$door$probability,
                                             ci = result$door$ci, ties = result$door$ties) else NULL,
  days_free = if (identical(family, "days-free")) result$dafx else NULL,
  maraca_win_odds = result$maraca_win_odds %||% NULL,
  sensitivity = result$sens,
  packages = packages, qc = qc, artifacts = basename(artifacts),
  provenance = list(r_version = R.version.string, platform = R.version$platform,
                    locale = Sys.getlocale("LC_CTYPE"), timezone = Sys.timezone(),
                    timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                    seed = seed %||% NA_integer_))
strip_nonfinite <- function(x) {
  if (is.list(x)) return(lapply(x, strip_nonfinite))
  if (is.numeric(x)) { x[!is.finite(x)] <- NA; return(x) }
  x
}
if (!he_pkg_available("jsonlite")) he_stop("MS_PACKAGE_MISSING", "writing the machine result requires 'jsonlite'.")
json_path <- sp("machine", "results.json")
writeLines(jsonlite::toJSON(strip_nonfinite(machine), auto_unbox = TRUE, na = "null", null = "null",
                            digits = NA, pretty = TRUE, force = TRUE), json_path, useBytes = TRUE)
artifacts <- c(artifacts, json_path)

# =============================================================== PROVENANCE ===
inv <- sprintf("Rscript run_hce.R %s",
               paste(vapply(names(opt_cli), function(k) {
                 v <- opt_cli[[k]]
                 if (k %in% c("input", "outdir", "labels", "labels-file", "spec", "components-file")) v <- basename(v)
                 sprintf("--%s %s", k, v)
               }, character(1)), collapse = " "))
spec_yaml <- c(
  "# Normalized options for this run. Absolute paths are reduced to file names",
  "# on purpose; no absolute path from this machine is recorded in any artifact.",
  "hierarchical_endpoints:",
  sprintf("  analysis: %s", family),
  sprintf("  format: %s", fmt_in),
  sprintf("  input: %s", basename(input_path)),
  sprintf("  input_sha256: %s", input_sha %||% "not computed"),
  sprintf("  labels: %s", basename(labels_path)),
  sprintf("  prefix: %s", prefix),
  sprintf("  field: %s", field),
  sprintf("  estimand: %s", estimand),
  sprintf("  confidence_level: %s", format(conf_level)),
  sprintf("  ci_sep: %s", gv("ci-sep", "endash")),
  sprintf("  p_style: %s", p_style),
  sprintf("  digits_win: %d", digits_win),
  sprintf("  digits_pct: %d", digits_pct),
  sprintf("  engine: %s", gvar("engine", "kernel")),
  sprintf("  ci_method: %s", gvar("ci_method", "engine")),
  sprintf("  tie_break_at_level: %s", tie_break),
  sprintf("  threshold_rule: %s", gvar("threshold_rule", "not applicable")),
  sprintf("  matched: %s", tolower(as.character(matched))),
  sprintf("  strata: %s", if (length(strata_vars)) paste(strata_vars, collapse = ",") else "none"),
  sprintf("  stratum_weight: %s", stratum_weight),
  sprintf("  prespecified: %s", tolower(as.character(prespecified))),
  sprintf("  hierarchy_source: %s", gv("hierarchy-source", "not applicable")),
  sprintf("  seed: %s", if (is.null(seed)) "null" else as.character(seed)),
  sprintf("  analysis_id: %s", analysis_id),
  sprintf("  estimand_hash: %s", estimand_hash %||% "not computed"),
  "  invocation: |",
  sprintf("    %s", inv))
sy <- sp("provenance", "spec.yaml"); writeLines(spec_yaml, sy, useBytes = TRUE)
sess <- c(
  sprintf("analysis_id: %s", analysis_id),
  sprintf("estimand_hash: %s", estimand_hash %||% "not computed"),
  sprintf("timestamp: %s", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")),
  sprintf("timezone: %s", Sys.timezone()),
  sprintf("R: %s", R.version.string),
  sprintf("platform: %s", R.version$platform),
  sprintf("locale: %s", Sys.getlocale("LC_CTYPE")),
  sprintf("seed: %s", if (is.null(seed)) "not used" else as.character(seed)),
  "packages:",
  if (length(packages)) vapply(packages, function(p)
    sprintf("  - %s: %s (%s; %s)", p$name, p$version %||% "not installed", p$role, p$status), character(1))
  else "  - none beyond base R for this route",
  sprintf("input_file: %s", basename(input_path)))
st_path <- sp("provenance", "session.txt"); writeLines(sess, st_path, useBytes = TRUE)
artifacts <- c(artifacts, sy, st_path)

ms_content_finish()
artifacts <- unique(c(artifacts,list.files(staging,recursive=TRUE,full.names=TRUE)))
manifest <- data.frame(
  artifact = vapply(artifacts, function(f) {
    p <- gsub("\\\\", "/", f); s <- gsub("\\\\", "/", staging)
    sub(paste0("^", s, "/"), "", p)
  }, character(1)),
  bytes = vapply(artifacts, function(f) as.integer(file.info(f)$size), integer(1)),
  sha256 = vapply(artifacts, he_sha256, character(1)), stringsAsFactors = FALSE)
mf <- sp("provenance", "manifest.csv")
utils::write.csv(manifest, mf, row.names = FALSE)

# ============================================================ RELEASE SCAN ====
reader_files <- list.files(staging, pattern = "\\.(md|csv)$", recursive = TRUE, full.names = TRUE)
reader_files <- reader_files[basename(dirname(reader_files)) != "machine"]
reader_text <- paste(unlist(lapply(reader_files, function(f) readLines(f, warn = FALSE))), collapse = "\n")

raw_names <- unique(c(arm_col, gv("id-col"), gv("match-id-col"), strata_vars, gv("door-col"),
                      gv("dafx-col"), gv("death-col"), gv("radar-col"),
                      unlist(lapply(gvar("specs", list()), function(s)
                        c(s$col, s$time_col, s$status_col)))))
raw_names <- raw_names[!is.na(raw_names) & nchar(raw_names) >= 3]
raw_names <- raw_names[grepl("[_.0-9]|[A-Z]", raw_names)]
raw_names <- setdiff(raw_names, unname(labels))
raw_names <- setdiff(raw_names, result$components %||% character(0))
re_escape <- function(s) gsub("([][{}()+*^$|\\\\?.-])", "\\\\\\1", s)
leaked <- raw_names[vapply(raw_names, function(nm)
  grepl(sprintf("(^|[^A-Za-z0-9_])%s([^A-Za-z0-9_]|$)", re_escape(nm)), reader_text), logical(1))]
if (length(leaked)) {
  he_stop("MS_RAW_NAME_LEAK",
          "HE-02: raw column name(s) reached a reader-facing artifact: %s.",
          paste(sprintf("'%s'", leaked), collapse = ", "))
}
if (grepl("(^|[^A-Za-z])[A-Za-z]:[\\\\/]", reader_text)) {
  he_stop("MS_PATH_LEAK", "HE-02: an absolute filesystem path reached a reader-facing artifact.")
}
draft_text <- paste(unlist(lapply(c(m_path, r_path), function(f) readLines(f, warn = FALSE))), collapse = " ")
flag_hits <- unique(regmatches(draft_text,
                               gregexpr("(?<![A-Za-z0-9_-])--[A-Za-z][A-Za-z0-9-]+", draft_text, perl = TRUE))[[1]])
if (length(flag_hits)) {
  he_stop("MS_FLAG_LEAK", "HE-02: a command-line flag name reached the drafted report: %s.",
          paste(sprintf("'%s'", utils::head(flag_hits, 5)), collapse = ", "))
}
banned <- he_scan_banned(reader_text)
if (length(banned)) {
  he_stop("MS_CLAIM_CEILING",
          "HE-16: a reader-facing artifact restates a win statistic as something it is not (pattern: %s).",
          paste(banned, collapse = " | "))
}
if (!identical(as.numeric(published_pairs), as.numeric(result$n_pairs %||% (result$n_t * result$n_c)))) {
  he_stop("MS_RELEASE_BLOCKED",
          "HE-15: the pairwise-comparison count in the machine result (%s) differs from the tables (%s).",
          he_fmt_count(published_pairs), he_fmt_count(result$n_pairs %||% (result$n_t * result$n_c)))
}

# ================================================================= PROMOTE ====
for (s in SUBDIRS) {
  src <- file.path(staging, s)
  files <- list.files(src, full.names = TRUE)
  if (!length(files)) { unlink(src, recursive = TRUE); next }
  dst <- file.path(outdir, s)
  dir.create(dst, showWarnings = FALSE, recursive = TRUE)
  for (f in files) {
    target <- file.path(dst, basename(f))
    if (file.exists(target)) unlink(target)
    if (!file.rename(f, target)) { file.copy(f, target, overwrite = TRUE); unlink(f) }
  }
}
# Promote the root inventory only after the original release scan succeeds.
content_inventory <- file.path(staging,"outputs.json")
if (file.exists(content_inventory) && !file.copy(content_inventory,file.path(outdir,"outputs.json"),overwrite=TRUE))
  stop("MS_CONTENT_PROMOTION: output inventory copy failed",call.=FALSE)
unlink(staging, recursive = TRUE)
cleanup_ok <- TRUE
while (grDevices::dev.cur() > 1L) try(grDevices::dev.off(), silent = TRUE)
if (file.exists("Rplots.pdf")) unlink("Rplots.pdf")

msg("medstat hierarchical-endpoints: %s", family_label)
msg("  analysis id     %s", analysis_id)
msg("  estimand hash   %s", estimand_hash %||% "not computed")
if (!is.null(result$stats)) {
  msg("  win ratio       %s", fmt_stat(result$est$win_ratio, result$est$win_ratio_ci[1], result$est$win_ratio_ci[2]))
  msg("  win odds        %s", fmt_stat(result$est$win_odds, result$est$win_odds_ci[1], result$est$win_odds_ci[2]))
  msg("  net benefit     %s percentage points",
      he_fmt_ci(100 * result$est$net_benefit, 100 * result$est$net_benefit_ci[1],
                100 * result$est$net_benefit_ci[2], digits_pct, ci_sep))
  msg("  unresolved ties %s%% of %s pairwise comparisons",
      fmt_pctv(100 * gvar("raw_ptie", result$stats$p_tie)), he_fmt_count(result$n_pairs))
}
msg("  artifacts       %d recorded in provenance/%s_manifest.csv, under %s", nrow(manifest), prefix, outdir)
msg("  guardrails      %d row(s) in qc/%s_warnings.md", nrow(qc), prefix)
invisible(NULL)

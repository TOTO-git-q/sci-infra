# samplesize_qc.R -- a small, all-advisory guardrail report (SS-01..SS-07).
# ASCII only on purpose (CONVENTIONS.md rule 2).
#
# This is deliberately much smaller than assoc-workflow's AW-01..AW-17: a
# sample-size calculator has no fitted model to misreport and no draft to
# withhold, so none of these rules block anything -- they are all reminders
# that the *inputs*, not the arithmetic, are usually where a real sample-size
# calculation goes wrong (effect size picked from a Cohen convention instead
# of a literature/pilot estimate, no dropout inflation, extreme allocation
# ratios). Modelled on the "effect size priority" and "avoid observed power"
# guidance in scientific-agent-skills/statistical-power's SKILL.md (Lakens
# 2022; Arnold et al. 2011), which the audit (research/phase2/
# audit3p-sample-size.md section 2.7) singled out as the one third-party
# SKILL.md worth writing like.
#
# One anti-pattern this module structurally cannot produce: "observed" /
# post-hoc power computed from a completed study's own effect estimate
# (Hoenig & Heisey 2001, "The Abuse of Power", Am Stat 55(1):19-24). This
# engine only ever solves for N given alpha/power -- there is no "--solve
# power" mode that takes a fixed n and an observed effect, so the anti-
# pattern is unrepresentable rather than merely flagged.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

SS_QC_IDS <- c("SS-01", "SS-02", "SS-03", "SS-04", "SS-05", "SS-06", "SS-07")

# ctx: list(design=, dropout=, effect_source=character("given"|"derived"|NA),
#           event_prob=, ratio=, power=, alpha=)
run_qc_ss <- function(ctx) {
  rows <- list()
  add <- function(id, triggered, message) {
    rows[[length(rows) + 1]] <<- data.frame(id = id, severity = "advisory",
                                             triggered = isTRUE(triggered), message = message,
                                             stringsAsFactors = FALSE)
  }

  add("SS-01", is.null(ctx$dropout) || is.na(ctx$dropout) || ctx$dropout <= 0,
      if (is.null(ctx$dropout) || is.na(ctx$dropout) || ctx$dropout <= 0)
        "[TRIGGERED] No --dropout given. The N above is the number of ANALYSABLE participants/events, not the number to recruit; inflate by the anticipated loss-to-follow-up/non-response rate (n_recruit = n / (1 - dropout)) before writing a protocol or IRB budget, or re-run with --dropout." else
        "[pass] SS-01: --dropout was supplied. n_total (and n1/n2) remain the analysable (pre-dropout) count; the recruitment target that reflects --dropout is the separate n_total_recruit (and n1_recruit/n2_recruit) column.")

  add("SS-02", isTRUE(ctx$effect_from_convention),
      if (isTRUE(ctx$effect_from_convention))
        "[TRIGGERED] The effect size was entered directly as a standardised-effect number (Cohen's d/f/h/w) rather than derived from a minimal important difference or a shrunk pilot/literature estimate. Cohen's small/medium/large conventions are a last resort (Lakens 2022, Sample Size Justification) -- state explicitly in the write-up which convention was used and why a literature- or MID-based estimate was not available." else
        "[pass] SS-02: the effect size was derived from stated raw-scale assumptions (means/proportions/rates), not a bare Cohen's-convention number.")

  add("SS-03", !is.null(ctx$power) && !is.na(ctx$power) && ctx$power < 0.8,
      if (!is.null(ctx$power) && !is.na(ctx$power) && ctx$power < 0.8)
        sprintf("[TRIGGERED] --power %.2f is below the conventional 0.80 floor. A target power below 80%% is an unusual, harder-to-defend choice for a primary analysis -- state the rationale explicitly if intentional.", ctx$power) else
        "[pass] SS-03: target power is at or above the conventional 0.80 floor (or not applicable to this design).")

  surv_design <- ctx$design %in% c("survival_logrank", "survival_ni")
  add("SS-04", surv_design && (is.null(ctx$event_prob) || is.na(ctx$event_prob)),
      if (surv_design && (is.null(ctx$event_prob) || is.na(ctx$event_prob)))
        "[TRIGGERED] --event-prob was not given, so only the number of EVENTS is reported, not a total sample size. Supply --event-prob (the anticipated pooled probability that an enrolled participant experiences the primary event during follow-up, from prior literature/pilot data) to convert events into a recruitment target." else
        "[pass] SS-04: not a survival design, or --event-prob was supplied.")

  add("SS-05", !is.null(ctx$ratio) && !is.na(ctx$ratio) && (ctx$ratio > 3 || ctx$ratio < 1 / 3),
      if (!is.null(ctx$ratio) && !is.na(ctx$ratio) && (ctx$ratio > 3 || ctx$ratio < 1 / 3))
        sprintf("[TRIGGERED] --ratio %.2f is a highly unequal allocation. Unequal allocation costs statistical efficiency relative to 1:1 (the total N needed keeps rising as the ratio moves away from 1) -- confirm this ratio is required by the design (e.g. limited cases, a cheaper/safer control arm) and not just a convenience choice.", ctx$ratio) else
        "[pass] SS-05: allocation ratio is within a conventional range of 1:1 (or not applicable to this design).")

  add("SS-06", !is.null(ctx$alpha) && !is.na(ctx$alpha) && !(ctx$alpha %in% c(0.05, 0.025, 0.01)),
      if (!is.null(ctx$alpha) && !is.na(ctx$alpha) && !(ctx$alpha %in% c(0.05, 0.025, 0.01)))
        sprintf("[TRIGGERED] --alpha %.4g is not one of the conventional 0.05 (two-sided)/0.025 (one-sided)/0.01 values. State the rationale for a non-standard significance level explicitly (e.g. a pre-specified multiplicity correction).", ctx$alpha) else
        "[pass] SS-06: significance level is a conventional value (or not applicable to this design).")

  # SS-07 (audit 2026-10, with defect E3): non-inferiority/superiority
  # designs are one-sided, so --alpha is the ONE-sided level. ICH E9 and the
  # CONSORT extension for non-inferiority trials use one-sided 0.025 (the
  # one-sided half of a two-sided 0.05); a larger one-sided alpha is a
  # non-conventional, more permissive design and is flagged.
  ni_design <- !is.null(ctx$design) && ctx$design %in% c("mean_2sample_ni", "prop_2sample_ni", "survival_ni")
  ni_trig <- ni_design && !is.null(ctx$alpha) && !is.na(ctx$alpha) && ctx$alpha > 0.025 + 1e-12
  add("SS-07", ni_trig,
      if (ni_trig)
        sprintf("[TRIGGERED] This non-inferiority/superiority design uses a ONE-sided alpha of %.4g. ICH E9 and the CONSORT extension for non-inferiority trials use one-sided 0.025 (equivalent to a two-sided 0.05 confidence interval); a one-sided alpha above 0.025 is non-conventional and must be justified explicitly, or re-run with --alpha 0.025.", ctx$alpha) else
        "[pass] SS-07: not a non-inferiority/superiority design, or its one-sided alpha is at most the conventional 0.025.")

  # ---- design-specific rules for the WP-N4 designs (appended only for them,
  # so the original 18 designs keep exactly SS-01..SS-07) ----
  des <- ctx$design; rs <- ctx$res
  if (!is.null(des) && des %in% c("mean_2sample_equiv", "prop_2sample_equiv")) {
    td <- rs$extra$true_diff; mg <- rs$extra$equiv_margin
    trig <- !isTRUE(all.equal(td, 0))
    add("SS-08", trig,
        if (trig) sprintf("[TRIGGERED] The sample size assumes a NON-zero true difference of %s (%.0f%% of the equivalence margin %s). The required N rises steeply as the assumed true difference approaches the margin; take it from a pilot study or the reference literature, and consider re-running at a less favourable value.", format(td), 100 * abs(td) / mg, format(mg)) else
          "[pass] SS-08: the sample size assumes a zero true difference, the most favourable case for equivalence; any real difference between the arms raises the required N.")
  }
  if (!is.null(des) && des %in% c("cluster_mean", "cluster_prop")) {
    kmin <- min(rs$extra$n_clusters_arm1, rs$extra$n_clusters_arm2)
    add("SS-09", kmin < 4,
        if (kmin < 4) sprintf("[TRIGGERED] Only %d cluster(s) in the smaller arm. With so few clusters the normal-approximation design effect and any cluster-level inference are unreliable (fewer than 4 clusters per arm is this module's conservative flag, not a published cut-off); plan more, smaller clusters or an exact/permutation analysis.", kmin) else
          "[pass] SS-09: at least 4 clusters per arm.")
    add("SS-10", isTRUE(rs$extra$icc == 0),
        if (isTRUE(rs$extra$icc == 0)) "[TRIGGERED] --icc 0 makes the design effect 1, i.e. the cluster trial is sized as an individually randomised one. An intracluster correlation of exactly zero is rarely credible; state its source (pilot data, a published ICC for the same outcome and setting) or use a plausible positive value." else
          "[pass] SS-10: a positive intracluster correlation was assumed; its source should be stated in the protocol.")
  }
  if (!is.null(des) && identical(des, "repeated_measures")) {
    rho <- rs$extra$rho
    add("SS-11", rho > 0.8,
        if (rho > 0.8) sprintf("[TRIGGERED] The assumed within-subject correlation %.2f is above 0.8, the upper end of empirical baseline/follow-up correlations (mean about 0.5 across 464 correlations from 20 trials, Trials 2019); a high rho shrinks N sharply, so confirm it from pilot data of the same instrument and interval.", rho) else
          "[pass] SS-11: the assumed within-subject correlation is not above 0.8; it remains a planning assumption whose source should be stated.")
  }

  do.call(rbind, rows)
}

render_qc_md_ss <- function(checks) {
  n_trig <- sum(checks$triggered)
  lines <- c(sprintf("# Sample-size guardrail report (%s..%s)", checks$id[1], checks$id[nrow(checks)]), "",
             sprintf("%d/%d advisory rule(s) triggered. Every rule here is informational -- none of them withhold any output; this is a checklist, not a gate.", n_trig, nrow(checks)),
             "")
  for (i in seq_len(nrow(checks))) {
    lines <- c(lines, sprintf("- **%s**: %s", checks$id[i], checks$message[i]))
  }
  lines
}

# survey_report.R -- Methods-snippet drafting for the survey-design skill.
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md Sec 2).
#
# Expects survey_design.R (for %||%) and report_engine.R (for oxford(),
# ucfirst(), fmt_ci(), survey_weighting_statement(), software_statement())
# to already be source()-d into this session -- run_survey_audit.R does
# this before sourcing this file. This mirrors the guidance in
# _shared/docs/report_engine.md: "more complete survey-design Methods
# wording ... should live in each module's own report script", the same
# division of labour rcs-analysis/scripts/rcs_report.R uses.

if (!exists("oxford", mode = "function") || !exists("survey_weighting_statement", mode = "function")) {
  stop("MS_MISSING_DEPENDENCY: survey_report.R requires report_engine.R to be source()-d first.", call. = FALSE)
}
if (!exists("%||%", mode = "function")) {
  stop("MS_MISSING_DEPENDENCY: survey_report.R requires survey_design.R (for %||%) to be source()-d first.", call. = FALSE)
}

# Labels a weight column by the NCHS naming convention (WTINT*/WTMEC*/...)
# purely for the English phrase used in the Methods sentence -- same
# name-based labelling weight_advisor() uses in survey_design.R, kept as a
# separate small copy here because this file only needs the prose string,
# not the full candidate-scoring logic.
#
# Only the SPECIFIC NCHS-documented prefixes below are labelled "NHANES ...".
# The old fallback ("any column starting with WT" -> "NHANES sampling
# weight") mislabels every other WT*-named survey's weight as NHANES --
# this skill's own description explicitly covers KNHANES too, and KNHANES's
# real weight columns (wt_tot, wt_itvex, ...) matched that fallback and
# produced a manuscript sentence naming the wrong data source
# (audit-findings.md). A generic, source-agnostic phrase is the honest
# default; a caller who wants "NHANES ..." for a genuinely NHANES weight
# with a non-standard column name can rename the column or edit the draft.
.sd_weight_phrase <- function(w) {
  wu <- toupper(w %||% "")
  if (grepl("^WTINT", wu)) return("NHANES interview sample weight")
  if (grepl("^WTMEC", wu)) return("NHANES examination (MEC) sample weight")
  if (grepl("^WTSAF", wu)) return("NHANES fasting subsample weight")
  if (grepl("^WTSOG", wu) || grepl("OGTT", wu)) return("NHANES OGTT subsample weight")
  if (grepl("^WTDRD1", wu)) return("NHANES one-day dietary recall weight")
  if (grepl("^WTDR2D", wu)) return("NHANES two-day dietary recall weight")
  if (grepl("^WTPH", wu)) return("NHANES phlebotomy sample weight")
  "sampling weight"
}

.sd_weight_phrase_cn <- function(w) {
  wu <- toupper(w %||% "")
  if (grepl("^WTINT", wu)) return("NHANES家庭访谈权重")
  if (grepl("^WTMEC", wu)) return("NHANES体检(MEC)权重")
  if (grepl("^WTSAF", wu)) return("NHANES空腹子样本权重")
  if (grepl("^WTSOG", wu) || grepl("OGTT", wu)) return("NHANES OGTT子样本权重")
  if (grepl("^WTDRD1", wu)) return("NHANES单日膳食回顾权重")
  if (grepl("^WTDR2D", wu)) return("NHANES两日膳食回顾权重")
  if (grepl("^WTPH", wu)) return("NHANES采血样本权重")
  "抽样权重"
}

# One English paragraph per design feature actually present on `des`/`audit`;
# character(0) contributions are dropped so absent features leave no empty
# section (same pattern as rcs_report.R's methods_en()). Manuscript-safe
# content only -- internal QC diagnostics (implied-population-total sanity
# check, weight_advisor cross-check) live in .sd_qc_notes_en() instead (see
# below) and are rendered under a separate, clearly-marked section by
# survey_methods_snippet(), not mixed into "## Methods (English)"
# (audit-findings.md GAP-3).
.sd_methods_paragraphs_en <- function(des, audit, wa, prefix) {
  wv        <- attr(des, "ms_weight_var")
  strata_v  <- attr(des, "ms_svy_strata")
  psu_v     <- attr(des, "ms_svy_psu")
  nest_flag <- attr(des, "ms_svy_nest")
  cyc       <- attr(des, "ms_cycle_info")
  cyc_issue <- attr(des, "ms2_cycle_issue")
  domain_ap <- identical(attr(des, "ms_provenance"), "subset_of_full")
  domain_ds <- attr(des, "ms_domain_desc")
  is_mi     <- isTRUE(attr(des, "ms_mi"))
  n_imp     <- attr(des, "ms_n_imputations")
  design_df <- audit$checks$design_df$value
  n_unw     <- audit$checks$n_unweighted$value
  lonely_n  <- audit$checks$lonely_psu_count$value
  have_strata <- !is.null(strata_v)
  have_psu    <- !is.null(psu_v)

  p <- character(0)

  # -- 1. core design declaration -----------------------------------------
  # Built dynamically from which of strata_v/psu_v were actually supplied to
  # build_design() -- the old fixed wording opened with "accounting for the
  # survey's stratified, multistage probability sampling design" even when
  # NEITHER was supplied, immediately contradicted a few words later by
  # "(strata: not supplied; primary sampling units: not supplied)" in the
  # SAME sentence (audit-findings.md GAP-1). This never claims design
  # elements the design does not have.
  if (have_strata && have_psu) {
    design_phrase <- sprintf(
      "accounting for the survey's stratified, multistage probability sampling design (strata: %s; primary sampling units: %s; nest = %s)",
      strata_v, psu_v, if (isTRUE(nest_flag)) "TRUE" else "FALSE")
  } else if (have_strata || have_psu) {
    present_bit <- if (have_strata) sprintf("the stratification variable (%s)", strata_v) else sprintf("the primary sampling unit variable (%s)", psu_v)
    missing_bit <- if (have_strata) "no primary sampling unit variable was supplied" else "no stratification variable was supplied"
    design_phrase <- sprintf("using %s for variance estimation (%s; nest = %s)",
                             present_bit, missing_bit, if (isTRUE(nest_flag)) "TRUE" else "FALSE")
  } else {
    design_phrase <- "with no stratification or primary sampling unit variable supplied to the design, so variance was estimated without that design information"
  }
  core <- sprintf(
    "Analyses incorporated the %s (%s), %s. Variance estimation used Taylor series linearization.",
    .sd_weight_phrase(wv), wv %||% "NA", design_phrase)
  if (!have_strata || !have_psu) {
    core <- paste(core, "Because svy_strata and/or svy_psu was not supplied to build_design(), the reported design degrees of freedom below are degenerate (row-count scale) and must not be reported as a genuine design df.")
  }
  p <- c(p, core)

  # -- 2. cycle pooling ------------------------------------------------------
  if (!is.null(cyc)) {
    if (isTRUE(cyc$hit_2017_2020)) {
      # .ms_canon_cycle() (survey_design.R, shared) is the same code
      # identity match audit_design()/build_design() use internally, unlike
      # the previous grepl("2017", ...) selector below, which also matched a
      # standalone "2017-2018" code and silently took whichever one sorted
      # first -- a real bug on its own (wrong span quoted) independent of
      # the "overlap" FAIL case run_survey_audit.R now also detects.
      is_2020 <- vapply(cyc$codes, function(cd) identical(.ms_canon_cycle(cd), "20172020"), logical(1))
      pp_span <- unname(cyc$spans[is_2020][1]) %||% 3.2
      other <- cyc$codes[!is_2020]
      if ("span_override" %in% cyc_issue || "overlap" %in% cyc_issue) {
        # A non-standard span was supplied, or the pre-pandemic code was
        # pooled together with a standalone 2017-2018 code that it already
        # contains -- run_survey_audit.R already FAILed cycle_combination
        # for this design (see its "4b" step). Do not cite NCHS/PMID
        # compliance for a coefficient that is not actually the documented
        # one; point at the audit report instead.
        p <- c(p, sprintf(
          "Cycle-specific weights were rescaled before pooling the %s NHANES cycle(s) (span-ratio coefficients: %s), but this design's cycle_combination check FAILED (see %s_design_audit.md) -- %s Do not treat this design's pooled estimates as following NCHS's 2017-March 2020 combining-cycles guidance without resolving that first.",
          oxford(cyc$codes), paste(sprintf("%s: %.6f", cyc$codes, cyc$coefficients), collapse = ", "), prefix,
          paste(c(
            if ("span_override" %in% cyc_issue) sprintf("the 2017-March 2020 code was given a %.4g-year span instead of the documented 3.2 years;", pp_span),
            if ("overlap" %in% cyc_issue) "a standalone 2017-2018 code was pooled alongside the 2017-March 2020 code, which already contains that data;"
          ), collapse = " ")))
      } else {
        p <- c(p, sprintf(
          "Because the 2017-March 2020 cycle represents %.1f years of data collection interrupted by the COVID-19 pandemic, cycle-specific weights were rescaled before pooling%s: %s. Coefficients follow NCHS guidance (Akinbami et al., Vital Health Stat 2(190), 2022; PMID 35593699). The 2017-2018 and 2019-March 2020 components of the pre-pandemic file were not analyzed or compared separately, consistent with NCHS guidance that the 2019-March 2020 portion does not represent a defined population on its own.",
          pp_span,
          if (length(other)) sprintf(" with the %s cycle(s)", oxford(other)) else "",
          paste(sprintf("%s weight x %.6f (span %.4g / total %.4g)", cyc$codes, cyc$coefficients, cyc$spans, cyc$total_span), collapse = "; ")))
      }
    } else {
      p <- c(p, sprintf(
        "Data from the %s NHANES cycles were combined (N = %d cycles). The %s for each cycle was multiplied by its NCHS combining-cycles coefficient (%s) to construct the pooled analytic weight, following NCHS combining-cycles guidance rather than averaging the raw per-cycle weights.",
        oxford(cyc$codes), length(cyc$codes), .sd_weight_phrase(wv),
        paste(sprintf("%s: %.6f", cyc$codes, cyc$coefficients), collapse = ", ")))
    }
  }

  # -- 3. domain / subgroup ---------------------------------------------------
  if (domain_ap) {
    p <- c(p, sprintf(
      "Subgroup/complete-case analyses were conducted using the subset() method on the full survey design object (domain: %s) rather than by restricting the underlying dataset, so that the stratum and PSU structure of excluded observations was preserved for variance estimation. Design degrees of freedom were recomputed for this domain (df = %s; n = %s participants with non-zero sampling weight).",
      domain_ds %||% "unlabelled", if (is.finite(design_df)) sprintf("%.4g", design_df) else "not estimable", n_unw))
  }

  # -- 4. multiple imputation --------------------------------------------------
  if (is_mi) {
    p <- c(p, sprintf(
      "Missing data were multiply imputed (M = %d imputed datasets). The survey design was reconstructed within each imputed dataset (svydesign() applied to each member of an imputationList) rather than averaged or stacked beforehand; estimates from models fit within each design should be pooled across imputations using Rubin's rules (MIcombine()).",
      n_imp))
  }

  # -- 5. lonely PSU ------------------------------------------------------------
  if (isTRUE(lonely_n > 0)) {
    sens <- audit$checks$adjust_domain_lonely_sensitivity$value
    se_ratio <- if (is.data.frame(sens) && nrow(sens)) {
      fse <- sens$se[is.finite(sens$se)]
      if (length(fse)) max(fse) / min(fse) else NA_real_
    } else NA_real_
    # The quoted ratio is SE(svytotal(~1)) -- the standard error of the
    # ESTIMATED POPULATION TOTAL OF A CONSTANT, used here purely as a
    # design-only probe because it needs no analysis variable to compute.
    # It is NOT the SE of any analysis estimate and its spread does not
    # generally match a real variable's (e.g. svymean(~bmi)) SE spread
    # across the same settings -- naming it explicitly here prevents a
    # reader from citing this ratio as if it described their own outcome
    # variable's precision (audit-findings.md).
    p <- c(p, sprintf(
      "At least one stratum in this design/domain contained a single primary sampling unit after weighting (%d stratum/strata). Sensitivity of the standard error of the estimated population total (svytotal(~1), a design-only probe, not any analysis estimate) to the five documented survey.lonely.psu settings (fail/remove/adjust/average/certainty), crossed with survey.adjust.domain.lonely, is reported in %s_lonely_psu_sensitivity.csv%s; this analysis used survey.lonely.psu = 'adjust' (this module's documented default) unless stated otherwise. Re-run this sensitivity check on the actual analysis variable(s) before citing a specific ratio for those estimates.",
      lonely_n, prefix, if (is.finite(se_ratio)) sprintf(" (SE ratio %.2fx across settings for this population-total probe)", se_ratio) else ""))
  }

  # -- 6. generic weighting disclosure (reuses the shared ms.* template) -------
  # ms.methods.survey_weighting's fixed wording always claims "sampling
  # weights, strata, and primary sampling units" were incorporated -- that
  # is only true when both were actually supplied. Call it only in that
  # case; write an equally explicit, locally-accurate sentence otherwise
  # (audit-findings.md GAP-1's second contradiction). This does not modify
  # report_engine.R (shared); it just does not call the one sentence that
  # cannot be made conditionally accurate.
  if (have_strata && have_psu) {
    p <- c(p, survey_weighting_statement(artifacts = "all subsequent estimates from this design"))
  } else {
    missing_txt <- if (!have_strata && !have_psu) "stratum and primary-sampling-unit information" else if (!have_strata) "stratum information" else "primary-sampling-unit information"
    p <- c(p, sprintf(
      "All subsequent estimates from this design incorporate the sampling weight (%s), so that they come from the same weighted model; because no %s was supplied to the design, the reported standard errors reflect weighting only, not a full stratified multistage design.",
      wv %||% "NA", missing_txt))
  }

  p
}

# Internal QC diagnostics that must never be pasted into a submitted Methods
# section as-is: the implied-population-total sanity check and the
# weight_advisor() least-common-denominator cross-check are both
# self-directed statements about whether THIS analysis picked the right
# inputs, not statements about what was done that belong in a manuscript
# (audit-findings.md GAP-3: both used to appear unconditionally inside
# "## Methods (English)", including on fully-PASS runs). Rendered by
# survey_methods_snippet() under a separate "Design QC notes" heading.
.sd_qc_notes_en <- function(des, audit, wa) {
  p <- character(0)

  ipt <- audit$checks$implied_population_total$value
  if (is.list(ipt) && !is.na(ipt$known)) {
    p <- c(p, sprintf(
      "The implied population total (svytotal, %.0f) differed from the known population figure (%.0f) by %+.2f%%, %s the +-5%% tolerance used to flag a possible weight-variable mismatch.",
      ipt$estimate, ipt$known, ipt$pct_diff, if (abs(ipt$pct_diff) > 5) "outside" else "within"))
  }

  if (!is.null(wa) && !is.na(wa$recommended_weight)) {
    wv <- attr(des, "ms_weight_var")
    match_note <- if (identical(wa$recommended_weight, wv)) {
      "which matches the weight variable used in this design."
    } else {
      sprintf("which differs from the weight variable actually used in this design (%s) -- see the audit report's weight_lcd_crosscheck field before trusting the chosen weight.", wv %||% "NA")
    }
    p <- c(p, sprintf(
      "An independent least-common-denominator weight check (weight_advisor()) recommended %s for the analysis variable set checked, %s",
      wa$recommended_weight, match_note))
  }

  p
}

.sd_methods_paragraphs_cn <- function(des, audit, wa, prefix) {
  wv        <- attr(des, "ms_weight_var")
  strata_v  <- attr(des, "ms_svy_strata")
  psu_v     <- attr(des, "ms_svy_psu")
  nest_flag <- attr(des, "ms_svy_nest")
  cyc       <- attr(des, "ms_cycle_info")
  cyc_issue <- attr(des, "ms2_cycle_issue")
  domain_ap <- identical(attr(des, "ms_provenance"), "subset_of_full")
  domain_ds <- attr(des, "ms_domain_desc")
  is_mi     <- isTRUE(attr(des, "ms_mi"))
  n_imp     <- attr(des, "ms_n_imputations")
  design_df <- audit$checks$design_df$value
  n_unw     <- audit$checks$n_unweighted$value
  lonely_n  <- audit$checks$lonely_psu_count$value
  have_strata <- !is.null(strata_v)
  have_psu    <- !is.null(psu_v)

  p <- character(0)
  # 与英文版同一处修复(GAP-1)：分层/PSU 缺失时不再先声称"以反映该调查分层、
  # 多阶段概率抽样的设计"再在括号里承认"未提供"，而是如实只描述实际纳入的
  # 设计要素。
  if (have_strata && have_psu) {
    design_phrase <- sprintf("以反映该调查分层、多阶段概率抽样的设计(分层变量: %s; 初级抽样单位: %s; nest = %s)",
                             strata_v, psu_v, if (isTRUE(nest_flag)) "TRUE" else "FALSE")
  } else if (have_strata || have_psu) {
    present_bit <- if (have_strata) sprintf("分层变量(%s)", strata_v) else sprintf("初级抽样单位变量(%s)", psu_v)
    missing_bit <- if (have_strata) "未提供初级抽样单位变量" else "未提供分层变量"
    design_phrase <- sprintf("方差估计纳入了%s，但%s(nest = %s)", present_bit, missing_bit, if (isTRUE(nest_flag)) "TRUE" else "FALSE")
  } else {
    design_phrase <- "未向设计提供分层或初级抽样单位变量，方差估计不包含这部分设计信息"
  }
  core_cn <- sprintf("分析纳入了%s(%s)，%s，方差估计采用Taylor级数线性化。",
                     .sd_weight_phrase_cn(wv), wv %||% "NA", design_phrase)
  if (!have_strata || !have_psu) {
    core_cn <- paste0(core_cn, "由于build_design()未获得svy_strata和/或svy_psu，下文报告的设计自由度已退化为行数尺度，不能作为真实设计自由度呈报。")
  }
  p <- c(p, core_cn)

  if (!is.null(cyc)) {
    if (isTRUE(cyc$hit_2017_2020)) {
      is_2020_cn <- vapply(cyc$codes, function(cd) identical(.ms_canon_cycle(cd), "20172020"), logical(1))
      pp_span_cn <- unname(cyc$spans[is_2020_cn][1]) %||% 3.2
      if ("span_override" %in% cyc_issue || "overlap" %in% cyc_issue) {
        p <- c(p, sprintf(
          "本设计的周期合并系数已计算(%s)，但cycle_combination核查未通过(详见%s_design_audit.md)：%s因此不应将本设计的合并估计视为遵循NCHS 2017-March2020周期合并指南。",
          paste(sprintf("%s系数=%.6f", cyc$codes, cyc$coefficients), collapse = "; "), prefix,
          paste(c(
            if ("span_override" %in% cyc_issue) sprintf("2017-March2020周期被赋予%.4g年跨度而非文件规定的3.2年；", pp_span_cn),
            if ("overlap" %in% cyc_issue) "独立的2017-2018周期代码与已包含该数据的2017-March2020代码被一并合并；"
          ), collapse = "")))
      } else {
      p <- c(p, sprintf(
        "因2017年-2020年3月周期为受新冠疫情中断、跨度%.1f年的特殊文件，合并前按NCHS指南对各周期权重做了系数重标定(%s;引自Akinbami et al., Vital Health Stat 2(190), 2022; PMID 35593699)，且未将2017-2018与2019-2020年3月两部分单独分析或作趋势比较。",
        pp_span_cn,
        paste(sprintf("%s系数=%.6f", cyc$codes, cyc$coefficients), collapse = "; ")))
      }
    } else {
      p <- c(p, sprintf(
        "合并了%s共%d个NHANES周期的数据，各周期权重按NCHS周期合并指南乘以相应系数(%s)构造合并分析权重，而非直接平均各周期原始权重。",
        paste(cyc$codes, collapse = "、"), length(cyc$codes),
        paste(sprintf("%s: %.6f", cyc$codes, cyc$coefficients), collapse = ", ")))
    }
  }

  if (domain_ap) {
    p <- c(p, sprintf(
      "亚组/完整病例分析通过对完整设计对象调用subset()方法实现(域: %s)，而非先筛数据框再重建设计，以保留被排除记录的分层/PSU信息用于方差估计。该域的设计自由度已重新计算(df = %s; 非零权重样本量 n = %s)。",
      domain_ds %||% "未标注", if (is.finite(design_df)) sprintf("%.4g", design_df) else "不可估计", n_unw))
  }

  if (is_mi) {
    p <- c(p, sprintf(
      "缺失数据采用多重插补(M = %d次)，调查设计在每一份插补数据集内部单独构建(对imputationList的每个成员调用svydesign())，而非先平均或堆叠插补集；各插补集内拟合的模型估计应使用Rubin法则(MIcombine())合并。",
      n_imp))
  }

  if (isTRUE(lonely_n > 0)) {
    p <- c(p, sprintf(
      "该设计/域内至少有一个分层在加权后只剩一个初级抽样单位(共%d个此类分层)，标准误对五种survey.lonely.psu取值(fail/remove/adjust/average/certainty，交叉survey.adjust.domain.lonely)的敏感性见%s_lonely_psu_sensitivity.csv；本分析除另有说明外采用survey.lonely.psu='adjust'(本模块记录的默认值)。",
      lonely_n, prefix))
  }

  p
}

# Assemble the full draft file. `des` is the design/domain object that was
# actually audited; `audit` is audit_design()'s return value; `wa` is
# weight_advisor()'s return value or NULL.
survey_methods_snippet <- function(des, audit, wa = NULL, lang = "en", prefix = "survey") {
  lang <- match.arg(lang, c("en", "cn", "both"))
  out <- c(
    "# Survey design audit -- Methods draft",
    "",
    "Numbers below are generated from the audited design object. Edit the wording",
    "freely, but re-run rather than retype if the data, weights, or domain change.",
    "",
    sprintf("Status: **%s** (see %s_design_audit.md for the full field-by-field report).", audit$status, prefix),
    "")
  if (lang %in% c("en", "both")) {
    out <- c(out, "## Methods (English)", "",
             paste(.sd_methods_paragraphs_en(des, audit, wa, prefix), collapse = "\n\n"), "")
  }
  if (lang %in% c("cn", "both")) {
    out <- c(out, "## 方法（中文）", "",
             paste(.sd_methods_paragraphs_cn(des, audit, wa, prefix), collapse = "\n\n"), "")
  }
  # Internal QC diagnostics, kept OUT of "## Methods" -- see .sd_qc_notes_en()
  # (audit-findings.md GAP-3). Only ever generated in English regardless of
  # --lang, matching how these two paragraphs already worked before GAP-3's
  # fix (the CN paragraph function never included them).
  qc <- .sd_qc_notes_en(des, audit, wa)
  if (length(qc)) {
    out <- c(out, "## Design QC notes (not for the manuscript)", "",
             "Internal diagnostics for you, the analyst, about whether this design/weight choice looks right.",
             "Do not paste this section into a submitted Methods; if a finding here needs to be disclosed,",
             "write it in your own words in the Methods/Limitations section instead.", "",
             paste(qc, collapse = "\n\n"), "")
  }
  out
}

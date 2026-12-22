# baseline_table.R -- Table 1 (baseline characteristics table) engine.
# ASCII only on purpose: R on Windows with a GBK locale mangles UTF-8 source.
#
# Design decision (research/phase2/P0-baseline-table.md section 4/8.3, MUST/NEVER
# list): wrap gtsummary + tableone, do not hand-roll SMD / chi-square / Fisher
# routing as fresh statistical primitives -- that is exactly what the two
# 845-library "table-1-generator" skills got wrong (bad SMD, no survey support,
# unconditional chi-square, no docx). This file's own job is the glue gtsummary
# does not do out of the box:
#   - type/statistic/test MUST be passed explicitly (P0 section 4.2: gtsummary's
#     zero-config add_p() defaults every continuous variable to wilcox.test,
#     which silently contradicts the skewness-routed mean(SD)/median[IQR]
#     decision from var_typing.R::classify_variable());
#   - SMD is computed via tableone::CreateTableOne()/svyCreateTableOne() for
#     BOTH 2-group and 3+-group cases (not gtsummary's add_difference(~"smd"),
#     which errors outright above 2 groups -- P0 section 4 table, row (1));
#   - the unweighted-N-in-header override for survey tables (P0 section 3.1)
#     is applied unconditionally when a design is used, because
#     tbl_svysummary()'s default header shows the WEIGHTED population total,
#     not the analytic sample size;
#   - variable typing and test selection are read from var_typing.R
#     (classify_variable()/recommend_test()), the single source of truth this
#     suite uses for that decision so baseline-table and assoc-workflow agree.
#
# Depends on (source before this file):
#   _shared/scripts/var_typing.R      (classify_variable, recommend_test, expected_cell_min)
#   _shared/scripts/survey_design.R   (build_design, safe_domain, audit_design) -- survey runs only
# Uses at call time (not sourced by this file):
#   _shared/scripts/render_md.R       (format_p, p_label, ci_separator, render_md_table)
#   _shared/scripts/render_docx.R     (render_docx_table)

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || (length(a) == 1 && is.na(a))) b else a

.bt_require_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("MS_MISSING_PACKAGE: the '%s' package is required for baseline-table (install.packages('%s')).",
                 pkg, pkg), call. = FALSE)
  }
}

# ------------------------------------------------------------- schema doc ----

# BASELINE_TABLE_SCHEMA -- the wide, per-variable tidy structure this module
# writes to <prefix>_table1_data.csv. Column names follow P0-baseline-table.md
# section 8.4's field list with the one rename that section's own errata
# already calls for (p_value_adj -> p_adjusted, to match this suite's naming
# habit -- see skills/_shared/docs/effect_table_schema.md's "2026-08-14
# integration audit" note). This is NOT EFFECT_TABLE_SCHEMA (effect_table.R):
# that schema is long/tidy, one row per effect estimate; this one is wide, one
# row per (variable, level), with one column per comparison group -- the two
# are different data shapes for a documented reason, see that same note.
# Group-label columns are dynamic (named after the actual strata levels, e.g.
# "grp_Male"/"grp_Female"), so they are not listed as fixed columns here.
baseline_table_schema <- function() {
  data.frame(
    column = c("variable", "level", "row_type", "var_type", "summary_stat", "n_groups",
               "test_name", "test_r_call", "p_value", "p_adjusted", "p_adj_method",
               "smd", "smd_type", "missing_n", "missing_pct", "missing_pct_weighted",
               "weighted", "notes"),
    meaning = c(
      "analysis variable name",
      "level within a categorical/binary/ordinal variable; NA for the variable's own summary row and for continuous variables",
      "gtsummary's own row tag: 'label' (the variable's own summary row), 'level' (one category row), or 'missing' (the Missing-data row)",
      "continuous | binary | categorical | ordinal | constant (classify_variable() type)",
      "mean_sd | median_iqr | n_pct (recommend_test()$descriptive_stat)",
      "number of comparison groups (1 when --strata was not given)",
      "actual test executed (gtsummary test alias, or the bt_svy_wald_test custom-function label under the survey Wald fallback)",
      "R call signature for the test actually used, for Methods/audit trail",
      "raw two-sided P value; NA when n_groups<2 or --rct suppressed it",
      "multiplicity-adjusted P value; NA unless --p-adjust was given",
      "adjustment method used for p_adjusted; NA when p_adjusted is NA",
      "standardized mean difference (tableone::ExtractSmd() 'average' column for 3+ groups, the single pairwise value for 2 groups); NA when --smd was not requested or the variable is constant",
      "pairwise_avg (3+ groups) | pairwise (2 groups) | NA",
      "unweighted missing count for this variable across the analysis domain",
      "unweighted missing percentage",
      "weighted missing percentage; NA unless a survey design was used",
      "TRUE if this row's descriptive stats/tests came from a weighted survey design",
      "free-text caveats surfaced from classify_variable()/recommend_test(), or this engine's own routing notes"
    ),
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------- formula builder -----

# gtsummary's type=/statistic=/test=/value= arguments accept a list of
# two-sided formulas (var ~ "value"). Building them as strings and parsing
# with as.formula() (rather than trying to hand-assemble a call tree) keeps
# this file readable and works for variable names that need backticks.
# env = globalenv() matters: gtsummary evaluates the RHS in the formula's own
# environment when it needs a dynamic value, and a formula built inside a
# function has that function's execution frame as its environment, which goes
# away once the function returns -- pointing it at globalenv() up front avoids
# a "object not found" surprise several calls later.
.bt_mk_formula <- function(varname, value) {
  stats::as.formula(paste0("`", varname, "` ~ ", deparse(value)), env = globalenv())
}

# ---------------------------------------------------------- classification ---

# .bt_classify_all(): run classify_variable() on every analysis variable once,
# so typing is decided a single time and reused for the gtsummary spec, the
# SMD factorVars list, and the written test_log -- never re-derived
# independently at each of those three call sites (which is how a suite
# accumulates the "two packages disagree quietly" defect class).
.bt_classify_all <- function(data, vars, factor_vars = character(0)) {
  out <- lapply(vars, function(v) {
    if (!v %in% names(data)) {
      stop(sprintf("MS_MISSING_COLUMNS: analysis variable '%s' is not a column of the input data.", v),
           call. = FALSE)
    }
    force_type <- if (v %in% factor_vars) "categorical" else NULL
    classify_variable(data[[v]], var_name = v, force_type = force_type)
  })
  names(out) <- vars
  out
}

# ------------------------------------------------ gtsummary spec assembly ----

# Test-name translation tables: recommend_test()'s test_name vocabulary (the
# single routing decision var_typing.R makes) mapped onto the string aliases
# gtsummary's add_p()/add_p.tbl_svysummary() actually understand (see
# `tools::Rd_db("gtsummary")[["tests.Rd"]]`, cross-checked live on this
# machine -- gtsummary 2.5.1 -- rather than assumed from the vignette).
# NA entries mean "no direct gtsummary alias exists"; callers fall back with
# an explicit note rather than silently picking something adjacent.
.BT_TEST_MAP_UNWEIGHTED <- c(
  independent_t   = "t.test",
  mann_whitney_u  = "wilcox.test",
  anova           = "oneway.test",
  kruskal_wallis  = "kruskal.test",
  # gtsummary 2.5.1's OWN zero-config default for a 2x2 table is
  # chisq.test.no.correct (P0-baseline-table.md 4.2/4.3); this module instead
  # maps to plain "chisq.test", which applies R's default Yates continuity
  # correction on 2x2 tables -- matching what recommend_test()'s test_r_call
  # documents as "the" chi-square call (var_typing.R), and what
  # render_conventions.md flags as the one place base R and gtsummary disagree
  # by default. The choice is recorded per-row in test_r_call so the Methods
  # draft states which correction was used, per that same documented caveat.
  chi_square      = "chisq.test",
  fisher_exact    = "fisher.test"
)
.BT_TEST_MAP_SURVEY <- c(
  independent_t   = "svy.t.test",
  mann_whitney_u  = "svy.wilcox.test",
  # No design-based one-way-ANOVA alias exists in gtsummary's tbl_svysummary
  # test roster (checked against the live alias table -- only svy.kruskal.test
  # is offered for 3+ groups). P0-baseline-table.md section 3.2 documents the
  # correct design-based route for this cell as regTermTest(svyglm(...),
  # method="Wald"); wired in below as a custom test function
  # (bt_svy_wald_test()) via gtsummary's documented custom-function mechanism
  # (assign_tests.Rd), not re-derived independently.
  anova           = "bt_svy_wald_test",
  kruskal_wallis  = "svy.kruskal.test",
  chi_square      = "svy.chisq.test",
  # No design-based Fisher-exact equivalent exists (survey inference is
  # asymptotic by construction); the Rao-Scott second-order F test
  # (svy.chisq.test) is used instead, with a note recorded when the
  # UNWEIGHTED expected-cell-count check would have routed to Fisher in a
  # non-survey analysis, so the caveat is not silently lost.
  fisher_exact    = "svy.chisq.test"
)

# bt_svy_wald_test(): custom add_p() test function for design-based 3+-group
# ANOVA-equivalent comparisons of a continuous variable, following gtsummary's
# documented custom-function contract (tools::Rd_db("gtsummary")[["tests.Rd"]]
# "Custom Functions" section: accepts data=/variable=/by=/..., returns a
# one-row data.frame with a p.value column at minimum). Must live somewhere
# gtsummary's internal dispatch can find it by name -- gtsummary looks the
# alias up via get(), so this function needs to be visible in the calling
# environment (true as long as this file is source()'d at top level rather
# than into a private environment, which is how run_table1.R uses it).
# NOTE: returning a `parameter` column here that mixes character/numeric
# across variables makes dplyr::bind_rows() inside gtsummary error
# (vctrs type-combine failure) when more than one variable uses this test in
# the same add_p() call -- confirmed on this machine (gtsummary 2.5.1) -- so
# this function deliberately reports only p.value/statistic/method.
bt_svy_wald_test <- function(data, variable, by, ...) {
  f <- stats::as.formula(paste0("`", variable, "` ~ `", by, "`"))
  fit <- survey::svyglm(f, design = data)
  rt <- survey::regTermTest(fit, stats::as.formula(paste0("~`", by, "`")), method = "Wald")
  data.frame(
    p.value = as.numeric(rt$p),
    statistic = as.numeric(rt$Ftest[1]),
    method = "Design-based Wald test (survey::regTermTest on svyglm, method='Wald')",
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------ reader-facing test names ---

# .BT_TEST_HUMAN_NAME: fallback names for gtsummary test aliases. The Methods
# paragraph and footnote use bt_test_name_from_card() after add_p() runs. Every alias either .BT_TEST_MAP_*
# table can produce must have an entry here -- an alias with no entry leaking
# into reader-facing prose is exactly the defect this map exists to close
# (baseline-table-acceptance.md F-3: a prior version pasted t.test/
# svy.chisq.test/bt_svy_wald_test -- R call/internal-function spelling, not a
# test's name -- straight into the drafted Methods paragraph; the reference
# templates this module ships in reporting-templates.md already used the
# human-readable form shown here, so the two are now consistent).
.BT_TEST_HUMAN_NAME <- c(
  t.test           = "Welch's t test",
  wilcox.test      = "the Mann-Whitney U test",
  "oneway.test"    = "Welch's one-way ANOVA",
  kruskal.test     = "the Kruskal-Wallis test",
  chisq.test       = "the chi-squared test",
  fisher.test      = "Fisher's exact test",
  svy.t.test       = "a design-based t test",
  svy.wilcox.test  = "a design-based Wilcoxon rank-sum test",
  svy.kruskal.test = "a design-based Kruskal-Wallis test",
  svy.chisq.test   = "the Rao-Scott second-order-corrected chi-squared test",
  bt_svy_wald_test = "a design-based Wald test"
)

# B3 fix (audit): Fisher's exact test on an r x c table larger than 2x2 runs
# with a Monte Carlo P value. The exact network algorithm (FEXACT) exhausts its
# workspace on ordinary Table 1 data (a 6x3 table, n = 3000, one rare level
# raised "FEXACT error 6"); gtsummary swallowed the error, the P cell came out
# blank, the run exited 0 and QC BT-03 reported a pass. B and the seed are
# fixed so the Monte Carlo P is reproducible run to run.
.BT_FISHER_MC_B    <- 10000L
.BT_FISHER_MC_SEED <- 20250813L
.BT_FISHER_MC_NAME <- "Fisher's exact test (Monte Carlo, B = 10000)"

# bt_test_human_name(): vectorised alias -> reader-facing name lookup, used by
# run_table1.R when assembling the Methods draft and the footnote (never the
# raw alias itself). Falls back to the alias unchanged for anything not in
# the table above rather than erroring, on this suite's house rule that a
# reader who expects a word should get one, not a refusal -- but every alias
# .bt_build_specs() can actually produce IS in the table above, so this
# fallback should never fire in practice; it exists only so a future test
# alias added to .BT_TEST_MAP_* without a matching entry here degrades to a
# visible (if inelegant) string instead of an NA that silently drops the test
# out of the Methods sentence's oxford() list.
bt_test_human_name <- function(alias) {
  out <- unname(.BT_TEST_HUMAN_NAME[alias])
  ifelse(is.na(out), alias, out)
}

# Read the method recorded by add_p(), including the correction flag that
# gtsummary omits from its displayed chi-squared method label.
bt_test_name_from_card <- function(card, alias, is_2x2 = FALSE) {
  if (is.null(card) || !is.data.frame(card)) return(NA_character_)
  stat <- function(key) {
    x <- card$stat[card$stat_name == key]
    if (!length(x)) return(NA_character_)
    as.character(x[[1]])
  }
  method <- stat("method")
  if (is.na(method)) return(NA_character_)
  if (identical(alias, "t.test")) {
    if (grepl("Welch", method, fixed = TRUE)) return("Welch's t test")
    if (grepl("Two Sample t-test", method, fixed = TRUE)) return("the two-sample t test")
    return(NA_character_)
  }
  if (identical(alias, "chisq.test") && grepl("Chi-squared", method, fixed = TRUE)) {
    if (isTRUE(is_2x2) && identical(toupper(stat("correct")), "TRUE"))
      return("the chi-squared test with Yates' continuity correction")
    return("the chi-squared test")
  }
  # B3: name the Monte Carlo variant when that is what the card says ran.
  if (identical(alias, "fisher.test") && grepl("simulated p-value", method, fixed = TRUE)) {
    b <- suppressWarnings(as.numeric(stat("B")))
    return(if (is.finite(b)) sprintf("Fisher's exact test (Monte Carlo, B = %d)", as.integer(b))
           else .BT_FISHER_MC_NAME)
  }
  bt_test_human_name(alias)
}

# .bt_test_rcall(): the R call signature for the test ACTUALLY dispatched
# (identified by its gtsummary alias), for test_log.csv's test_r_call column.
# Deliberately keyed on `alias`, not on recommend_test()'s test_name -- the
# two diverge in two documented cases: (a) the no-gtsummary-alias fallback in
# .bt_build_specs() (an ordinal trend test routes to chi-square/Fisher
# instead), and (b) the entire survey branch, where every alias is a
# design-based function recommend_test() (unweighted by design, see
# var_typing.R's header) never mentions at all. A prior version copied
# recommend_test()'s own test_r_call unconditionally, so a survey run's audit
# trail claimed stats::chisq.test()/stats::oneway.test() were run when
# survey::svychisq()/regTermTest() actually were (tests/audit-findings.md M6;
# baseline-table-acceptance.md F-6).
.bt_test_rcall <- function(alias, is_2x2 = NA, fisher_mc = FALSE) {
  # B3: the Monte Carlo Fisher call is what is dispatched beyond 2x2.
  if (identical(alias, "fisher.test") && isTRUE(fisher_mc)) {
    return(sprintf(paste0("stats::fisher.test(tab, simulate.p.value = TRUE, B = %d)  # fisher.test (Monte Carlo, B=%d), ",
                          "set.seed(%d) before add_p(); the exact network algorithm (FEXACT) is impractical beyond 2x2"),
                   .BT_FISHER_MC_B, .BT_FISHER_MC_B, .BT_FISHER_MC_SEED))
  }
  switch(alias,
    t.test           = "stats::t.test(x ~ group, var.equal = FALSE)  # Welch's t test",
    wilcox.test      = "stats::wilcox.test(x ~ group)",
    "oneway.test"    = "stats::oneway.test(x ~ group)  # Welch's ANOVA (unequal variances assumed); use aov(x ~ group) for the classic equal-variance F test",
    kruskal.test     = "stats::kruskal.test(x ~ group)",
    chisq.test       = if (isTRUE(is_2x2)) {
      "stats::chisq.test(tab)  # 2x2 table: Yates' continuity correction applied (correct=TRUE, the base R default)"
    } else {
      "stats::chisq.test(tab)  # correct=TRUE is the base R default, but Yates' correction only changes the statistic on a 2x2 table"
    },
    fisher.test      = "stats::fisher.test(tab)",
    svy.t.test       = "survey::svyttest(x ~ group, design)  # gtsummary dispatches this via cardx::ard_survey_svyttest()",
    svy.wilcox.test  = "survey::svyranktest(x ~ group, design, test = 'wilcoxon')  # via cardx::ard_survey_svyranktest()",
    svy.kruskal.test = "survey::svyranktest(x ~ group, design, test = 'KruskalWallis')  # via cardx::ard_survey_svyranktest()",
    svy.chisq.test   = "survey::svychisq(~x + group, design, statistic = 'F')  # Rao-Scott second-order correction (gtsummary's default); via cardx::ard_survey_svychisq()",
    bt_svy_wald_test = "survey::regTermTest(survey::svyglm(x ~ group, design), ~group, method = 'Wald')",
    NA_character_
  )
}

# .bt_build_specs(): the routing step. For every analysis variable, decide
# (a) how gtsummary should summarise it (type/statistic), (b) which test
# gtsummary should run for it (test, only when n_groups>=2 and testing was
# requested), and (c) a human-readable record of that decision for the
# test_log/Methods draft. Returns list(type, statistic, test, log) where
# type/statistic/test are lists of formulas ready for tbl_(svy)summary()/
# add_p(), and log is a data.frame (one row per variable) with the columns
# baseline_table_schema() promises for test_name/test_r_call/notes.
#
# expected_min_by_var: named numeric vector, expected_cell_min(table(x, by))
# per categorical/binary/ordinal variable; NA when not computable (no strata,
# or continuous variable). Always computed on the UNWEIGHTED cross-tab, even
# under a survey design (see .BT_TEST_MAP_SURVEY's fisher_exact note) --
# design-based Fisher has no defined equivalent, so this is reported as
# context, not used to switch the survey test.
# n_levels_by_var (optional): named integer vector of observed non-missing
# levels per variable; used only to decide whether a Fisher-routed table is
# 2x2 (exact) or larger (Monte Carlo, B3). NULL falls back to var_type.
.bt_build_specs <- function(classifications, exact_vars, n_groups, survey,
                             expected_min_by_var, dichotomize, alpha = 0.05,
                             n_levels_by_var = NULL) {
  vars <- names(classifications)
  type_l <- list(); stat_l <- list(); test_l <- list(); value_l <- list()
  args_l <- list()
  log_rows <- vector("list", length(vars))
  test_map <- if (survey) .BT_TEST_MAP_SURVEY else .BT_TEST_MAP_UNWEIGHTED

  for (i in seq_along(vars)) {
    v <- vars[[i]]; cv <- classifications[[v]]
    notes <- cv$notes
    var_type_for_test <- if (cv$type == "constant") "constant" else cv$type

    # -- type/statistic ------------------------------------------------------
    if (cv$type == "continuous") {
      stat_kind <- if (isTRUE(cv$normal)) "mean_sd" else "median_iqr"
      type_l[[v]]  <- .bt_mk_formula(v, "continuous")
      stat_l[[v]]  <- .bt_mk_formula(v, if (stat_kind == "mean_sd") "{mean} ({sd})" else "{median} ({p25}, {p75})")
    } else if (cv$type == "binary" && dichotomize) {
      stat_kind <- "n_pct"
      # Show the LAST level (factor level order / sorted unique value order)
      # -- the common "n (%) of the higher-coded/positive level" convention
      # (0/1 -> shows 1; "No"/"Yes" -> shows "Yes"). The actual level string
      # needs the raw data vector, which this function does not receive (only
      # classify_variable() output) -- build_table1() fills value_l[[v]] in
      # with the real level via .bt_pick_level(data[[v]]) right after calling
      # this function; the placeholder here is overwritten before use, and
      # build_table1() also appends which level was shown to this variable's
      # notes and its rendered row label (see that function).
      #
      # {n}/{n_unweighted}: under tbl_svysummary(), "{n}" is the WEIGHTED
      # count, not a sample size -- using it here made a survey table's body
      # show a population total in every categorical cell while the table's
      # own footnote claimed "unweighted n" (blocker: tests/audit-findings.md
      # B1 / baseline-table-acceptance.md F-1). "{n_unweighted}" is the token
      # P0-baseline-table.md section 3.1 names explicitly for this.
      type_l[[v]] <- .bt_mk_formula(v, "dichotomous")
      stat_l[[v]] <- .bt_mk_formula(v, if (survey) "{n_unweighted} ({p}%)" else "{n} ({p}%)")
      value_l[[v]] <- .bt_mk_formula(v, "")
      notes <- c(notes, "dichotomized (--dichotomize): showing one level only (see this variable's own notes/row label for which one)")
    } else {
      stat_kind <- "n_pct"
      type_l[[v]] <- .bt_mk_formula(v, "categorical")
      # See the dichotomize branch's comment just above for why survey uses
      # {n_unweighted} rather than {n}.
      stat_l[[v]] <- .bt_mk_formula(v, if (survey) "{n_unweighted} ({p}%)" else "{n} ({p}%)")
    }

    # -- test ------------------------------------------------------------
    test_name <- NA_character_; test_alias <- NA_character_; test_rcall <- NA_character_
    fisher_mc <- FALSE
    if (n_groups >= 2 && cv$type != "constant") {
      is_exact <- v %in% exact_vars
      rt <- recommend_test(
        var_type = var_type_for_test, n_groups = n_groups, paired = FALSE,
        normal = cv$normal, trend = FALSE,
        expected_min = if (is_exact) 0 else (expected_min_by_var[[v]] %||% NA_real_))
      notes <- c(notes, rt$notes)
      test_name <- rt$test_name
      test_alias <- unname(test_map[test_name])
      if (is.na(test_alias)) {
        # No direct gtsummary alias for this recommend_test() outcome (e.g. a
        # trend test) -- fall back to the chi-square/Fisher branch for
        # categorical types (still valid, just not the more powerful ordered
        # test) and record why, rather than silently skipping the variable.
        fallback_type <- if (!is.na(expected_min_by_var[[v]] %||% NA) && expected_min_by_var[[v]] < 5) "fisher_exact" else "chi_square"
        test_alias <- unname(test_map[fallback_type])
        notes <- c(notes, sprintf(
          "no gtsummary alias for recommend_test() outcome '%s'; fell back to %s (%s)",
          test_name, fallback_type, test_alias))
      }
      # test_r_call describes the call ACTUALLY dispatched (test_alias), not
      # recommend_test()'s own suggestion (test_name) -- see .bt_test_rcall()'s
      # header comment for why those two can differ (the fallback just above,
      # and unconditionally under the survey branch).
      is_2x2 <- var_type_for_test == "binary" && n_groups == 2
      # B3: any Fisher-routed table that is not 2x2 gets a Monte Carlo P.
      nlev <- if (!is.null(n_levels_by_var) && v %in% names(n_levels_by_var)) n_levels_by_var[[v]] else NA
      tab_2x2 <- if (is.finite(nlev)) (n_groups == 2 && nlev == 2) else is_2x2
      fisher_mc <- identical(test_alias, "fisher.test") && !tab_2x2
      test_rcall <- .bt_test_rcall(test_alias, is_2x2 = is_2x2, fisher_mc = fisher_mc)
      test_l[[v]] <- .bt_mk_formula(v, test_alias)
      if (fisher_mc) {
        args_l[[v]] <- .bt_mk_formula(v, list(simulate.p.value = TRUE, B = .BT_FISHER_MC_B))
        notes <- c(notes, sprintf("Fisher's exact test beyond 2x2: Monte Carlo P (B = %d, seed %d)",
                                  .BT_FISHER_MC_B, .BT_FISHER_MC_SEED))
      }
    } else if (cv$type == "constant") {
      notes <- c(notes, "constant variable: excluded from between-group testing (see recommend_test())")
    }

    log_rows[[i]] <- data.frame(
      variable = v, var_type = cv$type, summary_stat = stat_kind,
      test_name_requested = test_name %||% NA_character_,
      test_alias_used = test_alias %||% NA_character_,
      test_r_call = test_rcall %||% NA_character_,
      expected_min = expected_min_by_var[[v]] %||% NA_real_,
      # Normality-criterion values classify_variable() already computes and
      # returns (var_typing.R), but a prior version of this file never copied
      # them into the log -- so the Methods draft's own claim that
      # "Shapiro-Wilk/Q-Q correlation [are] reported for reference" had
      # nothing backing it anywhere in the module's output (major:
      # tests/audit-findings.md M4). NA for non-continuous variables, same as
      # classify_variable()'s own contract.
      skewness = cv$skewness, filliben_r = cv$filliben_r, shapiro_p = cv$shapiro_p,
      notes = paste(notes, collapse = " | "),
      stringsAsFactors = FALSE
    )
  }

  list(type = type_l, statistic = stat_l, test = test_l, value = value_l,
       test_args = args_l,
       log = do.call(rbind, log_rows), tested_vars = names(test_l))
}

# .bt_pick_level(): which level to show for a dichotomized binary variable --
# the LAST level in FACTOR order (SKILL.md / troubleshooting.md: "the last
# level in factor/sorted-value order"). A factor keeps the order it carries
# (so a column relevelled by the caller, or relabelled by --level-labels,
# whose level order .bt_apply_level_labels() fixes as the sorted ORIGINAL
# values mapped through the labels, is respected); a character column is
# factor()-ed, i.e. sorted order; a numeric column is sorted-value order.
# This matches the coercion .auto_var_type() in var_typing.R applies for
# typing purposes. Levels with no observed value are ignored (droplevels), so
# an unused trailing level can never be the one "shown". The old code sorted
# the level LABELS alphabetically, which disagreed with this comment whenever
# the factor order was not alphabetical (WP-F3.2).
.bt_pick_level <- function(x) {
  xc <- x[!is.na(x)]
  if (is.logical(xc)) return("TRUE")
  if (is.character(xc)) xc <- factor(xc)
  if (is.factor(xc)) { lv <- levels(droplevels(xc)); return(as.character(lv[length(lv)])) }
  u <- sort(unique(xc))
  as.character(u[length(u)])
}

# ------------------------------------------------------------------ SMD ------

# .bt_smd(): SMD via tableone, for BOTH 2-group and 3+-group tables, on
# purpose -- gtsummary's add_difference(~"smd") only supports exactly 2 levels
# (P0-baseline-table.md section 4 row 1: "must have exactly two levels" on a
# 3rd group), so using tableone uniformly avoids stitching together two
# different SMD engines for the 2-group and 3+-group cases. `design` is a
# survey.design/svyimputationList (from build_design()/safe_domain()) when
# weighted, NULL otherwise. Returns list(table = the full tableone::ExtractSmd()
# matrix (pairwise + average when 3+ groups), average = named vector of the
# "average" column (or the single pairwise column when there are 2 groups),
# type = "pairwise_avg" | "pairwise").
.bt_smd <- function(data, vars, strata, factor_vars_all, design = NULL) {
  .bt_require_pkg("tableone")
  fvars <- intersect(factor_vars_all, vars)
  if (is.null(design)) {
    ct <- tableone::CreateTableOne(vars = vars, strata = strata, data = data,
                                    factorVars = fvars, smd = TRUE, test = FALSE)
  } else {
    ct <- tableone::svyCreateTableOne(vars = vars, strata = strata, data = design,
                                       factorVars = fvars, smd = TRUE, test = FALSE)
  }
  sm <- tableone::ExtractSmd(ct)
  n_groups <- ncol(sm) # "average"+pairwise, or a single pairwise column for 2 groups
  # setNames(..., rownames(sm)) rather than a bare `sm[, col]`: when exactly
  # ONE variable is eligible for SMD, ExtractSmd() returns a 1-row matrix, and
  # `[` drops the rowname on a single-row extraction (R's own [ behaviour, not
  # a tableone quirk) -- so `names(avg)` came back NULL, and every downstream
  # `tb$variable %in% names(smd_by_var)` lookup (table1_to_display(),
  # run_table1.R's tidy export) was then all-FALSE: the SMD silently
  # disappeared from the table and the tidy CSV while table1_smd.csv still
  # had it (major: tests/audit-findings.md M2). rownames(sm) is always
  # defined (row names come from `vars`), so this is correct at every row
  # count, not just >1.
  if ("average" %in% colnames(sm)) {
    avg <- stats::setNames(as.numeric(sm[, "average"]), rownames(sm)); smd_type <- "pairwise_avg"
  } else {
    avg <- stats::setNames(as.numeric(sm[, 1]), rownames(sm)); smd_type <- "pairwise"
  }
  list(table = sm, average = avg, type = smd_type)
}

# --------------------------------------------------------------- missing -----

# .bt_missing(): per-variable missing counts, unweighted always, weighted
# additionally when a design is passed. Deliberately variable-level (not
# variable x group) to keep table1_missing.csv a plain small table -- the
# per-group missing counts are already visible as the "Missing" row inside
# the main table (gtsummary's missing="ifany" row_type=="missing"), this file
# is the compact audit companion described in P0-baseline-table.md 8.2.
.bt_missing <- function(data, vars, design = NULL) {
  n_total <- nrow(data)
  rows <- lapply(vars, function(v) {
    n_miss <- sum(is.na(data[[v]]))
    pct_w <- NA_real_
    if (!is.null(design)) {
      pct_w <- tryCatch({
        f <- stats::as.formula(paste0("~I(is.na(`", v, "`))"))
        est <- survey::svymean(f, design, na.rm = TRUE)
        nm <- names(stats::coef(est))
        hit <- grep("TRUE$", nm)
        if (length(hit)) 100 * as.numeric(stats::coef(est))[hit[1]] else NA_real_
      }, error = function(e) NA_real_)
    }
    data.frame(variable = v, n_missing = n_miss, pct_missing = 100 * n_miss / n_total,
               pct_missing_weighted = pct_w, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# --------------------------------------------------------- level labels -----

# .bt_apply_level_labels(): recode x's values through an orig -> display
# named-character map (the CLI's --level-labels), returned as a factor whose
# level ORDER follows sort(unique(original values)) mapped through the label
# -- the same implicit order classify_variable()/.auto_var_type() already
# gives a character/factor column (factor(x) with no explicit levels=), so a
# variable's dichotomize-level choice and its type routing do not change
# depending on whether --level-labels was used, only the TEXT shown does.
# Values with no entry in label_map pass through unchanged (never silently
# dropped, unlike a naive match()-based recode); NA stays NA. Two original
# values mapped to the same label text collapse to one factor level (an
# intentional category merge, not an error).
#
# Coercing to a factor here means a variable given --level-labels is typed
# "categorical"/"binary" by classify_variable() even without also passing
# --factor-vars for it (is.factor(xc) short-circuits .auto_var_type() -- see
# var_typing.R) -- documented in run_table1.R's --help text rather than
# silently surprising a caller who only intended to relabel, not retype.
.bt_apply_level_labels <- function(x, label_map) {
  if (is.null(label_map) || !length(label_map)) return(x)
  xc <- as.character(x)
  ord <- sort(unique(xc[!is.na(xc)]))
  new_ord <- ifelse(ord %in% names(label_map), unname(label_map[ord]), ord)
  recoded <- ifelse(is.na(xc), NA_character_,
                     ifelse(xc %in% names(label_map), unname(label_map[xc]), xc))
  factor(recoded, levels = unique(new_ord))
}

# ----------------------------------------------------------- main builder ----

# build_table1(): the single entry point run_table1.R calls. See this file's
# header for the design rationale of each piece. Arguments:
#   data           data.frame, one row per participant.
#   vars           character vector of analysis variables (Table 1 rows).
#   strata         grouping column name, or NULL for a single-column
#                  ("Overall") descriptive table.
#   factor_vars    vars that must be treated as categorical/binary even though
#                  they are numeric-coded (classify_variable() never guesses
#                  this -- see var_typing.R's header comment).
#   exact_vars     vars for which Fisher's exact test is forced regardless of
#                  the expected-cell-count check (mirrors tableone's exact=).
#   weights/svy_strata/svy_psu/cycle_var: passed straight to
#                  survey_design.R::build_design() when weights is non-NULL;
#                  triggers the whole survey branch.
#   smd            TRUE/FALSE/NULL. NULL (default) means "on when strata is
#                  given, off otherwise" -- SMD needs >=2 groups to mean
#                  anything.
#   rct            TRUE hides the P-value column entirely and forces smd=TRUE
#                  (CONSORT Item 15 / P0-baseline-table.md section 6 #1, 7.4).
#   dichotomize    TRUE collapses binary variables to a single displayed
#                  level (AMA/NEJM/Lancet common convention). Default FALSE:
#                  picking a level to hide is a real correctness risk on
#                  arbitrary data (see .bt_pick_level()'s note), so this
#                  module opts for showing both levels unless asked.
#   overall        TRUE adds an Overall column alongside the per-group columns
#                  (ignored when strata is NULL, which is already "overall
#                  only").
#   missing_text   label for the Missing row (default "Missing").
#   alpha          significance level. Does NOT change test ROUTING (skewness
#                  and expected-cell-count thresholds are fixed, per
#                  var_typing.R); only stated in run_table1.R's drafted
#                  Methods paragraph (software_statement()).
#   var_labels     named character vector/list, analysis-variable name ->
#                  reader-facing row label (e.g. c(age = "Age, years")).
#                  Passed straight through to gtsummary's own label=
#                  argument. NULL (default): every row is labelled with its
#                  raw column name, as before this option existed (major:
#                  tests/audit-findings.md M3/baseline-table-acceptance.md
#                  F-4 -- there was previously no way for a caller to supply
#                  one at all, since the CLI reads a plain CSV with no label
#                  attribute to carry).
#   level_labels   named list of named character vectors, analysis-variable
#                  name -> (raw level value -> display label), e.g.
#                  list(sex = c(f = "Female", m = "Male")). Applied via
#                  .bt_apply_level_labels() before classification, so a
#                  dichotomized row's shown level and the SMD/test routing
#                  all see the SAME relabeled data the rendered table does.
#                  May also key the `strata` column. NULL (default): no
#                  relabeling.
#
# Returns a list with:
#   $table_body     raw gtsummary table_body (tibble), kept for advanced callers
#   $group_labels   character vector, the column order stat_1.. correspond to
#   $n_unweighted   named integer vector, unweighted n per group (+ "Overall")
#   $smd            output of .bt_smd(), or NULL
#   $missing        output of .bt_missing()
#   $test_log       the routing log data.frame from .bt_build_specs()
#   $design         the survey.design object USED for the table (the
#                   safe_domain() subset excluding missing-strata rows when
#                   any were dropped, otherwise the full design), or NULL
#   $dichotomized   named character vector, dichotomized variable -> the
#                   level actually shown (empty when --dichotomize was off or
#                   no binary variable qualified)
#   $meta           list(n_groups, survey, rct, dichotomize, alpha, strata, vars)
build_table1 <- function(data, vars, strata = NULL, factor_vars = character(0),
                          exact_vars = character(0), weights = NULL,
                          svy_strata = NULL, svy_psu = NULL, cycle_var = NULL,
                          smd = NULL, rct = FALSE, dichotomize = FALSE,
                          overall = FALSE, missing_text = "Missing", alpha = 0.05,
                          p_adjust_method = NULL, var_labels = NULL, level_labels = NULL) {
  .bt_require_pkg("gtsummary")
  .bt_require_pkg("tidyselect")
  if (!is.data.frame(data) || nrow(data) == 0) {
    stop("MS_EMPTY_DATA: build_table1() needs a non-empty data.frame.", call. = FALSE)
  }
  missing_vars <- setdiff(c(vars, strata), names(data))
  if (length(missing_vars)) {
    stop(sprintf("MS_MISSING_COLUMNS: column(s) not found in data: %s", paste(missing_vars, collapse = ", ")),
         call. = FALSE)
  }
  survey <- !is.null(weights)
  if (survey && (is.null(svy_strata) || is.null(svy_psu))) {
    stop("MS_INVALID_PARAMETER: --weights requires both --svy-strata and --svy-psu (build_design() needs the full design; see survey_design.md).",
         call. = FALSE)
  }

  # ------------------------------------------------------- level relabeling
  # Applied FIRST, to the full incoming data (every var/strata --level-labels
  # names), before any row is dropped and before the survey design is built:
  # a display relabeling must never change which/how many rows are analysed,
  # and the survey design built below must see the SAME level text the
  # rendered table and test routing use, or the design's $variables and the
  # table would silently disagree on what a level is called.
  if (!is.null(level_labels) && length(level_labels)) {
    for (v in intersect(names(level_labels), c(vars, strata))) {
      data[[v]] <- .bt_apply_level_labels(data[[v]], level_labels[[v]])
    }
  }

  # Drop rows with missing strata up front for the DISPLAY/classification
  # data.frame used everywhere below EXCEPT the survey design construction --
  # `data` at this exact point (full, relabeled, not yet strata-filtered) is
  # what build_design() receives just below. The domain that excludes
  # missing-strata rows is reached via safe_domain()'s subset(), never by
  # filtering the data.frame before svydesign() (SKILL.md hard rule: "Never
  # build a svydesign() on pre-filtered data" -- a prior version violated its
  # own rule here, safe_domain() was imported and never called, and the
  # violation crashed outright the moment a real dataset had a missing-strata
  # row inside a stratum with few PSUs, e.g. ordinary NHANES item
  # nonresponse: blocker, tests/audit-findings.md B2 /
  # baseline-table-acceptance.md's R2-adjacent finding).
  data_full <- data
  n_strata_dropped <- 0L
  if (!is.null(strata)) {
    keep <- !is.na(data[[strata]])
    n_strata_dropped <- sum(!keep)
    data <- data[keep, , drop = FALSE]
    if (!nrow(data)) stop("MS_EMPTY_DATA: every row has a missing strata value.", call. = FALSE)
    # Canonicalise group order once, reused everywhere (gtsummary's stat_1..k
    # column order, tableone's SMD, the n_unweighted table) so a "group 1" in
    # one artefact is provably the same group as in every other artefact.
    if (!is.factor(data[[strata]])) data[[strata]] <- factor(data[[strata]], levels = sort(unique(data[[strata]])))
    else data[[strata]] <- droplevels(data[[strata]])
    group_labels <- levels(data[[strata]])
    n_groups <- length(group_labels)
    if (n_groups < 2) stop("MS_INVALID_PARAMETER: --strata has fewer than 2 non-missing levels after dropping NA.", call. = FALSE)
  } else {
    group_labels <- character(0)
    n_groups <- 1L
  }
  if (isTRUE(rct)) { smd <- TRUE }
  if (is.null(smd)) smd <- (n_groups >= 2)
  do_test <- (n_groups >= 2) && !isTRUE(rct)

  # ---------------------------------------------------------- classification
  classifications <- .bt_classify_all(data, vars, factor_vars = factor_vars)
  factor_vars_all <- vars[vapply(classifications, function(cv) cv$type %in% c("binary", "categorical", "ordinal"), logical(1))]

  expected_min_by_var <- stats::setNames(rep(NA_real_, length(vars)), vars)
  if (!is.null(strata)) {
    for (v in factor_vars_all) {
      tab <- table(data[[v]], data[[strata]])
      expected_min_by_var[[v]] <- expected_cell_min(tab)
    }
  }

  # ------------------------------------------------------------ survey design
  # build_design() sees `data_full` -- the complete data as it stood BEFORE
  # the strata-NA drop above (still relabeled, never row-filtered) -- per the
  # MUST rule survey_design.R's own header states and this file's own header
  # comment cites. The analysis domain (excluding missing-strata rows, when
  # any were dropped) is reached the only sanctioned way: safe_domain()'s
  # subset(), immediately after. When strata was not given, or was given but
  # had no missing values, the domain IS the full design -- no subsetting
  # needed, and `des` stays the object returned by build_design() itself.
  des <- NULL
  if (survey) {
    .bt_require_pkg("survey")
    des_full <- build_design(data_full, weights = weights, svy_strata = svy_strata,
                              svy_psu = svy_psu, cycle_var = cycle_var)
    des <- if (!is.null(strata) && n_strata_dropped > 0) {
      safe_domain(des_full, expr = sprintf("!is.na(`%s`)", strata),
                  label = sprintf("non-missing %s", strata))
    } else {
      des_full
    }
  }

  # ------------------------------------------------------- gtsummary spec
  n_levels_by_var <- vapply(vars, function(v) length(unique(stats::na.omit(data[[v]]))), integer(1))
  specs <- .bt_build_specs(classifications, exact_vars = exact_vars, n_groups = n_groups,
                            survey = survey, expected_min_by_var = expected_min_by_var,
                            dichotomize = dichotomize, alpha = alpha,
                            n_levels_by_var = n_levels_by_var)
  # value= (which level to show) only needed for dichotomized binary vars, and
  # .bt_build_specs() built the FORMULA already but needs the actual level;
  # fill it in now using the real vector (kept out of .bt_build_specs() so
  # that function does not need the raw data, only classify_variable() output).
  # dichotomized_levels records that level per variable so build_table1()'s
  # caller can state it in the table itself (table1_to_display()) rather than
  # leaving every artifact pointing at another one to find it out (major:
  # tests/audit-findings.md M1 / baseline-table-acceptance.md F-5 -- the
  # footnote said "see test_log.csv", test_log's own note said "see the
  # footnote", and the actual level string appeared in NEITHER).
  dichotomized_levels <- character(0)
  if (length(specs$value)) {
    for (v in names(specs$value)) {
      lvl <- .bt_pick_level(data[[v]])
      specs$value[[v]] <- .bt_mk_formula(v, lvl)
      dichotomized_levels[[v]] <- lvl
      li <- which(specs$log$variable == v)
      if (length(li)) {
        specs$log$notes[li] <- paste0(specs$log$notes[li], sprintf(" | dichotomized: showing level '%s'", lvl))
      }
    }
  }

  # -------------------------------------------------- row/column labels ----
  # --labels: reader-facing row labels, passed straight through to
  # gtsummary's own label= argument (major: tests/audit-findings.md M3 /
  # baseline-table-acceptance.md F-4 -- there was previously no CLI path for
  # a caller to supply one, since run_table1.R reads a plain CSV with no
  # label attribute to carry). Variables with no entry in var_labels keep
  # gtsummary's own default (the raw column name), exactly as before this
  # option existed.
  label_l <- list()
  if (!is.null(var_labels) && length(var_labels)) {
    for (v in intersect(names(var_labels), vars)) {
      label_l[[v]] <- .bt_mk_formula(v, unname(var_labels[[v]]))
    }
  }

  # --------------------------------------------------------------- build tbl
  # gtsummary's type=/statistic=/value=/test= arguments must be UNNAMED lists
  # of formulas (it reads the variable off each formula's LHS itself); handing
  # it the NAMED list .bt_build_specs() builds (named for THIS file's own
  # convenience, e.g. specs$type[["age"]]) makes some internal gtsummary
  # helpers that also call names() on the same object see the variable name
  # twice and misbehave (observed: ".assign_default_values": "the condition
  # has length > 1"). unname() immediately before the gtsummary call keeps
  # the named form everywhere else in this file (it is genuinely useful here,
  # e.g. filling in specs$value[[v]] by name) while handing gtsummary the
  # shape it actually expects.
  # by= accepts a quoted-or-unquoted column name per gtsummary's own
  # documentation, so a bare string is the supported call here (unlike
  # include=, which genuinely wants tidyselect::all_of() for a stored
  # character vector). Passing a variable-held string to by= still triggers
  # gtsummary's own internal deprecated-selection warning either way it is
  # spelled (confirmed on this machine: bare string AND all_of() both warn,
  # just about different internals) -- suppressed at the two call sites below
  # with a comment, rather than chasing an upstream warning this file cannot
  # actually silence by changing its own calling convention.
  by_arg <- strata
  value_arg <- if (length(specs$value)) unname(specs$value) else NULL
  label_arg <- if (length(label_l)) unname(label_l) else NULL
  # missing_stat: gtsummary's own default is "{N_miss}", which under
  # tbl_svysummary() is the WEIGHTED missing count -- the same {n} vs
  # {n_unweighted} defect as the categorical statistic above, just on the
  # Missing row instead of the level rows (blocker: tests/audit-findings.md
  # B1's own reproduction includes this row; baseline-table-acceptance.md
  # F-2 -- a survey table's own Missing row showed a count two orders of
  # magnitude larger than that table's own header N, and disagreed with the
  # SAME run's <prefix>_missing.csv, which was already unweighted).
  # "{N_miss_unweighted}" is the survey-specific token that fixes it.
  missing_stat_arg <- if (survey) "{N_miss_unweighted}" else "{N_miss}"
  if (survey) {
    tbl <- suppressWarnings(gtsummary::tbl_svysummary(
      des, by = by_arg, include = tidyselect::all_of(vars),
      type = unname(specs$type), statistic = unname(specs$statistic),
      value = value_arg, label = label_arg, missing = "ifany",
      missing_text = missing_text, missing_stat = missing_stat_arg))
  } else {
    tbl <- suppressWarnings(gtsummary::tbl_summary(
      data, by = by_arg, include = tidyselect::all_of(vars),
      type = unname(specs$type), statistic = unname(specs$statistic),
      value = value_arg, label = label_arg, missing = "ifany",
      missing_text = missing_text, missing_stat = missing_stat_arg))
  }
  p_failed <- character(0)
  if (do_test && length(specs$test)) {
    # B3: Monte Carlo Fisher for non-2x2 tables, under a fixed seed; the
    # caller's RNG state is restored afterwards.
    test_args_arg <- if (length(specs$test_args)) unname(specs$test_args) else NULL
    if (length(specs$test_args)) {
      had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
      old_seed <- if (had_seed) get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
      on.exit({
        if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
        else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
          rm(".Random.seed", envir = globalenv())
      }, add = TRUE)
      set.seed(.BT_FISHER_MC_SEED)
    }
    tbl <- gtsummary::add_p(tbl, test = unname(specs$test), test.args = test_args_arg,
                            include = tidyselect::all_of(specs$tested_vars))
    # B3: gtsummary turns a test error into an NA p.value plus a console
    # message and carries on. A tested variable with no P must never reach the
    # table as a blank cell: record it (bt$p_failed), mark the cell, note the
    # error in the test log, and let QC BT-03 raise it.
    tb_p <- tbl$table_body
    for (v in specs$tested_vars) {
      pv <- tb_p$p.value[tb_p$variable == v & tb_p$row_type == "label"]
      if (!length(pv) || all(is.na(pv))) {
        card <- tbl$cards$add_p[[v]]
        err <- if (is.data.frame(card) && "error" %in% names(card)) {
          e <- unique(unlist(card$error)); e <- e[!is.na(e) & nzchar(e)]
          if (length(e)) gsub("\\s+", " ", e[1]) else "no P value returned"
        } else "no P value returned"
        p_failed[[v]] <- err
        li <- which(specs$log$variable == v)
        if (length(li)) {
          specs$log$notes[li] <- paste0(specs$log$notes[li],
                                        if (nzchar(specs$log$notes[li])) " | " else "",
                                        sprintf("P value NOT computed: %s", err))
        }
      }
    }
    specs$log$test_name_actual <- vapply(seq_len(nrow(specs$log)), function(i) {
      v <- specs$log$variable[i]
      alias <- specs$log$test_alias_used[i]
      if (is.na(alias)) return(NA_character_)
      is_2x2 <- n_groups == 2 && length(unique(stats::na.omit(data[[v]]))) == 2
      bt_test_name_from_card(tbl$cards$add_p[[v]], alias, is_2x2)
    }, character(1))
    if (!is.null(p_adjust_method)) {
      # add_q() multiplicity-adjusts the p.value column already on the table
      # (gtsummary's own p.adjust() wrapper); this suite's house rule (project
      # brief: "FDR/Bonferroni off by default, raw P always reported alongside
      # the adjusted one when on") is satisfied automatically because add_q()
      # ADDS a q.value column rather than replacing p.value.
      tbl <- gtsummary::add_q(tbl, method = p_adjust_method)
    }
  }
  if (!"test_name_actual" %in% names(specs$log)) specs$log$test_name_actual <- NA_character_
  if (!is.null(strata) && isTRUE(overall)) {
    tbl <- gtsummary::add_overall(tbl)
  }
  if (survey) {
    # P0-baseline-table.md section 3.1: tbl_svysummary()'s default header N is
    # the WEIGHTED population total; overwrite with the unweighted analytic n,
    # the NHANES-house convention this suite standardises on.
    tbl <- gtsummary::modify_header(tbl, gtsummary::all_stat_cols() ~ "**{level}**, N_unwt = {n_unweighted}")
  }

  # ----------------------------------------------------------------- SMD ----
  smd_out <- NULL
  if (isTRUE(smd) && n_groups >= 2) {
    smd_vars <- vars[vapply(classifications, function(cv) cv$type != "constant", logical(1))]
    if (length(smd_vars)) {
      smd_out <- tryCatch(
        .bt_smd(data, smd_vars, strata, factor_vars_all, design = if (survey) des else NULL),
        error = function(e) {
          message(sprintf("baseline-table: SMD computation failed (%s); table1_smd.csv will be omitted.",
                           conditionMessage(e)))
          NULL
        })
    }
  }

  # ------------------------------------------------------------- missing ----
  miss_out <- .bt_missing(data, vars, design = if (survey) des else NULL)

  # ------------------------------------------------------------ unweighted n
  n_unweighted <- if (!is.null(strata)) {
    tab <- table(data[[strata]]); as.integer(tab)[match(group_labels, names(tab))]
  } else integer(0)
  names(n_unweighted) <- group_labels
  n_unweighted <- c(n_unweighted, Overall = nrow(data))

  list(
    table_body = tbl$table_body,
    gts_tbl = tbl,
    group_labels = group_labels,
    n_unweighted = n_unweighted,
    n_strata_dropped = n_strata_dropped,
    smd = smd_out,
    missing = miss_out,
    test_log = specs$log,
    # B3: tested variables whose P could not be computed -> error message.
    p_failed = p_failed,
    design = des,
    dichotomized = dichotomized_levels,
    classifications = classifications,
    # The analysis data.frame exactly as the table saw it (level-relabelled,
    # missing-strata rows dropped, strata a factor in group order). Added for
    # the --trend-test route; nothing in the frozen path reads it.
    analysis_data = data,
    meta = list(n_groups = n_groups, survey = survey, rct = isTRUE(rct),
                dichotomize = isTRUE(dichotomize), overall = isTRUE(overall),
                do_test = do_test, smd = isTRUE(smd), alpha = alpha,
                strata = strata, vars = vars, missing_text = missing_text,
                p_adjust_method = p_adjust_method)
  )
}

# --------------------------------------------------- display data.frame -----

# table1_to_display(): turn build_table1()'s output into the plain,
# already-formatted data.frame render_md_table()/render_docx_table() (the
# GENERIC layer -- effect_table_schema.md's own note says a wide Table 1 does
# not go through format_effect_table_for_display(), which is specific to the
# long EFFECT_TABLE_SCHEMA shape) expect: every column already a display
# string, header text already final. Re-uses format_p()/p_label() from
# render_md.R for the P column so a number never renders two different ways
# in this module's tables vs the rest of the suite (render_md.R must already
# be source()'d by the caller -- this function does not source it itself, to
# avoid re-deciding the source-order contract render_docx.R already
# establishes).
# B3: marker for a P cell whose test failed (explained in the footnote).
.BT_P_FAILED_MARK <- "NC"

table1_to_display <- function(bt, style = "generic", smd_digits = 2, na_string = "--") {
  if (!exists("format_p", mode = "function") || !exists("p_label", mode = "function")) {
    stop("MS_MISSING_DEPENDENCY: table1_to_display() requires render_md.R to be sourced first (for format_p()/p_label()).", call. = FALSE)
  }
  tb <- bt$table_body
  lab_txt <- tb$label
  if (length(bt$dichotomized)) {
    # State the shown level IN THE TABLE ITSELF, on the variable's own
    # "label" row -- "sex" becomes "sex: m" -- rather than leaving every
    # artifact point at another one to find it out (major:
    # tests/audit-findings.md M1 / baseline-table-acceptance.md F-5).
    is_dich_label_row <- tb$row_type == "label" & tb$variable %in% names(bt$dichotomized)
    lab_txt[is_dich_label_row] <- sprintf("%s: %s", lab_txt[is_dich_label_row],
                                           bt$dichotomized[tb$variable[is_dich_label_row]])
  }
  indent <- function(lab, row_type) ifelse(row_type %in% c("level", "missing"), paste0("  ", lab), lab)
  out <- data.frame(Characteristic = indent(lab_txt, tb$row_type), stringsAsFactors = FALSE)

  # Record lineage at each actual display assignment, including overwrites
  # when two generated headers collide. Capture must follow the final frame.
  reader_columns <- c(Characteristic = "reader_label")
  if ("stat_0" %in% names(tb)) {
    n0 <- bt$n_unweighted[["Overall"]]
    hdr <- sprintf("Overall (N = %s)", format(n0, big.mark = ","))
    out[[hdr]] <- ifelse(is.na(tb$stat_0), na_string, tb$stat_0)
    reader_columns[hdr] <- "overall"
  }
  gl <- bt$group_labels
  for (i in seq_along(gl)) {
    col <- sprintf("stat_%d", i)
    if (!col %in% names(tb)) next
    n_g <- bt$n_unweighted[[gl[i]]]
    hdr <- sprintf("%s (%sN = %s)", gl[i], if (isTRUE(bt$meta$survey)) "unweighted " else "", format(n_g, big.mark = ","))
    out[[hdr]] <- ifelse(is.na(tb[[col]]), na_string, tb[[col]])
    reader_columns[hdr] <- paste0("grp_", gl[i])
  }

  if (isTRUE(bt$meta$smd) && !is.null(bt$smd)) {
    smd_by_var <- bt$smd$average
    out[["SMD"]] <- ifelse(tb$row_type == "label" & tb$variable %in% names(smd_by_var),
                            formatC(smd_by_var[tb$variable], format = "f", digits = smd_digits), "")
    reader_columns["SMD"] <- "smd"
  }
  if (isTRUE(bt$meta$do_test) && "p.value" %in% names(tb)) {
    pl <- p_label(style)
    out[[pl$header]] <- ifelse(is.na(tb$p.value), "", format_p(tb$p.value, style = style))
    reader_columns[pl$header] <- "p_value"
    # B3: a tested variable whose test failed gets an explicit marker on its
    # own label row instead of a blank that reads as "not tested".
    if (length(bt$p_failed)) {
      fail_row <- tb$row_type == "label" & tb$variable %in% names(bt$p_failed)
      out[[pl$header]][fail_row] <- .BT_P_FAILED_MARK
    }
    if (!is.null(bt$meta$p_adjust_method) && "q.value" %in% names(tb)) {
      out[[sprintf("%s-adjusted %s", bt$meta$p_adjust_method, pl$header)]] <-
        ifelse(is.na(tb$q.value), "", format_p(tb$q.value, style = style))
      reader_columns[sprintf("%s-adjusted %s", bt$meta$p_adjust_method, pl$header)] <- "p_adjusted"
    }
  }
  # --trend-test (baseline_trend.R): an EXTRA column after every existing P
  # column, never replacing one. NC marks a variable whose trend test errored.
  if (!is.null(bt$trend)) {
    pl_t <- p_label(style)
    tp <- bt$trend$p
    is_lab <- tb$row_type == "label" & tb$variable %in% names(tp)
    cell <- rep("", nrow(tb))
    pv <- unname(tp[tb$variable])
    ok <- is_lab & !is.na(pv)
    cell[ok] <- format_p(pv[ok], style = style)
    cell[is_lab & is.na(pv) & tb$variable %in% names(bt$trend$failed)] <- .BT_P_FAILED_MARK
    out[[sprintf("%s for trend", pl_t$header)]] <- cell
    reader_columns[sprintf("%s for trend", pl_t$header)] <- "p_trend"
  }
  attr(out, "reader_columns") <- unname(reader_columns[names(out)])
  out
}

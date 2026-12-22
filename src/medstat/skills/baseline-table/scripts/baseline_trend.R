# baseline_trend.R -- ordered-group trend tests for baseline-table (--trend-test).
# ASCII only on purpose (see _shared/docs/CONVENTIONS.md rule 2).
#
# What this file adds: an extra "P for trend" column next to the ordinary
# between-group P of a Table 1 whose --strata has >= 3 ORDERED levels
# (--strata-order a,b,c declares the order; it is mandatory, because a trend
# test across levels in alphabetical order is a test nobody asked for).
#
#   binary variable            Cochran-Armitage test, stats::prop.trend.test()
#                              with scores 1..k (the order of --strata-order)
#   continuous variable        Jonckheere-Terpstra test, normal approximation
#                              with the Hollander-Wolfe tie correction
#   categorical, > 2 levels    linear-by-linear association (Mantel-Haenszel
#                              M2 = (N - 1) r^2, 1 df); the category scores are
#                              the positions of the levels in the displayed level
#                              order (numeric order for numeric codes)
#   survey design              svyglm() with the group score as a NUMERIC
#                              predictor (binary: quasibinomial logit; continuous:
#                              gaussian; categorical > 2 levels: gaussian on the
#                              level-position score), P = design-based Wald test
#
# Engine decision: every statistic above is computed here in base R, so the
# P for trend is identical on every platform whether or not DescTools / clinfun /
# coin are installed (the native Windows R of this suite has none of them).
# Installed packages are used as an independent CROSS-CHECK of this file's own
# arithmetic, never as the primary engine:
#   Cochran-Armitage  vs DescTools::CochranArmitageTest
#   Jonckheere-Terpstra  vs DescTools::JonckheereTerpstraTest, else
#                        clinfun::jonckheere.test (both use the variance WITHOUT
#                        the tie correction, so the cross-check is made against
#                        this file's no-tie-correction variant of the same code)
#   linear-by-linear  vs coin::lbl_test, else DescTools::MHChisqTest
# A disagreement beyond 1e-8 in P is surfaced by QC rule BT-26.
#
# Depends on (source before this file): var_typing.R (classify_variable),
# render_md.R (format_p, p_label) -- called at display time only.

.BT_TREND_XTOL <- 1e-8

.bt_trend_na <- function(...) list(stat = NA_real_, p = NA_real_, direction = NA_character_,
                                    note = paste(c(...), collapse = " "))

.bt_direction <- function(slope_sign) {
  if (is.na(slope_sign) || slope_sign == 0) return(NA_character_)
  if (slope_sign > 0) "increasing" else "decreasing"
}

# ------------------------------------------------------ Jonckheere-Terpstra --

# bt_jt_test(): x numeric, g integer group position (larger = later in the
# declared order). JT = sum over group pairs i < j of the Mann-Whitney count
# #(x_j > x_i) + 0.5 #(x_j == x_i); positive z = values rise across the groups.
# Null mean (N^2 - sum n_i^2) / 4; variance by Hollander & Wolfe (1999) sec 6.2
# with the tie terms; tie_correct = FALSE reproduces the no-tie variance that
# DescTools/clinfun use (cross-check only, never reported).
bt_jt_test <- function(x, g, tie_correct = TRUE) {
  ok <- is.finite(x) & !is.na(g)
  x <- as.numeric(x[ok]); g <- as.integer(g[ok])
  lv <- sort(unique(g)); k <- length(lv); N <- length(x)
  if (k < 2L || N < 3L) return(.bt_trend_na("fewer than 2 non-empty groups or fewer than 3 observations."))
  ni <- as.numeric(table(factor(g, levels = lv)))
  JT <- 0
  for (i in seq_len(k - 1L)) {
    s <- sort(x[g == lv[i]])
    for (j in (i + 1L):k) {
      xj <- x[g == lv[j]]
      lo <- findInterval(xj, s, left.open = TRUE)  # #(x_i <  x_j)
      le <- findInterval(xj, s)                    # #(x_i <= x_j)
      JT <- JT + sum((lo + le) / 2)
    }
  }
  EJ <- (N^2 - sum(ni^2)) / 4
  V <- N * (N - 1) * (2 * N + 5) - sum(ni * (ni - 1) * (2 * ni + 5))
  V <- V / 72
  if (isTRUE(tie_correct)) {
    tt <- as.numeric(table(x))
    V <- (N * (N - 1) * (2 * N + 5) - sum(ni * (ni - 1) * (2 * ni + 5)) -
            sum(tt * (tt - 1) * (2 * tt + 5))) / 72 +
      sum(ni * (ni - 1) * (ni - 2)) * sum(tt * (tt - 1) * (tt - 2)) / (36 * N * (N - 1) * (N - 2)) +
      sum(ni * (ni - 1)) * sum(tt * (tt - 1)) / (8 * N * (N - 1))
  }
  if (!is.finite(V) || V <= 0) return(.bt_trend_na("all values are tied; the Jonckheere-Terpstra variance is zero."))
  z <- (JT - EJ) / sqrt(V)
  list(stat = z, p = 2 * stats::pnorm(-abs(z)), direction = .bt_direction(sign(z)),
       JT = JT, mean = EJ, var = V, n = N, note = "")
}

# ------------------------------------------------------- Cochran-Armitage ---

# bt_ca_test(): y logical (event = the displayed level), g integer scores.
bt_ca_test <- function(y, g) {
  ok <- !is.na(y) & !is.na(g)
  y <- as.logical(y[ok]); g <- as.integer(g[ok])
  lv <- sort(unique(g))
  if (length(lv) < 2L) return(.bt_trend_na("fewer than 2 non-empty groups."))
  x <- as.numeric(tapply(y, factor(g, levels = lv), sum))
  n <- as.numeric(tapply(y, factor(g, levels = lv), length))
  if (sum(x) == 0 || sum(x) == sum(n)) return(.bt_trend_na("the variable has no variation (every observation is on one level)."))
  tr <- tryCatch(stats::prop.trend.test(x, n, score = lv), error = function(e) NULL)
  if (is.null(tr)) return(.bt_trend_na("prop.trend.test() failed."))
  ps <- x / n
  sl <- sum(n * (lv - sum(n * lv) / sum(n)) * ps)
  list(stat = as.numeric(tr$statistic), p = as.numeric(tr$p.value), direction = .bt_direction(sign(sl)),
       x = x, n = n, note = "")
}

# ------------------------------------------------- linear-by-linear (M-H) ----

# bt_lbl_test(): v categorical (factor or character/numeric), g integer scores.
# Row scores = group position, column scores = position of the category in
# levels(factor(v)) (a factor keeps its own order; numeric codes sort
# numerically; character sorts alphabetically). M2 = (N - 1) r^2 on 1 df.
bt_lbl_test <- function(v, g) {
  ok <- !is.na(v) & !is.na(g)
  v <- if (is.factor(v)) droplevels(v[ok]) else factor(v[ok])
  g <- as.integer(g[ok])
  N <- length(v)
  if (nlevels(v) < 2L || length(unique(g)) < 2L || N < 3L)
    return(.bt_trend_na("fewer than 2 non-empty groups or categories."))
  cs <- as.integer(v)
  r <- suppressWarnings(stats::cor(g, cs))
  if (!is.finite(r)) return(.bt_trend_na("zero variance in the group or category scores."))
  M2 <- (N - 1) * r^2
  list(stat = M2, p = stats::pchisq(M2, df = 1, lower.tail = FALSE), direction = .bt_direction(sign(r)),
       r = r, n = N, cat_levels = levels(v), note = "")
}

# --------------------------------------------------------- cross-checks -----

# .bt_trend_xcheck(): independent re-computation by an installed package.
# Returns list(engine, p, ok) or NULL when no package is installed.
.bt_trend_xcheck <- function(kind, own, x = NULL, g = NULL, y = NULL, v = NULL) {
  has <- function(pkg) requireNamespace(pkg, quietly = TRUE)
  res <- NULL
  if (kind == "ca" && has("DescTools")) {
    ok <- !is.na(y) & !is.na(g)
    y <- y[ok]; g <- g[ok]
    ev <- as.numeric(tapply(y, factor(g), sum)); nn <- as.numeric(tapply(y, factor(g), length))
    p <- tryCatch(suppressWarnings(DescTools::CochranArmitageTest(as.table(cbind(ev, nn - ev)))$p.value),
                  error = function(e) NA_real_)
    res <- list(engine = "DescTools::CochranArmitageTest", p = as.numeric(p), ref = own$p)
  } else if (kind == "jt") {
    nt <- bt_jt_test(x, g, tie_correct = FALSE)$p
    if (has("DescTools")) {
      ok <- is.finite(x) & !is.na(g)
      p <- tryCatch(suppressWarnings(DescTools::JonckheereTerpstraTest(x[ok], g[ok], exact = FALSE)$p.value),
                    error = function(e) NA_real_)
      res <- list(engine = "DescTools::JonckheereTerpstraTest", p = as.numeric(p), ref = nt)
    } else if (has("clinfun")) {
      ok <- is.finite(x) & !is.na(g)
      p <- tryCatch(suppressWarnings(clinfun::jonckheere.test(x[ok], g[ok])$p.value), error = function(e) NA_real_)
      res <- list(engine = "clinfun::jonckheere.test", p = as.numeric(p), ref = nt)
    }
  } else if (kind == "lbl") {
    ok <- !is.na(v) & !is.na(g)
    vv <- if (is.factor(v)) droplevels(v[ok]) else factor(v[ok])
    tab <- as.table(table(factor(g[ok]), vv))
    if (has("coin")) {
      p <- tryCatch(as.numeric(coin::pvalue(coin::lbl_test(tab))), error = function(e) NA_real_)
      res <- list(engine = "coin::lbl_test", p = p, ref = own$p)
    } else if (has("DescTools")) {
      p <- tryCatch(as.numeric(DescTools::MHChisqTest(unclass(tab))$p.value), error = function(e) NA_real_)
      res <- list(engine = "DescTools::MHChisqTest", p = p, ref = own$p)
    }
  }
  if (is.null(res)) return(NULL)
  res$ok <- is.finite(res$p) && is.finite(res$ref) &&
    abs(res$p - res$ref) <= .BT_TREND_XTOL + 1e-6 * max(res$p, res$ref)
  res
}

# ------------------------------------------------------ survey (Wald) -------

# .bt_trend_survey(): design-based P for trend. `des` is the survey design the
# table used; `score` and `y` are added as design columns with update() so the
# fit sees exactly the design the table sees. Wald F test of the score term
# (survey::regTermTest), design degrees of freedom.
.bt_trend_survey <- function(des, strata, strata_order, var, kind, lvl = NULL, cat_levels = NULL) {
  gv <- as.character(des$variables[[strata]])
  sc <- match(gv, strata_order)
  xv <- des$variables[[var]]
  y <- switch(kind,
    binary = as.numeric(as.character(xv) == lvl) * ifelse(is.na(xv), NA_real_, 1),
    continuous = as.numeric(xv),
    categorical = match(as.character(xv), cat_levels))
  d2 <- stats::update(des, .bt_score = sc, .bt_y = y)
  fam <- if (kind == "binary") stats::quasibinomial() else stats::gaussian()
  fit <- survey::svyglm(.bt_y ~ .bt_score, design = d2, family = fam)
  rt <- survey::regTermTest(fit, ~.bt_score, method = "Wald")
  b <- unname(stats::coef(fit)[".bt_score"])
  list(stat = as.numeric(rt$Ftest[1]), p = as.numeric(rt$p), direction = .bt_direction(sign(b)),
       beta = b, note = "")
}

# ------------------------------------------------------------ the driver ----

# bt_trend_run(): one row per tested variable.
#   bt            build_table1() result (classifications, design, meta, analysis_data)
#   strata_order  character vector, the declared group order (positions = scores)
# Returns list(table = data.frame, order, survey, p = named numeric of P by
# variable, failed = named character of variables with no P).
bt_trend_run <- function(bt, strata_order) {
  meta <- bt$meta; strata <- meta$strata; vars <- meta$vars
  survey <- isTRUE(meta$survey)
  dat <- bt$analysis_data
  g_all <- match(as.character(dat[[strata]]), strata_order)
  rows <- vector("list", length(vars))
  for (i in seq_along(vars)) {
    v <- vars[i]; cv <- bt$classifications[[v]]
    row <- data.frame(variable = v, var_type = cv$type, trend_kind = NA_character_,
                      trend_test = NA_character_, trend_stat = NA_real_,
                      trend_p = NA_real_, trend_direction = NA_character_, trend_n = NA_integer_,
                      trend_scores = NA_character_, trend_xcheck = NA_character_, trend_xcheck_ok = NA,
                      trend_failed = FALSE, trend_note = "", stringsAsFactors = FALSE)
    if (identical(cv$type, "constant")) {
      row$trend_note <- "constant variable: no trend test."
      rows[[i]] <- row; next
    }
    x <- dat[[v]]
    kind <- if (cv$type == "continuous") "continuous" else if (cv$type == "binary" ||
              (cv$type %in% c("categorical", "ordinal") && length(unique(stats::na.omit(x))) == 2L)) "binary" else "categorical"
    lvl <- NULL; cat_levels <- NULL
    if (kind == "binary") lvl <- .bt_pick_level(x)
    if (kind == "categorical") {
      xc <- x[!is.na(x)]
      cat_levels <- if (is.factor(x)) levels(droplevels(x)) else levels(factor(xc))
    }
    row$trend_kind <- kind
    row$trend_scores <- sprintf("1..%d (%s)", length(strata_order), paste(strata_order, collapse = " < "))
    out <- tryCatch({
      if (survey) {
        r <- .bt_trend_survey(bt$design, strata, strata_order, v, kind, lvl = lvl, cat_levels = cat_levels)
        r$test <- switch(kind,
          binary = "Design-based Wald test for trend (survey-weighted logistic regression on the group score)",
          continuous = "Design-based Wald test for trend (survey-weighted linear regression on the group score)",
          categorical = "Design-based Wald test for trend (survey-weighted linear regression of the level-position score on the group score)")
        r$n <- sum(!is.na(x) & !is.na(g_all)); r$xc <- NULL
        r
      } else if (kind == "binary") {
        yb <- as.character(x) == lvl; yb[is.na(x)] <- NA
        r <- bt_ca_test(yb, g_all); r$test <- "Cochran-Armitage test for trend"
        r$n <- sum(!is.na(yb) & !is.na(g_all))
        r$xc <- .bt_trend_xcheck("ca", r, g = g_all, y = yb)
        r
      } else if (kind == "continuous") {
        xn <- as.numeric(x)
        r <- bt_jt_test(xn, g_all); r$test <- "Jonckheere-Terpstra test for trend"
        r$n <- sum(is.finite(xn) & !is.na(g_all))
        r$xc <- .bt_trend_xcheck("jt", r, x = xn, g = g_all)
        r
      } else {
        r <- bt_lbl_test(x, g_all); r$test <- "Linear-by-linear association test"
        r$n <- sum(!is.na(x) & !is.na(g_all))
        r$xc <- .bt_trend_xcheck("lbl", r, g = g_all, v = x)
        r
      }
    }, error = function(e) {
      list(stat = NA_real_, p = NA_real_, direction = NA_character_, test = NA_character_,
           n = NA_integer_, xc = NULL, note = paste("trend test failed:", gsub("\\s+", " ", conditionMessage(e))))
    })
    row$trend_test <- out$test %||% NA_character_
    row$trend_stat <- out$stat; row$trend_p <- out$p
    row$trend_direction <- out$direction %||% NA_character_
    row$trend_n <- as.integer(out$n %||% NA_integer_)
    note <- out$note %||% ""
    if (kind == "categorical") {
      note <- trimws(paste(note, sprintf("scores for the categories: positions in the level order (%s).",
                                         paste(cat_levels, collapse = " < "))))
    }
    if (is.na(out$p)) {
      row$trend_failed <- TRUE
      if (!nzchar(note)) note <- "no P for trend could be computed."
    }
    if (!is.null(out$xc)) {
      row$trend_xcheck <- sprintf("%s P = %s", out$xc$engine, format(signif(out$xc$p, 6)))
      row$trend_xcheck_ok <- isTRUE(out$xc$ok)
    }
    row$trend_note <- note
    rows[[i]] <- row
  }
  tab <- do.call(rbind, rows)
  p <- stats::setNames(tab$trend_p, tab$variable)
  failed <- tab$variable[tab$trend_failed]
  list(table = tab, order = strata_order, survey = survey, p = p,
       failed = stats::setNames(tab$trend_note[tab$trend_failed], failed))
}

# ----------------------------------------------------------- prose pieces ---

bt_trend_footnote <- function(tr, p_header = "P") {
  tt <- tr$table
  order_txt <- paste(tr$order, collapse = " < ")
  if (isTRUE(tr$survey)) {
    s <- sprintf("%s for trend is the design-based Wald test of the group score (1 to %d, in the order %s) entered as a numeric predictor in a survey-weighted regression of the variable on that score (logistic for binary variables, linear for continuous variables%s); it is two-sided and is not adjusted for multiple comparisons.",
                 p_header, length(tr$order), order_txt,
                 if (any(tt$trend_kind %in% "categorical" & !is.na(tt$trend_test))) "; for categorical variables with more than two levels, a linear regression of the level-position score" else "")
    return(s)
  }
  parts <- character(0)
  used <- unique(stats::na.omit(tt$trend_test))
  if ("Cochran-Armitage test for trend" %in% used) parts <- c(parts, "the Cochran-Armitage test for binary variables")
  if ("Jonckheere-Terpstra test for trend" %in% used) parts <- c(parts, "the Jonckheere-Terpstra test (normal approximation with tie correction) for continuous variables")
  if ("Linear-by-linear association test" %in% used) parts <- c(parts, "the linear-by-linear association test for categorical variables with more than two levels (level-position scores)")
  sprintf("%s for trend is a two-sided test across the ordered groups (%s; scores 1 to %d): %s; it is not adjusted for multiple comparisons. A significant ordinary P together with a non-significant P for trend indicates a non-monotone pattern.",
          p_header, order_txt, length(tr$order), if (length(parts)) oxford(parts) else "no test could be computed")
}

bt_trend_methods_sentence <- function(tr) {
  tt <- tr$table
  order_txt <- paste(tr$order, collapse = " < ")
  if (isTRUE(tr$survey)) {
    return(sprintf("Because the groups (%s) are ordered, a P for trend was computed as the design-based Wald test of the group score (1 to %d) entered as a numeric predictor in a survey-weighted logistic regression (binary variables) or linear regression (continuous variables and level-position scores of categorical variables).",
                   order_txt, length(tr$order)))
  }
  parts <- character(0)
  used <- unique(stats::na.omit(tt$trend_test))
  if ("Cochran-Armitage test for trend" %in% used) parts <- c(parts, "the Cochran-Armitage test for binary variables")
  if ("Jonckheere-Terpstra test for trend" %in% used) parts <- c(parts, "the Jonckheere-Terpstra test with tie correction for continuous variables")
  if ("Linear-by-linear association test" %in% used) parts <- c(parts, "the linear-by-linear association test with level-position scores for categorical variables with more than two levels")
  sprintf("Because the groups (%s) are ordered, a P for trend across them (scores 1 to %d) was computed with %s.",
          order_txt, length(tr$order), if (length(parts)) oxford(parts) else "no applicable test")
}

# ------------------------------------------------------------ QC rule ------

# BT-26 (medium, advisory): trend-run disclosures.
#   (a) a categorical (nominal) variable got a linear-by-linear test with
#       positional scores -- meaningful only if the level order is a real scale;
#   (b) a P for trend could not be computed;
#   (c) an installed package disagrees with this file's own arithmetic;
#   (d) the ordinary omnibus P is < alpha but the P for trend is not: the
#       pattern is not monotone, so it must not be described as a trend.
bt_qc_trend <- function(tr, bt, alpha = 0.05, prefix = "table1") {
  tt <- tr$table
  lst <- function(x) if (length(x) <= 6) paste(x, collapse = ", ") else sprintf("%s (+%d more)", paste(x[1:6], collapse = ", "), length(x) - 6)
  nominal <- tt$variable[tt$var_type %in% "categorical" & tt$trend_kind %in% "categorical" & !is.na(tt$trend_p)]
  failed <- names(tr$failed)
  disagree <- tt$variable[!is.na(tt$trend_xcheck_ok) & !tt$trend_xcheck_ok]
  omni <- integer(0)
  tb <- bt$table_body
  if (!is.null(tb) && "p.value" %in% names(tb)) {
    pv <- stats::setNames(tb$p.value[tb$row_type == "label"], tb$variable[tb$row_type == "label"])
    for (v in tt$variable) {
      po <- pv[v]; pt <- tr$p[v]
      if (length(po) == 1 && !is.na(po) && !is.na(pt) && po < alpha && pt >= alpha) omni <- c(omni, v)
    }
    omni <- unlist(omni)
  }
  msg <- c(
    if (length(nominal)) sprintf("Categorical variable(s) with more than two levels (%s) were tested by linear-by-linear association with the POSITION of each level as its score; that P for trend is meaningful only if the level order is a genuine ordinal scale (the order used is in %s_test_log.csv, column trend_note). Declare the variable ordinal or drop the trend test for it if it is nominal.", lst(nominal), prefix),
    if (length(failed)) sprintf("No P for trend could be computed for %s (see %s_test_log.csv, column trend_note); the cell is marked NC in the table.", lst(failed), prefix),
    if (length(disagree)) sprintf("The P for trend of %s differs from an installed reference implementation by more than %g (columns trend_xcheck/trend_xcheck_ok in %s_test_log.csv); do not report it until the discrepancy is resolved.", lst(disagree), .BT_TREND_XTOL, prefix),
    if (length(omni)) sprintf("%s ha%s an ordinary between-group P below %g but a P for trend that is not: the differences across the groups are not monotone, so they must not be described as a trend or dose-response.", lst(omni), if (length(omni) == 1) "s" else "ve", alpha))
  trig <- length(msg) > 0
  data.frame(id = "BT-26", severity = "medium", triggered = trig, blocking = FALSE,
             message = if (trig) paste(msg, collapse = " ") else
               "Not triggered: every P for trend was computed, no nominal categorical variable received a positional-score test, no reference implementation disagreed, and no variable is significant on the omnibus P while its trend P is not.",
             stringsAsFactors = FALSE)
}

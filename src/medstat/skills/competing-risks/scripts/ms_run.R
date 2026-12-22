# ms_run.R -- the --multistate driver. ASCII only on purpose
# (_shared/docs/CONVENTIONS.md rule 2).
#
# run_cmprsk.R hands control to ms_main() BEFORE it validates any of the
# competing-risks-only required flags, so a --multistate command line shares
# nothing with the legacy path except the argument parser, the _shared layer
# and cr_core.R's small helpers. That separation is deliberate and is what the
# byte-level legacy regression in tests/run_smoke_test.R checks.

MS_USAGE <- "
Multistate models (medstat / competing-risks skill, --multistate mode)

  Rscript run_cmprsk.R --multistate --data d.csv --ms-id id \\
    --ms-tstart Tstart --ms-tstop Tstop --ms-status status --ms-from from --ms-to to \\
    --ms-clock forward --ms-timepoints 1,3,5 --outdir out/

Competing risks is the DEGENERATE case of this model (one transient state,
several absorbing states, no return). Drop --multistate to get the
cause-specific / Fine-Gray half of this same module.

Required
  --multistate             enter multistate mode
  --data PATH              CSV or .rds
  --ms-id NAME             participant identifier column
  --ms-clock forward|reset REQUIRED, no default. 'forward' = clock-forward
                           (Markov, hazards indexed by time since entry);
                           'reset' = clock-reset (semi-Markov, hazards indexed
                           by time in the current state). The corpus leaves
                           this undeclared in 20/28 papers; this module refuses
                           to guess because it is the model's main assumption.
  --ms-timepoints t1,t2    times at which state occupation probabilities are
                           reported

Input shape (give ONE group; the engine router reads the shape from it)
  (a) mstate long form   --ms-tstart --ms-tstop --ms-status --ms-from --ms-to
  (b) counting process   --ms-tstart --ms-tstop --ms-event --ms-istate
                         [--ms-censor-label '(censored)']
  (c) panel / snapshots  --ms-time --ms-state

Model
  --engine auto|mstate|msm|flexsurv|survival
                           default 'auto': exact transition times -> mstate,
                           panel data -> msm, clock-reset -> flexsurv. The
                           routing decision and its reason are printed.
  --ms-covariates a,b,c    transition-specific hazard-ratio covariates
  --exposure NAME          which covariate the table footnote names as the
                           covariate of primary interest (optional)
  --ms-states 'A,B,C,Death'  state order (severity ascending, absorbing last);
                           also the default stacking order for the figure
  --ms-group NAME          a grouping column; occupation probabilities and
                           length of stay are estimated separately per group
  --ms-horizon H           restriction horizon for length of stay
                           (default max(--ms-timepoints))
  --ms-time-units TEXT     e.g. years, months (label only)
  --ms-dist NAME           flexsurv distribution (default weibull)
  --ms-qmatrix '0,.25;.1,0'  msm initial intensity matrix, rows ';'-separated
  --ms-deathexact STATE    msm: state whose entry time is known exactly
  --ms-sim-m N             flexsurv clock-reset simulation size (default 1000)
  --ms-exclude-reason TEXT why the transitions absent from the model were left
                           out (G-2 requires the reason in Methods)
  --ms-sparse-threshold N  transitions with fewer events than this are flagged
                           by G-3 (default 10)
  --test-markov            run markovMSM::AUC.test (typed refusal with an
                           install pointer when markovMSM is absent)
  --ms-cohort-simulation   refused: cost-effectiveness / decision-analytic
                           Markov cohort simulation is out of scope (G-10)

Tables and text
  --hr-display table|forest|both   default 'table' (the wide T-2 layout)
  --los / --no-los         expected length of stay table; default ON
  --los-caliber full|alive default 'full' (time after absorption accrues to
                           the absorbing state, so the times sum to the
                           horizon); 'alive' stops the clock at absorption
  --los-boot N             subject-level bootstrap resamples for the length-of-
                           stay confidence intervals (there is no closed-form
                           variance for this estimand). Default 200, or 50 for
                           --engine flexsurv, whose refits are the slowest;
                           0 turns the intervals off and the footnote says so
  --effect-phrasing narrative|juxtaposed   default 'narrative'
  --ci-sep dash|to|comma   confidence-interval separator, default 'dash'

Figures
  --reverse-style arrow|dashed     how a backward transition is drawn (default
                           'arrow'; 'dashed' separates progression from recovery)
  --arrow-counts / --no-arrow-counts   transition counts on the arrows,
                           default ON
  --arrow-rates            also write the rate per 1000 person-time units on
                           the arrows (default off)
  --state-colors ['A=#hex;B=#hex']  colour-code the state boxes
  --occprob-style stacked|lines|contrast   default 'stacked'
  --stack-layout stacked|mirrored  facet arrangement for two groups
  --stack-order 'Death,B,A'        bottom-to-top band order
  --swimmer                patient-trajectory swimmer plot (default off)
  --sankey                 Sankey/alluvial start-to-end flow plot (default off)

Output
  --outdir PATH  (default ./ms_output)  --prefix TEXT  --seed N  --labels / --labels-file  --force
"

ms_bool_flag <- function(opt, on, off, default) {
  if (!is.null(opt[[off]])) return(FALSE)
  if (!is.null(opt[[on]])) return(TRUE)
  default
}

ms_choice <- function(opt, key, allowed, default) {
  v <- opt[[key]] %||% default
  if (!v %in% allowed) .ms_stop("MS_INVALID_PARAMETER",
    sprintf("--%s must be one of %s (got '%s').", key, paste(allowed, collapse = ", "), v))
  v
}

ms_parse_matrix <- function(s, n) {
  rows <- trimws(strsplit(s, ";", fixed = TRUE)[[1]])
  rows <- rows[nzchar(rows)]
  m <- do.call(rbind, lapply(rows, function(r) as.numeric(trimws(strsplit(r, ",", fixed = TRUE)[[1]]))))
  if (nrow(m) != n || ncol(m) != n) .ms_stop("MS_INVALID_PARAMETER",
    sprintf("--ms-qmatrix must be a %dx%d matrix (rows separated by ';'), got %dx%d.", n, n, nrow(m), ncol(m)))
  m
}

ms_subset <- function(msd, ids) {
  out <- msd
  if (!is.null(msd$panel)) out$panel <- msd$panel[msd$panel$id %in% ids, , drop = FALSE]
  if (!is.null(msd$long)) out$long <- msd$long[msd$long$id %in% ids, , drop = FALSE]
  if (!is.null(msd$cp)) out$cp <- msd$cp[msd$cp$id %in% ids, , drop = FALSE]
  out$n_subjects <- length(ids)
  out
}

# ms_los_bootstrap(): PACK W1 M-6's "CIs of all these estimands [were obtained
# by] bootstrapping", implemented as the subject-level bootstrap that phrase
# names. Every replicate draws ONE set of subjects and refits every group from
# that same draw, so the between-group DIFFERENCE column gets an interval that
# respects the shared resample rather than being reconstructed from two
# independent ones.
#
# A replicate that cannot be refitted (a draw that loses a transition
# altogether) is dropped, not retried, and the number that survived is reported
# in the footnote -- a bootstrap that silently ran at a smaller n than it claims
# is exactly the kind of number this suite refuses to print.
ms_los_bootstrap <- function(msd, group_ids, run_engine, los_of, B, seed) {
  gnames <- names(group_ids)
  all_ids <- unique(unlist(group_ids, use.names = FALSE))
  n <- length(all_ids)
  gof <- lapply(group_ids, function(v) all_ids %in% v)
  draws <- list(); ok <- 0L
  set.seed(seed + 1L)
  for (b in seq_len(B)) {
    pick <- sample.int(n, n, replace = TRUE)
    rep_ok <- TRUE
    one <- list()
    for (g in gnames) {
      ids_g <- all_ids[pick[gof[[g]][pick]]]
      if (length(ids_g) < 2) { rep_ok <- FALSE; break }
      f <- tryCatch(suppressWarnings(run_engine(ms_resample(msd, ids_g), character(0),
                                                want_ci = FALSE, grid_n = 40)),
                    error = function(e) NULL)
      if (is.null(f) || is.null(f$occ_curve) || !nrow(f$occ_curve)) { rep_ok <- FALSE; break }
      l <- tryCatch(los_of(f$occ_curve, g), error = function(e) NULL)
      if (is.null(l) || !nrow(l) || anyNA(l$los)) { rep_ok <- FALSE; break }
      one[[g]] <- stats::setNames(l$los, l$state)
    }
    if (!rep_ok) next
    ok <- ok + 1L
    draws[[ok]] <- one
  }
  if (!ok) return(list(ok = 0L, ci = NULL, diff = NULL))
  qci <- function(v) {
    v <- v[is.finite(v)]
    if (length(v) < 2) return(c(NA_real_, NA_real_))
    stats::quantile(v, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
  }
  at <- function(v, s) if (!is.null(v) && s %in% names(v)) as.numeric(v[[s]]) else NA_real_
  ci <- list()
  for (g in gnames) {
    sts <- unique(unlist(lapply(draws, function(d) names(d[[g]])), use.names = FALSE))
    if (!length(sts)) next
    m <- vapply(sts, function(s) qci(vapply(draws, function(d) at(d[[g]], s), numeric(1))), numeric(2))
    ci[[g]] <- data.frame(state = sts, ci_low = m[1, ], ci_high = m[2, ], stringsAsFactors = FALSE)
  }
  diff <- NULL
  if (length(gnames) == 2) {
    sts <- unique(unlist(lapply(draws, function(d) names(d[[gnames[1]]])), use.names = FALSE))
    if (length(sts)) {
      m <- vapply(sts, function(s) qci(vapply(draws, function(d)
        at(d[[gnames[1]]], s) - at(d[[gnames[2]]], s), numeric(1))), numeric(2))
      diff <- data.frame(state = sts, ci_low = m[1, ], ci_high = m[2, ], stringsAsFactors = FALSE)
    }
  }
  list(ok = ok, ci = ci, diff = diff)
}

ms_make_outdirs <- function(outdir) {
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  for (sub in c("tables", "figures", "draft", "qc", "provenance")) {
    dir.create(file.path(outdir, sub), showWarnings = FALSE, recursive = TRUE)
  }
  invisible(outdir)
}

ms_person_time <- function(msd) {
  if (msd$shape == "panel") {
    p <- msd$panel
    out <- stats::setNames(rep(0, length(msd$states)), msd$states)
    for (ix in split(seq_len(nrow(p)), p$id)) {
      b <- p[ix, , drop = FALSE]; b <- b[order(b$time), , drop = FALSE]
      if (nrow(b) < 2) next
      d <- diff(b$time)
      for (i in seq_along(d)) out[b$state[i]] <- out[b$state[i]] + d[i]
    }
    return(as.list(out))
  }
  cp <- msd$cp
  out <- stats::setNames(rep(0, length(msd$states)), msd$states)
  agg <- tapply(cp$tstop - cp$tstart, cp$istate, sum)
  for (k in names(agg)) out[msd$states[as.integer(k)]] <- agg[[k]]
  as.list(out)
}

# =========================================================================
ms_main <- function(opt, here) {
  if (!is.null(opt[["help"]])) { cat(MS_USAGE); return(invisible(0)) }
  if (!is.null(opt[["spec"]])) .ms_stop("MS_INVALID_PARAMETER",
    "--spec is a legacy (competing-risks) input only; pass the --ms-* flags directly in --multistate mode.")
  if (!is.null(opt[["ms-cohort-simulation"]])) .ms_stop("MS_MS_OUT_OF_SCOPE", paste(
    "cost-effectiveness / decision-analytic Markov COHORT SIMULATION is out of scope for this module (G-10).",
    "This engine fits multistate models to participant-level follow-up data; cycling a transition-probability",
    "matrix over a hypothetical cohort to compute costs and QALYs is a health-economic modelling exercise",
    "and belongs in a dedicated tool."))

  msg <- function(...) cat(sprintf(...), "\n", sep = "")
  if (is.null(opt[["data"]])) { cat(MS_USAGE); .ms_stop("MS_INVALID_PARAMETER", "--data is required.") }
  if (!file.exists(opt[["data"]])) .cr_stop("MS_FILE_NOT_FOUND", opt[["data"]])
  clock <- opt[["ms-clock"]]
  if (is.null(clock)) .ms_stop("MS_MS_MISSING_CLOCK", paste(
    "--ms-clock is required and has no default: declare 'forward' (clock-forward / Markov: hazards indexed",
    "by time since study entry) or 'reset' (clock-reset / semi-Markov: hazards indexed by time spent in the",
    "current state). This is the model's main assumption and 20 of the 28 papers in this module's exemplar",
    "corpus leave it undeclared -- the engine will not guess it."))
  if (!clock %in% c("forward", "reset")) .ms_stop("MS_INVALID_PARAMETER", "--ms-clock must be 'forward' or 'reset'.")
  times <- suppressWarnings(as.numeric(csv_list(opt[["ms-timepoints"]] %||% opt[["timepoints"]])))
  if (!length(times) || anyNA(times)) .ms_stop("MS_INVALID_PARAMETER",
    "--ms-timepoints must be at least one comma-separated number.")
  times <- sort(unique(times))

  outdir <- opt[["outdir"]] %||% "ms_output"
  # The output skeleton is NOT created here. It used to be, and an error
  # anywhere in reading/routing/fitting then left behind an outdir containing
  # five empty subdirectories and nothing else -- the visible half of R-1's
  # --test-markov crash. Nothing is written before step [7/9], so the skeleton
  # is created there, immediately before the first file. See ms_make_outdirs().
  prefix <- opt[["prefix"]] %||% "ms"
  seed <- as.integer(opt[["seed"]] %||% 20250814)
  set.seed(seed)
  force <- !is.null(opt[["force"]])

  var_labels <- NULL
  if (!is.null(opt[["labels"]]) && !is.null(opt[["labels-file"]])) {
    .cr_stop("MS_INVALID_PARAMETER", "pass either --labels or --labels-file, not both.")
  }
  if (!is.null(opt[["labels"]])) var_labels <- parse_kv_list(opt[["labels"]], pair_sep = ";")
  else if (!is.null(opt[["labels-file"]])) {
    lf <- utils::read.csv(opt[["labels-file"]], stringsAsFactors = FALSE)
    if (!all(c("variable", "label") %in% names(lf))) {
      .cr_stop("MS_INVALID_PARAMETER", "--labels-file must have columns 'variable,label'.")
    }
    var_labels <- stats::setNames(as.character(lf$label), lf$variable)
  }

  dat <- if (grepl("\\.rds$", opt[["data"]], ignore.case = TRUE)) readRDS(opt[["data"]]) else
    utils::read.csv(opt[["data"]], stringsAsFactors = FALSE, check.names = TRUE, na.strings = c("NA", ""))
  if (!nrow(dat)) .cr_stop("MS_EMPTY_DATA", "the input file has no rows.")

  cols <- list(id = opt[["ms-id"]], tstart = opt[["ms-tstart"]], tstop = opt[["ms-tstop"]],
               status = opt[["ms-status"]], from = opt[["ms-from"]], to = opt[["ms-to"]],
               event = opt[["ms-event"]], istate = opt[["ms-istate"]], time = opt[["ms-time"]],
               state = opt[["ms-state"]], censor_label = opt[["ms-censor-label"]])
  state_order <- csv_list(opt[["ms-states"]])
  msg("[1/9] reading the multistate input")
  msd <- ms_read(dat, cols, state_order)
  msg("      shape=%s  states=%d (%s)  permitted transitions=%d  participants=%s",
      msd$shape, length(msd$states), paste(msd$states, collapse = ", "), msd$n_trans,
      ms_fmt_count(msd$n_subjects))

  covars <- csv_list(opt[["ms-covariates"]])
  group_var <- opt[["ms-group"]]
  subj_cov <- ms_subject_covars(dat, cols$id, c(covars, group_var))
  exposure <- opt[["exposure"]]
  # W-3's juxtaposed sentence names the contrast ("{Var} {level} vs {ref}"), so
  # the reference level has to travel with the effect rows (R-7). Same rule the
  # T-2 table uses for its "Reference" row: the first level of factor(x).
  ref_levels <- list()
  for (cv in covars) {
    x <- if (!is.null(subj_cov) && cv %in% names(subj_cov)) subj_cov[[cv]] else NULL
    if (!is.null(x) && (is.factor(x) || is.character(x) || is.logical(x))) {
      ref_levels[[cv]] <- levels(factor(x))[1]
    }
  }

  msg("[2/9] routing the engine (PACK V-2: routing is by data shape, not by preference)")
  rt <- ms_route_engine(msd, opt[["engine"]], clock)
  msg("      engine=%s -- %s", rt$engine, rt$reason)

  qmatrix0 <- if (!is.null(opt[["ms-qmatrix"]])) ms_parse_matrix(opt[["ms-qmatrix"]], length(msd$states)) else NULL
  if (!is.null(qmatrix0)) {
    # An explicit initial intensity matrix DEFINES the model's permitted
    # transitions; anything observed outside it becomes an excluded transition
    # for guard G-2 rather than silently entering the model.
    msd$tmat <- ms_tmat_from_q(qmatrix0, msd$states)
    msd$absorbing <- msd$states[apply(msd$tmat, 1, function(r) all(is.na(r)))]
    msd$transient <- setdiff(msd$states, msd$absorbing)
    msd$n_trans <- sum(!is.na(msd$tmat))
    if (!is.null(msd$cp)) msd$long <- ms_cp_to_long(msd$cp, msd$tmat, msd$states)
    msg("      --ms-qmatrix given: the model's permitted transitions are its non-zero entries (%d).",
        msd$n_trans)
  }

  msg("[3/9] transition counts (T-1) and structural self-checks")
  tc <- ms_transition_counts(msd)
  excluded <- ms_excluded_transitions(msd, tc)
  simult <- ms_simultaneous_transitions(msd)
  gaps <- ms_followup_gaps(msd)
  if (!tc$identity_ok) .ms_stop("MS_MS_IDENTITY", "the transition-count table's row identity failed (G-9).")

  horizon <- as.numeric(opt[["ms-horizon"]] %||% max(times))
  time_units <- opt[["ms-time-units"]] %||% ""
  dist <- opt[["ms-dist"]] %||% "weibull"
  sim_m <- as.integer(opt[["ms-sim-m"]] %||% 1000)
  qmatrix <- qmatrix0
  deathexact <- if (!is.null(opt[["ms-deathexact"]])) {
    d <- opt[["ms-deathexact"]]
    k <- match(d, msd$states)
    if (is.na(k)) suppressWarnings(as.integer(d)) else k
  } else NULL

  # cv: the covariate set for THIS fit. The whole-cohort fit carries
  # --ms-covariates (that is where the transition-specific hazard ratios come
  # from); a per-group fit carries none, because the group-specific occupation
  # probability is the non-parametric within-group estimate, and re-entering a
  # covariate that is constant inside the group (the usual case -- --ms-group
  # is normally also listed in --ms-covariates) makes the model rank-deficient.
  # want_ci = FALSE inside the length-of-stay bootstrap: a replicate only needs
  # the occupation curve to integrate, and re-running msm's / flexsurv's
  # simulation-based interval routine inside every replicate would cost two
  # orders of magnitude more for numbers that are then thrown away.
  run_engine <- function(sub_msd, cv = covars, want_ci = TRUE, grid_n = NULL) {
    switch(rt$engine,
      mstate   = ms_fit_mstate(sub_msd, cv, subj_cov, times, horizon, clock),
      survival = ms_fit_survival(sub_msd, cv, subj_cov, times, horizon, clock),
      msm      = ms_fit_msm(sub_msd, cv, subj_cov, times, horizon, clock, qmatrix, deathexact,
                            grid_n = grid_n %||% 100, want_ci = want_ci),
      flexsurv = ms_fit_flexsurv(sub_msd, cv, subj_cov, times, horizon, clock, dist,
                                 grid_n = grid_n %||% 60, sim_m = sim_m, seed = seed,
                                 want_ci = want_ci))
  }

  msg("[4/9] fitting (%s)", rt$engine)
  fit_all <- run_engine(msd)
  occ_curve_by_group <- list()
  group_ids <- list()
  if (!is.null(group_var)) {
    gvals <- subj_cov[[group_var]]
    lv <- if (is.factor(gvals)) levels(droplevels(gvals)) else sort(unique(as.character(gvals[!is.na(gvals)])))
    for (g in lv) {
      ids <- subj_cov$id[!is.na(gvals) & as.character(gvals) == g]
      sub <- ms_subset(msd, ids)
      f <- tryCatch(run_engine(sub, character(0), want_ci = FALSE), error = function(e) e)
      if (inherits(f, "error")) { .ms_note("MS_NOTE: group '%s' could not be fitted: %s", g, conditionMessage(f)); next }
      occ_curve_by_group[[g]] <- f$occ_curve
      group_ids[[g]] <- ids
    }
    if (!length(occ_curve_by_group)) {
      occ_curve_by_group[["Overall"]] <- fit_all$occ_curve
      group_ids[["Overall"]] <- unique(subj_cov$id)
    }
  } else {
    occ_curve_by_group[["Overall"]] <- fit_all$occ_curve
    group_ids[["Overall"]] <- if (!is.null(subj_cov)) unique(subj_cov$id) else
      unique(if (!is.null(msd$panel)) msd$panel$id else msd$cp$id)
  }
  group_n <- lapply(group_ids, length)

  msg("[5/9] state occupation probabilities (T-3) and the sum-to-1 identity (G-1)")
  occ <- ms_occ_at(fit_all$occ_curve, times)
  rowsum <- ms_rowsum_check(occ)
  msg("      %d (starting state x time) row(s) checked; max |sum - 1| = %.3g", rowsum$n_checked, rowsum$max_dev)

  primary_from <- if (length(msd$transient)) msd$transient[1] else msd$states[1]
  if (!primary_from %in% occ$from_state) primary_from <- occ$from_state[1]

  do_los <- ms_bool_flag(opt, "los", "no-los", TRUE)
  los_caliber <- ms_choice(opt, "los-caliber", c("full", "alive"), "full")
  # PACK T-4's footnote slot is "CIs from {bootstrap, n = {B}}" and W1 M-6 is
  # verbatim that these estimands' CIs come from bootstrapping: there is no
  # closed-form variance for the integral of an occupation-probability curve.
  # The default is engine-dependent because the cost of ONE replicate is: a
  # stratified Cox refit (mstate/survival, milliseconds), an intensity-matrix
  # optimisation (msm, ~0.1 s) or a parametric refit plus an ODE solve per grid
  # point (flexsurv, ~1 s). 0 disables and the footnote then says so.
  los_boot <- as.integer(opt[["los-boot"]] %||% (if (identical(rt$engine, "flexsurv")) 50L else 200L))
  if (is.na(los_boot) || los_boot < 0) .ms_stop("MS_INVALID_PARAMETER",
    "--los-boot must be a non-negative integer (0 disables the bootstrap).")
  los_by_group <- NULL
  los_boot_info <- NULL
  los_diff_ci <- NULL
  if (do_los) {
    msg("[6/9] expected length of stay (T-4, --los; caliber=%s, bootstrap n=%d)", los_caliber, los_boot)
    los_by_group <- list()
    step_curve <- rt$engine %in% c("mstate", "survival")
    los_of <- function(curve, g) {
      fs <- if (primary_from %in% curve$from_state) primary_from else curve$from_state[1]
      ms_los(curve, horizon, fs, los_caliber, msd$absorbing, step = step_curve)
    }
    for (g in names(occ_curve_by_group)) los_by_group[[g]] <- los_of(occ_curve_by_group[[g]], g)
    if (los_boot > 0) {
      bt <- ms_los_bootstrap(msd, group_ids, run_engine, los_of, los_boot, seed)
      los_boot_info <- list(n = los_boot, ok = bt$ok)
      if (bt$ok > 0) {
        for (g in names(los_by_group)) {
          q <- bt$ci[[g]]
          if (is.null(q)) next
          los_by_group[[g]]$ci_low <- q$ci_low[match(los_by_group[[g]]$state, q$state)]
          los_by_group[[g]]$ci_high <- q$ci_high[match(los_by_group[[g]]$state, q$state)]
        }
        los_diff_ci <- bt$diff
      }
      msg("      bootstrap: %d of %d resamples produced a usable refit", bt$ok, los_boot)
    } else {
      los_boot_info <- list(n = 0L, ok = 0L)
    }
  } else {
    msg("[6/9] --no-los: skipping the length-of-stay table")
  }

  markov_res <- NULL
  markov_note <- NULL
  if (!is.null(opt[["test-markov"]])) {
    msg("      --test-markov: running markovMSM::AUC.test")
    # A failing assumption TEST must not take the whole run with it: before
    # this, an error inside AUC.test aborted the script after the output
    # skeleton had been created, leaving five empty directories and no results
    # at all (R-1). The refusal for a MISSING package stays fatal -- that is a
    # command-line error, not an analysis outcome -- so it is re-raised.
    markov_res <- tryCatch(ms_markov_test(msd, times), error = function(e) e)
    if (inherits(markov_res, "error")) {
      m <- conditionMessage(markov_res)
      if (grepl("^MS_MISSING_PACKAGE|^MS_MS_ENGINE_SHAPE|^MS_INVALID_PARAMETER", m)) stop(m, call. = FALSE)
      markov_note <- sprintf(paste("--test-markov: markovMSM::AUC.test failed and was skipped; the rest of",
                                   "the analysis is unaffected. Error: %s"), m)
      .ms_note("MS_NOTE: %s", markov_note)
      markov_res <- NULL
    }
  }

  # ---------------------------------------------------------- rendering ----
  msg("[7/9] writing tables")
  ms_make_outdirs(outdir)
  ci_sep <- ms_choice(opt, "ci-sep", c("dash", "to", "comma"), "dash")
  hr_display <- ms_choice(opt, "hr-display", c("table", "forest", "both"), "table")
  effect_phrasing <- ms_choice(opt, "effect-phrasing", c("narrative", "juxtaposed"), "narrative")

  tidy_counts <- do.call(rbind, lapply(seq_along(msd$states), function(i) data.frame(
    from = msd$states[i], to = msd$states, n = as.integer(tc$counts[i, ]),
    censored = if (tc$kind == "exact") as.integer(tc$censored[i]) else NA_integer_,
    total = as.integer(tc$total[i]), permitted = !is.na(msd$tmat[i, ]), stringsAsFactors = FALSE)))
  utils::write.csv(tidy_counts, file.path(outdir, "tables", paste0(prefix, "_ms_transitions.csv")), row.names = FALSE)
  t1 <- ms_table_transitions(tc, msd$states, var_labels)
  render_md_table(t1, title = sprintf("Table 1. Observed transitions between states (n = %s participants).",
                                      ms_fmt_count(msd$n_subjects)),
                  footnote = ms_transitions_footnote(tc, msd, excluded, opt[["ms-exclude-reason"]], var_labels),
                  path = file.path(outdir, "tables", paste0(prefix, "_ms_transitions.md")))
  if (!is.null(tc$entering_check)) {
    utils::write.csv(tc$entering_check, file.path(outdir, "qc", paste0(prefix, "_ms_entering_check.csv")),
                     row.names = FALSE)
  }

  sparse_threshold <- as.integer(opt[["ms-sparse-threshold"]] %||% 10)
  ord <- ms_transition_order(msd)
  ord$n <- vapply(seq_len(nrow(ord)), function(i)
    tc$counts[match(ord$from[i], msd$states), match(ord$to[i], msd$states)], numeric(1))
  sparse <- ord[ord$n < sparse_threshold, , drop = FALSE]
  if (!nrow(sparse)) sparse <- NULL
  origins <- unique(ord$from)
  intermediate <- intersect(origins, setdiff(msd$transient, primary_from))

  hr <- fit_all$hr
  if (!"degenerate" %in% names(hr)) hr$degenerate <- FALSE
  degen_labels <- if (nrow(hr)) unique(hr$transition[hr$degenerate %in% TRUE]) else character(0)
  if (nrow(hr)) {
    et <- new_effect_table()
    for (i in seq_len(nrow(hr))) {
      et <- suppressWarnings(add_effect_rows(et,
        term = hr$covariate[i], analysis_id = sprintf("transition_%s_to_%s",
                                                      gsub("[^A-Za-z0-9]+", "_", hr$from[i]),
                                                      gsub("[^A-Za-z0-9]+", "_", hr$to[i])),
        level = hr$level[i], effect_type = "HR", estimate = hr$estimate[i],
        ci_low = hr$ci_low[i], ci_high = hr$ci_high[i], p_value = hr$p_value[i],
        n_unweighted = msd$n_subjects, weighted = FALSE, test_name = rt$engine,
        notes = sprintf("Transition-specific hazard ratio, %s.", hr$transition[i]), validate = FALSE))
    }
    utils::write.csv(et, file.path(outdir, "tables", paste0(prefix, "_ms_transition_hr.csv")), row.names = FALSE)
    if (hr_display %in% c("table", "both")) {
      t2 <- ms_table_hr_wide(hr, msd, covars, subj_cov, var_labels, var_labels, ci_sep)
      if (!is.null(t2)) {
        ms_render_hr_md(t2, attr(t2, "ms_origin"), attr(t2, "ms_dest"),
                        title = sprintf(paste("Table 2. Hazard ratios (95%% CI) for transitions from %s",
                                              "to each of the other states."),
                                        paste(apply_var_labels(origins, var_labels), collapse = ", ")),
                        footnote = ms_hr_footnote(msd, covars, exposure, var_labels, var_labels, sparse,
                                                  intermediate, rt$engine, fit_all$software,
                                                  degenerate = degen_labels),
                        path = file.path(outdir, "tables", paste0(prefix, "_ms_transition_hr.md")))
      }
    }
    # R-3: the non-identified cells and the fitting warning behind them land in
    # qc/ instead of being lost -- coxph's "beta may be infinite" was raised,
    # muffled by nothing, and recorded nowhere.
    if (length(degen_labels) || length(fit_all$hr_warnings %||% character(0))) {
      dgf <- hr[hr$degenerate %in% TRUE, c("covariate", "level", "from", "to", "transition",
                                           "estimate", "ci_low", "ci_high"), drop = FALSE]
      if (!nrow(dgf)) dgf <- hr[0, c("covariate", "level", "from", "to", "transition",
                                     "estimate", "ci_low", "ci_high"), drop = FALSE]
      dgf$reason <- if (nrow(dgf)) "unbounded confidence interval (estimate not identified)" else character(0)
      dgf$fit_warning <- if (nrow(dgf))
        paste(fit_all$hr_warnings %||% "(none recorded)", collapse = "; ") else character(0)
      utils::write.csv(dgf, file.path(outdir, "qc", paste0(prefix, "_ms_hr_convergence.csv")),
                       row.names = FALSE)
    }
  }

  utils::write.csv(occ, file.path(outdir, "tables", paste0(prefix, "_ms_occupation.csv")), row.names = FALSE)
  t3 <- ms_table_occupation(occ, msd$states, times, var_labels, ci_sep, time_units, msd$absorbing)
  render_md_table(t3, title = sprintf(paste("Table 3. Estimated probability of being in each state at %s%s",
                                            "after baseline."), paste(format(times, trim = TRUE), collapse = ", "),
                                      if (nzchar(time_units)) paste0(" ", time_units) else ""),
                  footnote = c(sprintf("Probabilities are %s estimates.", fit_all$estimator),
                               "Rows within a starting state sum to 1; the Total row prints that identity.",
                               # WP-F1.4: the flexsurv covariate route predicts at ONE reference
                               # profile; say which (see .ms_reference_newdata()).
                               if (identical(rt$engine, "flexsurv") && length(covars))
                                 "Probabilities are for a reference covariate profile: covariates at their subject-level mean (numeric) or reference level (categorical)."
                               else NULL,
                               # R-2. The old fallback asserted "this engine does
                               # not return them for this quantity", which was
                               # false for all four engines -- the CI columns were
                               # simply never populated. When an interval really is
                               # missing the footnote now names the step that could
                               # not supply it instead of blaming the package.
                               if (all(is.na(occ$conf.low)))
                                 sprintf(paste("No confidence intervals are shown: the interval routine for",
                                               "this quantity (%s) returned nothing for this fit."),
                                         fit_all$ci_method %||% "the engine's own")
                               else sprintf("95%% CIs are %s.", fit_all$ci_method %||%
                                              "the estimator's own intervals")),
                  path = file.path(outdir, "tables", paste0(prefix, "_ms_occupation.md")))

  if (!is.null(los_by_group)) {
    los_tidy <- do.call(rbind, lapply(names(los_by_group), function(g)
      data.frame(group = g, los_by_group[[g]], stringsAsFactors = FALSE)))
    utils::write.csv(los_tidy, file.path(outdir, "tables", paste0(prefix, "_ms_los.csv")), row.names = FALSE)
    t4 <- ms_table_los(los_by_group, if (identical(los_caliber, "alive")) setdiff(msd$states, msd$absorbing)
                       else msd$states, horizon, time_units, var_labels, ci_sep, diff_ci = los_diff_ci)
    render_md_table(t4, title = sprintf("Table 4. Expected time spent in each state within %s%s of baseline.",
                                        ms_fmt_time(horizon), if (nzchar(time_units)) paste0(" ", time_units) else ""),
                    footnote = ms_los_footnote(horizon, time_units, los_caliber, fit_all$estimator,
                                               primary_from, var_labels, boot = los_boot_info),
                    path = file.path(outdir, "tables", paste0(prefix, "_ms_los.md")))
  }

  extras <- list()
  if (identical(rt$engine, "msm")) {
    e <- fit_all$extra
    if (!is.null(e$qmatrix)) {
      qd <- do.call(rbind, lapply(seq_along(msd$states), function(i) data.frame(
        quantity = "intensity", from = msd$states[i], to = msd$states,
        value = as.numeric(e$qmatrix[i, ]), stringsAsFactors = FALSE)))
      extras[[length(extras) + 1]] <- qd
    }
    if (!is.null(e$sojourn)) extras[[length(extras) + 1]] <- data.frame(
      quantity = "mean_sojourn", from = rownames(e$sojourn), to = NA_character_,
      value = e$sojourn$estimates, stringsAsFactors = FALSE)
    if (!is.null(e$totlos)) extras[[length(extras) + 1]] <- data.frame(
      quantity = "total_los", from = msd$states, to = NA_character_,
      value = as.numeric(e$totlos), stringsAsFactors = FALSE)
    extras[[length(extras) + 1]] <- data.frame(quantity = "minus2loglik", from = NA_character_,
                                               to = NA_character_, value = e$minus2loglik,
                                               stringsAsFactors = FALSE)
  }
  if (identical(rt$engine, "survival") && !is.null(fit_all$extra$survcheck)) {
    ev <- fit_all$extra$survcheck$events
    edf <- do.call(rbind, lapply(seq_len(nrow(ev)), function(i) data.frame(
      state = rownames(ev)[i], n_transitions = colnames(ev), n_subjects = as.integer(ev[i, ]),
      stringsAsFactors = FALSE)))
    utils::write.csv(edf, file.path(outdir, "qc", paste0(prefix, "_ms_survcheck_events.csv")), row.names = FALSE)
  }
  if (length(extras)) {
    utils::write.csv(do.call(rbind, extras), file.path(outdir, "qc", paste0(prefix, "_ms_engine_extras.csv")),
                     row.names = FALSE)
  }

  msg("[8/9] writing figures")
  arrow_counts <- ms_bool_flag(opt, "arrow-counts", "no-arrow-counts", TRUE)
  arrow_rates <- !is.null(opt[["arrow-rates"]])
  reverse_style <- ms_choice(opt, "reverse-style", c("arrow", "dashed"), "arrow")
  state_colors <- NULL
  if (!is.null(opt[["state-colors"]])) {
    v <- opt[["state-colors"]]
    if (identical(v, "TRUE")) {
      pal <- grDevices::hcl.colors(length(msd$states), palette = "Set 2")
      state_colors <- as.list(stats::setNames(pal, msd$states))
    } else {
      state_colors <- as.list(parse_kv_list(v, pair_sep = ";"))
    }
  }
  pt <- ms_person_time(msd)
  try(ms_fig_statefig(msd, tc, file.path(outdir, "figures", paste0(prefix, "_ms_statefig.png")),
                      reverse_style = reverse_style, arrow_counts = arrow_counts, arrow_rates = arrow_rates,
                      state_colors = state_colors, person_time = pt, state_labels = var_labels,
                      title = "State transition diagram"), silent = TRUE)

  occprob_style <- ms_choice(opt, "occprob-style", c("stacked", "lines", "contrast"), "stacked")
  stack_layout <- ms_choice(opt, "stack-layout", c("stacked", "mirrored"), "stacked")
  stack_order <- csv_list(opt[["stack-order"]])
  occ_plot <- lapply(occ_curve_by_group, function(o) {
    fs <- if (primary_from %in% o$from_state) primary_from else o$from_state[1]
    o[o$from_state == fs & o$time <= horizon + 1e-12, , drop = FALSE]
  })
  # R-6: the contrast style draws a between-group DIFFERENCE curve, so it must
  # not carry the stacked plot's title either.
  occ_title <- if (identical(occprob_style, "contrast") && length(occ_plot) == 2)
    sprintf("Difference in state occupation probabilities (%s - %s)", names(occ_plot)[1], names(occ_plot)[2])
  else sprintf("State occupation probabilities from %s", apply_var_labels(primary_from, var_labels))
  try(ms_fig_occupation(occ_plot, msd$states,
                        file.path(outdir, "figures", paste0(prefix, "_ms_occupation.png")),
                        stack_order = if (length(stack_order)) stack_order else NULL,
                        layout = stack_layout, style = occprob_style, state_labels = var_labels,
                        time_units = time_units, group_n = group_n[names(occ_plot)],
                        title = occ_title), silent = TRUE)
  fig_forest <- hr_display %in% c("forest", "both") && nrow(hr)
  if (fig_forest) {
    try(ms_fig_forest(hr, msd, file.path(outdir, "figures", paste0(prefix, "_ms_hr_forest.png")),
                      var_labels, var_labels, "Transition-specific hazard ratios"), silent = TRUE)
  }
  swim_target <- if (length(msd$transient) > 1) msd$transient[2] else msd$transient[1]
  if (!is.null(opt[["swimmer"]])) {
    try(ms_fig_swimmer(msd, file.path(outdir, "figures", paste0(prefix, "_ms_swimmer.png")),
                       state_labels = var_labels, time_units = time_units,
                       title = "Individual state trajectories", seed = seed), silent = TRUE)
  }
  if (!is.null(opt[["sankey"]])) {
    try(ms_fig_sankey(msd, tc, file.path(outdir, "figures", paste0(prefix, "_ms_sankey.png")),
                      state_labels = var_labels, title = "Start and end states of all transitions"),
        silent = TRUE)
  }

  msg("[9/9] guards, draft and provenance")
  gctx <- list(rowsum = rowsum, excluded = excluded, exclude_reason = opt[["ms-exclude-reason"]],
               sparse = sparse, sparse_threshold = sparse_threshold, intermediate = intermediate,
               simultaneous = simult, gaps = gaps, clock = clock, counts_identity_ok = tc$identity_ok,
               degenerate = degen_labels, fit_warnings = fit_all$hr_warnings %||% character(0))
  guards <- ms_guards(gctx)
  extra_notes <- character(0)
  if (!is.null(markov_note)) extra_notes <- c(extra_notes, markov_note)
  if (ms_is_competing_risks(msd)) {
    extra_notes <- c(extra_notes, paste(
      "Competing-risks degeneration: this transition structure is one transient state with",
      "mutually exclusive absorbing states and no return -- the degenerate multistate model that IS a",
      "competing-risks analysis. The state occupation probabilities in Table 3 are the cumulative",
      "incidence functions. For cause-specific and Fine-Gray subdistribution hazard ratios on the same",
      "data, run this module WITHOUT --multistate."))
  }
  if (isTRUE(fit_all$extra$p0_fallback)) {
    extra_notes <- c(extra_notes, paste(
      "survfit() could not be started from every individual state (survcheck flagged the data), so the",
      "occupation probabilities shown start from the observed baseline state distribution."))
  }
  guard_lines <- ms_render_guards_md(guards, force = force, extra = extra_notes)
  writeLines(enc2utf8(guard_lines), file.path(outdir, "qc", paste0(prefix, "_ms_guards.md")), useBytes = TRUE)
  utils::write.csv(guards, file.path(outdir, "qc", paste0(prefix, "_ms_guards.csv")), row.names = FALSE)
  blocked <- ms_guards_block(guards, force)

  simult_sentence <- if (simult$n > 0)
    sprintf(paste("%s transition record(s) occurring at the same time for the same participant were retained",
                  "and modelled as recorded."), ms_fmt_count(simult$n))
  else "No transitions were recorded at the same time for the same participant."
  baseline_desc <- switch(rt$engine,
    mstate = "left unspecified and estimated non-parametrically, stratified by transition",
    survival = "left unspecified and estimated non-parametrically, with a separate baseline per transition",
    msm = "assumed constant over time (time-homogeneous transition intensities)",
    flexsurv = sprintf("modelled parametrically with a separate %s distribution for each transition", dist))
  res <- list(msd = msd, tc = tc, occ = occ, hr = hr, covars = covars, times = times, horizon = horizon,
              time_units = time_units, clock = clock, excluded = excluded,
              exclude_reason = opt[["ms-exclude-reason"]], state_labels = var_labels,
              term_labels = var_labels, effect_phrasing = effect_phrasing, ci_sep = ci_sep,
              intermediate = intermediate, primary_from = primary_from, los_by_group = los_by_group,
              sparse_transitions = if (!is.null(sparse)) sparse$label else character(0),
              software = fit_all$software, estimator_desc = sprintf("The engine was %s: %s.", rt$engine,
                                                                    fit_all$estimator),
              baseline_desc = baseline_desc, simult_sentence = simult_sentence,
              markov_test = markov_res, arrow_counts = arrow_counts,
              # R-4/R-5/R-6/R-7: everything the Methods, Results and legend
              # generators need in order to describe what this run ACTUALLY
              # produced rather than what a fixed template assumed.
              gaps = gaps, has_hr = nrow(hr) > 0, has_los = !is.null(los_by_group),
              has_forest = fig_forest, has_swimmer = !is.null(opt[["swimmer"]]),
              has_sankey = !is.null(opt[["sankey"]]), swimmer_target = swim_target,
              occprob_style = occprob_style,
              stack_order = if (length(stack_order)) stack_order else NULL,
              contrast_groups = names(occ_plot),
              ref_levels = ref_levels)
  methods_txt <- ms_methods_en(res)
  results_txt <- ms_results_en(res)
  legends <- ms_legends_en(res)
  draft <- c(sprintf("# Multistate draft -- %s", prefix), "",
             "Numbers below are generated from the fitted model. Edit the wording freely, but",
             "re-run rather than retype if any estimate changes.", "")
  if (blocked) {
    draft <- c(draft, "## DRAFT WITHHELD", "",
               "A blocking guard triggered (see qc/*_ms_guards.md) and --force was not given.")
  } else {
    draft <- c(draft, "## Methods", "", methods_txt, "", "## Results", "", results_txt,
               "", "## Figure legends", "", legends)
  }
  writeLines(enc2utf8(draft), file.path(outdir, "draft", paste0(prefix, "_ms_draft.md")), useBytes = TRUE)

  utils::capture.output(print(utils::sessionInfo()), file = file.path(outdir, "provenance", "session_info.txt"))
  .sq <- function(s) sprintf("'%s'", gsub("'", "''", as.character(s), fixed = TRUE))
  spec <- c("# Replayable spec for the --multistate branch of run_cmprsk.R.",
            sprintf("data: %s", .sq(normalizePath(opt[["data"]], mustWork = FALSE))),
            sprintf("multistate: {shape: %s, engine: %s, engine_auto: %s, clock: %s}",
                    .sq(msd$shape), .sq(rt$engine), if (rt$auto) "true" else "false", .sq(clock)),
            sprintf("states: [%s]", paste(vapply(msd$states, .sq, character(1)), collapse = ", ")),
            sprintf("timepoints: [%s]", paste(format(times, trim = TRUE), collapse = ", ")),
            sprintf("horizon: %s", format(horizon, trim = TRUE)),
            sprintf("covariates: [%s]", paste(vapply(covars, .sq, character(1)), collapse = ", ")),
            sprintf("options: {los: %s, los_caliber: %s, los_boot: %d, hr_display: %s, occprob_style: %s, stack_layout: %s, effect_phrasing: %s, ci_sep: %s, arrow_counts: %s, arrow_rates: %s, reverse_style: %s, swimmer: %s, sankey: %s}",
                    if (do_los) "true" else "false", .sq(los_caliber), los_boot,
                    .sq(hr_display), .sq(occprob_style),
                    .sq(stack_layout), .sq(effect_phrasing), .sq(ci_sep),
                    if (arrow_counts) "true" else "false", if (arrow_rates) "true" else "false",
                    .sq(reverse_style), if (!is.null(opt[["swimmer"]])) "true" else "false",
                    if (!is.null(opt[["sankey"]])) "true" else "false"),
            sprintf("output: {outdir: %s, prefix: %s, seed: %d}", .sq(outdir), .sq(prefix), seed))
  writeLines(spec, file.path(outdir, "provenance", paste0(prefix, "_ms_spec_used.yaml")))

  jr <- list(mode = "multistate", shape = msd$shape, engine = rt$engine, engine_auto = rt$auto,
             engine_reason = rt$reason, clock = clock, states = msd$states,
             absorbing = msd$absorbing, n_states = length(msd$states), n_transitions = msd$n_trans,
             n_subjects = msd$n_subjects, timepoints = times, horizon = horizon,
             occupation_rowsum_max_dev = rowsum$max_dev, occupation_rowsum_ok = rowsum$ok,
             transition_identity_ok = tc$identity_ok,
             n_observed_transitions = if (tc$kind == "exact") tc$n_transitions else sum(tc$counts),
             n_model_rows = if (!is.null(msd$long)) nrow(msd$long) else nrow(msd$panel),
             n_model_events = if (!is.null(msd$long)) sum(msd$long$status) else NULL,
             los_total = if (!is.null(los_by_group)) sum(los_by_group[[1]]$los) else NULL,
             los_boot_requested = if (do_los) los_boot else NULL,
             los_boot_ok = if (!is.null(los_boot_info)) los_boot_info$ok else NULL,
             occupation_ci_available = any(is.finite(occ$conf.low)),
             markov_test_run = !is.null(markov_res),
             markov_holds = if (!is.null(markov_res)) markov_res$holds else NULL,
             markov_min_p = if (!is.null(markov_res)) markov_res$min_p else NULL,
             n_degenerate_transitions = length(degen_labels),
             minus2loglik = fit_all$extra$minus2loglik %||% NULL,
             guards_triggered = sum(guards$triggered), guards_blocking = sum(guards$triggered & guards$blocking),
             draft_blocked = blocked, force_override = force,
             competing_risks_degenerate = ms_is_competing_risks(msd))
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    writeLines(jsonlite::toJSON(jr, auto_unbox = TRUE, digits = 12, pretty = TRUE, null = "null", na = "null"),
               file.path(outdir, paste0(prefix, "_ms_results.json")))
  }

  msg("")
  msg("Done. Wrote files to %s", normalizePath(outdir))
  msg("Read draft/%s_ms_draft.md first, and qc/%s_ms_guards.md for the guardrail findings.", prefix, prefix)
  invisible(0)
}

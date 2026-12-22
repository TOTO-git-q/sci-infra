# QC rules for interval-censored-survival (IC-01 .. IC-12)

Every rule has a source. Blocking rules stop the run; IC-01 can never be forced, IC-05 can be forced with `--force`
(the override is recorded in `qc/<prefix>_qc.csv`). The drafted Methods and Results never contradict a triggered rule.

| Rule | Severity | Triggers when | Required action | Source |
|---|---|---|---|---|
| IC-01 | blocking (not forceable) | Interval layout: any L < 0, L > R, R <= 0 or a missing R after coding. Delayed-entry layout: entry < 0 or exit not after entry | Correct the input. Left-censored: L = 0. Right-censored: R empty or Inf. | Sun 2006 ch. 1: the observation is (L, R] with 0 <= L <= R |
| IC-02 | warning | More than 30% of the finite intervals are wider than 3x the median finite interval width (at least five finite intervals) | Check for missed visits; report the interval-width distribution; the survival function is weakly identified | Turnbull 1976; Sun 2006 ch. 2 |
| IC-03 | warning | Delayed-entry layout: fewer than 10 participants at risk at the first event time (entry < t <= exit) | Start the analysis later or accept unstable early hazards | Therneau and Grambsch 2000 sec. 3.7; Klein and Moeschberger 2003 sec. 4.6 |
| IC-04 | info | Always, interval layout: the midpoint-imputation Cox model is fitted and shown beside the interval-censored estimate. In the delayed-entry layout the comparison is the Cox model that ignores entry | Report it as a sensitivity analysis only; never as the primary result | Lindsey and Ryan 1998; Law and Brookmeyer 1992 |
| IC-05 | blocking (`--force`) | Interval layout: no interval-censored or left-censored row (all times exact or right-censored). Delayed-entry layout: no entry time above zero | Use survival-nonph or assoc-workflow --model cox; or `--force` | WP-N7 spec |
| IC-06 | warning | Own Turnbull EM and survival::survfit (open-left end points matched) differ by more than 1e-3 in cumulative mass | Inspect convergence and ties; do not quote survival until the engines agree | Suite two-engine convention |
| IC-07 | warning | In the primary tier the Weibull AIC is more than 2 units above the best of the three families | Prefer the semi-parametric hazard ratio, or report the better-fitting AFT time ratio too | Burnham and Anderson 2002 sec. 2.6; Collett 2015 sec. 6.4 |
| IC-08 | warning | A reported survival probability has identified bounds wider than 0.05 (the time falls inside a Turnbull interval) | Quote the bounds, or quote survival at visit times | Turnbull 1976 |
| IC-09 | warning | Fewer than 10 events per covariate parameter in the primary tier | Reduce the covariate list or call the model exploratory | Peduzzi et al. 1995; Vittinghoff and McCulloch 2007 |
| IC-10 | warning | Any participant excluded for a missing time, entry, exposure or covariate value | Methods states the count; consider the missing-data module | Suite convention |
| IC-11 | warning | A variable shown to the reader has no `--labels` entry | Pass `--labels` | Suite convention |
| IC-12 | info / warning | A typed note exists: icenReg missing (semi-parametric skipped), a parametric family failed, `interval` missing (built-in score test used) | The Methods names the route actually taken | WP-N7 fallback chain; Fay and Shih 1998 |

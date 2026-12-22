# Open issues and deliberate omissions

Recorded so that nobody has to rediscover them, and so that a future change
knows what it is changing.

## Deliberate omissions

1. **The asymptotic variance is not reimplemented.** WINS uses a separate
   variance construction for each of the three win statistics, and they are not
   delta-method transforms of one another: on `data_tte` its win-odds interval
   (1.661–2.581) is narrower than the delta transform of its own net-benefit
   interval would give. Reproducing that family from the outside would be
   guessing at three papers' conventions. `--engine wins` therefore takes the
   interval from the package, and `--engine native` resamples. Point estimates
   are identical either way.

2. **IPCW is not reimplemented.** `--censoring ipcw` requires `--engine wins`.

3. **The counts route has no interval, by construction.** A published
   level-by-level count table does not carry the correlation between the pairs
   a participant takes part in. `--reported-ci` carries the source's own
   interval through, labelled as reported.

4. **Three of PACK table T4's six sensitivity rows are not synthesised.**
   "Death separated as its own level", "severe levels only" as the paper defines
   severity, and "time-to-event formulation of levels 1 and 2" all require
   components the caller did not declare. Inventing them would be fabricating an
   analysis. What is produced: levels 1 and 2 swapped, the full hierarchy
   reversed, the highest-priority level removed, the most severe half only, and
   each lower level promoted to the top. To get the other three, declare the
   restructured components and run again.

5. **No covariate adjustment beyond stratification.** 82.2% of published trials
   adjust for nothing, the win ratio can only be stratified by categorical
   variables, and IPTW-style adjustment (which WINS supports) has not been
   validated here.

6. **Recurrent-event components are not supported.** A component is one event
   per participant. EMPULSE's recurrent heart-failure-event level would have to
   be pre-collapsed to a count and declared as an ordinal component.

7. **The forest figures are drawn in this module, not through
   `_shared/scripts/forest.R`.** That helper hard-codes its right-most column as
   "P for interaction" and renders it only on category-header rows, and it has
   no place for the two arm-specific "wins, No." columns the exemplar win-ratio
   forests put to the left of the plotting band. Nothing in `_shared/` was
   modified. If `forest.R` ever grows a configurable last column and extra
   numeric columns, this is the first thing that should switch over.

## Known limitations worth watching

8. **`--matched` has had no published worked example to validate against.**
   Exactly one of the 21 reviewed win-ratio trials used matched pairing. The
   implementation forms pairs only within a matched set and pools by stratum;
   it is exercised in the smoke test only for flag effectiveness, not against an
   external number.

9. **The maraca figure needs a hierarchy of one shape**: one or more
   time-to-event levels followed by exactly one continuous level. Anything else
   is a typed refusal, not a degraded plot.

10. **The follow-up trajectory figure (F5) shows point estimates without a
    band.** Recomputing the interval at every grid point would multiply the
    engine calls, and the figure's job is to show the *shape* of the dependence
    on follow-up. A band is a reasonable future addition.

11. **The component-effect table and figure are ordinary per-component
    analyses**, not a decomposition of the win ratio. They use participants as
    the denominator, so they are deliberately kept on a separate figure from the
    win statistics, and every measure is oriented so that a value below 1
    favours the treatment group (which is why the continuous components are
    reported as control-versus-treatment win odds).

12. **Large trials produce large matrices.** The kernel materialises an
    `Nt x Nc` matrix per level. At 5000 per arm that is 25 million doubles per
    level; the bootstrap multiplies that by the number of resamples. For a trial
    of that size, prefer `--engine wins` (no resampling) or reduce
    `--bootstrap-reps`.

13. **Container parity.** `WINS`, `maraca` and `BuyseTest` were installed into
    the native R library during development. The `medstat-r` container needs the
    same three before this module's smoke test can run there.

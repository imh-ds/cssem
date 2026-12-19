# cssem (development)

## `fit_states()` item diagnostics use `workers`

* The leave-one-item-out refits behind `fit$residual_dependence`
  (`diagnostics = TRUE`) now run on the `workers` processes as well. On a model
  with 17 constructs they had taken about 70 percent of a 16-worker fit. Results
  are unchanged.

## `fit_states()` can use several processes

* New `workers` argument (default one process; or set `options(cssem.workers = )`)
  fits the construct-by-fold measurement models in parallel, and `progress = TRUE`
  reports each finished fit. Results do not depend on `workers`. Before this, a
  model with many constructs fitted them one after another on a single core.
  `associate()` and the bootstraps are not yet parallel.

## Fixed: corrected interaction effects depended on how a construct was coded

* The errors-in-variables correction treated the measurement error of a product
  term `A:B` as unrelated to that of `A`, of `B` and of other products sharing a
  construct, which holds only for centred, unrelated constructs. A 0/1 moderator
  left unstandardized could shift the corrected `A:B` estimate by many times its
  size, and even a standardized one could bias it when the predictor's variance
  differs between groups. The correction now uses the full error covariance of
  the products, so it no longer changes with the coding (keep both main effects
  in the model). Corrected estimates, intervals and p-values for models with
  interactions change, including all coefficients of an equation that has one,
  and so do `conditional_slopes()` and the corrected conditional effects.
  Models without interactions are unaffected.

## Flexible causal estimands use their own splits (2026-12-17)

* `causal_effect()` with `adjusted_dml` or `adjusted_ame` now cross-fits on five
  splits of its own, drawn from `seed` and keeping clusters together, instead of
  reusing the measurement folds. **Estimates and intervals from these two
  estimands change**, with or without survey weights. With the usual three
  folds, `adjusted_dml` standard errors were about 11% too small in the hardest
  survey-weight setting (500 cases, very unequal weights); with five splits about
  4% on 400 datasets, and coverage rose from 92.0% to 93.5%.

## Survey weights: coverage simulation (2026-12-17)

* Weighted intervals and tests were checked by simulation (6,000 replications;
  respondent weights only, design effect up to about 1.5, n = 500 and 1500).
  Coverage met the .935 to .965 standard in 79 of 84 checks and was close in 4.
  The exception: `causal_effect()` with `adjusted_dml` covered 91% at n = 500
  with the most unequal weights. Binary outcomes and some functions were not
  simulated; see `docs/superpowers/specs/2026-12-16-survey-weight-coverage.md`.

## Survey weights: effect and group functions (2026-12-16)

* `indirect_effect()`, `conditional_indirect_effect()`, `causal_effect()` (all
  three estimands), `causal_indirect_effect()` and `group_comparison()` now
  accept weighted associations. They average over the weighted population, fit
  their models with the weights, and resample each respondent together with
  their weight. `group_comparison()` p-values still come from permuting group
  labels. None of these intervals account for strata or clusters of a sampling
  design.
  `unique_effects()` and `bootstrap_model()` still refuse weights.

## Survey weights: interactions, and mixed-model p-values (2026-12-16)

* Weighted fits now accept interactions, including the measurement-error
  correction for continuous outcomes, and `conditional_slopes()` uses the
  weights. Moderator levels then refer to the weighted mean and spread.
* A model with both continuous and binary or ordinal outcomes now accepts
  `eiv_bootstrap` and `reliability`, so its continuous paths get corrected
  estimates and p-values. Both were refused before.

## Survey weights: binary and ordinal outcomes (2026-12-16)

* Weighted fits now support binary and ordinal structural outcomes with linear
  predictors. Their standard errors, intervals and p-values are robust
  (sandwich) estimates, summed within clusters when clusters are given. Strata
  and finite-population corrections are still not used.
* `marginal_contrast()` averages over the weighted population and refits with
  weights in its bootstrap.
* Fixed: `marginal_contrast()` on a weighted fit refitted its bootstrap samples
  without the weights.

## Survey weights with missing scores (2026-12-16)

* Fixed: a weighted fit with missing scores failed under the default
  `missing_policy = "available"`, because one set of weights was not limited to
  each equation's rows.

## Documentation pass for the first development release

* The README, tutorial, package overview and `?structural_outcome` now show that
  `cssem` fits logit models (binary and ordinal outcomes), with a worked example.
* The error for a categorical outcome that is not in its raw codes now says to
  declare it with `manifest(..., standardize = FALSE)`.
* Added a package overview page (`?cssem`) with a task-ordered workflow and
  function map, and runnable examples for the core declaration, fitting,
  association, prediction, and reporting functions (`ordinal()`,
  `continuous()`, `mixed_items()`, `manifest()`, `specify_measurement()`,
  `fit_states()`, `associate()`, `effect_ledger()`, `sample_accounting()`,
  `make_splits()`, `predict()`, `measurement_assessment()`,
  `check_data()`, `check_model()`).
* Rewrote the README around install, a runnable first analysis, and a task
  map; added `URL` and `BugReports` to `DESCRIPTION`.
* Corrected the `fit_states()` help, which named the wrong default structural
  missing-data policy (the default is `"available"`), and removed broken links
  to untracked validation artifacts and internal plans from `docs/`.

## P-values for ordinal and binary outcomes (2026-12-11)

* `parameter_table()` and `summary()` now report `p_value` for ordinal and
  binary structural coefficients: a two-sided Wald z test from the fitted
  likelihood, matching the standard error and interval already shown. Before,
  `p_value` was `NA` for these rows. Like the interval, the test conditions on
  the locked scores and does not carry measurement uncertainty.

## Available-case structural fitting (2026-12-11)

* `associate()` now defaults to `missing_policy = "available"`: each structural
  equation uses every respondent with observed scores on that equation's own
  constructs. Before, a respondent missing one outcome was dropped from every
  equation, even those for outcomes they answered. Results change when scores
  are missing; use `missing_policy = "complete"` for the old rule. The estimates
  assume the missingness does not depend on the unseen values.
* Printed output, `summary()` and `sample_accounting()` show the number of
  respondents per equation. A respondent is dropped only when none of their
  scores is observed.
* Constraints and `effect_level = "within"` or `"between"` keep the complete-case
  rule and say so. `indirect_effect()`, `causal_effect()` and
  `causal_indirect_effect()` use the respondents observed on their own paths.

## Effect functions with categorical outcomes (2026-12-11)

* `indirect_effect()`, `causal_indirect_effect()`, `causal_effect()`,
  `conditional_indirect_effect()` and `group_comparison()` fit a binary or
  ordinal outcome as continuous. They now warn and note it in their printed
  output; effects are in score points, not log-odds.
* Fixed: with an ordinal outcome, the indirect-effect functions reported an
  uncorrected estimate from the ordinal model beside an interval from linear
  refits. Both now come from the linear fit, so that estimate changes.

## Interactions on categorical outcomes (2026-12-10)

* `associate()` now accepts `A:B` interactions on binary and ordinal outcomes,
  with main effects declared by `linear()`. The coefficients are on the
  (cumulative) log-odds scale and are not corrected for measurement error.
* A 22-condition simulation (500 replications each) passed its provisional
  false-positive and standard-error gates. Interaction estimates averaged 66% to
  72% of the latent value. See `docs/validation-categorical-interactions.md`.
* New: `categorical_interaction_manifest()` and
  `validate_categorical_interaction()` run that check.
* `marginal_contrast()`, `predict()` and `plot_data()` work with these models.
  `conditional_slopes()`, `indirect_effect()`,
  `conditional_indirect_effect()`, `causal_effect()`,
  `causal_indirect_effect()` and `group_comparison()` refuse them.
* Fixed: predicting a single row from an ordinal outcome model no longer
  fails.

# cssem 0.6.0 (2026-12-09)

## Survey weights, point estimates (2026-12-09)

* `fit_states(design = list(weights = ))` now fits survey weighted point
  estimates: weighted measurement M-step, score standardization and
  reliability, and weighted linear structural paths. Intervals and p-values
  resample rows (or clusters) with their weights and ignore the sampling
  design; the association says so and reports the Kish effective sample size.
  Only linear paths with Gaussian outcomes are supported; the other estimators
  refuse weighted fits.

## Unique effects for gated equations (2026-12-09)

* `unique_effects()` now handles outcome equations fitted on a gated
  population: it uses only that equation's rows, so the effects describe the
  eligible respondents. In run 48495952259 (200 replications per
  cell, gate rates .3 and .5, n 500 and 1000) 11 of 12 cells pass: type I error
  is .041 to .074 for items, .036 to .071 for components and .030 to .075 for
  the omnibus test. The failing cell is component coverage at n = 500, gate
  rate .3 and a nonzero effect (.895).
  `group_comparison()` still declines gated equations.

## Multilevel interim (2026-12-09)

* `associate(effect_level = "within")` centers each locked score on its
  cluster mean and corrects for measurement error relative to the
  within-cluster variance, so effects describe variation inside clusters.
* `associate(effect_level = "between")` regresses cluster means (one row per
  cluster, at least six clusters) and corrects for the within-cluster noise
  left in each mean, using the within-cluster variance divided by the
  harmonic mean cluster size. It describes differences among clusters. Neither
  level supports gated constructs, constraints or categorical outcomes.
* `indirect_effect()` and the moderation functions resample whole clusters in
  their bootstraps for clustered associations.
* Calibration (GitHub Actions run 48439607852, 200 replications per cell;
  30, 60 and 150 clusters of 5 or 20; ICC .1 and .3; null effects, or .4
  within and -.4 between): 23 of 24 within cells pass and 14 of 16 gated
  between cells pass (bias below .03, coverage and type I error within two
  Monte Carlo standard errors). The three failures all have 5 per cluster:
  between effects at ICC .1 are biased by -.059 at 150 clusters and -.070
  at 60 clusters (coverage .887), and the within effect at 30 clusters and
  ICC .3 is biased by -.036.
* Between effects at 30 clusters (8 cells) are reported but not gated, and
  some are poor: with 5 per cluster and ICC .1 about a fifth of replications
  gave no estimate, the null cell had bias -.17, and intervals were about 4
  wide. Between effects need many clusters and more than a handful of rows
  in each; only sizes 5 and 20 were tested.
* With clusters given to `fit_states()`, corrected-effect intervals now
  resample whole clusters (and the BCa jackknife leaves out whole clusters)
  instead of single rows; before, they ignored the dependence among rows of
  a cluster. `associate()` reports `$cluster_structure` (cluster counts,
  sizes, intraclass correlation of each score).

* `unique_effects()`, `causal_effect()`, `causal_indirect_effect()`,
  `group_comparison()` and prediction for new records refuse `"within"` and
  `"between"` associations, whose scores do not line up with individual rows.

## Gated constructs for skip logic (2026-12-08)

* New `gated(items, given = ~ condition)` declares a construct that was asked
  only when a condition on observed columns holds (for example the items on a
  product asked only of its users). Rows whose gate is false are skipped by
  design: they get no score, the sample ledger counts them as `skipped`, apart
  from nonresponse, and answers on them are ignored with a warning. A row
  whose gate column is missing is counted as `gate_unknown`. The construct's
  scale and reliability are set on the rows that were asked.
* `associate()` fits each equation on the rows where all of its constructs
  were asked; effect tables carry `population` and `n_used`. A predictor built
  from the gate column itself is refused, as are equality constraints while
  gates exist.
* `indirect_effect()` and the moderation functions combine paths only within
  one shared population and report it; the causal functions refuse gated
  constructs; `unique_effects()` and `group_comparison()` decline gated
  equations; `predict()` returns `not_eligible` or `gate_unknown` rows;
  `fitted()` and `residuals()` are `NA` outside an equation's rows;
  `parameter_table()`, `print()`, and `evidence_report()` show each equation's
  population and rows.
* New `gated_manifest()` and `validate_gated()` simulate a gated outcome
  (gate rates .3 to .8, with and without an unmeasured cause shared by the
  gate and the outcome, a gated predictor, nonresponse among the eligible, and
  answers despite a false gate) and score bias, coverage, and type I error
  against each path's population target, the sample ledger, and listwise,
  lavaan FIML, and pairwise sum-score comparators. In the 200-replication run
  bias stays at or below .025 (about .01 for the gated outcome's own slope) and
  type I error is .045 to .055. Six of 30 gated cells miss the coverage window:
  five are slightly conservative (.985 to .990) on paths the gate does not
  touch, one is D to E at .90 (Monte Carlo SE .021).
* A subset equation's reliability and latent standardization now use the
  construct's error variance, which selection on the latent state does not
  change. Before, a gate that depends on an earlier construct overstated
  reliability on the eligible rows and left the gated slope about .04 too
  high (.08 under nonresponse). The same correction applies to ungated data
  with prior-only rows. `indirect_effect()` and the moderation functions use
  it for gated subsets too.
* Whole-row rule, kept on purpose: a respondent who skips every item of a
  construct that was asked of them (nonresponse) leaves every equation, also
  those that do not involve it. When that nonresponse depends on another
  construct, those equations describe the retained respondents, not everyone,
  and the validation scores that cell's other paths against the retained
  population.

## Corrected-path intervals (2026-12-08)

* `associate()`'s corrected interval is now BCa-shaped (jackknife
  acceleration) and at least t(n - k - 1) times the bootstrap standard error
  wide, keeping its asymmetry; `corrected_p` inverts that interval. The
  percentile interval it replaces covered about .93 at n = 200 and .94 at
  n = 500 in simulation; the new interval covers .937, .943, and .946 at
  n = 200, 500, and 1000. Corrected intervals and p-values change slightly
  for every model.
* For higher-order constructs, `associate()` now uses the reliability that is
  corrected for loading-estimation noise (it re-estimated the uncorrected value
  from posterior variances before), which removed a small-sample
  underestimate of the structural effect.

## Unique effects beyond the construct (2026-12-07)

* New `unique_effects()` tests whether an item, or a component of a
  higher-order construct, relates to a structural outcome beyond the construct
  score. Items enter as leave-one-item-out predictive residuals under each
  fold's refitted encoder; components enter as specific-factor posterior means
  and also report the latent effect. Each outcome and construct block starts
  with an `(omnibus)` HC3 Wald row, the identified test that the block adds
  anything, with a wild-bootstrap p-value; per-unit rows are Holm-adjusted one-at-a-time tests with held-out
  Delta R^2 and a multidimensionality flag for items. Requires a Gaussian
  outcome with linear main effects (and `retain_data = TRUE` for items);
  ineligible cases return rows with reasons.
* `parameter_table()`, `plot()`, and `evidence_report(unique = )` report unique
  effects. The refusal of a higher-order construct used with its own component
  now points to `unique_effects(units = "component")`.
* New `unique_effects_manifest()` and `validate_unique_effects()` simulate
  item-specific and component-specific effects and score type I error, power,
  the omnibus test, sibling artifacts, the multidimensionality flag, component
  coverage, and naive, two-stage, and lavaan comparators. The second run
  (GitHub Actions 48018925760, 200 replications per cell) passed all 41 gated
  cells.

## Higher-order constructs (2026-12-06)

* New `higher_order()` declares a reflective second-order construct from
  first-order constructs in `specify_measurement()`. The higher-order state and
  its components are estimated jointly by marginal likelihood, so the
  components' locked scores, reliabilities, and errors-in-variables corrections
  come from the same measurement model as the higher-order state. Declaring a
  block therefore changes its components' scores slightly;
  `fit$higher_order_diagnostics` reports each loading and the correlation with
  the items-only score. Two levels only; two-component blocks require
  `equal_loadings = TRUE`.
* `fit$higher_order_local_fit` compares each implied component correlation with
  a saturated pairwise estimate and warns when a residual in an
  over-identified block exceeds .10 and is beyond sampling error (Bonferroni
  z test over the block's pairs, with the saturated correlation's standard
  error). The check is at the component level, so it cannot see an item that
  cross-loads on another component. `construct_card()` includes it.
* `associate()` and `check_model()` reject edges or directed paths between a
  higher-order construct and its own components, and their joint use as
  predictors of one outcome. `causal_effect()` and `causal_indirect_effect()`
  refuse such combinations. Components that are not structural nodes no longer
  need to be listed in `order`.
* New `higher_order_manifest()` and `validate_higher_order()` simulate
  second-order data and score loading, state, and reliability recovery,
  corrected-path coverage and type I error, misspecification detection, and
  two-stage and lavaan comparators. A first run found a .9 loading
  underestimated in mixed blocks, an overstated higher-order reliability for
  weak blocks at small n, and false local-fit flags at n = 200. Loadings are
  now estimated by an ECME step with a weak (1 - gamma^2) prior, the
  higher-order reliability is shrunk by the estimation-noise share of its
  held-out score, and local-fit flags require a significant residual. These
  changes have not been re-validated, so higher-order constructs are not in
  `supported_envelope()`.

## Calibration of corrected-path p-values (2026-11-27)

* A pre-registered simulation through the item-level workflow found that
  `corrected_p` rejected a true-zero path at .042 to .073 at nominal .05 across
  42 conditions, all inside the registered .025 to .075 band (.054 pooled, so
  slightly liberal; 7 conditions outside .04 to .06). Power was well below that
  of a test on error-free states, and reliability was overestimated at 150
  respondents. Stabilized corrections never occurred and are not covered. No
  package behaviour changed. See `docs/validation-corrected-p.md`.

## Constrained fits no longer report corrected estimates (2026-11-26)

* Fixed `associate()` with an active `cssem_constraint()` still reporting the
  unconstrained errors-in-variables estimates in `corrected_effects`. A path
  fixed to zero could therefore show a nonzero headline estimate in
  `parameter_table()`, and `effect_ledger()`, `evidence_report()`, and routing
  read the same values. For every edge of a constrained fit, `naive_estimate` is
  now the constrained coefficient, the corrected and latent-standardized
  estimates, intervals, standard errors, and p-values are `NA`,
  `eiv_applicable` is `FALSE`, and the correction diagnostics (including the
  `structural_eiv` rows of `numerical_diagnostics()`) are `NA` with a message
  saying the correction is disabled. `parameter_table()` gives the same reason.
  Rerun `associate()` to correct results from a constrained fit made with an
  earlier version.
* Fixed `indirect_effect()` applying the same unconstrained correction to a
  constrained association, which could report a nonzero effect through a path
  fixed to zero. It now reports naive effects from the constrained coefficients.
  `eiv_bootstrap` above zero is now an error for constrained associations,
  because resamples were refit without the constraints.

## Causal estimates refuse constrained fits (2026-11-26)

* `causal_effect()` and `causal_indirect_effect()` now stop for an association
  with an active `cssem_constraint()`. They estimate their own models from the
  locked scores without applying the constraints, so a path fixed to zero could
  be reported as a nonzero causal effect. `route()` therefore stops when given
  causal edges for such a fit, and `evidence_report()` stops when causal effects
  are combined with a constrained association. Routing and evidence reports
  without causal effects are unchanged. Rerun `associate()` without constraints
  for causal estimates.

## Group comparisons apply constraints within groups (2026-11-26)

* Fixed `group_comparison()` refitting each group without an association's
  active `cssem_constraint()`, so a path fixed to zero could show a nonzero
  estimate in every group. The constraints are now applied within each group,
  in the observed estimates and every permutation draw. Equality-linked paths
  share one value per group, which may differ between groups, and have identical
  contrasts. A fixed path takes its value in every group and its contrast is
  unavailable. A group that is too small or rank deficient is unavailable, and
  unsolvable permutation draws are excluded. Constrained results add a
  `constraint` column and `successful_permutations`. Permutation p-values remain
  label-randomization diagnostics. Unconstrained comparisons are unchanged.

## Marginal contrast intervals apply constraints (2026-11-27)

* Fixed `marginal_contrast()` with `reps` above zero refitting bootstrap
  replicates without an association's active `cssem_constraint()`. The interval
  described the unconstrained model, so it could exclude the reported estimate
  and could be nonzero for a path fixed to zero. Every replicate now refits all
  structural equations under the constraints. A fixed path has the contrast
  implied by its declared value and no interval, with `interval_status`
  `"fixed_by_constraint"`. Recompute intervals from constrained fits made with
  an earlier version. Unconstrained contrasts are unchanged.

## Unavailable group contrasts report no null interval (2026-11-27)

* Fixed `group_comparison()` reporting `null_low` and `null_high` of 0 for an
  unavailable unconstrained contrast, such as a smooth edge or a group too small
  to fit, when `permutations` was above zero. Both are now `NA`, as they already
  were for constrained associations and with no permutations. Available
  contrasts are unchanged.

## P-values for corrected structural paths (2026-11-26)

* `associate()` now reports `corrected_se` and `corrected_p` in
  `corrected_effects` and `effect_ledger()` when `eiv_bootstrap` is above zero;
  `parameter_table()` carries them as `se` and a new `p_value` column. The
  p-value is a two-sided percentile-bootstrap test of a zero corrected
  coefficient, computed from the same draws as the existing interval, so
  estimates and intervals are unchanged. Draws are not retained on older
  objects: rerun `associate()` to obtain the new columns.
* The test is conditional on the locked scores and selected shapes and is not
  adjusted for multiple paths. A score-level pilot rejected a true-zero path at
  .048 to .064 for a nominal .05. The later item-level calibration, with its
  scope, is reported above under "Calibration of corrected-path p-values". See
  `docs/associational-structure.md`.

## Study-specific simulation workflow (2026-09-23)

* Added `study_spec()`, `simulate_study()`, and `summarize_study()` for
  reproducible callback-driven simulation studies with scenario/sample-size
  grids, independent truth callbacks, deterministic sequential or PSOCK runs,
  and retained failure/partial-result accounting. Summaries include bias, RMSE,
  interval width and availability, conditional/unconditional coverage and
  detection, convergence and failure rates, and Monte Carlo uncertainty.
* Added a G4 reliability/shape-selection bootstrap validation study and a
  manually triggered GitHub Actions workflow that runs its 500-by-199
  confirmation in 20 deterministic shards. The combine job verifies the full
  replication grid and runtime provenance before summarizing. The completed
  confirmation (Actions run `35954818332`) passed its registered bias,
  coverage, failure, and bootstrap-availability gates for the four declared
  scenarios; results and limits are recorded in `docs/validation-g15.md`. The
  sample-size planner remains gated because G6 outer-validation metrics lack an
  independently calibrated uncertainty method. Commits: `486c949`, `9b9345a`,
  `cb20ccf`, `3f340fb`, `f9f984c`, `0620bbc`, `50b6b7f`, `f3d13a0`, `72cf6ac`,
  `4dbd2f9`.

## Causal assumptions and validation contract (2026-09-22)

* Added typed causal-versus-associational graphs, machine-readable assumption
  states, DAG/backdoor audits, and optional design gating for direct and
  mediation estimands. Assumptions remain declarations; a graph audit cannot
  verify no unmeasured confounding or positivity.
* Added estimand-specific nuisance diagnostics and a continuous-treatment
  residual-variation support proxy, explicitly labeled as not a positivity
  proof. Added independent-truth causal validation scenarios for confounding,
  weak overlap, nuisance misspecification, score measurement error, nonlinear
  treatment response, and mediation. Results report bias and interval coverage
  when available, plus admissibility and diagnostics. The simulation runner
  validates locked scores and does not refit the measurement pipeline.
* `causal_indirect_effect(..., mediators=)` now filters the displayed
  path-specific effects to paths using the requested mediator set while
  preserving its all-path total and indirect estimands. Implementation
  commits: `8adba22`, `8d7874a`, `02c4617`.

## Defined contrasts, paired comparisons, and linear constraints (2026-09-22)

* Added stable `parameter_id` and availability/status fields to public
  parameter tables, plus `contrast_spec()` and `contrast()` safe arithmetic.
  Joint row/cluster bootstrap draws evaluate every referenced term together,
  preserving covariance and recording fixed or repeated shape selection,
  replicate failures, and unavailable terms. Commits: `5082f19`, `4390942`,
  `f1efc1f`, `b4b7cde`, `99907ea`.
* Added `compare_outer()` and `compare_models()` for paired held-out RMSE,
  MAE, and R-squared comparisons on identical outer partitions. Split,
  observation, target, and score-basis fingerprints are checked before metric
  arithmetic; explicit model-B-to-model-A construct maps or observed-row
  alignments are retained when supplied. Commit: `90ce50f`.
* Added `cssem_constraint()` and constrained `associate()` support for
  deterministic pooled least-squares equality and fixed-value restrictions on
  selected linear locked-score edges. Rank/conditioning diagnostics are
  exposed; EIV correction, information weighting, nonlinear/interactions,
  measurement equality, and ordinal structural constraints are rejected.
  Commit: `8603b88`.

## Cluster-aware analysis (2026-09-21)

* Added cluster/subject-aware measurement and outer-validation partitions with
  leakage checks, row-to-unit provenance, and independent-unit counts.
* Added `bootstrap_model(resample = "cluster")` for complete-unit resampling,
  duplicate-draw provenance, deterministic measurement refits, and explicit
  `cluster_resampling_only` status text. Existing row bootstrap behavior remains
  the default.
* Hardened cluster bootstrap refits so duplicated source units remain in one
  measurement fold, explicit cluster labels reach point callbacks, and
  replicate metadata separates distinct source units from draw occurrences.
* Extended `sample_accounting()` with independent-unit denominators and
  unit-level ledgers, and added explicit rejection of unsupported survey
  weights, strata, finite-population corrections, replicate weights, and
  design-based standard errors. These changes do not implement multilevel,
  longitudinal, growth, or survey-weighted SEM. Commits: `16d38f2`, `e0cbd83`,
  `1bf4727`, `2118ff5`, `5556996`.

## Group comparison and invariance diagnostics (2026-09-21)

* Added `measurement_invariance()` with a pooled common-anchor scale, group
  construct summaries, conditional ordinal/continuous item parameters, and
  reference-group discrimination/threshold or slope/intercept diagnostics.
  Small groups, manifest constructs, sparse items, and the future need for a
  joint constrained estimator are reported explicitly.
* Added `group_comparison()` for reference-directed structural path contrasts
  on pooled locked scores. Linear and product edges receive per-group estimates,
  size-preserving permutation p-values, and null intervals; nonlinear edges are
  explicitly unavailable when a scalar contrast is undefined. Core commits:
  `183cc0b`, `845e274`, `23551e2`, `27e84c1`.

## Structural prediction (2026-09-21)

* Added `predict.cssem_association()` for predictor-only structural scoring.
  Observed-parent predictions do not require outcome indicators, preserve the
  fitted measurement scale, handle interactions, flag extrapolation, and make
  missing parent inputs explicit.
* Added recursive upstream prediction for unavailable endogenous mediators,
  with cycle detection, observed-versus-recursive source metadata, and clear
  unavailable-exogenous errors.
* Added `prediction_assessment()` with RMSE, MAE, R-squared, calibration
  intercept/slope, target-availability status, and an optional training
  target-mean baseline. Core implementation commits: `e7a0e4f`, `97a722d`,
  `f7a4cd1`, `566543f`, `b58d4df`, `cf60de7`.

## Bug fixes (2026-09-20 audit)

* **A1 — Nonlinear mediation baselines:** mediation contrasts now use the same
  active edge set for the shifted and zero-shift predictions. This removes the
  observed-versus-fitted mediator substitution that could create divergent or
  spurious nonlinear effects as the intervention step shrank.

* **A2 — Causal mediation temporal order:** causal mediation now validates the
  supplied order against every included path and adjustment variable, rejects
  contradictory orders, and checks that confounders precede treatment and
  mediators lie between treatment and outcome before assigning a causal label.

* **A3 — Mediator-subset adjustment checks:** causal mediation now applies
  adjustment admissibility checks to every declared treatment-to-outcome path,
  even when a caller requests only a subset of mediators for reporting.

* **A4 — Flexible causal identification:** DML and average-marginal-effect
  estimands now diagnose treatment variation with their cross-fitted nonlinear
  residuals. Near-deterministic or weak residual variation is unavailable or
  unstable and cannot receive a causal-under-assumptions label.

* **A5 — Evidence verdict direction:** specification-gap verdicts now interpret
  theory-minus-shadow gaps with the correct sign, so large negative gaps weaken
  a robustness verdict instead of being treated as strong evidence.

* **A6 — Ordinal score validation:** fitting and scoring share validation that
  rejects fractional or non-finite ordinal values before integer conversion;
  fractional values can no longer be silently truncated into other categories.

* **A7 — Numeric factor conversion:** continuous and manifest inputs now parse
  factor labels and numeric strings by their measured values rather than factor
  level positions, with malformed and non-finite values rejected consistently
  during fitting and scoring.

* **A8 — Interaction corrections:** product interaction edges are now eligible
  for structural errors-in-variables correction and bootstrap reporting, with
  constituent reliability products shown consistently across structural and
  moderation reports.

* **A9 — Causal-effect reporting:** `print.causal_effect()` now distinguishes
  an undeclared temporal order from a declared but weakly identified effect,
  reporting the actual reason for a non-causal label.

* **A10 — Validation independence:** mediation validation now uses independent
  analytic path-product and interaction targets, plus a separately implemented
  intervention integration target for smooth mediation. The former propagation
  results remain available as explicitly named sample oracles, and validation
  output reports errors against both bases.

## Historical fixes newly recorded

* Interaction edges are now labelled as product terms throughout structural
  ledgers and effect cards, and fitted-curve grids no longer emit spurious
  warnings for interaction names.

* Measurement fitting, association, structural-fold construction, and
  mediation/moderation bootstraps now preserve the caller's random-number
  stream after using deterministic internal seeds.

* Model metadata now uses the package version, and stale comments no longer
  claim that the eigenvalue limiter guarantees corrected estimates are never
  worse than naive estimates.

* The manuscript's ridge-penalty description now matches the log-scale penalty
  used by ordinal estimation.

* Validation item generation now preserves sparse threshold schedules when a
  skew shift is also requested.

* Comparator score frames now reject row-count mismatches unless an explicit
  case index is supplied, preventing scores from being assigned to the wrong
  respondents when an engine drops cases.

* Simulation shard seeds are now derived from unsharded job indices, so
  changing the shard count no longer changes the scenario-to-seed pairing.

## Breaking changes

* Ordinal indicators supplied as **text** are now rejected. They were coded
  with `factor(x, ordered = TRUE)`, whose level order is alphabetical, so an
  ordinary frequency scale became `"always" < "never" < "often" < "rarely" <
  "sometimes"`: the response scale was scrambled and nothing warned. On a
  four-item construct at N = 300 with loadings of .80, the locked score's
  correlation with the generating latent was **-0.265**, against **0.905** for
  the identical data as integer codes. Supply such an item as an ordered factor
  whose levels are in scale order, or as integer category codes; columns of
  numeric strings (`"1"`, `"2"`) are unambiguous and are still accepted. A
  factor's own level order is now honoured rather than re-sorted, so an ordered
  factor and the equivalent integer codes give identical scores.

## Breaking changes (reporting)

* `route()` no longer reports a declared causal edge as `status = "causal"`
  when the estimate is not identified. The status was assigned before the
  effect was estimated, so an edge whose `causal_effect()` label came back
  `adjusted_association` -- identification strength below .10, meaning almost
  no treatment variation survives adjustment -- still read as a causal pathway
  in the routing table and in `evidence_report()`, beside an interpretation
  saying "weak identification". Such an edge now carries the new status
  `"causal_weak"`, which keeps its declaration, estimand, adjustment set,
  estimate, and robustness value while reporting that it is not an established
  causal pathway. Code matching on `status == "causal"` will now exclude these
  edges, which is the intent.

* `evidence_report()` types a `causal_effect` claim from its adjustment set
  rather than always calling it `"direct"`. A claim whose adjustment set
  excludes the declared mediators of its treatment-outcome pair leaves every
  mediating path open, so it is now typed `"total (adjusted)"`;
  `"direct (adjusted)"` is used when a declared mediator is adjusted. Note that
  with a declared temporal order the post-treatment guard refuses mediator
  adjustment outright, so a causal-labelled `"adjusted_linear"` claim is always
  a total-effect contrast. `causal_effect()` objects carry `claim_type` and
  `adjusted_mediators`.

## Bug fixes (reporting and propagation)

* `indirect_effect()` and `causal_indirect_effect()` report a proportion
  mediated computed from the effects they actually report. It was always the
  naive indirect over the naive total, printed directly beneath disattenuated
  effects under a heading reading "Effects are disattenuated": in the package's
  own worked example it printed 0.466 while the effects above it, 0.235 and
  0.424, give 0.554. The proportion is now withheld when the total and the
  indirect are reported on different bases, which happens when only one of them
  is correction-eligible; the objects carry `proportion_mediated_basis` and
  retain `proportion_mediated_naive`, and the printed value names its basis
  when that is not naive.

* `conditional_slopes()` and `conditional_indirect_effect()` evaluate moderator
  levels on the moderator's own scale. Levels are documented as
  standard-deviation units but were used as raw values, which is correct only
  because modeled constructs are standardized. A `manifest()` covariate kept in
  natural units was not: with age in years (SD about 12), the
  "-1 SD / mean / +1 SD" rows were evaluated at ages -1, 0, and 1 -- three
  years of a forty-year range -- and labelled as spanning two standard
  deviations. Levels are now converted to mean plus level times SD, the
  reported `moderator_value` is on that scale, and the index of moderated
  mediation divides by the span in the same units so it is per unit of the
  moderator either way. Standardized constructs are unaffected.

* `print()` on a `conditional_indirect_effect` no longer fails when the index
  of moderated mediation could not be computed. The narrative read
  `if (estimate > 0)`, which errors on `NA`, and described an index of exactly
  zero as "weakens". The three cases -- unavailable, not distinguishable from
  zero, and signed -- are now reported separately.

* `evidence_report()` lists a causal claim once when the same effect arrives
  both through `routing` and through `causal=`; previously it appeared twice
  and read as two independent pieces of evidence. The explicitly passed object
  is kept, since it may carry a bootstrap interval the routed one lacks.

* `print()` on a `causal_indirect_effect` names the actual reason a claim is
  not causal. The line was hard-coded to "no declared temporal order", but the
  same label is assigned when the order was declared and identification
  strength fell below .10; the strength is now reported in that case.

## Bug fixes (measurement)

* The stored ordinal category schema is now the category values themselves -- a
  factor's labels in their declared order, or the numeric codes -- rather than
  the positions of the categories observed in the frame at hand, and
  `score_states()` maps new records against those values. Previously the
  positions were re-derived from whatever frame was passed, so for factor
  indicators new records built independently of the estimation sample (a
  different set of observed categories, hence a different level set) were mapped
  to the wrong categories: scoring records that happened to omit one category
  shifted their scores by up to **0.51 SD**, silently. Numeric codes were
  unaffected. An unseen category still raises an error rather than being
  remapped.

## New features

* Added `manifest()`, a single-item, non-construct covariate declaration for
  [specify_measurement()]. Its locked score is the (by default standardized)
  observed column itself, computed out-of-fold from training-fold statistics
  only, exactly like every other construct's cross-fitted score. Its
  reliability is asserted, not estimated: `1` by default, or an externally
  supplied value (e.g. a published test-retest reliability for a
  deliberately single-item measure) that `associate()`'s errors-in-variables
  correction consumes exactly as a measured construct's estimated
  reliability. This closes a real gap: previously nothing could enter the
  structural model without being a fitted multi-item construct, so a raw
  control (age, a binary group indicator) had no path in at all.

* Continuous-only and mixed ordinal/continuous constructs now share the same
  marginal-ML/EAP measurement model as ordinal-only constructs, instead of
  falling back to the weaker, posterior-free `"alternating_mixed_scale"`
  estimator (removed). Ordinal items contribute a graded-response category
  log-probability and continuous items a Gaussian log-density to the same
  quadrature-grid posterior; ordinal items are still updated by BFGS on the
  posterior-weighted graded-response likelihood, continuous items by
  closed-form posterior-weighted least squares. This means continuous and
  mixed constructs now get a real posterior, a real marginal EAP
  reliability, and therefore real errors-in-variables disattenuation in
  `associate()` -- previously these constructs always reported `NA`
  reliability and were silently excluded from correction. An all-ordinal
  construct runs the identical sequence of operations as before this change
  (verified via the full existing regression suite); this is a strict
  superset of the prior ordinal-only estimator, not a rewrite of it.

* `ordinal()`-declared indicators now reject non-integer category codes
  (e.g. an averaged sub-scale accidentally declared ordinal) with a clear
  error, instead of `as.integer()` silently truncating them and discarding
  information.

* Added reusable split control and whole-pipeline outer validation. `make_splits()`
  supports deterministic random, grouped, and forward-only time partitions with
  integer row-ID provenance; `fit_states(split = ...)` accepts those assignments
  explicitly; and `validate_outer()` refits measurement and structural selection
  inside each outer training sample. Its result separates `internal_selection`
  metrics from untouched `outer_test` predictions and retains failed partitions
  with their stage and message. Predictor-only prospective scoring remains the
  documented G7 limitation.

## Bug fixes

* `indirect_effect()` and `causal_indirect_effect()` no longer fail with
  "subscript out of bounds" on full-mediation structures (no declared direct
  `x -> y` edge) when disattenuating. The undeclared direct effect is zero by
  construction and no longer blocks the disattenuated total.

* `associate(reliability = ...)` now changes the errors-in-variables
  correction. Previously, whenever the fit carried posterior variances (every
  `fit_states()` fit does), reliability was re-estimated from them and the
  supplied values were silently ignored, while `effect_ledger()` still
  reported them as `predictor_reliability`. Supplied values now override the
  fit's reliability for the named constructs only; unnamed constructs keep
  the fit's value (previously a supplied vector replaced all of them). Values
  must be named by locked constructs and lie in `(0, 1]`.

* `score_states()` now returns new-record scores on the `locked_scores`
  scale. It previously returned raw posterior means (SD about
  `sqrt(reliability)` rather than 1), so structural coefficients estimated on
  locked scores understated effects for new records by roughly
  `1 - sqrt(reliability)`. `fit_states()` now stores the standardization it
  applies (`score_center`, `score_scale`); fits created before this change
  keep the raw scale with a warning to refit.

## Measurement convergence

* `fit_states()` now defaults to `iterations = 15` (an EM cap of 30) instead
  of 6 (a cap of 12). The old default stopped before convergence on ordinary
  data: all four constructs of a 600-respondent, four-item example, and 59 of
  175 fits in the continuous-integration simulation. EM still stops as soon
  as it converges, so the extra budget costs little (55 s to 59 s on that
  example, now converged in every fold).

* `fit_states()` now warns, with a condition of class
  `cssem_nonconvergence`, when any construct's full-data or fold encoder
  reaches the EM cap; previously non-convergence was visible only in
  `fit$measurement_engine`. `measurement_engine` also reports
  `folds_converged` out of `folds`. The simulation harnesses, which record
  convergence per job, muffle the warning. The `"exploratory"` preset's
  deliberately light budget now warns too.

## Changes to shape selection

* `associate()` now decides whether an edge is nonlinear with a curvature test
  that has a stated error rate, and uses cross-validation only to choose which
  shape to report. The test is a heteroskedasticity-robust (HC3) Wald test of
  the spline terms against the linear fit, Bonferroni-combined over
  `spline_df` and Holm-adjusted across an outcome's shape-searched predictors,
  controlled by the new `shape_alpha` argument (default `.05`). Its p-value is
  reported in `candidate_metrics` and `effect_ledger()` as `nonlinearity_p`. A
  flagged edge must still improve on the linear baseline out of fold to be
  reported as curved. Robust standard errors are used because the regressors
  are cross-fitted posterior means whose precision varies by respondent, which
  a classical F-test's constant-variance assumption does not cover.

  The previous rule required a tuned repeated-CV margin (`smooth_uncertainty`,
  `shape_stability_min`) to be cleared both within repeats and overall. A
  cross-validated loss improvement has no calibrated null distribution, so any
  threshold on it is tuned rather than justified, and the settings that held
  the false-curve rate near zero did so by discarding real curvature. Those two
  arguments are retained, but now govern only which shape is reported: whether
  a monotone candidate is preferred over a spline that predicts equally well.

  In a 60-replication benchmark (N = 300, four ordinal items, three folds,
  Quality ~ Trust), detection of modest monotone kinks rose from 55% to 83%
  (increasing) and 85% to 98% (decreasing), and from 47% to 78% for diminishing
  returns, while false nonlinear selection stayed at or below 5% for
  unrelated, linear, and skewed-indicator data. On the true latent scores the
  same test detects these shapes 100% of the time, so the remaining gap is
  measurement error, not the selection rule.

* A curved shape must now remove at least `shape_min_gain` (default `.005`) of
  the linear model's out-of-fold error before it is reported in place of the
  straight line. The curvature test answers whether curvature is real, not
  whether it is worth reporting, and those differ at large samples: strongly
  skewed indicators leave the scores mildly curved even when the relation
  between the constructs is linear, and a confirmation benchmark flagged that
  curvature in 20% of replications at N = 1000 despite it removing about 0.5%
  of the prediction error. The floor cut that to 3% while leaving detection of
  real shapes essentially unchanged (for example, diminishing returns at low
  reliability, 70% to 60%). Curvature under strongly skewed indicators should
  still be interpreted cautiously; it can be a property of the scores rather
  than of the constructs.

* A monotone shape is now reported whenever it predicts indistinguishably from
  the best candidate, instead of only when the best improvement fell under an
  absolute .05 cross-validated threshold. That cap had no justification and
  sent the strongest monotone effects to the spline label precisely because
  they were strong: in benchmark, thresholds were labelled monotone in 65% of
  replications and saturating curves in 32%, despite both being monotone by
  construction. Detection of curvature is unaffected; only the reported label
  changes.

* Monotone shape candidates now face the same acceptance rule as spline
  candidates in `associate()`. Previously a monotone candidate counted as
  supported in a cross-validation repeat whenever its mean improvement was
  merely positive (which happens in about half of all repeats with no signal),
  and a monotone winner could be accepted on the strength of a different
  candidate's significance. Every candidate must now improve on the linear
  baseline by more than `smooth_uncertainty` standard errors, both within
  repeats (selection frequency) and overall. In a 40-replication benchmark
  (N = 300, four ordinal items, three folds) this cut false nonlinear
  selection from 29% to 3% when the predictor is unrelated to the outcome,
  and from 7% to 0% when the relation is linear. The price is lower detection
  of modest monotone kinks (88% to 47% for the harness's monotone-increasing
  scenario, 95% to 83% for monotone-decreasing); strong, smooth, threshold,
  and plateau shapes are detected at unchanged rates.

* Monotone shapes can now be concave as well as convex. The increasing basis
  was the linear term plus `(x - knot)_+` hinges with nonnegative
  coefficients, so its slope could only increase: `monotone_increasing()`
  could not represent diminishing returns or saturation, the most common
  monotone nonlinearities. The basis now pairs a convex hinge
  `(x - knot)_+` with a concave hinge `min(x - knot, 0)` at each knot; both
  are nondecreasing, so the sign constraint still guarantees a monotone fit
  while spanning convex, concave, S-shaped, and linear curves. In the same
  benchmark, the monotone family went from never being selected to being
  selected in 55% of replications for a concave-increasing relation and 38%
  for a saturating one, overall nonlinear detection there rose from 52% to
  68% and from 88% to 97%, and false nonlinear selection fell from 3% to 0%.

# cssem 0.5.0 (2026-08-15)

Frozen as a known reference point before work begins on manifest
(single-item, non-construct) covariates and continuous/mixed-scale
measurement support.

## New features

* Added `specify_measurement()` and `specify_structure()`, friendlier front
  doors for `cssem_model()`/`cssem_structure()` that resolve to identical
  internal specifications.
  * `specify_measurement()` declares constructs with `ordinal()`/`continuous()`
    helpers, bundling indicators, scale, and default keys instead of spelling
    out `list(indicators = , scales = )` by hand.
  * `specify_structure()` declares each outcome with a formula
    (`Outcome ~ predictor1 + predictor2`), using standard `A:B` colon syntax
    for interaction predictors. Wrap a predictor in `linear()`,
    `auto_monotone()`, `monotone_increasing()`, `monotone_decreasing()`, or
    `smooth()` to declare a non-default edge shape policy; these are formula
    markers only (parsed via `stats::terms()` specials, never evaluated as
    functions), so they never shadow `base`/`stats` names.
  * `cssem_model()`, `cssem_structure()`, and `cssem_effect()` are now
    soft-deprecated (`.Deprecated()`, one warning per call) in favor of
    `specify_measurement()`/`specify_structure()`. They remain exported and
    fully functional; both front doors resolve to identical internal
    specifications and are interchangeable.

* Renamed the remaining 36 exported `cssem_*()` functions to bare names
  (e.g. `cssem_fit()` -> `fit_states()`, `cssem_associate()` -> `associate()`,
  `cssem_mediation()` -> `indirect_effect()`), so the public API reads as its
  own vocabulary rather than a forked branch of `lavaan`/`seminr`. The full
  old-name -> new-name mapping, including the collision analysis behind each
  choice, is recorded in `docs/naming-convention-v0.5.csv`. Notable renames:
  * `cssem_mediation()`/`cssem_mediation_ledger()`/`cssem_moderated_mediation()`
    moved off "mediation" vocabulary entirely (to `indirect_effect()`,
    `indirect_effect_ledger()`, `conditional_indirect_effect()`) to avoid
    reading as a fork of the `mediation` package's own `mediate()`/
    `mediations()`.
  * `cssem_simple_slopes()` -> `conditional_slopes()`, avoiding an exact name
    collision with `reghelper::simple_slopes()`.
  * `cssem_structure()`/`cssem_effect()` -> `specify_structure()` avoids
    `base::structure()`.
  * Every old `cssem_*()` name remains exported as a soft-deprecated
    `.Deprecated()` alias that forwards to its replacement unchanged
    (see `R/deprecated.R`); no existing code breaks.
  * S3 classes and their `print()`/`plot()` methods were renamed consistently
    alongside their constructor (e.g. class `"cssem_fit"` -> `"fit_states"`,
    `print.cssem_fit()` -> `print.fit_states()`) so dispatch stays coherent
    with the new names. Classes whose constructor name changed but which
    already used a different class string (e.g. `cssem_associate()`'s
    `"cssem_association"`, `cssem_route()`'s `"cssem_routing"`) were left
    unchanged.

## Bug fixes and hardening

* `cssem_causal_effect()` (and therefore `cssem_route()`) now refuses an
  adjustment set containing constructs at or after the treatment in the
  declared `temporal_order`. Previously a post-treatment adjustment (e.g.
  conditioning on a mediator) passed silently and could earn the
  "causal under assumptions" label; it now errors with a pointer to
  `cssem_causal_mediation()` for mediator analysis.

* Smooth-shape candidate bases no longer abort the fit when heavily tied scores
  (e.g. composites of few ordinal items) collapse the spline's quantile-based
  interior knots onto a boundary knot. `.train_basis()` retries with the
  deduplicated interior quantiles and degrades to the linear column when no
  interior knot survives, so the smooth candidate competes as linear instead of
  erroring.

## Validation harness

* The `ordinal_factor_proxy` comparator engine sign-aligns its first
  principal component with the block's row-mean composite. `prcomp()`'s
  rotation sign is arbitrary, so the unaligned proxy randomly flipped the sign
  of downstream structural slopes across replications, inflating its recorded
  bias to roughly the magnitude of the true slope; aligned, its structural
  bias matches the composite proxy's.
* `cssem_run_structural_comparator_validation()` gains a `lavaan_sam` native
  comparator: Croon-corrected factor-score regression via lavaan's
  structural-after-measurement estimator (`sam(..., sam.method = "local")`,
  items treated as continuous with FIML because lavaan's local SAM does not yet
  support standard errors for categorical indicators). It is scored on the same
  truth-referenced bias and coverage metrics as the CB-SEM and PLS-SEM native
  comparators.

# cssem 0.4.0

## Bug fixes and hardening

* Fixes mediation propagation zeroing every effect when the treatment `x` is
  itself an endogenous construct: the forward pass overwrote `x` with its own
  stage-model prediction, erasing the injected shift before it could propagate.
  `cssem_mediation()`, `cssem_causal_mediation()`, and
  `cssem_moderated_mediation()` now recover the correct total, direct, and
  indirect effects for an endogenous treatment.
* `cssem_route()` now rejects `predictive`/`representational` pairs that are not
  declared structural edges instead of silently dropping them.
* `cssem_construct_card()` matches item-level warnings by exact indicator name,
  so item `a1` no longer also captures warnings for `a10`.

## New features

* Adds `cssem_evidence_report()`: the unified, causal-aware evidence artifact that
  composes the construct, effect, and causal layers into one profile -- a
  construct section (recovery, distinctiveness, warnings), an effect-surface
  section (shape, disattenuated estimate, predictive contribution, stability,
  shadow gap), and a causal-claims section (declared direct and
  interventional-mediation effects with identification and robustness). Each edge
  now carries its routed causal status instead of a hardcoded associational label,
  and every row gets a plain-language verdict derived from transparent rules over
  the raw signals -- an evidentiary profile, not a significance test. This is the
  primary artifact intended to replace the coefficient-table-plus-fit-indices
  ritual.
* Adds `cssem_causal_mediation()`: an interventional (causal) mediation estimand
  that elevates the disattenuated mediation decomposition to interventional
  total, direct, and indirect effects under a declared adjustment set. It
  enforces causal discipline the associational `cssem_mediation()` does not --
  requiring a non-empty adjustment set, requiring those confounders to be
  declared predictors of the outcome and every mediator, refusing to adjust for
  any construct downstream of the treatment, and reporting a causal-admissibility
  panel (identification strength, stage-model fit, a mediator-outcome robustness
  value, and minimum path reliability). A `causal_under_assumptions` label also
  requires a declared temporal order. For additive mediator models the g-computed
  indirect effect equals the interventional indirect effect; on a
  measurement-error benchmark the disattenuated interventional indirect recovers
  the truth (bias 0.009) that a composite-score product attenuates by ~44%.
  Exposure-induced mediator-outcome confounding and mediator interactions are not
  yet modeled and are flagged.
* Adds `cssem_causal_effect()`: a declared, adjusted causal effect on locked
  construct states, disattenuated for measurement error and adjusted for linear
  confounding. It reports the unadjusted, adjusted-attenuated, and
  adjusted-disattenuated estimates, an identification diagnostic, a
  Cinelli-Hazlett robustness value, and a reliability-sensitivity curve, and it
  requires both an adjustment set and a declared temporal order before applying
  a causal-under-assumptions label -- discipline and sensitivity that CB-SEM and
  PLS-SEM do not provide.
* Adds `estimand = "adjusted_ame"` to `cssem_causal_effect()` (and
  `cssem_causal_edge()`): the cross-fitted doubly-robust average marginal effect
  (average derivative `E[d/dx E[Y | X = x, C]]`) with an analytic
  influence-function interval. Unlike the partially-linear `"adjusted_dml"`, it
  does not assume a constant slope, so it is the correct summary when the
  treatment effect is nonlinear in the treatment; on a nonlinear dose-response
  with a skewed treatment it recovers the true average marginal effect (bias
  0.008) where the partially-linear estimand answers a different, curvature-
  weighted question (bias 0.244). Estimated on the denoised construct states and
  not disattenuated.
* Adds an optional `estimand = "adjusted_dml"` to `cssem_causal_effect()` (and
  `cssem_causal_edge()`): a cross-fitted partially-linear double-machine-learning
  estimate with flexible spline nuisances and an analytic orthogonal-score
  interval. It removes *nonlinear* confounding that a linear structural
  adjustment leaves behind -- a gain over CB-SEM's linear-only adjustment -- and
  is estimated on the denoised construct states. Prototyping found that
  disattenuating or otherwise measurement-error-correcting the DML estimate
  over-corrects in the nonlinear setting (treatment attenuation and residual
  confounding are opposite-signed) and that on denoised states the DML estimate
  is not better than the same estimator on composite scores; the estimand is
  therefore offered as flexible confounder adjustment, without claiming a
  measurement-error advantage over dedicated causal-ML.
* Adds edge routing via `cssem_route()` and `cssem_causal_edge()`: assigns every
  declared structural edge a status (associational by default, or predictive,
  representational, or causal) and prints a Path Routing Table stating each
  edge's allowed interpretation. A causal status requires an adjustment set and a
  declared temporal order, so no path is read causally by default.
* Adds moderation and moderated mediation. Declared `"A:B"` interaction terms
  enter the effect surface as product moderation effects; `cssem_simple_slopes()`
  reports conditional slopes with Johnson-Neyman regions; and
  `cssem_moderated_mediation()` reports conditional indirect effects and the index
  of moderated mediation with plain-language output. Interaction terms are
  disattenuated using the product of the constituents' reliabilities, which
  recovers the index of moderated mediation that measurement error attenuates.
  Adds a moderated-mediation validation harness.
* Adds associational mediation via `cssem_mediation()`: a simulation-based path
  decomposition (total, direct, indirect, and per-path effects) that handles
  single, parallel, and serial mediation uniformly, disattenuates linear and
  monotone edges, and reports bootstrap intervals. Adds a validation harness and
  a benchmark against native CB-SEM (`lavaan`) and PLS-SEM (`seminr`) mediation.
  On the benchmark grid the disattenuated indirect effect matches CB-SEM on bias
  and coverage and is far less attenuated than PLS-SEM.
* Propagates measurement uncertainty instead of discarding it: `cssem_fit()` now
  reports per-construct marginal reliability (`reliability`), per-respondent
  posterior SD (`score_posterior_sd`), and real posterior plausible-value draws
  (replacing the prior fixed-variance placeholder bag).
* Adds an errors-in-variables structural correction to `cssem_associate()`. For
  linear and monotone edges, structural slopes are disattenuated using the
  posterior reliability and reported with a bootstrap interval
  (`eiv_bootstrap`), recovering the true effect that composite and PLS pipelines
  attenuate. Smooth edges are reported but not yet corrected.
* Extends the structural comparator with truth-referenced metrics (structural
  coefficient bias, interval coverage, shape recovery) and adds native CB-SEM
  (`lavaan` latent SEM) and PLS-SEM (`seminr` path) structural comparators, so
  the disattenuation and shape-recovery advantages are visible and fairly scored
  against each incumbent's own structural estimates.
* Adds realistic social/behavioral validation scenarios: saturating `plateau`,
  `threshold`, and concave `diminishing` structural effects, plus
  `low_reliability`, `careless` (heteroskedastic responder noise), and `skewed`
  (floor-effect) measurement stress. Existing release gates are unchanged; new
  scenarios appear in the structural and comparator artifacts.
* Adds `cssem_respondent_information()` and a Construct Card reliability summary
  reporting per-respondent posterior SD and information weights, surfacing
  careless responding that CB-SEM and PLS-SEM cannot flag. An experimental,
  default-off inverse-variance `respondent_weighting` option is available in
  `cssem_associate()`; validation showed it does not improve point-estimate bias
  (posterior width is score-dependent), so it is not used for confirmatory
  estimates.
* Constrains the monotone shape basis to be genuinely monotone (the linear term
  was previously left free, letting a symmetric U-shape masquerade as a monotone
  effect). Strong symmetric nonlinear effects are now correctly selected as
  smooth, and false-nonlinear selection on linear and null data is lower.
* Propagates reliability-estimation uncertainty into the errors-in-variables
  bootstrap interval by re-estimating reliability on each resample, restoring
  interval coverage under low measurement reliability.

# cssem 0.3.0

* Positions the package as a v0.3.0 research release of cross-fitted
  manifestation measurement plus associational structural modeling.
* Adds cross-fitted locked-score structural selection with temporal and
  unrestricted shadow-model specification gaps.
* Adds supported-envelope reporting and deterministic measurement/structural
  validation suites for the associational release.
* Adds optional `lavaan`/`seminr` comparator artifacts that separate latent
  recovery from held-out downstream association-preservation benchmarks, with
  success-rate reporting for handoff-ready summaries.
* Adds structural comparator artifacts that hold the associational selector
  fixed while swapping score engines, so shape-selection and shadow-gap
  benchmarks can show where CS-SEM specifically stands out.
* Adds a coverage-adjusted structural comparator summary so high structural
  fit can be interpreted alongside partial score coverage in external
  comparator handoffs.
* Keeps the release scope explicitly non-causal: no causal claims, formative
  constructs, or global SEM fit indices are supported.

# cssem 0.2.0

* Adds deterministic measurement and associational-structure validation suites.
* Adds temporal and unrestricted shadow-gap release gates and a supported
  operating-envelope report.

# cssem 0.1.1

* Initial research release of the CS-SEM measurement foundation.
* Adds cross-fitted construct states for theory-declared manifestation blocks.
* Adds marginal graded-response estimation for ordinal indicators, EAP scoring,
  measurement diagnostics, and deterministic validation simulations.

# cssem 0.1.0

* Project initialization.

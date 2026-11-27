# Calibration of corrected-path p-values

**Status:** the pre-registered study completed on 2026-11-27
([run 45974910808](https://github.com/imh-ds/cssem/actions/runs/45974910808),
commit `e8b3f32`). All 36,000 replications are present with no errors. All 42
linear-declared null cells fall inside the registered pass band, 7 of them with
a flag. The result covers the data conditions listed under
[Design](#design) and nothing else. Within them the test leans slightly
liberal, most at 150 respondents, and has much less power than a test on
error-free states.

## Question

`associate()` reports `corrected_p`, a two-sided percentile-bootstrap p-value
for a zero errors-in-variables corrected path, when `eiv_bootstrap` is above
zero. This study asks how often it rejects at .05 when respondents answer items,
scores come from `fit_states()`, and the path is truly zero or small.

## Acceptance rule

Fixed before any study result existed, and written in the header of the study
script:

- Per null cell of the tested path, the share of replications with
  `corrected_p < .05` passes between .025 and .075 (Bradley's liberal
  criterion) and is also flagged outside .04 to .06.
- The point estimate decides. Monte Carlo intervals do not change a verdict.
- The verdict covers the 42 cells with declared linear paths. The 36
  shape-search cells use the same band but are reported separately.
- No replication is dropped for being stabilized or non-converged.

## Design

Latent `X1` and `X2` are standard normal with correlation `rho`.
`Y = 0.5 X1 + b2 X2 + error`, with unit variance. The tested path is
`X2 -> Y`. Each construct has four items, `loading * state + normal error`,
used as continuous values or cut at -1.2, -0.4, 0.4 and 1.2 into five ordinal
categories. All three constructs share one item type. Data are complete.

| Factor | Levels |
| --- | --- |
| n | 150, 400, 800 |
| Item loading | .55, .80 (estimated reliability about .61 to .66 and .85 to .88) |
| Item type | ordinal, continuous |
| rho | 0, .3, .6 |
| b2 | 0 (2,000 replications per cell), .10 and .20 (1,000 per cell) |

- **Stress arm** (6 null cells): `rho = .6`, `X1` loading .55, `X2` and `Y`
  loading .80, so the predictor with the real effect is the poorly measured one.
- **Shape-search arm** (36 null cells): the same fits analysed with `Y ~ X1 + X2`
  and the default `auto` shapes.
- **Analysis:** `fit_states()` with default settings except
  `diagnostics = FALSE`; `associate()` with `Y ~ linear(X1) + linear(X2)`,
  `eiv_bootstrap = 999`, `shadow_scope = "unrestricted"`.
- **Shared fits:** the outcome and `X2` variants of a replication were fitted in
  one measurement model, which gives results identical to separate fits (checked
  by the script). Cells with the same n, loading and item type therefore share
  random numbers, and their Monte Carlo errors are correlated.

With 2,000 replications the Monte Carlo 95% interval around a rate of .05 is
about +/-.010; with 1,000 replications a power estimate is within about +/-.031.

## Type I error, declared linear paths

Share of replications rejecting a true-zero `X2 -> Y` path at .05. `*` marks a
flagged cell (outside .04 to .06). Every cell passes. The last two columns show
ordinary least squares on the same locked scores at `rho = .6`, and the share
of replications in which any of the three measurement models reached its
iteration cap.

| Items | Loading | n | rho = 0 | rho = .3 | rho = .6 | Uncorrected OLS at rho = .6 | Not converged |
| --- | --- | --- | --- | --- | --- | --- | --- |
| ordinal | .55 | 150 | .052 | .059 | .058 | .165 | 72% |
| ordinal | .55 | 400 | .053 | .051 | .060 | .364 | 5% |
| ordinal | .55 | 800 | .046 | .048 | .058 | .638 | 0% |
| ordinal | .80 | 150 | .053 | .054 | .050 | .097 | 1% |
| ordinal | .80 | 400 | .053 | .050 | .048 | .164 | 0% |
| ordinal | .80 | 800 | .052 | .048 | .050 | .278 | 0% |
| continuous | .55 | 150 | .056 | .045 | .052 | .155 | 13% |
| continuous | .55 | 400 | .053 | .052 | .056 | .361 | 0% |
| continuous | .55 | 800 | .042 | .048 | .060* | .595 | 0% |
| continuous | .80 | 150 | .069* | .066* | .060* | .088 | 0% |
| continuous | .80 | 400 | .048 | .052 | .054 | .143 | 0% |
| continuous | .80 | 800 | .045 | .046 | .050 | .207 | 0% |

Stress arm:

| Items | n | corrected_p (95% Monte Carlo interval) | Uncorrected OLS | Bias of the null estimate | Not converged |
| --- | --- | --- | --- | --- | --- |
| ordinal | 150 | .073* (.062 to .085) | .334 | .029 | 34% |
| ordinal | 400 | .060* (.051 to .072) | .683 | .010 | 2% |
| ordinal | 800 | .057 (.048 to .068) | .927 | .008 | 0% |
| continuous | 150 | .062* (.053 to .074) | .306 | .020 | 5% |
| continuous | 400 | .051 (.042 to .062) | .676 | .011 | 0% |
| continuous | 800 | .060 (.050 to .071) | .917 | .005 | 0% |

"Bias" is the mean latent-standardized estimate of the zero path.

### The test is slightly liberal

Passing the band is not the same as holding .05 exactly.

- Pooled over the 42 cells the rate is .054, and 29 cells are above .05.
- Nine cells have a Monte Carlo interval entirely above .05 and none entirely
  below it. About two intervals would miss by chance if every cell were exact.
- The largest rate, .073, passes, but its interval reaches .085, above the
  .075 limit.

| n | Mean rejection at .01 (max) | Mean rejection at .05 (max) | Mean rejection at .10 (max) |
| --- | --- | --- | --- |
| 150 | .011 (.017) | .058 (.073) | .111 (.136) |
| 400 | .010 (.015) | .053 (.060) | .107 (.119) |
| 800 | .007 (.011) | .051 (.060) | .100 (.107) |

The bootstrap standard error tracks the sampling standard deviation of the
tested estimate closely (ratio .96 to 1.08 over all linear cells). The 95%
percentile interval covered zero in 92.4% to 95.4% of replications in null
cells. It excluded zero slightly more often than `corrected_p` fell below .05
(by up to .008), because the p-value adds one draw to its numerator and
denominator.

## Shape search

With default `auto` shapes all 36 null cells pass and 6 are flagged (rates .043
to .070). The tested path was selected as smooth, so had no p-value, in 0.75% to
2.1% of replications per cell. Rates are conditional on a p-value being
reported. Where it was reported it equalled the declared-linear p-value, so the
search changed which replications had a p-value, not its value. All truths in
this study are linear: nothing here concerns p-values when a relation is curved.

## Power

Rejection at .05 for the tested path, averaged (and ranged) over item type and
rho. The last column applies ordinary least squares to the true latent states,
which no analysis of item data can use; it shows what measurement error costs.

| True X2 path | Loading | n | corrected_p: mean (range) | Same test on true latent states: mean |
| --- | --- | --- | --- | --- |
| .10 | .55 | 150 | .108 (.093 to .119) | .266 |
| .10 | .55 | 400 | .205 (.152 to .240) | .582 |
| .10 | .55 | 800 | .350 (.213 to .442) | .854 |
| .10 | .80 | 150 | .183 (.151 to .207) | .257 |
| .10 | .80 | 400 | .408 (.320 to .491) | .577 |
| .10 | .80 | 800 | .665 (.483 to .767) | .855 |
| .20 | .55 | 150 | .282 (.206 to .319) | .779 |
| .20 | .55 | 400 | .592 (.386 to .733) | .992 |
| .20 | .55 | 800 | .846 (.624 to .958) | 1.000 |
| .20 | .80 | 150 | .576 (.472 to .664) | .776 |
| .20 | .80 | 400 | .929 (.821 to .973) | .993 |
| .20 | .80 | 800 | .997 (.987 to 1.000) | 1.000 |

- Correlated predictors cost power. With loading .55 and a path of .20, mean
  power was .66 at `rho = 0` and .44 at `rho = .6`.
- Ordinal items gave a little less power than continuous items (.69 against .72
  at a path of .20).
- At `rho = 0`, where uncorrected OLS held its error rate reasonably (.046 to
  .062), it had higher power than `corrected_p` in 20 of 24 cells, by .014 on
  average and at most .042. At `rho > 0` its higher power is not comparable,
  because it also rejects true-zero paths far too often.

## Reliability and bias

The correction uses the posterior reliability estimate, which overstated the
squared correlation between score and true state at small n. The effect of the
real predictor was then under-corrected, and part of it leaked into the zero
path in the stress arm.

| Items | Loading | n | Estimated reliability | Squared correlation with the true state | Mean X1 estimate (true .50), range over rho |
| --- | --- | --- | --- | --- | --- |
| ordinal | .55 | 150 | .629 | .573 | .445 to .459 |
| ordinal | .55 | 400 | .614 | .594 | .483 to .486 |
| ordinal | .55 | 800 | .610 | .598 | .489 to .492 |
| ordinal | .80 | 150 | .857 | .840 | .489 to .491 |
| ordinal | .80 | 400 | .852 | .846 | .496 to .497 |
| ordinal | .80 | 800 | .851 | .846 | .498 to .499 |
| continuous | .55 | 150 | .659 | .609 | .454 to .461 |
| continuous | .55 | 400 | .643 | .626 | .483 to .487 |
| continuous | .55 | 800 | .638 | .630 | .493 to .494 |
| continuous | .80 | 150 | .884 | .870 | .492 to .494 |
| continuous | .80 | 400 | .879 | .874 | .496 to .496 |
| continuous | .80 | 800 | .878 | .875 | .499 to .500 |

## Convergence

The default iteration cap was often reached with weakly loading items at 150
respondents. Rejection rates did not differ in a consistent direction:

| Cells (pooled over rho) | Not converged | Rejected at .05, converged | Rejected at .05, not converged |
| --- | --- | --- | --- |
| ordinal, loading .55, n = 150 | 72% | .051 (n = 1677) | .059 (n = 4323) |
| stress arm, ordinal, n = 150 | 34% | .078 (n = 1326) | .062 (n = 674) |
| continuous, loading .55, n = 150 | 13% | .051 (n = 5239) | .050 (n = 761) |
| ordinal, loading .55, n = 400 | 5% | .055 (n = 5671) | .052 (n = 329) |

Convergence depends on the data drawn, so this is not a controlled comparison,
and refitting with more iterations was not studied.

## Not validated

- **Stabilized corrections.** None occurred in any of the 454,021 corrected
  estimates (the lowest predictor reliability was .36, above the .15 floor), so
  the p-value's behaviour when `eiv_stable` is `FALSE` is unknown.
- Non-normal latent states, skewed or uneven item categories, item or category
  counts other than those above, mixed item types within a model.
- Missing item data, cross-loadings, residual dependence, careless responding.
- `manifest()` covariates, interactions, curved true relations, smooth edges,
  more than two predictors, mediated or multi-equation structures.
- Samples outside 150 to 800, loadings outside .55 to .80, and negative
  predictor correlations or ones above .6.
- Adjustment for testing several paths.
- User-supplied `reliability`, `respondent_weighting = "information"`, clustered
  data, categorical outcomes, and constrained fits.
- Fewer than 999 bootstrap draws.
- Interval coverage of nonzero paths, which was not evaluated.

## Reproduce

[tools/validation/path-p-item-calibration.R](../tools/validation/path-p-item-calibration.R)
simulates, fits, shards and summarizes the study;
[the workflow](../.github/workflows/path-p-calibration.yaml) runs it from a
pushed `eiv-p-sim-smoke-*` or `eiv-p-sim-full-*` tag. From a checkout with
cssem installed:

```sh
Rscript tools/validation/path-p-item-calibration.R --mode=check
Rscript tools/validation/path-p-item-calibration.R --mode=run --tier=full \
  --shard=1 --shards=120 --workers=4 --outdir=eiv-p-out
Rscript tools/validation/path-p-item-calibration.R --mode=summarise \
  --tier=full --indir=eiv-p-artifacts --outdir=eiv-p-combined
```

The run used R 4.6.0 on Ubuntu 24.04, cssem 0.5.0 and about 420 core-hours of
measurement and structural fitting. A four-replication smoke run
([45973630916](https://github.com/imh-ds/cssem/actions/runs/45973630916))
passed its timing gate first and is not part of the results. The figures above
come from the `cells.csv` summary of the `eiv-p-full-results` artifact. The
per-replication files, which include locked scores and posterior standard
deviations for rescoring without refitting, are the `eiv-p-full-shard-*`
artifacts. GitHub deletes all of them on 2027-02-25.

An earlier [score-level pilot](../tools/validation/path-p-null-pilot.R), which
simulated construct scores directly, rejected true-zero paths at .048 to .064.

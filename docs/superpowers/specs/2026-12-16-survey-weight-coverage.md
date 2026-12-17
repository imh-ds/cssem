# Survey weights: interval coverage simulation (CSEM-31, stage 5)

Status: owner asked to build and pilot (2026-12-16). Harness in
`R/survey-weight-validation.R`, workflow
`.github/workflows/survey-weight-sim.yaml`. The full run finished on 2026-12-17; see Results.

## Question

With respondent weights only (no strata or clusters), do the 95% intervals and
.05 tests reported by weighted `cssem` fits behave as stated?

Point estimates have unit tests (equal weights reproduce the unweighted result;
unequal selection is recovered). Intervals have no evidence yet.

## Population

Latent X and W are standard normal. g, k and h are independent fair coin flips
that drive selection. g changes the slopes on X, k the slope of Y on M, and h
changes none.

- M = b1(g) X + .2 W + b3(g) X*W + error
- Y = b2(k) M + 0 X + 0 W + error
- Z (ordinal, 4 categories) from a proportional-odds model with b4(g) X + 0 W

b1 and b4 are .6 when g = 1 and .2 when g = 0; b3 is .3 and .1; b2 is .6 when
k = 1 and .2 when k = 0.

X, W, M and Y are each measured by four five-category items (loading .75).
Z is one observed column.

## Design

| Factor | Levels |
| --- | --- |
| Weight ratio (largest to smallest) | 1 (equal), 3, 9 |
| Sample size | 500, 1500 |

Six cells, 1,000 replications each. Selection probability rises with g, k and
h; the weight is its inverse, and the ratio is split equally between the three
on the log scale. Ratio 1 is the control: a failure there is not caused by
weighting. The design effect is about 1.1 at ratio 3 and 1.5 at ratio 9.

Every replication fits one measurement model and one structural model, so all
quantities below come from the same data:

| Quantity | Function | Null case | Non-null case |
| --- | --- | --- | --- |
| Corrected path | `associate(eiv_bootstrap = 499)` | X to Y, W to Y | X to M, M to Y |
| Corrected interaction | same | (none) | X:W on M |
| Ordinal path (sandwich) | same | W to Z | X to Z |
| Conditional slope | `conditional_slopes()` | (none) | X on M at W = -1, 0, 1 |
| Indirect effect | `indirect_effect()` | (none) | X to Y through M |
| Causal effect (linear) | `causal_effect()` | (none) | M to Y given X, W |
| Causal effect (`adjusted_dml`) | `causal_effect()` | (none) | M to Y given X, W |
| Group difference | `group_comparison()` | split on h; split on g for Y on M | split on g for M on X |

The null group split is on h on purpose: the two groups then have different
weight distributions but equal slopes, which is where permuting labels could go
wrong.

## Target values

`cssem` does not remove all attenuation from every quantity (interactions,
ordinal paths and DML in particular), so coverage of the latent value would mix
bias with interval quality. Each quantity is therefore compared with its
**population value on the estimator's own scale**: the same model fitted without
weights to four samples of 25,000 drawn directly from the population, averaged.
Paths that are zero by construction, the group split on h, and the split on g for Y on M, have target 0. Bias against
the latent value is reported separately and is not gated.

## Gates

Proposed, per quantity and cell, with 1,000 replications (Monte Carlo standard
error about .007 at .95):

- **Pass:** coverage .935 to .965; rejection under a null .036 to .064.
- **Marginal:** coverage .92 to .98; rejection .02 to .08.
- **Fail:** outside the marginal band.

Also reported without a gate: the ratio of mean reported standard error to the
standard deviation of the estimates, and, for the naive M to Y slope, the
coverage of a weighted regression with robust standard errors on the same
scores as a benchmark.

If intervals fail at every weight ratio including 1, the cause is not the
weights. If they fail only as the ratio grows, the first suspect is that the
bootstrap holds the measurement model fixed, and the follow-up is to refit it
in each replicate on a smaller number of replications.

## Change after the pilot

The first population let g set both the X to M and the M to Y slope. That gives
X a small direct effect on Y (about 0.031) in the mixed population, so it was
not a null. The M to Y slope now depends on a third independent selection
variable k, and the weight ratio is split equally between g, k and h. The group
split on g for Y on M is therefore a second null check. Pilot results from the
first population are not reused.

## Cost

A smoke test on this laptop, with the measurement fit capped at 10 to 20
iterations as in earlier studies, ran one replication (n = 500, 99 resamples)
in 43 s. The earlier 3-minute timing used default settings. The pilot (3 of 120
shards, plus the target jobs) sets the real figure for the full run. The
repository is public, so standard runners carry no minute charge.

## Build

Follow the categorical-interaction study: `R/` harness, shard and combine
scripts in `inst/scripts/`, one workflow with a tag trigger, raw results cached
per shard so a failed shard reruns alone.

## Decisions

The owner accepted 1,000 replications per cell and the gates above. Open: if
weights in the real data differ by much more than 9 to 1, raise the top level.

## Results

Full run 50007528153 (commit 360495e, 2026-12-17): 6,000 replications, no failed
jobs, 99.9% of measurement fits converged.

| Gate | Pass | Marginal | Fail |
| --- | --- | --- | --- |
| Coverage (quantity by cell) | 79 | 4 | 1 |
| Rejection under a null | 32 | 4 | 0 |

- **Fail:** `causal_effect(estimand = "adjusted_dml")`, ratio 9, n = 500:
  coverage .909. The same cell at n = 1500 gave .948, and `adjusted_linear` was
  .953 to .962 in all six cells. The cause was examined afterwards (next
  section).
- **Marginal coverage:** conditional slope at W = -1, n = 500, ratios 1 and 3
  (.932, .934); corrected Y on M, ratio 3, n = 1500 (.967); corrected Y on X,
  ratio 9, n = 1500 (.933, rejection .067).
- **Marginal rejection, otherwise conservative:** group differences on h,
  .027 to .035 in three cells.
- Bias against the estimator-scale target was at most .014 in every cell.

Limits: design effect up to about 1.5; no strata or clusters; normal latent
variables, four five-category items per construct; n = 500 and 1500. Not
simulated: binary outcomes, `marginal_contrast()`, `adjusted_ame`,
`conditional_indirect_effect()`, `causal_indirect_effect()`. Group differences
were checked for false positives and have no interval.

The run predates the change to the interaction correction in pull request 16.
Comparing both versions on three datasets (n = 500, ratio 9), estimates moved by
at most .004 and interval ends by at most .016. The full study was not rerun.

## The `adjusted_dml` shortfall

The flexible estimands reused the three measurement folds for cross-fitting.
400 refits of the failing cell, with the full run's seeds:

| Splits used by DML | SE / empirical SD | Coverage |
| --- | --- | --- |
| Measurement folds (3) | .893 | .920 |
| 3 new random splits | .912 | .920 |
| 5 new random splits | .962 | .935 |

Five splits lowered the spread of the estimates by about 8% (bootstrap 90%
interval 4 to 12%). A bias of about -.01 remains. `causal_effect()` now draws five
splits of its own for `adjusted_dml` and `adjusted_ame`. The full study was not
rerun, and `adjusted_ame` was not tested for coverage.

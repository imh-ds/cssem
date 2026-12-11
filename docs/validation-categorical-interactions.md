# Interactions on categorical outcomes: simulation check

Harness: `validate_categorical_interaction()` with the full
`categorical_interaction_manifest()`. Run 48679260472 (tag `interaction-sim-1`,
commit `b07ba35`, package 0.6.0, seed 20261210): 22 conditions, 500
replications each, 60 of 60 shards, no failed jobs.

## Design

* Two correlated predictors (r = .3), each measured by four four-category items
  with loadings of .7. The outcome is one observed item from a cumulative-logit
  model with latent coefficients .6 and .4 and an interaction of 0 or .15.
* Outcome distributions: balanced (four equal categories), top-heavy
  (5%, 10%, 25%, 60%) and binary (20/80). n = 1,000 or 7,000.
* Some conditions gate one of the interacting predictors (about 60% of rows
  used) or add 24 groups with an intraclass correlation of .1.
* `cssem` is `associate()` with an ordinal or binomial outcome. `gaussian` treats
  the outcome as continuous (least squares on the locked scores, HC3 standard
  errors) and is reported for comparison only.

## Gates

The gates are provisional and apply to `cssem` only. Without an interaction, the
rejection rate at .05 must be within two Monte Carlo standard errors of .05
(about 3% to 7%). With one, the mean standard error divided by the empirical
standard deviation must lie between .9 and 1.1. All 22 conditions passed:
rejection rates were 3.8% to 6.2% and standard error ratios .93 to 1.04.

## Results

| Outcome | n | Interaction | Gate | Groups | cssem rejects | cssem SE ratio | cssem estimate / true | gaussian rejects |
|---|---|---|---|---|---|---|---|---|
| balanced | 1000 | 0 | info | 0 | 4.0% | 1.02 |  | 5.2% |
| balanced | 1000 | 0 | none | 0 | 6.2% | 0.98 |  | 5.8% |
| balanced | 1000 | 0.15 | info | 0 | 24.0% | 1.04 | 0.69 | 17.8% |
| balanced | 1000 | 0.15 | none | 0 | 41.4% | 0.98 | 0.71 | 39.0% |
| balanced | 7000 | 0 | info | 0 | 4.0% | 1.01 |  | 5.2% |
| balanced | 7000 | 0 | none | 0 | 4.8% | 0.98 |  | 4.6% |
| balanced | 7000 | 0 | none | 24 | 5.2% | 0.99 |  | 6.2% |
| balanced | 7000 | 0.15 | info | 0 | 93.0% | 0.99 | 0.69 | 81.8% |
| balanced | 7000 | 0.15 | none | 0 | 99.8% | 0.98 | 0.72 | 99.6% |
| balanced | 7000 | 0.15 | none | 24 | 99.8% | 0.99 | 0.69 | 98.6% |
| binary | 7000 | 0 | none | 0 | 3.8% | 1.04 |  | 99.6% |
| binary | 7000 | 0.15 | none | 0 | 87.6% | 1.04 | 0.69 | 20.8% |
| topheavy | 1000 | 0 | info | 0 | 5.0% | 1.00 |  | 19.6% |
| topheavy | 1000 | 0 | none | 0 | 5.8% | 0.99 |  | 40.2% |
| topheavy | 1000 | 0.15 | info | 0 | 19.0% | 1.03 | 0.72 | 5.8% |
| topheavy | 1000 | 0.15 | none | 0 | 32.4% | 0.93 | 0.71 | 5.6% |
| topheavy | 7000 | 0 | info | 0 | 5.0% | 1.04 |  | 88.8% |
| topheavy | 7000 | 0 | none | 0 | 4.8% | 0.96 |  | 99.0% |
| topheavy | 7000 | 0 | none | 24 | 5.6% | 1.03 |  | 97.0% |
| topheavy | 7000 | 0.15 | info | 0 | 79.4% | 1.04 | 0.67 | 7.2% |
| topheavy | 7000 | 0.15 | none | 0 | 97.6% | 1.00 | 0.70 | 4.6% |
| topheavy | 7000 | 0.15 | none | 24 | 96.2% | 1.00 | 0.66 | 6.0% |

## What this means

* The ordinal and binomial tests kept their false-positive rate and their
  standard errors matched the spread of the estimates.
* Interaction estimates averaged 66% to 72% of the latent value. The likely
  reason is measurement error in the predictor scores, which is not corrected for
  categorical outcomes. Read the size of an interaction as conservative.
* Power is limited at n = 1,000 (19% to 41%) and higher at n = 7,000 (79% or more).
* Treating a top-heavy or 20/80 outcome as continuous is not safe for
  interactions. With no true interaction it rejected in 20% to 99% of top-heavy
  replications and 99.6% of binary ones. With a true interaction it rejected in
  only 5% to 7% of top-heavy replications.

## Not covered

Other numbers of items or categories, other interaction sizes, non-logit
errors, curved main effects, group effects that are related to the predictors,
and cluster-robust inference (the standard errors ignore clusters).

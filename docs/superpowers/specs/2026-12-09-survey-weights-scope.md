# Survey weights: scope proposal (CSEM-31)

Status: proposal for owner sign-off. Nothing here is implemented. Owner
priority 5 of 5 ("nice to have, not needed now").

## Today

`fit_states(design = )` rejects `weights`, `strata`, `fpc`, `replicate_weights`
and `design_based_se` with an explicit message (`R/design.R`,
`.reject_unsupported_design_fields()`). `respondent_weighting = "information"`
is posterior precision weighting, not a survey weight, and must stay separate.

## Where a weight would have to enter

| Stage | Where | What changes |
| --- | --- | --- |
| Measurement | `.measurement_objective()`, `.update_item_encoders()` in `R/encoder.R` (and the higher-order E/M steps in `R/higher-order.R`) | Each respondent's log-likelihood and posterior contribution is multiplied by the weight in the M-step and in the objective. The E-step posteriors stay per respondent. |
| Score standardization | locked-score centering and scaling, reliability | Weighted mean and variance; reliability from the weighted error variance. |
| Structural | `.eiv_coefficients()` already takes `weights`; shape models in `.fit_shape_model()` and the cross-validated metrics | Weighted moments exist for EIV; the shape fits and CV error need weights. |
| Uncertainty | row and cluster bootstraps in `R/structure.R`, `R/mediation.R`, `R/moderation.R`, `R/bootstrap.R` | A bootstrap that ignores the design is wrong for weighted data: it needs replicate weights or a design-aware resample (strata and clusters). |
| Accounting | sample ledger, `n_used` | Report nominal rows and the effective sample size (Kish). |

## Proposed slices

1. **Weighted point estimates.** `design = list(weights = <column or vector>)`
   flows to the encoder, scores and structural fits. Strata, fpc and
   replicate weights stay rejected. Intervals come from a clearly labelled
   row bootstrap with a warning that it ignores the design (or are withheld).
   Validation: a population with unequal selection probabilities, where the
   unweighted fit is biased and the weighted fit recovers the population slope.
2. **Design-aware intervals.** Accept `replicate_weights` (jackknife, BRR,
   bootstrap) and cluster/strata resampling so intervals reflect the design.
   Validation: coverage under stratified, clustered, unequal-weight designs.
3. **Interplay.** Weights with gated constructs, within/between effects and
   information weighting: refuse at first, support later.

## Decisions needed

- Is slice 1 alone worth shipping, with the interval limitation stated, or
  should weights ship only with design-aware intervals (slices 1 and 2)?
- Weights as a column name, a vector, or both? (The cluster argument takes both.)
- Normalise weights internally (to mean 1) and say so, or require the caller to?
- Should respondents with a zero or missing weight leave the sample (ledger
  reason `zero_weight`), or be an error?

## Not in scope

Finite-population corrections, calibration or raking, nonresponse weight
construction, and multilevel weights (level-1 and level-2 weights).

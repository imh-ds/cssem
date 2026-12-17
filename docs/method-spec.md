# CS-SEM v0.6.0 method contract

CS-SEM estimates cross-fitted construct states for theory-declared,
one-dimensional manifestation constructs, then models declared structural
relationships on those locked scores. Its structural layer is associational by
default. A public causal estimand is a separate workflow with explicit
adjustment and temporal-order declarations; those declarations do not establish
that causal identification assumptions hold.

## Measurement declarations and scores

Use `specify_measurement()` with `ordinal()`, `continuous()`, `mixed_items()`,
or `manifest()` declarations. Each estimated construct must have at least two
unique indicators; an indicator may belong to one construct only. A manifest
declaration passes one observed column directly into the structural model and
does not fit a measurement encoder.

Ordinal indicators use ordered whole-number category codes. Their measurement
likelihood is graded-response; continuous indicators use a linear-Gaussian
item likelihood. `mixed_items()` combines these item types within one
construct, and the encoder fits them together on a common latent grid rather
than inferring a scale from observed values. Keys of `1` and `-1` orient items
before estimation. The fit returns out-of-fold posterior-mean scores; by
default, construct scores are standardized. Manifest columns are standardized
by default as well; `manifest(..., standardize = FALSE)` preserves their
observed units. A manifest reliability is an assertion supplied by the user
(default `1`), not an estimate from the single column.

`fit_states()` cross-fits the measurement encoder: each respondent's locked
score comes from an encoder trained without that respondent's fold. Full-data
encoders support scoring new records. The default `missing_policy = "partial"`
uses each observed item and omits missing item likelihood terms; `"listwise"`
excludes incomplete rows, and `"error"` rejects them. Structural handling is a
separate step: `associate()` defaults to `missing_policy = "available"`, which
fits each equation on the respondents observed on its own constructs;
`"complete"` drops a respondent from every equation if any score is missing. `sample_accounting()` reports the affected rows
and counts. `retain_data = FALSE` omits retained training frames and raw
row-aligned cluster labels while leaving score-based analysis, provenance,
scoring, and prediction available. Bootstrap refits and row-dependent
measurement diagnostics need the original rows and therefore require
`retain_data = TRUE`.

Missing responses under the default `"partial"` policy:

| Case | Locked or new-record score | Structural stage (`associate()`, `"complete"`) |
|---|---|---|
| Some items of a multi-item construct missing | Posterior from the observed items | Retained |
| Every item of a construct missing | Prior mean (near zero); counted `prior_only` | Excluded |
| A manifest value missing | `NA` | Excluded |

In text columns, empty or blank strings and the literal `"NA"` are read as
missing, as `read.csv()` does by default. Other non-numeric text in a
continuous or manifest column, and ordinal codes that are fractional, non-finite,
or outside the integer range, are errors rather than silent coercions.
`score_states()` applies the same rules to new records.

Per-respondent posterior widths and latent-state draws are exposed as
experimental research outputs. They are not calibrated confidence intervals
and are not part of the release-validation evidence. Likewise,
`respondent_weighting = "information"` is experimental and is not a survey
weighting method.

## Higher-order constructs, gated constructs, clusters and weights

`higher_order()` declares a two-level reflective construct. The higher-order
state and its first-order components are estimated jointly by marginal
likelihood, so their scores, reliabilities and corrections share one model.
Paths between a block and its own components are rejected.

`gated(items, given = ~ condition)` declares a construct asked only when a
condition on observed columns holds. Other rows get no score and are counted
as skipped, apart from nonresponse. Each structural equation uses the rows
where all its constructs were asked, with reliability re-derived on those rows,
and indirect effects combine paths only within one shared population.
Estimates describe the eligible population.

`unique_effects()` adds an item's leave-one-item-out predictive residual, or a
component's specific-factor score, to an outcome's linear Gaussian equation.
An omnibus test per block is the identified question; per-unit results are one
at a time.

`associate(effect_level = "within")` centers locked scores on cluster means;
`"between"` regresses cluster means and removes the within-cluster variance and
covariance they carry. Intervals resample whole clusters. This is not
multilevel SEM: there are no random slopes or cluster-level predictors.

`fit_states(design = list(weights = ))` weights the measurement model, score
standardization, reliability, linear paths and interactions. Binary and ordinal outcomes use
weighted likelihood with robust (sandwich) errors. Intervals and p-values
do not account for the sampling design, and strata, finite-population
corrections and replicate weights are rejected.

Evidence and limits for each are in the [capabilities
table](capabilities.md).

## Structural selection and effect summaries

`specify_structure()` declares one formula per outcome. Undeclared shape
markers default to `auto`, which compares a linear term, constrained monotone
increasing/decreasing terms, and natural splines with the requested degrees of
freedom (3 and 4 by default). `auto_monotone()` compares only linear and the two
monotone directions. `linear()`, `monotone_increasing()`,
`monotone_decreasing()`, and `smooth()` constrain the candidates for that
declared edge. These names are formula markers interpreted by
`specify_structure()`; they are not standalone model functions. At most one
nonlinear edge is retained per outcome. Curvature is tested against the linear
baseline, and repeated cross-validation and a parsimony rule help choose among
predictively similar candidates. This is a selection procedure, not a causal
test or a general search over every possible model.

Formula `A:B` terms are explicit product interactions. They are included only
when declared; shape markers cannot wrap an interaction. The selector does not
discover unlisted interactions, latent interactions, cycles, or feedback.
Declared outcome families are Gaussian by default, with optional binomial and
ordinal logit structural outcomes. Categorical outcomes support linear main effects
and declared interactions ([simulation check](validation-categorical-interactions.md)), and do not support
errors-in-variables correction,
information weighting, or constrained paths.

`associate()` reports selected shapes, predictive effect evidence, and
temporal/unrestricted shallow-tree shadow comparisons. Shadow gaps measure
relative predictive performance under the declared comparison; neither the
gaps nor the selected arrows establish causal direction. For eligible Gaussian
linear, monotone, and product terms, a reliability-based errors-in-variables
correction is available when reliability is available. It uses a stabilized
predictor-error covariance adjustment; reliability floors or covariance
shrinkage can affect estimates, and the correction is not an accuracy
guarantee. Smooth edges are not corrected. Optional bootstrap intervals
condition on selected shapes unless a workflow explicitly repeats selection.

With `eiv_bootstrap` above zero, each corrected path also reports a bootstrap
standard error (`corrected_se`) and a two-sided percentile-bootstrap p-value for
a zero corrected coefficient (`corrected_p`). The p-value conditions on the
locked scores and selected shapes and is not adjusted for multiple paths. A
[calibration study](validation-corrected-p.md) through the item-level workflow
found type I error of .042 to .073 at nominal .05 for two correlated predictors
with normal states, four items per construct, complete data, linear paths, and
150 to 800 respondents. It does not cover stabilized corrections or conditions
outside that design. See [corrected-path
p-values](associational-structure.md#p-values-for-corrected-paths).

`cssem_constraint()` declares equal or fixed linear locked-score coefficients,
estimated by pooled constrained least squares. A constrained fit reports no
errors-in-variables corrected estimates, standard errors, or p-values.
`indirect_effect()` decomposes it on the naive constrained coefficients, and
`causal_effect()`, `causal_indirect_effect()`, and causal routing refuse it.
`group_comparison()` applies the constraints within each group, so an
equality-linked value may differ between groups and a fixed path has no
contrast; its permutation p-values are label-randomization diagnostics.
`marginal_contrast()` bootstrap replicates are refit under the constraints, and
a fixed path has no interval. See [contrasts and constrained
paths](associational-structure.md#contrasts-and-constrained-paths).

The package also provides separately named associational indirect effects,
conditional effects, and causal estimands. Associational path decomposition
does not become causal by being called mediation. Causal estimands require
their documented design declarations, and software cannot verify consistency,
positivity, no unmeasured confounding, correct measurement, or the substantive
adequacy of an adjustment set from the data alone.

`causal_design()` distinguishes typed causal arrows from associational links
and records assumption statuses as analyst declarations. Its audit checks DAG
structure and graph-implied backdoor adjustment; a passing audit establishes
only consistency with that declared graph. Direct and mediation estimands can
use the audit to prevent unsupported graphs from receiving a causal label.
Continuous-treatment residual variation is reported as a support proxy, not a
positivity test. `causal_validation_manifest()` and `validate_causal()` compare
estimates with independent targets across six seeded score-level scenarios;
these simulations do not refit measurement models or verify assumptions for a
real study.

## Evidence and boundaries

The release artifact records recovery for named simulation scenarios.
`supported_envelope()` returns the thresholds, job counts, convergence, and
release-gate status from that checked-in artifact. The validated ordinal
measurement envelope is narrower than the set of implemented scale
declarations: one-dimensional ordinal blocks with at least four indicators,
sample size at least 200, loading at least 0.70, and at most 10% item
missingness. Cross-loadings, strong construct overlap, sparse categories, and
local dependence remain exploratory conditions. Structural and mediation
validation artifacts likewise describe only their registered scenarios and
metrics. They are not universal guarantees, sample-size rules, power analyses,
or evidence for an untested study design. See the [capabilities and evidence
table](capabilities.md) and checked-in
[`validation_results`](../tests/internal/validation_results/).

CS-SEM is not a global covariance-structure SEM. It does not fit covariance
matrices or report chi-square, CFI/TLI, RMSEA, or SRMR. Formative constructs,
higher-order structures beyond two levels, cross-loadings, correlated item
errors, and simultaneous feedback models are outside the current estimator. Comparator
engines are dependency-light validation proxies, not replacements for a full
`lavaan` covariance SEM or production `seminr` PLS-SEM implementation.

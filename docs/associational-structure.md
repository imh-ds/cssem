# Associational structural layer

associate() takes a fitted measurement object and a theory-declared
cssem_structure, then models the locked construct states. Structural
relationships are associational by default. The declared graph and its
predictive results do not by themselves identify causal direction. Causal
effects and both associational and causal indirect-effect estimands are
separate public workflows with distinct assumptions; see the
[method specification](method-spec.md).

## Declare a model and select shapes

Declare outcomes with specify_structure() formulas. Unwrapped predictors use
the "auto" policy. Formula markers let a theory specify the candidate shape
for an edge:

    structure <- specify_structure(
      Quality ~ auto_monotone(Trust),
      Loyalty ~ linear(Trust) + Quality,
      order = c("Trust", "Quality", "Loyalty")
    )

auto compares linear, monotone-increasing, monotone-decreasing, and
natural-spline forms (df = 3, 4 by default). auto_monotone() compares the
linear and monotone forms; linear(), monotone_increasing(),
monotone_decreasing(), and smooth() restrict the declared candidates.
These are formula syntax markers recognized by specify_structure(), not
standalone callable functions. At most one nonlinear edge is retained per
outcome. Curvature must pass the selector's robust test and predictive-gain
criteria. Repeated cross-validation reports stability; when an eligible
monotone curve is predictively indistinguishable from a more flexible shape,
the selector prefers the simpler monotone curve. These rules control a limited
shape search; they are not confirmatory tests of causal effects.

An interaction must be written explicitly with formula A:B syntax. The
selector does not discover undeclared interactions, feedback loops, or latent
interactions, and shape markers cannot wrap an interaction. Gaussian outcomes
are the default. Explicit binomial (logistic) and ordinal (proportional-odds) logit outcomes are available, with
linear main effects (declared with `linear()`) and `A:B` interactions;
categorical outcomes do not support EIV correction, information weighting, or
constrained paths. In a model that also has continuous outcomes,
`eiv_bootstrap` and `reliability` apply to the continuous equations. An interaction on a categorical outcome is on the log-odds
scale and is not corrected for measurement error; see
[the simulation check](validation-categorical-interactions.md).
`marginal_contrast()` and `plot_data(type = "curve", at = ...)` read it on the
outcome scale; `conditional_slopes()`, the indirect-effect, causal and group
comparison functions refuse it.

With linear main effects only, `indirect_effect()`, `causal_indirect_effect()`,
`causal_effect()`, `conditional_indirect_effect()` and `group_comparison()` do
not use the log-odds model of a categorical outcome. They fit that outcome as
continuous, warn, and note it in their output.

For eligible Gaussian linear, monotone, and product terms, associate() can
report a reliability-based errors-in-variables correction. It corrects
predictor measurement error with a stabilized covariance adjustment; the
reliability floor or covariance shrinkage may affect the result, so correction
is not an accuracy guarantee. For a product term `A:B` the correction uses the
error covariance between the product, its constituents and other products that
share one, assuming errors unrelated to the true states and to each other.
Corrected interactions therefore do not depend on how a construct is coded (for
example a 0/1 or a standardized moderator), provided both main effects are in
the model; the main-effect coefficients are still slopes at the other
construct's zero. Smooth terms are not corrected. Optional
corrected-effect bootstrap intervals condition on the selected shapes.
respondent_weighting = "information" remains experimental and is off by
default.

## P-values for corrected paths

Set eiv_bootstrap to get a standard error and p-value beside each corrected
interval:

    association <- associate(fit, structure, eiv_bootstrap = 999, seed = 42)
    effect_ledger(association)[, c("outcome", "predictor",
      "corrected_estimate", "corrected_ci_low", "corrected_ci_high",
      "corrected_se", "corrected_p")]

parameter_table() carries the same values as se and p_value.

corrected_p tests whether the corrected coefficient is zero. It is a two-sided
percentile-bootstrap p-value: twice the smaller share of draws on either side
of zero, with one added to the numerator count and denominator. It can never be
below 2 / (eiv_bootstrap + 1), and it uses the same draws as the percentile
interval, so the two agree about zero apart from borderline cases.
latent_standardized_estimate is the corrected estimate times a positive
constant, so the same p-value applies.

Read it with these limits:

- It is a test of association, not of a causal effect.
- It conditions on the locked scores and the selected shapes. The measurement
  model is not refit, and shape selection is not repeated.
- Predictor reliability is re-estimated on each resample only when posterior
  score variances are available, the outcome has no interaction term, and the
  value was not supplied through reliability. Otherwise it is held fixed.
- It is not adjusted for testing several paths.
- Smooth edges, categorical outcomes, constrained fits, and runs with
  eiv_bootstrap = 0 report NA.
- Check eiv_stable. A stabilized correction affects the interval and p-value
  too.
- Do not substitute a p-value from an uncorrected regression. When a
  correlated predictor is measured with error, that test can reject far too
  often for a corrected path that is truly zero.

A [calibration study](validation-corrected-p.md) ran the whole workflow from item
responses: three constructs of four continuous or five-category items, normal
latent states, complete data, two predictors correlated 0 to .6, declared linear
paths, 150 to 800 respondents, and 999 draws.

- **False positives.** At nominal .05 a true-zero path was rejected at .042 to
  .073 across 42 conditions. All met the pre-registered band of .025 to .075 and
  7 fell outside .04 to .06. The test is slightly liberal (.054 pooled, .058 at
  150 respondents). Uncorrected OLS reached .93.
- **Power is limited.** For a true path of .10, mean power ran from .11 (150
  respondents, reliability near .63) to .67 (800, near .86); a test on error-free
  states had .26 to .86. For .20 it ran from .28 to over .99.
- **Small samples.** At 150 respondents, reliability was overestimated by up to
  .06, which pulled a true path of .50 down to between .45 and .49 and pushed a
  zero path up by as much as .03.
- **Not covered.** Stabilized corrections never occurred, so their effect on
  corrected_p is unknown. The study also says nothing about missing data,
  non-normal states, other item formats, interactions, curved relations, smooth
  edges, larger models, or multiplicity.

## Shadow benchmarks

Declare an ordering when theory supplies a temporal order:

    structure <- specify_structure(
      Quality ~ auto_monotone(Trust),
      Loyalty ~ linear(Trust) + Quality,
      order = c("Trust", "Quality", "Loyalty")
    )

With the default shadow_scope = "both", outcomes receive cross-validated
shallow-tree benchmarks:

| Benchmark | Eligible predictors | Substantive question |
| --- | --- | --- |
| temporal | Locked constructs earlier than the outcome in order | Given the declared ordering, how does the theory model predict relative to earlier constructs? |
| unrestricted | Other same-wave locked constructs | How much predictive information lies outside the declared directional model? |

For Trust → Quality → Loyalty, Loyalty is excluded from the temporal Quality
shadow because it follows Quality in the declared order. It remains available
to the unrestricted Quality shadow. A better unrestricted benchmark may
reflect downstream association, feedback, common causes, or measurement
overlap; it does not establish that the theory arrow is reversed.

The reported specification gap is theory cross-validated performance minus
shadow cross-validated performance. Positive values favor the declared theory
model over that benchmark; negative values favor the benchmark and can flag
omitted predictors, interactions, nonlinear behavior, or same-wave dependence.
They do not automatically replace the declared theory.

    association <- associate(fit, structure)
    effect_card(association, "Loyalty")
    effect_ledger(association)
    specification_gap(association, "temporal")
    specification_gap(association, "unrestricted")

effect_ledger() reports selected shapes, repeated-CV stability, predictive
contribution when each edge is removed, and the shadow gaps. It is an evidence
profile, not a causal verdict or a calibrated confidence interval.

## Contrasts and constrained paths

parameter_table() assigns stable IDs to structural edges and derived effects,
including separate :naive and :corrected edge aliases. Use contrast_spec() for
arithmetic over those IDs:

    spec <- contrast_spec(list(
      difference = "edge:Loyalty~Trust:naive - edge:Loyalty~Quality:naive",
      product = "edge:Quality~Trust:naive * edge:Loyalty~Quality:naive"
    ))
    contrast(association, spec, reps = 999, seed = 42)

All referenced terms share each row or cluster bootstrap draw. Fixed-selection
intervals condition on the selected shapes. selection = "repeat" reruns the
shape decision and retains per-replicate shape signatures. Unavailable
corrected terms and invalid ratios remain NA with an availability reason.

For a prespecified linear locked-score restriction, declare equality groups or
fixed coefficients with cssem_constraint() and pass the object to
associate():

    structure <- specify_structure(
      Quality ~ linear(Trust),
      Loyalty ~ linear(Trust) + linear(Quality),
      order = c("Trust", "Quality", "Loyalty")
    )
    constrained <- associate(fit, structure,
      constraints = cssem_constraint(fixed = c("Loyalty~Trust" = 0)))
    effect_ledger(constrained)

The estimator is deterministic pooled constrained least squares and reports
rank and conditioning diagnostics. Every selected edge must be linear.
Constraints reject eiv_bootstrap above zero, a reliability override,
information weighting, interactions, nonlinear selected edges, and categorical
outcomes; they do not turn this associational layer into a likelihood SEM.

A constrained fit reports only constrained, uncorrected results. This applies to
every edge, including edges that no constraint names:

- naive_estimate is the constrained coefficient. The corrected estimate, its
  interval, corrected_se, corrected_p, the latent-standardized columns, and the
  correction diagnostics are NA, and eiv_applicable is FALSE.
- parameter_table() reports the coefficient with basis "naive", with se and
  p_value NA.
- Cross-validated results for the declared model, including R-squared, error
  changes, the curvature p-value, and specification gaps, are NA.

Later steps treat a constrained fit as follows:

| Function | Behavior on a constrained fit |
| --- | --- |
| indirect_effect() | Naive effects from the constrained coefficients; eiv_bootstrap must be 0 |
| causal_effect(), causal_indirect_effect() | Stop with an error |
| route() | Stops if given causal edges; other statuses are routed |
| evidence_report() | Works without causal effects; stops if any are supplied |
| contrast() | Reruns associate() with the constraints on each draw; :corrected IDs are unavailable |
| group_comparison() | Applies the constraints within each group; fixed paths have no contrast |
| marginal_contrast() | Refits each bootstrap replicate under the constraints; fixed paths have no interval |

The causal functions refuse because they estimate their own models from the
locked scores. Rerun associate() without constraints if you need a causal
estimand.

group_comparison() solves each group, observed or permuted, by constrained
least squares on its own rows:

    group_comparison(constrained, group = "region", permutations = 999, seed = 42)

- Equality-linked paths share one value within a group, and that value may
  differ between groups. Nothing is forced to be equal across groups. Linked
  paths have identical differences and p-values, so count them as one
  comparison.
- A fixed path takes its declared value in every group. Its difference is zero
  by design, so the contrast is unavailable, with no difference or p-value.
- Other paths are compared from the constrained within-group solve.
- A group that is too small or rank deficient for the solve is unavailable with
  a reason; it is never refit without the constraints. Permutation draws that
  cannot be solved are left out, and successful_permutations reports how many
  were used.

Permutation p-values are label-randomization diagnostics, not causal
interaction tests, and they have not been calibrated for constrained
comparisons.

marginal_contrast() with reps above zero refits every structural equation on
each resample under the constraints, because an equality constraint can link
outcomes:

    marginal_contrast(constrained, "Loyalty", "Trust", values = c(-1, 1), reps = 999)

A replicate that cannot be solved counts as a failure; it is never refit
without the constraints. A fixed path has the contrast implied by its declared
value, is not resampled, and has no interval, with interval_status
"fixed_by_constraint". Intervals for constrained fits condition on the locked
scores and have not been calibrated.

Use compare_outer() for paired held-out comparison of two completed
validate_outer() results. Both results must retain identical partitions,
observation rows, score bases, target availability, and outer_test metric
scope. compare_models() reuses one cssem_splits object for two theories.
When construct names differ, pass an explicit named model-B-to-model-A
alignment map only when indicators and observed target bases are genuinely
common. The comparison reports predictive metric deltas and partition
bootstrap intervals; it does not expose AIC/BIC, likelihood-ratio tests, or
global SEM fit statistics.

# A CS-SEM tutorial: from raw survey data to a reported analysis

This is an informal walk-through of the `cssem` workflow. It uses simulated survey
records, so you can run every chunk without data or network access. The same code
ships as the package vignette (`vignettes/cssem_tutorial.Rmd`; run
`vignette("cssem_tutorial", package = "cssem")` after installing). Long provenance
records are shortened here.

```r
# install.packages("remotes")
remotes::install_github("imh-ds/cssem")
library(cssem)
```

First, a helper that simulates a small five-point survey with a trust scale, a loyalty scale and age:

```r
item5 <- function(x) pmin(pmax(as.integer(round(x) + 3L), 1L), 5L)
make_survey_data <- function(n, seed, add_missing = FALSE) {
  set.seed(seed)
  trust_state <- stats::rnorm(n)
  age <- stats::rnorm(n, mean = 40, sd = 8)
  loyalty_state <- .45 * trust_state + .02 * age + stats::rnorm(n)
  data <- data.frame(
    trust_1 = item5(trust_state + stats::rnorm(n, sd = .6)),
    trust_2 = item5(trust_state + stats::rnorm(n, sd = .7)),
    trust_time = trust_state + stats::rnorm(n, sd = .5),
    loyalty_1 = item5(loyalty_state + stats::rnorm(n, sd = .6)),
    loyalty_2 = item5(loyalty_state + stats::rnorm(n, sd = .7)),
    age = age
  )
  if (add_missing) data$trust_2[seq(5L, n, by = 19L)] <- NA_integer_
  data
}
```

This tutorial walks through a small, deterministic study from scale declarations
to prediction and support checks. It uses simulated records so it can run without
network access. The sample size and resampling counts are deliberately modest;
use the study's full design and stronger convergence settings for substantive
analysis.

## Declare scales and inspect sample coverage

`mixed_items()` combines existing ordinal and continuous item declarations; it
does not infer scales from the observed values. `partial` missingness lets each
observed indicator contribute to the respondent's measurement posterior.


``` r
survey_data <- make_survey_data(120L, 2026L, add_missing = TRUE)
new_data <- make_survey_data(30L, 2027L)
model <- specify_measurement(
  Trust = mixed_items(ordinal("trust_1", "trust_2"), continuous("trust_time")),
  Loyalty = ordinal("loyalty_1", "loyalty_2"),
  Age = manifest("age"), folds = 3
)
fit <- fit_states(model, survey_data, seed = 23, iterations = 6,
  diagnostics = FALSE, missing_policy = "partial", retain_data = FALSE)
sample_accounting(fit)
#> CS-SEM sample accounting: 120/120 rows retained (policy: partial)
#>        stage  target n_total n_retained n_effective n_score_finite n_complete
#>  measurement   Trust     120        120         120            120        113
#>  measurement Loyalty     120        120         120            120        120
#>  measurement     Age     120        120         120            120        120
#>  n_partial n_prior_only independent_unit_n n_excluded
#>          7            0                 NA          0
#>          0            0                 NA          0
#>          0            0                 NA          0
```

The fit keeps locked construct scores and encoders but omits the training data
frames. `sample_accounting()` preserves row positions and counts. Functions that
need original item rows, such as measurement assessment and bootstrap refits,
require a fit made with `retain_data = TRUE`. Increase `iterations` when the
measurement engine reports that a construct reached its iteration cap; a
suppressed warning in this compact example does not imply convergence.

The provenance record keeps the call, resolved options, software versions,
schema, row positions, and split metadata without embedding observations:


``` r
cssem_provenance(fit)
#> $schema_version
#> [1] 1
#> 
#> $operation
#> [1] "fit_states"
#> 
#> $call
#> [1] "fit_states(model = model, data = \"<omitted>\", seed = 23, iterations = 6, diagnostics = FALSE, missing_policy = \"partial\", retain_data = FALSE)"
#> 
#> $settings
#> $settings$model
#> $settings$model$constructs
#> $settings$model$constructs$Trust
#> $settings$model$constructs$Trust$indicators
#> [1] "trust_1"    "trust_2"    "trust_time"
#> 
#> $settings$model$constructs$Trust$scales
#> [1] "ordinal"    "ordinal"    "continuous"
#> 
#> $settings$model$constructs$Trust$keys
#> [1] 1 1 1
#> 
#> $settings$model$constructs$Trust$manifest
#> [1] FALSE
#> 
#> ... (183 more lines omitted; run the code to see the full record)
```

## Fit and inspect the associational structure

Construct states are standardized scores. The declared paths below are
associational predictive relationships, not automatically causal effects.


``` r
structure <- specify_structure(
  Loyalty ~ linear(Trust) + linear(Age),
  order = c("Age", "Trust", "Loyalty")
)
association <- associate(fit, structure, structural_repeats = 1,
  shadow_scope = "temporal", seed = 24)
effect_ledger(association)
#>   outcome predictor  shape theory_r_squared mean_mse_improvement
#> 1 Loyalty     Trust linear       0.07226245                    0
#> 2 Loyalty       Age linear       0.07226245                    0
#>   mse_improvement_se selection_frequency nonlinearity_p edge_drop_mse_increase
#> 1                 NA                   1             NA              0.1654254
#> 2                 NA                   1             NA              0.1112053
#>   edge_drop_mse_se temporal_gap unrestricted_gap naive_estimate
#> 1       0.04148732    0.1185591               NA      0.3532884
#> 2       0.03265759    0.1185591               NA      0.2516084
#>   corrected_estimate predictor_reliability outcome_reliability
#> 1          0.3975690             0.8894984           0.8047917
#> 2          0.2506546             1.0000000           0.8047917
#>   latent_standardized_estimate latent_standardized_ci_low
#> 1                    0.4179683                         NA
#> 2                    0.2794048                         NA
#>   latent_standardized_ci_high corrected_ci_low corrected_ci_high corrected_se
#> 1                          NA               NA                NA           NA
#> 2                          NA               NA                NA           NA
#>   corrected_p eiv_applicable eiv_stable eiv_n eiv_rank eiv_condition_number
#> 1          NA           TRUE       TRUE   120        2             1.065568
#> 2          NA           TRUE       TRUE   120        2             1.065568
#>   eiv_corrected_condition_number eiv_singular correction_shrink
#> 1                        1.13884        FALSE                 1
#> 2                        1.13884        FALSE                 1
#>   correction_strength reliability_floor_applied
#> 1                   1                     FALSE
#> 2                   1                     FALSE
#>                                                eiv_diagnostic        status
#> 1 Full errors-in-variables correction was numerically stable. associational
#> 2 Full errors-in-variables correction was numerically stable. associational
cssem_provenance(association)
#> ... (450 more lines omitted; run the code to see the full record)
```

## Get a p-value for a corrected path

The ledger gives you a corrected estimate for each path, but no measure of its
sampling uncertainty, because resampling is off by default. Set `eiv_bootstrap`
to the number of resamples you want; 999 is a sensible choice when you plan to
report a p-value. Then pick out the columns you need.

```r
association_p <- associate(fit, structure, structural_repeats = 1,
  shadow_scope = "temporal", seed = 24, eiv_bootstrap = 999)
effect_ledger(association_p)[, c("outcome", "predictor", "corrected_estimate",
  "corrected_ci_low", "corrected_ci_high", "corrected_se", "corrected_p")]
#>   outcome predictor corrected_estimate corrected_ci_low corrected_ci_high
#> 1 Loyalty     Trust          0.3975690       0.21256716         0.5819744
#> 2 Loyalty       Age          0.2506546       0.07648472         0.4061832
#>   corrected_se corrected_p
#> 1   0.09420387       0.002
#> 2   0.08374931       0.002
```

`corrected_p` is a two-sided percentile-bootstrap test of a zero corrected
coefficient, drawn from the same resamples as the interval. It can't go below
`2 / (eiv_bootstrap + 1)`, so with 999 resamples the smallest value you'll see is
.002. `parameter_table()` shows the same numbers as `se` and `p_value`.

Read it with care. It tests an association, not a causal effect. It holds your
scores and selected shapes fixed, and it isn't adjusted for testing several
paths. A [simulation study](validation-corrected-p.md)
through the item-level workflow found it rejected a true-zero path 4% to 7% of
the time at a .05 cutoff, so it leans a little liberal, and it often missed
small real effects. That study used two predictors, four items per construct,
complete data, and straight-line paths. It didn't include a manifest covariate
like `Age` here, or any stabilized correction, so check `eiv_stable` and don't
assume the same error rate outside those conditions. See the
[associational structural guide](associational-structure.md) for the
details.

## Binary and ordinal outcomes (logit models)

`Loyalty` above is a continuous construct score. When the outcome is a yes/no
answer, CS-SEM can fit a logistic regression instead; for ordered categories it
can fit a proportional-odds (ordered logit) model. Here we make up a yes/no
outcome to show the steps. Two things differ from the model above: the outcome
column is kept as raw 0/1 with `standardize = FALSE`, and its family is named in
`families`.

```r
set.seed(31)
survey <- simulate_states(n = 300, seed = 31)
a <- as.numeric(scale(rowMeans(survey[paste0("a", 1:4)], na.rm = TRUE)))
survey$renewed <- rbinom(300, 1, plogis(a))

logit_model <- specify_measurement(
  A = ordinal("a1", "a2", "a3", "a4"),
  Renewed = manifest("renewed", standardize = FALSE),
  folds = 3
)
logit_fit <- fit_states(logit_model, survey, seed = 31, iterations = 30,
  diagnostics = FALSE)
logit_structure <- specify_structure(
  Renewed ~ linear(A),
  order = c("A", "Renewed"),
  families = list(Renewed = binary_outcome())
)
logit_association <- associate(logit_fit, logit_structure,
  structural_repeats = 1, seed = 31)
parameter_table(logit_association)
```

The estimate is a change in the log-odds of renewing for a one-unit change in
the score for `A`. It is not corrected for measurement error, and its p-value
treats the scores as fixed. Use `ordinal_outcome()` in the same place for an
ordered outcome. `?structural_outcome` lists what is and isn't supported.

## Contrasts and new-record prediction

The marginal contrast compares the expected outcome at two locked-score values.
The interval is conditional on the selected structural shape. Prediction scores
the new records with the fitted measurement encoders and reports the structural
outcome on the locked-score scale.


``` r
contrast <- marginal_contrast(association, "Loyalty", "Trust", values = c(-1, 1),
  reps = 40, seed = 27)
contrast
#> CS-SEM marginal contrast: Loyalty by Trust
#>  outcome predictor category  estimate probability_contrast low high
#>  Loyalty     Trust     <NA> 0.7065767                   NA  -1    1
#>  estimate_ci_low estimate_ci_high probability_contrast_ci_low
#>        0.3589319        0.9985478                          NA
#>  probability_contrast_ci_high            interval_method interval_status
#>                            NA percentile pairs bootstrap       available
#>  interval_reps successful_replicates level   n
#>             40                    40  0.95 120
cssem_provenance(contrast)
#> $schema_version
#> [1] 1
#> 
#> $operation
#> [1] "marginal_contrast"
#> 
#> $call
#> [1] "marginal_contrast(association = \"<omitted>\", outcome = \"Loyalty\", predictor = \"Trust\", values = c(-1, 1), reps = 40, seed = 27)"
#> 
#> $settings
#> $settings$outcome
#> [1] "Loyalty"
#> 
#> $settings$predictor
#> [1] "Trust"
#> 
predict(association, new_data, outcomes = "Loyalty")
#> ... (519 more lines omitted; run the code to see the full record)
```

## Check held-out performance

Outer validation refits measurement and structural selection on each training
partition. Its `outer_test` metrics refer to held-out records; internal selector
metrics remain separately labeled and must not be presented as held-out results.


``` r
splits <- make_splits(survey_data, method = "random", folds = 3, seed = 25)
outer <- validate_outer(model, structure, survey_data, splits, seed = 26,
  iterations = 6, diagnostics = FALSE,
  structural_args = list(structural_repeats = 1, shadow_scope = "temporal"))
#> Warning: The measurement model reached its 12-iteration EM cap before
#> converging for: Trust, Loyalty. Scores may still be moving; refit with a larger
#> `iterations` (see fit$measurement_engine).
#> Warning: The measurement model reached its 12-iteration EM cap before
#> converging for: Trust, Loyalty. Scores may still be moving; refit with a larger
#> `iterations` (see fit$measurement_engine).
#> Warning: The measurement model reached its 12-iteration EM cap before
#> converging for: Trust, Loyalty. Scores may still be moving; refit with a larger
#> `iterations` (see fit$measurement_engine).
outer
#> CS-SEM outer validation: 3/3 partitions successful; status = complete
#>   held-out metrics: outer_test; selection metrics: internal_selection
```

## Higher-order constructs

A higher-order construct is a latent state that drives several first-order
constructs, such as overall wellbeing driving emotional, social, and
psychological wellbeing. `higher_order()` declares one from first-order
constructs in the same `specify_measurement()` call. The block is estimated
jointly: the higher-order state and its components share one marginal-likelihood
measurement model, so their locked scores, reliabilities, and errors-in-variables
corrections are consistent with each other. This differs from scoring the
components first and then treating those scores as indicators, which carries
their measurement error into the second-order loadings.


``` r
make_wellbeing_data <- function(n, seed) {
  set.seed(seed)
  wellbeing <- stats::rnorm(n)
  component <- function(loading) loading * wellbeing + sqrt(1 - loading^2) * stats::rnorm(n)
  items <- function(state, prefix) {
    out <- sapply(1:3, function(j) item5(state + stats::rnorm(n, sd = .6)))
    colnames(out) <- paste0(prefix, 1:3)
    out
  }
  data.frame(items(component(.8), "emo"), items(component(.7), "soc"),
    items(component(.6), "psy"))
}
wellbeing_data <- make_wellbeing_data(200L, 31L)
wellbeing_model <- specify_measurement(
  Emotional = ordinal("emo1", "emo2", "emo3"),
  Social = ordinal("soc1", "soc2", "soc3"),
  Psychological = ordinal("psy1", "psy2", "psy3"),
  Wellbeing = higher_order("Emotional", "Social", "Psychological"),
  folds = 2
)
wellbeing_fit <- fit_states(wellbeing_model, wellbeing_data, seed = 32, iterations = 4)
measurement_parameters(wellbeing_fit, "Wellbeing")
#> CS-SEM measurement parameters: 3 row(s)
#>  construct          item        scale            parameter  estimate
#>  Wellbeing     Emotional higher_order higher_order_loading 0.7308658
#>  Wellbeing        Social higher_order higher_order_loading 0.6567631
#>  Wellbeing Psychological higher_order higher_order_loading 0.6964870
#>                                                                                 units
#>  standardized second-order loading (correlation of component with higher-order state)
#>  standardized second-order loading (correlation of component with higher-order state)
#>  standardized second-order loading (correlation of component with higher-order state)
wellbeing_fit$higher_order_local_fit
#>   higher_order component_a   component_b implied_correlation
#> 1    Wellbeing   Emotional        Social           0.4800057
#> 2    Wellbeing   Emotional Psychological           0.5090386
#> 3    Wellbeing      Social Psychological           0.4574270
#>   saturated_correlation    residual         se          z degrees_of_freedom
#> 1             0.4931860 -0.01318029 0.06190738 -0.2129034                  0
#> 2             0.5215276 -0.01248898 0.05996614 -0.2082673                  0
#> 3             0.4707640 -0.01333704 0.06550462 -0.2036045                  0
#>   informative flagged
#> 1       FALSE   FALSE
#> 2       FALSE   FALSE
#> 3       FALSE   FALSE
```

`measurement_parameters()` reports each component's second-order loading. The
local fit table compares the correlation each pair of components should have
under the higher-order model with a saturated estimate; a residual is flagged
when it exceeds .10 and is larger than sampling error would explain. With three components and free loadings the model reproduces every
correlation, so the table has no degrees of freedom and flags nothing. The check
becomes informative with four or more components, or three with
`equal_loadings = TRUE`. A two-component block requires `equal_loadings = TRUE`.

In the structural model, a higher-order construct can be a predictor, outcome,
mediator, or moderator. Paths between it and its own components are rejected,
because that relationship is measurement, not structure. So is using both as
predictors of the same outcome: the coefficients would not be interpretable.
Components that do not appear in the structure need not be listed in `order`.
Simulations found the structural effect unbiased, with some limits at small
samples and weak loadings; see [`capabilities.md`](capabilities.md).

## Unique effects beyond the construct

Sometimes the question is whether one item, or one component of a higher-order
construct, relates to the outcome beyond what the construct carries.
`unique_effects()` answers it for a fitted association. For items, each item's
leave-one-item-out predictive residual is added to the outcome's equation next
to the construct score; for higher-order blocks, each component's specific
factor is. The item path re-fits the measurement model within each fold, so it
needs a fit made with `retain_data = TRUE`, a Gaussian outcome, and linear main
effects.


``` r
fit_items <- fit_states(model, survey_data, seed = 23, iterations = 6,
  diagnostics = FALSE, missing_policy = "partial")
association_items <- associate(fit_items, structure, structural_repeats = 1,
  shadow_scope = "temporal", seed = 24)
unique_effects(association_items, construct = "Trust")
#> CS-SEM unique effects beyond the construct
#>  outcome construct       unit level coefficient ci_low ci_high p_holm
#>  Loyalty     Trust  (omnibus)  item          NA     NA      NA  0.733
#>  Loyalty     Trust    trust_1  item     0.00969 -0.169   0.188  1.000
#>  Loyalty     Trust    trust_2  item    -0.06281 -0.253   0.128  1.000
#>  Loyalty     Trust trust_time  item     0.04625 -0.117   0.210  1.000
#>  delta_r2_heldout multidimensionality_flag    status
#>          -0.04441                       NA available
#>          -0.03491                    FALSE available
#>          -0.02698                    FALSE available
#>          -0.00308                    FALSE available
#> 
#> Item coefficients are per SD of the item's leave-one-item-out residual (outcome standardized).
#> They mix specific content with random error, so they are lower bounds, not disattenuated effects.
#> A flagged item (local-dependence correlation >= .15 with another item) may indicate a second dimension.
#> 
#> (omnibus) rows test whether the block adds anything beyond the construct. Per-unit rows are
#> estimated one at a time; when one unit has an effect, siblings show small opposite-signed estimates.
#> Results are associational.
```

Read the `(omnibus)` row first. It tests whether the block adds anything beyond
the construct, and it is the question the data can answer. A construct score
plus one term per item has one more term than the block has dimensions of
information, so the per-item rows are estimated one at a time. Each is a valid
test that the outcome depends on the items only through the construct, but when
one item does carry an effect, its siblings show small opposite-signed
estimates. An item coefficient is an observed residual association. It is not a
disattenuated effect of the item's specific factor, and it is not causal.
`multidimensionality_flag` marks items whose residuals stay correlated after
the model's own dependence is removed, a sign that the construct may be two
factors rather than one item with a specific effect. For a higher-order block,
the component rows also report `latent_estimate`, the specific factor's effect
on the latent outcome. In simulation the omnibus and per-unit tests held their
nominal type I error, and component intervals covered at their nominal rate.
A separate run on gated outcomes (next section) found the same, except that
component intervals were too narrow when only about 150 of 500 respondents were
asked.

## Constructs asked of only some respondents

Surveys often ask a block only when an earlier answer makes it relevant: the
satisfaction items about a product only of people who use it. Those skipped
answers are not missing at random; they do not exist. Wrap the declaration in
`gated()` and give the condition as a one-sided formula on observed columns.


``` r
set.seed(31)
n <- 300
interest <- rnorm(n)
use <- as.integer(.8 * interest + rnorm(n) > 0)
satisfaction <- .4 * interest + sqrt(.84) * rnorm(n)
item <- function(z) cut(.8 * z + rnorm(n, sd = .6), c(-Inf, -1.5, -.5, .5, 1.5, Inf), labels = FALSE)
gated_data <- data.frame(i1 = item(interest), i2 = item(interest), i3 = item(interest), use = use,
  s1 = item(satisfaction), s2 = item(satisfaction), s3 = item(satisfaction))
gated_data[use == 0, c("s1", "s2", "s3")] <- NA
gated_model <- specify_measurement(
  Interest = ordinal("i1", "i2", "i3"),
  Use = manifest("use"),
  Satisfaction = gated(ordinal("s1", "s2", "s3"), given = ~ use == 1),
  folds = 3
)
gated_fit <- fit_states(gated_model, gated_data, seed = 32, iterations = 4, diagnostics = FALSE)
gated_association <- associate(gated_fit, specify_structure(Use ~ Interest, Satisfaction ~ Interest),
  structural_repeats = 1, seed = 33)
gated_association
#> CS-SEM associational fit: 2 declared outcome(s); causal interpretation disabled
#>   Satisfaction: fitted on respondents with use == 1 (n = 162 of 300); estimates are conditional on being asked
```

Each equation uses the rows where its constructs were asked, and the printout
names that population. `Use ~ Interest` uses every row; `Satisfaction ~
Interest` uses only the users, and its effect describes them, not what
non-users would have said. Rows skipped by design appear in
`sample_accounting()` as `skipped`, apart from nonresponse. A predictor built
from the gate column itself (here `Use` in the satisfaction equation) is
refused, because within the users it is constant. Indirect effects combine
paths only within one shared population, and causal estimands refuse gated
constructs.

One rule is worth knowing. A respondent who was asked a gated block but
answered none of it leaves every equation, also the ones that do not involve
that block. If such nonresponse depends on another construct, those equations
describe the respondents who stayed rather than everyone. `sample_accounting()`
shows how many rows were set aside and why, so compare it with your sampling
frame before generalizing.

## Respondents in clusters, and survey weights

Give `fit_states()` the cluster column (`cluster = "school"`) and
`associate()` resamples whole clusters for its intervals. `effect_level =
"within"` then estimates relations among people inside the same cluster, and
`effect_level = "between"` relations among cluster averages; the two can
differ in sign, and the default mixes them. `$cluster_structure` reports the
intraclass correlations, which tell you whether the distinction matters.
Between-cluster estimates are noisy when clusters are few or small and the
intraclass correlation is low.

Survey weights are given as `fit_states(design = list(weights = "w"))`. They
weight the point estimates. Intervals and p-values do not account for strata
or the sampling design, and the printout says so. Linear paths, interactions,
conditional slopes, mediation, causal effects and group comparisons are supported; binary and ordinal outcomes get
robust (sandwich) standard errors.

A [simulation](superpowers/specs/2026-12-16-survey-weight-coverage.md) with
respondent weights only (design effect up to about 1.5, 500 and 1,500
respondents) found intervals and tests at or near their stated levels. The
weakest case was `causal_effect()` with `adjusted_dml` at 500 respondents and
very unequal weights: 95% intervals covered 91% as first run, and about 93.5%
on 400 datasets after `adjusted_dml` was given five splits of its own. Larger
design effects, binary outcomes, strata and clusters were not simulated.

## Optional causal estimand

This call demonstrates the package's declared adjusted-linear estimand. Its
interpretation requires a defensible temporal order, an adequate adjustment set,
consistency, positivity, and no unmeasured confounding. The software checks some
structural and temporal-order constraints and can audit a typed causal graph,
but it cannot verify those study assumptions from the data or from the
declarations. The result label is not evidence that the assumptions hold. If you
fitted your association with `cssem_constraint()`, `causal_effect()` stops,
because it would estimate the effect without your constraints.


``` r
trust_loyalty_design <- causal_design(
  edges = data.frame(
    from = c("Age", "Age", "Trust"),
    to = c("Trust", "Loyalty", "Loyalty")
  ),
  treatment = "Trust", outcome = "Loyalty", adjust = "Age",
  assumptions = list(
    consistency = "assumed",
    no_unmeasured_confounding = "assumed",
    positivity = "assumed",
    measurement_validity = "assumed",
    temporal_order = "assumed"
  )
)
causal_effect(association, treatment = "Trust", outcome = "Loyalty",
  adjust = "Age", estimand = "adjusted_linear", disattenuate = FALSE,
  temporal_order = c("Age", "Trust", "Loyalty"),
  design = trust_loyalty_design)
#> CS-SEM effect: Trust -> Loyalty  (n = 120)
#> Interpretation: Causal under assumptions
#> Adjustment set:  Age 
#> Estimand:       adjusted_linear (disattenuated, linear adjustment)
#> 
#>   unadjusted effect      0.359  (confounded if the adjustment set matters)
#>   adjusted, attenuated   0.353  (adjusted but not disattenuated)
#>   adjusted effect       0.353  (naive)
#> 
#>   identification strength 1.00 (residual treatment variation after adjustment)
#>   support proxy            adequate  (linear_adjustment_residual_variance_ratio; not a positivity proof)
#>   nuisance diagnostics     linear_adjustment  (treatment RMSE 0.996; outcome RMSE 0.895)
#>   robustness value        0.32  (an unmeasured confounder explaining 32% of residual variance in both treatment and outcome would null the effect)
#> 
#> Associational-to-causal estimate under declared assumptions; not a randomized-experiment guarantee.
```

The [causal validation manifest](../R/causal-validation.R) also provides
independent structural targets for six score-level stress scenarios; it does
not refit measurement models or establish identification for the example data.

For the estimator's current evidence and explicit boundaries, see
[`capabilities.md`](capabilities.md) and the
[`method specification`](method-spec.md).

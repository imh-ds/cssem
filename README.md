# CS-SEM

**Cross-fitted construct-state structural equation modeling for survey data.**

CS-SEM turns the items of a questionnaire into one score per construct (a
"construct state"), then studies how those scores relate to one another. Each
respondent's score comes from a measurement model trained *without* that
respondent (cross-fitting), so the scores can be used downstream without
leaking a person's own answers back into their score. It handles ordinal
(Likert-type), continuous, and mixed items, missing responses, and skip logic.
Structural relationships are **associational by default**; causal estimands
are available only when you declare the assumptions behind them.

> **Development release (v0.6.0).** CS-SEM is a research package. The
> interface may still change before a stable release, and evidence from
> simulations covers named scenarios, not every study. See
> [what has and has not been validated](docs/capabilities.md).

## Installation

CS-SEM is not on CRAN. Install the development version from GitHub:

```r
# install.packages("pak")
pak::pak("imh-ds/cssem")
```

or, with `remotes`:

```r
# install.packages("remotes")
remotes::install_github("imh-ds/cssem", build_vignettes = TRUE)
```

## A first analysis

This runs end to end on simulated survey data (two constructs, four ordinal
items each), so you can try it without any data of your own:

```r
library(cssem)

survey <- simulate_states(n = 150, seed = 1)

# 1. Say which columns measure which construct.
model <- specify_measurement(
  A = ordinal("a1", "a2", "a3", "a4"),
  B = ordinal("b1", "b2", "b3", "b4"),
  folds = 3
)

# 2. Fit the measurement model and compute cross-fitted scores.
fit <- fit_states(model, survey, seed = 1, iterations = 30)
sample_accounting(fit)      # who was kept, who was partly or fully missing

# 3. Declare the structure you want to study, then estimate it.
structure <- specify_structure(B ~ linear(A), order = c("A", "B"))
association <- associate(fit, structure, seed = 2)

# 4. Report.
effect_ledger(association)
```

With your own data, the declaration step looks like this (reverse-keyed items
via `keys`, a mix of item types in one construct, and a single-item covariate):

```r
model <- specify_measurement(
  Trust = mixed_items(
    ordinal("trust_1", "trust_2", keys = c(1, -1)),
    continuous("trust_duration")
  ),
  Loyalty = ordinal("loyalty_1", "loyalty_2"),
  Age = manifest("age"),
  folds = 5
)
fit <- fit_states(model, survey_data, seed = 42, retain_data = FALSE)

structure <- specify_structure(
  Loyalty ~ linear(Trust) + linear(Age),
  order = c("Age", "Trust", "Loyalty")
)
association <- associate(fit, structure, seed = 43)
effect_ledger(association)
cssem_provenance(association)   # what produced this result
```

`linear()`, `auto_monotone()`, and the other shape labels are formula markers
read by `specify_structure()`; they are not functions you call on their own.

## Binary and ordinal outcomes (logit models)

CS-SEM is not limited to continuous outcomes. It fits:

- **logistic regression** for a yes/no outcome, with `binary_outcome()`;
- **proportional-odds (ordered logit)** models for an ordered outcome, with
  `ordinal_outcome()`.

Predictors can be construct scores from your items. Keep the outcome column in
its original codes with `manifest(..., standardize = FALSE)`, then name its
family in `specify_structure()`:

```r
# Add a yes/no outcome to the simulated survey from above.
set.seed(2)
a <- as.numeric(scale(rowMeans(survey[paste0("a", 1:4)], na.rm = TRUE)))
survey$bought <- rbinom(nrow(survey), 1, plogis(a))

model <- specify_measurement(
  A = ordinal("a1", "a2", "a3", "a4"),
  Bought = manifest("bought", standardize = FALSE),
  folds = 3
)
fit <- fit_states(model, survey, seed = 1, iterations = 30)

structure <- specify_structure(
  Bought ~ linear(A),
  order = c("A", "Bought"),
  families = list(Bought = binary_outcome())   # or ordinal_outcome()
)
association <- associate(fit, structure, seed = 2)
parameter_table(association)   # estimates are log-odds
```

The coefficients are not corrected for measurement error, and some functions
(mediation, causal effects, group comparison) do not use the logit model. See
`?structural_outcome` for the limits.

## Where to go next

| I want to... | Start here |
|---|---|
| See the whole workflow on one dataset | The tutorial: `vignette("cssem_tutorial")`, or [docs/tutorial.md](docs/tutorial.md) on GitHub |
| Find a function by task | `?cssem` (the package overview), then `help(package = "cssem")` |
| Plan a simulation study | `vignette("cssem_study_planning")` |
| Know what is validated and what is experimental | [Capabilities and evidence](docs/capabilities.md) |
| Understand the method | [Method specification](docs/method-spec.md) and [associational structure guide](docs/associational-structure.md) |
| Move from older `cssem_*()` names | [Migration table](docs/migration.md) |
| Report a bug or ask a question | [GitHub issues](https://github.com/imh-ds/cssem/issues) |

## What the package covers

- **Measurement:** one-dimensional constructs from ordinal, continuous, or
  mixed items, plus single-item `manifest()` covariates. Item keys reverse an
  indicator's direction before estimation. Construct scores are standardized
  by default.
- **Outcomes:** continuous by default; binary (logistic) and ordinal
  (proportional-odds) logit models when you declare them.
- **Structure:** the selector compares declared linear, monotone, and smooth
  shapes with repeated cross-validation and keeps at most one nonlinear edge
  per outcome. Interactions such as `A:B` are explicit product terms; the
  selector does not search for interactions you did not list.
- **Measurement error:** `associate()` reports a reliability-based
  errors-in-variables correction for eligible linear, monotone, and product
  terms. Set `eiv_bootstrap` above zero to add an interval, standard error,
  and bootstrap p-value to each corrected path; the
  [structural guide](docs/associational-structure.md#p-values-for-corrected-paths)
  states what that p-value does and does not support. Smooth-edge correction
  is unavailable, and a stabilized correction is not an accuracy guarantee.
- **Also available:**
  - `higher_order()` for a second-order construct estimated jointly with its
    first-order components;
  - `unique_effects()` to ask whether an item or component relates to an
    outcome beyond its construct;
  - `gated()` for items asked of only some respondents (skip logic);
  - mediation, moderation, group comparison, held-out validation, and
    prediction for new respondents;
  - optional causal estimands: `causal_design()` records causal versus
    associational edges and assumption statuses. Neither a passing graph audit
    nor an `assumed` status verifies the substantive assumptions of a study.
- **Experimental:** within/between-cluster effects
  (`associate(effect_level = "within")` or `"between"`), survey-weighted fits
  (`fit_states(design = list(weights = "w"))`: linear, binary and ordinal
  paths and the effect functions; intervals ignore strata and clusters, and
  were checked by simulation for respondent weights only), latent-state uncertainty draws, and information-based
  respondent weighting.

`retain_data = FALSE` omits the training data frames and row-aligned cluster
labels from a fit while keeping locked scores, encoders, sample accounting,
and provenance. Scoring, association, and prediction for new records still
work; bootstrap refits and raw-item measurement diagnostics need
`retain_data = TRUE`.

## What it is not

CS-SEM does not fit a global covariance-structure SEM. It does not report
chi-square, CFI/TLI, RMSEA, or SRMR, and it does not currently fit formative
constructs, higher-order structures beyond two levels, cross-loadings,
correlated item errors, or simultaneous feedback models. These are method
boundaries, not missing names for predictive metrics. The comparator engines
bundled for benchmarking are dependency-light proxies, not full covariance SEM
or production PLS-SEM implementations.

The released ordinal measurement envelope covers named simulation scenarios.
[`supported_envelope()`](man/supported_envelope.Rd) reports the thresholds,
job counts, convergence, and release-gate status from the artifact installed
with the package. It is not a universal sample-size rule, a power analysis, or
a guarantee for a new study.

## Citing CS-SEM

Run `citation("cssem")` or see [CITATION.cff](CITATION.cff). CS-SEM is
licensed under GPL (>= 3).

## Repository layout

| Folder | Contents |
|---|---|
| `R/`, `man/`, `NAMESPACE`, `DESCRIPTION` | The R package source and documentation. |
| `tests/` | Unit tests (`testthat/`) and validation walkthroughs with sample data (`internal/`). Large validation outputs are regenerated by the scripts there and are not tracked. |
| `vignettes/` | Tutorial and study-planning vignettes. |
| `inst/` | Shipped data (`extdata/`) and the simulation and validation scripts that the CI workflows call (`scripts/`). |
| `tools/` | Developer scripts for documentation, testing and validation. |
| `docs/` | Capabilities, method specification, validation records and migration tables. |
| `.github/workflows/` | Continuous integration and the simulation and validation workflows. |

See [CONTRIBUTING.md](CONTRIBUTING.md) before proposing a change.

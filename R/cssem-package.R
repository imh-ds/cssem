#' cssem: Cross-Fitted Construct-State Structural Equation Modeling
#'
#' CS-SEM turns survey items into one score per construct (a "construct
#' state"), then studies how those scores relate to each other. It is not a
#' covariance-structure SEM and reports no chi-square, CFI, or RMSEA fit
#' indices. Each respondent's score comes from a measurement model trained
#' without that respondent (cross-fitting), so the scores can be reused
#' downstream without leaking a respondent's own answers into their score.
#' Structural relationships are **associational** unless you declare causal
#' assumptions explicitly.
#'
#' @section A typical analysis:
#' 1. **Declare the measurement model** with [specify_measurement()], using
#'    [ordinal()], [continuous()], [mixed_items()], or [manifest()] for each
#'    construct.
#' 2. **Check it** with [check_model()] and [check_data()].
#' 3. **Fit and score** with [fit_states()]; inspect [measurement_assessment()],
#'    [sample_accounting()], and [construct_card()].
#' 4. **Declare the structure** with [specify_structure()], for example
#'    `Loyalty ~ linear(Trust) + linear(Age)`.
#' 5. **Estimate** with [associate()], then report with [effect_ledger()],
#'    [effect_card()], [evidence_report()], or [parameter_table()].
#' 6. **Go further** with [predict.cssem_association()], [bootstrap_model()],
#'    [validate_outer()] for held-out checks, or [indirect_effect()] for
#'    mediation.
#'
#' @section Binary and ordinal outcomes:
#' Outcomes are continuous unless you say otherwise. For logit models, pass
#' [binary_outcome()] (logistic regression) or [ordinal_outcome()]
#' (proportional odds) in the `families` argument of [specify_structure()], and
#' declare the outcome column with `manifest(..., standardize = FALSE)`. See
#' [structural_outcome()] for an example and the limits.
#'
#' @section Function map:
#' \describe{
#'   \item{Declare}{[specify_measurement()], [specify_structure()],
#'     [ordinal()], [continuous()], [mixed_items()], [manifest()],
#'     [gated()], [higher_order()], [binary_outcome()], [ordinal_outcome()]}
#'   \item{Check}{[check_model()], [check_data()], [make_splits()]}
#'   \item{Fit}{[fit_states()], [score_states()], [associate()]}
#'   \item{Inspect and report}{[effect_ledger()], [effect_card()],
#'     [construct_card()], [measurement_assessment()], [sample_accounting()],
#'     [evidence_report()], [parameter_table()], [plot_data()]}
#'   \item{Compare and extend}{[group_comparison()], [measurement_invariance()],
#'     [marginal_contrast()], [unique_effects()], [compare_models()],
#'     [validate_outer()]}
#'   \item{Mediation and moderation}{[indirect_effect()],
#'     [conditional_indirect_effect()], [conditional_slopes()]}
#'   \item{Causal estimands (optional)}{[causal_design()], [causal_effect()],
#'     [causal_indirect_effect()]}
#'   \item{Simulate and validate}{[simulate_states()], [study_spec()],
#'     [simulate_study()], [supported_envelope()], [validation_design()]}
#' }
#' Functions beginning `cssem_` are older names kept as deprecated aliases;
#' see `docs/migration.md` in the package repository for the mapping.
#'
#' @section Survey weights:
#' Respondent weights are given as `fit_states(design = list(weights = "w"))`
#' and carry through [associate()] and the effect functions, for linear,
#' binary and ordinal paths. Intervals and p-values ignore strata and clusters
#' of the sampling design; see [fit_states()] for what was checked.
#'
#' @section What the package does not claim:
#' Passing a check or an `assumed` causal status does not verify the
#' substantive assumptions of a study. Simulation evidence covers named
#' scenarios only; see [supported_envelope()] and `docs/capabilities.md` in
#' the repository for what has been validated and what is experimental.
#'
#' @section Getting started:
#' Run the examples in [fit_states()] and [associate()], or read the
#' tutorial: `vignette("cssem_tutorial", package = "cssem")`.
#'
#' @examples
#' \donttest{
#' data <- simulate_states(n = 150, seed = 1)
#' model <- specify_measurement(
#'   A = ordinal(paste0("a", 1:4)),
#'   B = ordinal(paste0("b", 1:4)),
#'   folds = 3
#' )
#' fit <- fit_states(model, data, seed = 1, iterations = 30, diagnostics = FALSE)
#' structure <- specify_structure(B ~ linear(A), order = c("A", "B"))
#' association <- associate(fit, structure, structural_repeats = 1, seed = 2)
#' effect_ledger(association)
#' }
#' @keywords internal
"_PACKAGE"

# Generics from stats that cssem registers S3 methods for. Declared here so the
# imports survive regeneration of NAMESPACE by roxygen; without them the
# namespace cannot load when only the declared dependencies are attached.
#' @importFrom stats coef confint fitted nobs predict residuals update vcov
NULL

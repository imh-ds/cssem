# Interventional (causal) mediation. This elevates the disattenuated,
# edge-masked g-computation of R/mediation.R to a causal estimand under a
# declared adjustment set and (for a causal label) a declared temporal order,
# with a causal-admissibility panel. The point estimate reuses the associational
# engine: for additive mediator models the disattenuated edge-masked indirect
# effect is the interventional indirect effect, so the two agree numerically. The
# causal content is the discipline layer -- adjustment-set gating, a
# post-treatment-adjustment guard, overlap / nuisance / sensitivity diagnostics,
# and an explicit causal-admissibility label -- exactly as causal_effect()
# adds to a single structural coefficient. Exposure-induced mediator-outcome
# confounding and mediator interactions are not yet handled and are flagged.

# Every construct reachable from a node by following declared forward edges (its
# descendants), used to reject adjusting for post-treatment constructs.
.descendants <- function(structure, node) {
  adjacency <- .forward_edges(structure)
  seen <- character(0); frontier <- adjacency[[node]]
  while (length(frontier)) {
    current <- frontier[[1L]]; frontier <- frontier[-1L]
    if (!current %in% seen) { seen <- c(seen, current); frontier <- c(frontier, adjacency[[current]]) }
  }
  seen
}

# Constituent constructs declared as predictors of an outcome (interaction terms
# contribute their constituents).
.declared_predictors <- function(structure, outcome) {
  predictors <- names(structure$effects[[outcome]])
  if (is.null(predictors)) return(character(0))
  unique(unlist(lapply(predictors, .predictor_constructs), use.names = FALSE))
}

# Cinelli-Hazlett robustness value for the mediator -> outcome (b) path of each
# mediator that is a direct predictor of the outcome, taken from a linear outcome
# model on the locked scores. The minimum across mediators is the weakest link.
.mediation_robustness <- function(scores, y, y_predictors, mediators) {
  direct <- intersect(mediators, y_predictors)
  if (!length(direct)) return(NA_real_)
  model <- .weighted_lm(stats::reformulate(y_predictors, y), scores)
  table <- summary(model)$coefficients
  values <- vapply(direct, function(m)
    if (m %in% rownames(table)) .robustness_value(table[m, "t value"], model$df.residual) else NA_real_, numeric(1))
  if (all(is.na(values))) NA_real_ else min(values, na.rm = TRUE)
}

.mediation_admissibility <- function(scores, structure, x, y, adjust, mediators, reliability) {
  # Identification: residual treatment variation after the adjustment set.
  treatment_r2 <- summary(.weighted_lm(stats::reformulate(adjust, x), scores))$r.squared
  identification_strength <- 1 - treatment_r2
  # Nuisance quality: how well each stage model's declared predictors explain it.
  y_predictors <- .declared_predictors(structure, y)
  outcome_r2 <- summary(.weighted_lm(stats::reformulate(y_predictors, y), scores))$r.squared
  mediator_r2 <- vapply(mediators, function(m) {
    predictors <- .declared_predictors(structure, m)
    if (!length(predictors)) NA_real_ else summary(.weighted_lm(stats::reformulate(predictors, m), scores))$r.squared
  }, numeric(1))
  robustness_value <- .mediation_robustness(scores, y, y_predictors, mediators)
  path_constructs <- unique(c(x, mediators, y, adjust))
  values <- if (is.null(reliability)) NA_real_ else reliability[intersect(path_constructs, names(reliability))]
  min_reliability <- if (all(is.na(values))) NA_real_ else min(values, na.rm = TRUE)
  overlap_status <- if (!is.finite(identification_strength) || identification_strength < .10) "weak" else
    if (identification_strength < .20) "limited" else "adequate"
  list(identification_strength = identification_strength, treatment_r2 = treatment_r2,
    outcome_r2 = outcome_r2, mediator_r2_min = if (all(is.na(mediator_r2))) NA_real_ else min(mediator_r2, na.rm = TRUE),
    robustness_value = robustness_value, min_path_reliability = min_reliability,
    overlap_diagnostic = list(method = "linear_adjustment_residual_variance_ratio",
      residual_variance_ratio = identification_strength, status = overlap_status,
      scope = "Continuous-treatment residual variation is a support proxy, not a positivity proof."),
    nuisance_diagnostics = list(method = "stagewise_linear_r2", outcome_r2 = outcome_r2,
      mediator_r2_min = if (all(is.na(mediator_r2))) NA_real_ else min(mediator_r2, na.rm = TRUE),
      evaluated_mediators = sum(is.finite(mediator_r2))))
}

# Validate the order used to earn a causal mediation label against both the
# declared graph and the structure's canonical order. The propagation engine
# uses the latter, so accepting a contradictory caller-supplied order would let
# metadata grant a causal label to an estimand evaluated under a different order.
.validate_causal_mediation_order <- function(structure, all_names, temporal_order,
                                             paths, x, y, adjust, model = NULL) {
  if (is.null(temporal_order)) return(FALSE)
  if (!is.character(temporal_order) || anyNA(temporal_order) ||
      any(!nzchar(temporal_order)) || anyDuplicated(temporal_order))
    stop("temporal_order must be a unique character vector of construct names.", call. = FALSE)
  if (any(!temporal_order %in% all_names))
    stop("temporal_order must contain only locked construct names.", call. = FALSE)

  path_nodes <- unique(unlist(paths, use.names = FALSE))
  required <- unique(c(path_nodes, adjust))
  if (!all(required %in% temporal_order))
    stop("temporal_order must contain the treatment, outcome, every directed-path mediator, and adjust constructs.", call. = FALSE)

  if (!is.null(structure$order)) {
    canonical <- .structural_temporal_order(structure, all_names, model)
    shared <- canonical[canonical %in% temporal_order]
    supplied_shared <- temporal_order[temporal_order %in% canonical]
    if (!identical(shared, supplied_shared))
      stop("temporal_order contradicts the declared structure order.", call. = FALSE)
  } else {
    # A derived order breaks ties between unrelated constructs by column
    # position, which carries no temporal meaning. Only the graph's ancestry is
    # binding, and propagation depends on nothing else.
    for (node in temporal_order) {
      later <- intersect(.descendants(structure, node), temporal_order)
      if (any(match(later, temporal_order) <= match(node, temporal_order)))
        stop("temporal_order contradicts the declared structure order.", call. = FALSE)
    }
  }

  for (path in paths) {
    path_positions <- match(path, temporal_order)
    if (any(diff(path_positions) <= 0L))
      stop("temporal_order contradicts a declared directed path.", call. = FALSE)
  }
  if (any(match(adjust, temporal_order) >= match(x, temporal_order)))
    stop("Adjustment constructs must precede the treatment in temporal_order.", call. = FALSE)
  if (match(x, temporal_order) >= match(y, temporal_order))
    stop("x must precede y in temporal_order.", call. = FALSE)
  invisible(TRUE)
}

#' Estimate an interventional (causal) mediation effect on locked construct states
#'
#' Elevates the disattenuated mediation decomposition of [indirect_effect()] to a
#' causal estimand. The effect of `x` on `y` is decomposed into interventional
#' total, direct, and indirect effects by simulating an `x` shift and propagating
#' it through the disattenuated construct-level models while holding the declared
#' `adjust` set fixed, so the indirect effect is adjusted for the confounders you
#' declare. For additive mediator models this g-computed indirect effect equals
#' the interventional indirect effect.
#'
#' Unlike [indirect_effect()], this estimator enforces causal discipline: it
#' requires a non-empty adjustment set, requires those constructs to be declared
#' predictors of the outcome and of each mediator (so every stage model conditions
#' on them), refuses to adjust for any construct that is downstream of the
#' treatment (a post-treatment adjustment would bias the effect), and reports a
#' causal-admissibility panel. A `causal_under_assumptions` label additionally
#' requires a declared `temporal_order`; otherwise the effect is reported as an
#' adjusted association. Exposure-induced mediator-outcome confounding and
#' mediator interactions are not yet modeled. Mediators are propagated with each
#' respondent's own structural residual, so an outcome model that is nonlinear
#' in a mediator is averaged over the mediator's residual distribution under an
#' additive-noise model; effects are finite contrasts for a shift of `delta`.
#' An optional causal design adds a backdoor audit, checks that every analyzed
#' treatment-to-outcome path is represented by causal DAG arrows, and requires
#' an explicit status for exposure-induced mediator-outcome confounding. These
#' declarations are assumptions; the function cannot verify them from data.
#'
#' An association fitted with an active [cssem_constraint()] is refused, because
#' the decomposition and its bootstrap do not apply the constraints to a
#' disattenuated or resampled model. [indirect_effect()] gives a naive
#' associational decomposition of a constrained fit.
#'
#' @param association A `cssem_association` from [associate()].
#' @param x Name of the locked treatment construct.
#' @param y Name of the locked outcome construct.
#' @param adjust Character vector of adjustment-set (confounder) construct names.
#'   Must be declared predictors of the outcome and of each mediator.
#' @param mediators Optional character vector of mediator constructs. Defaults to
#'   every intermediate construct on a declared directed path from `x` to `y`.
#' @param temporal_order Optional character vector asserting the temporal order of
#'   the constructs; required for a `causal_under_assumptions` label.
#' @param estimand Causal estimand. Currently `"interventional"`.
#' @param disattenuate Whether to disattenuate using the association reliability.
#'   Defaults to `TRUE`.
#' @param eiv_bootstrap Number of percentile-bootstrap resamples for the
#'   intervals. Zero (default) omits intervals.
#' @param delta Size of the `x` contrast in standardized units. Defaults to one.
#' @param seed Bootstrap seed.
#' @param design Optional [causal_design()] for graph and mediation-assumption
#'   auditing. When supplied, a causal label requires an admissible backdoor
#'   design, all required assumptions, and causal-DAG edges for the analyzed
#'   treatment-to-outcome paths.
#' @return An object of class `causal_indirect_effect`. It includes an optional
#'   `design_audit`, a continuous-treatment residual-variance support proxy,
#'   and `stagewise_linear_r2` nuisance diagnostics. The support proxy is not a
#'   positivity test, and declared assumptions are not verified by the function.
#' @examples
#' # causal_indirect_effect(association, x = "Satisfaction", y = "Loyalty",
#' #   adjust = "Trust", temporal_order = c("Trust", "Satisfaction", "Commitment", "Loyalty"))
#' @export
causal_indirect_effect <- function(association, x, y, adjust, mediators = NULL,
                                   temporal_order = NULL, estimand = c("interventional"),
                                   disattenuate = TRUE, eiv_bootstrap = 0L, delta = 1, seed = 1L,
                                   design = NULL) {
  causal_mediation_call <- match.call()
  .preserve_seed()
  estimand <- match.arg(estimand)
  if (!inherits(association, "cssem_association")) stop("association must be a cssem_association.", call. = FALSE)
  .refuse_level_effects(association, "causal_indirect_effect()")
  .refuse_categorical_interaction(association, "causal_indirect_effect()")
  .refuse_constrained(association, "causal_indirect_effect")
  scores <- association$scores
  if (is.null(scores)) stop("association does not carry locked scores; re-run associate().", call. = FALSE)
  all_names <- names(scores)
  if (length(x) != 1L || length(y) != 1L || !all(c(x, y) %in% all_names)) stop("x and y must be locked construct names.", call. = FALSE)
  if (identical(x, y)) stop("x and y must differ.", call. = FALSE)
  if (missing(adjust) || !length(adjust)) stop("causal_indirect_effect() requires a non-empty adjustment set; use indirect_effect() for an associational decomposition.", call. = FALSE)
  if (!all(adjust %in% all_names)) stop("adjust must be locked construct names.", call. = FALSE)
  if (any(adjust %in% c(x, y))) stop("adjust must be distinct from x and y.", call. = FALSE)
  if (!is.null(mediators) && !all(mediators %in% all_names)) stop("mediators must be locked construct names.", call. = FALSE)
  .refuse_gated_causal(association, unique(c(x, y, adjust, mediators,
    unlist(.structure_paths(association$structure, x, y), use.names = FALSE))), "causal_indirect_effect")
  eiv_bootstrap <- as.integer(eiv_bootstrap)
  if (is.na(eiv_bootstrap) || eiv_bootstrap < 0L) stop("eiv_bootstrap must be a non-negative integer.", call. = FALSE)
  if (!is.numeric(delta) || length(delta) != 1L || !is.finite(delta) || delta == 0) stop("delta must be a non-zero numeric scalar.", call. = FALSE)

  # Under missing_policy = "available", use the rows observed on every equation
  # along the paths and on the adjustment set.
  path_rows <- .path_population(association, x, y, "causal_indirect_effect")$rows &
    apply(is.finite(as.matrix(scores[, adjust, drop = FALSE])), 1L, all)
  scores <- scores[path_rows, , drop = FALSE]
  if (!is.null(association$design_weights))
    attr(scores, "weights") <- association$design_weights[path_rows]

  structure <- association$structure
  paths <- .structure_paths(structure, x, y)
  if (!length(paths)) stop("No directed path connects x to y in the declared structure.", call. = FALSE)
  path_mediators <- unique(unlist(lapply(paths, function(path)
    if (length(path) > 2L) path[-c(1L, length(path))] else character(0)), use.names = FALSE))
  if (is.null(mediators)) {
    mediators <- path_mediators
  } else if (!all(mediators %in% path_mediators)) {
    stop("mediators must be intermediate constructs on a declared x -> y path.", call. = FALSE)
  }
  if (!length(mediators)) stop("No mediating path connects x to y; there is no indirect effect to route.", call. = FALSE)
  .refuse_higher_order_overlap(association, c(x, y, adjust, mediators), "causal_indirect_effect")

  design_audit <- NULL
  if (!is.null(design)) {
    if (!inherits(design, "cssem_causal_design")) stop("design must be a cssem_causal_design.", call. = FALSE)
    if (!identical(design$treatment, x) || !identical(design$outcome, y) ||
        !setequal(design$adjust, adjust))
      stop("design treatment, outcome, and adjustment set must match causal_indirect_effect().", call. = FALSE)
    design_audit <- validate_causal_design(design, adjust = adjust, estimand = "mediation")
    causal_edges <- design$edges[design$edges$type == "causal", , drop = FALSE]
    declared_keys <- paste(causal_edges$from, causal_edges$to, sep = "\r")
    required_path_keys <- unique(unlist(lapply(paths, function(path) {
      if (length(path) < 2L) return(character(0))
      paste(path[-length(path)], path[-1L], sep = "\r")
    }), use.names = FALSE))
    paths_match <- all(required_path_keys %in% declared_keys)
    path_check <- data.frame(check = "mediation_paths_match_causal_dag", passed = paths_match,
      details = if (paths_match) "Every analyzed structural path is represented by causal DAG edges." else
        "At least one analyzed structural path is absent from the declared causal DAG.",
      stringsAsFactors = FALSE)
    design_audit$checks <- rbind(design_audit$checks, path_check)
    design_audit$causal_admissible <- isTRUE(design_audit$causal_admissible) && paths_match
  }

  # Discipline: never adjust for a construct downstream of the treatment.
  offenders <- intersect(adjust, .descendants(structure, x))
  if (length(offenders)) stop(sprintf("Cannot adjust for %s: downstream of the treatment %s (post-treatment adjustment biases the mediation effect).",
    paste(offenders, collapse = ", "), x), call. = FALSE)

  # Discipline: every confounder must be a declared predictor of the outcome and
  # of every mediator whose path contributes to the causal core. The core keeps
  # all declared x -> y paths even when `mediators` narrows the panel/reporting
  # selection, so checking only that selection would allow an unchecked path to
  # contribute to the returned total and indirect effects.
  needs <- c(list(y), as.list(path_mediators))
  for (node in needs) {
    missing_adjust <- setdiff(adjust, .declared_predictors(structure, node))
    if (length(missing_adjust)) stop(sprintf("Adjustment construct(s) %s must be declared as predictor(s) of %s to adjust the mediation effect for them.",
      paste(missing_adjust, collapse = ", "), node), call. = FALSE)
  }

  .validate_causal_mediation_order(structure, all_names, temporal_order, paths, x, y, adjust,
    model = association$fit$model)

  reliability <- NULL
  if (isTRUE(disattenuate)) {
    reliability <- association$reliability
    if (is.null(reliability) || all(is.na(reliability))) reliability <- NULL
  }

  association <- .continuous_categorical(association, "causal_indirect_effect()",
    .path_outcomes(structure, x, y))
  models <- stats::setNames(vector("list", length(all_names)), all_names)
  for (outcome in names(association$full_models)) models[[outcome]] <- association$full_models[[outcome]]
  core <- .cssem_mediation_core(models, scores, structure, x, y,
    reliability = reliability, delta = delta, eiv_bootstrap = eiv_bootstrap, seed = seed,
    model = association$fit$model)
  if (!is.null(mediators) && nrow(core$path_specific)) {
    keep <- vapply(strsplit(core$path_specific$mediators, ", ", fixed = TRUE),
      function(path_mediators) all(path_mediators %in% mediators), logical(1))
    core$path_specific <- core$path_specific[keep, , drop = FALSE]
    if (!nrow(core$path_specific))
      stop("No mediating path passes only through the requested mediators.", call. = FALSE)
  }

  # The admissibility diagnostics must describe the same all-path estimand as
  # the causal core, rather than only the optionally selected display subset.
  panel <- .mediation_admissibility(scores, structure, x, y, adjust, path_mediators, reliability)
  has_order <- !is.null(temporal_order) || !is.null(design)
  design_admissible <- is.null(design) || isTRUE(design_audit$causal_admissible)
  label <- if (has_order && panel$identification_strength >= .10 && design_admissible) "causal_under_assumptions" else "adjusted_association"

  result <- structure(c(core, list(x = x, y = y, adjust = adjust, mediators = mediators, estimand = estimand,
    n = nrow(scores), delta = delta, disattenuated = !is.null(reliability), bootstrap = eiv_bootstrap,
    temporal_order_declared = has_order, design_audit = design_audit,
    label = label, status = label), panel),
    class = "causal_indirect_effect")
  result$continuous_outcomes <- association$continuous_outcomes
  result$provenance_record <- .cssem_provenance_association_result("causal_indirect_effect",
    causal_mediation_call,
    settings = list(x = x, y = y, adjust = as.character(adjust), mediators = as.character(mediators),
      temporal_order = temporal_order, estimand = estimand,
      disattenuate = isTRUE(disattenuate), eiv_bootstrap = eiv_bootstrap,
      delta = delta, seed = seed,
      causal_design = if (is.null(design)) NULL else list(edges = design$edges,
        assumptions = design$assumptions)), association = association, packages = "MASS")
  result
}

#' Print an interventional CS-SEM mediation decomposition
#'
#' @param x A `causal_indirect_effect` object.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.causal_indirect_effect <- function(x, ...) {
  cat(sprintf("CS-SEM interventional mediation: %s -> %s  (n = %d, mediator%s: %s)\n",
    x$x, x$y, x$n, if (length(x$mediators) == 1L) "" else "s", paste(x$mediators, collapse = ", ")))
  .print_continuous_note(x)
  # The non-causal label has two causes -- no declared temporal order, or an
  # adjustment set leaving too little treatment variation -- and naming the
  # wrong one sends a reader to fix the wrong thing.
  interpretation <- if (identical(x$label, "causal_under_assumptions")) "Causal under assumptions"
    else if (!is.null(x$design_audit) && !isTRUE(x$design_audit$causal_admissible))
      "Adjusted association (not causal: design assumptions or path audit unmet)"
    else if (!isTRUE(x$temporal_order_declared)) "Adjusted association (not causal: no declared temporal order)"
    else sprintf("Adjusted association (not causal: weak identification, strength %.2f)",
      x$identification_strength)
  cat("Interpretation: ", interpretation, "\n", sep = "")
  cat("Adjustment set: ", paste(x$adjust, collapse = ", "), "\n", sep = "")
  basis <- if (isTRUE(x$disattenuated)) "disattenuated (errors-in-variables)" else "naive (not disattenuated)"
  intervals <- if (x$bootstrap > 0L) sprintf("; 95%% bootstrap intervals (%d resamples)", x$bootstrap) else ""
  cat("Effects are ", basis, intervals, ".\n\n", sep = "")
  format_effect <- function(effect, low, high) if (is.na(low)) sprintf("% .3f", effect) else
    sprintf("% .3f  [% .3f, % .3f]", effect, low, high)
  labels_eff <- c(total = "total effect", direct = "direct effect", indirect_total = "indirect effect")
  summary <- .mediation_reported(x$summary, isTRUE(x$disattenuated))
  for (i in seq_len(nrow(summary))) {
    cat(sprintf("  %-18s %s\n", labels_eff[[summary$component[i]]],
      format_effect(summary$reported_effect[i], summary$reported_ci_low[i], summary$reported_ci_high[i])))
  }
  if (is.finite(x$proportion_mediated))
    cat(sprintf("  %-18s %.3f%s\n", "prop. mediated", x$proportion_mediated, .proportion_note(x)))

  cat("\n  Causal admissibility panel:\n")
  cat(sprintf("    identification strength  %.2f  (residual treatment variation after adjustment)\n", x$identification_strength))
  if (!is.null(x$overlap_diagnostic))
    cat(sprintf("    support proxy            %s  (not a positivity proof)\n", x$overlap_diagnostic$status))
  if (!is.null(x$nuisance_diagnostics))
    cat(sprintf("    nuisance diagnostics     %s\n", x$nuisance_diagnostics$method))
  cat(sprintf("    outcome model R2         %.2f\n", x$outcome_r2))
  if (is.finite(x$mediator_r2_min)) cat(sprintf("    mediator model R2 (min)  %.2f\n", x$mediator_r2_min))
  if (is.finite(x$robustness_value)) cat(sprintf("    robustness value (b-path)%.2f  (an unmeasured mediator-outcome confounder explaining %.0f%% of residual variance in both would null the weakest indirect edge)\n",
    x$robustness_value, 100 * x$robustness_value))
  if (is.finite(x$min_path_reliability)) cat(sprintf("    min path reliability     %.2f\n", x$min_path_reliability))
  if (x$identification_strength < .10) cat("    WARNING: treatment is largely explained by the adjustment set; the effect is weakly identified.\n")

  cat("\nInterventional decomposition under declared assumptions; not a randomized-experiment guarantee.\n")
  cat("Point estimate equals the disattenuated g-computed indirect effect (exact for additive mediator models).\n")
  invisible(x)
}

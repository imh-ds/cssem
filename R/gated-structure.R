# CSEM-32 phase 3: rules for results built on an association whose equations
# were fitted on different respondents (gated() constructs). See the spec
# "Interpretation and refusals (D5)".

# Rows (over association$scores) used by one outcome's equation.
.equation_rows_of <- function(association, outcome) {
  rows <- association$equation_rows[[outcome]]
  if (is.null(rows)) rep(TRUE, nrow(association$scores)) else rows
}

# Population label of one outcome's equation: "all" or the gate condition.
.equation_population_of <- function(association, outcome) {
  population <- association$equation_population
  if (is.null(population) || !outcome %in% names(population)) "all" else unname(population[[outcome]])
}

.gated_constructs_in <- function(association, constructs) {
  model <- association$fit$model
  if (is.null(model)) character() else intersect(constructs, .gated_names(model))
}

# Causal estimands need a selection model once an equation is restricted to
# the respondents a gate let through, so they are refused (D5).
.refuse_gated_causal <- function(association, constructs, caller) {
  gated <- .gated_constructs_in(association, constructs)
  if (!length(gated)) return(invisible(NULL))
  gates <- vapply(gated, function(nm) paste(deparse(association$fit$model$constructs[[nm]]$gate[[2L]],
    width.cutoff = 500L), collapse = " "), character(1))
  stop(sprintf(paste0("%s() does not support gated() constructs: %s was asked only of respondents with %s, ",
    "and a causal effect within that population would need a model of who was asked. ",
    "Use associate() or indirect_effect() for the conditional association."), caller,
    paste(sprintf("'%s'", gated), collapse = ", "), paste(unique(gates), collapse = " / ")), call. = FALSE)
}

# Equations combined along the x -> y paths must share one population: a
# product of coefficients estimated on different respondents has no
# interpretation. Returns the shared population and the rows to use.
.path_population <- function(association, x, y, caller) {
  paths <- .structure_paths(association$structure, x, y)
  outcomes <- intersect(unique(c(unlist(lapply(paths, `[`, -1L)), y)), names(association$full_models))
  if (!length(outcomes)) outcomes <- y
  populations <- vapply(outcomes, function(o) .equation_population_of(association, o), character(1))
  if (length(unique(populations)) > 1L)
    stop(sprintf(paste0("%s() cannot combine equations fitted on different respondents: %s. ",
      "Indirect effects are available only when every equation on the path shares one population."), caller,
      paste(sprintf("'%s' (%s)", outcomes, populations), collapse = ", ")), call. = FALSE)
  rows <- Reduce(`&`, lapply(outcomes, function(o) .equation_rows_of(association, o)))
  list(population = unname(populations[[1L]]), rows = rows, outcomes = outcomes)
}

# Prediction on new data for a gated equation: TRUE where every gate of the
# equation's gated constructs holds, FALSE where one is FALSE, NA where a gate
# cannot be evaluated (its column is absent or missing).
.prediction_gate_eligibility <- function(association, outcome, newdata) {
  model <- association$fit$model
  predictors <- names(association$structure$effects[[outcome]])
  constructs <- unique(c(outcome, unlist(lapply(predictors, .predictor_constructs), use.names = FALSE)))
  gated <- .gated_constructs_in(association, constructs)
  eligible <- rep(TRUE, nrow(newdata))
  for (nm in gated) {
    gate <- model$constructs[[nm]]$gate
    value <- if (all(all.vars(gate) %in% names(newdata))) .evaluate_gate(nm, gate, newdata) else rep(NA, nrow(newdata))
    eligible <- eligible & value
  }
  eligible
}

# One line per equation fitted on a gated population, for print and summary.
.print_gated_populations <- function(association) {
  population <- association$equation_population
  if (is.null(population)) return(invisible(NULL))
  for (outcome in names(population)[population != "all"])
    cat(sprintf("  %s: fitted on respondents with %s (n = %d of %d); estimates are conditional on being asked\n",
      outcome, population[[outcome]], sum(.equation_rows_of(association, outcome)), nrow(association$scores)))
  # Equations fitted on fewer respondents because of missing answers.
  for (outcome in names(population)[population == "all"]) {
    used <- sum(.equation_rows_of(association, outcome))
    if (used < nrow(association$scores))
      cat(sprintf("  %s: fitted on %d of %d retained respondents with observed scores for this equation\n",
        outcome, used, nrow(association$scores)))
  }
  invisible(NULL)
}

# Gated equations for evidence_report(): outcome, population, n_used.
.evidence_populations <- function(association) {
  population <- association$equation_population
  gated <- if (is.null(population)) character() else names(population)[population != "all"]
  data.frame(outcome = gated, population = unname(population[gated]),
    n_used = vapply(gated, function(o) sum(.equation_rows_of(association, o)), integer(1)),
    stringsAsFactors = FALSE, row.names = NULL)
}

# Attach each construct's error variance to a reliability vector when the
# scores are restricted to a gated population (a strict subset of the
# association's rows); .corrected_models() then re-derives reliability on
# those rows. Selection on a latent state shrinks the score variance but not
# its error variance, so the association-level reliability would overstate it.
# `effect_level = "within"` and `"between"` associations hold centered scores or
# cluster means. Estimators that pair them with item rows, individual records or
# their own refits would silently mix levels, so they refuse.
.refuse_level_effects <- function(association, what) {
  if (!is.null(association$effect_level) && !identical(association$effect_level, "total"))
    stop(sprintf("%s does not support effect_level = \"%s\" associations; use \"total\".",
      what, association$effect_level), call. = FALSE)
  invisible(association)
}

# Features that refit equations as straight lines, or report effects on the
# outcome's own scale, have not been built for an interaction on a categorical
# outcome.
.refuse_categorical_interaction <- function(association, what, outcomes = names(association$full_models)) {
  for (outcome in intersect(outcomes, names(association$full_models))) {
    if (.structural_family(association$response_families[[outcome]])$family != "gaussian" &&
        any(.is_interaction_vec(names(association$full_models[[outcome]]$shapes))))
      stop(sprintf("%s does not support interactions on the categorical outcome '%s'; use marginal_contrast() or plot_data(type = \"curve\", at = ...).",
        what, outcome), call. = FALSE)
  }
  invisible(association)
}

# Functions that decompose or compare effects work with linear equations only.
# For a categorical outcome they replace the log-odds model with a linear fit of
# the same terms on the locked scores, so that point estimates, intervals and the
# reliability correction all describe one model, and say that they did so.
.continuous_categorical <- function(association, what, outcomes = names(association$full_models)) {
  outcomes <- Filter(function(outcome)
    .structural_family(association$response_families[[outcome]])$family != "gaussian",
    intersect(outcomes, names(association$full_models)))
  if (!length(outcomes)) return(association)
  for (outcome in outcomes) {
    rows <- .equation_rows_of(association, outcome)
    association$full_models[[outcome]] <- .fit_shape_model(association$scores[rows, , drop = FALSE],
      outcome, association$full_models[[outcome]]$shapes)
  }
  warning(sprintf("%s: %s", what, .continuous_note(outcomes)), call. = FALSE)
  association$continuous_outcomes <- outcomes
  association
}

.continuous_note <- function(outcomes) sprintf(
  "categorical outcome(s) %s treated as continuous (linear fit on locked scores); effects are in score points, not log-odds.",
  paste(sprintf("'%s'", outcomes), collapse = ", "))

.print_continuous_note <- function(x) {
  if (length(x$continuous_outcomes)) cat("Note: ", .continuous_note(x$continuous_outcomes), "\n", sep = "")
}

# Outcomes whose equations lie on a directed path from x to y.
.path_outcomes <- function(structure, x, y) unique(unlist(lapply(.structure_paths(structure, x, y),
  function(path) path[-1L]), use.names = FALSE))

# Mark scores with the cluster of each row so the bootstrap in the mediation and
# moderation functions resamples whole clusters (NULL clusters: plain rows).
# With `weighted = TRUE` the caller carries survey weights: they travel with the
# scores, so refits, corrections and resamples use each row's own weight.
.tag_clusters <- function(scores, association, rows = NULL, weighted = FALSE) {
  if (!weighted) .refuse_design_weights(association, "Indirect and moderated effect estimation")
  if (weighted && !is.null(association$design_weights))
    attr(scores, "weights") <- if (is.null(rows)) association$design_weights else association$design_weights[rows]
  if (identical(association$effect_level, "between"))
    stop("Indirect and moderated effects are not supported for effect_level = \"between\" associations; use \"within\" or \"total\".", call. = FALSE)
  groups <- association$cluster_rows
  if (is.null(groups)) return(scores)
  if (!is.null(rows) && length(groups) == length(rows)) groups <- groups[rows]
  if (length(groups) == nrow(scores)) attr(scores, "cluster") <- groups
  scores
}

# Rows of a bootstrap draw: whole clusters with replacement when the scores are
# tagged with clusters, single rows otherwise.
.resample_scores <- function(scores) {
  groups <- attr(scores, "cluster")
  n <- nrow(scores)
  idx <- if (is.null(groups)) sample.int(n, n, replace = TRUE) else {
    units <- split(seq_len(n), as.character(groups))
    unlist(units[sample.int(length(units), length(units), replace = TRUE)], use.names = FALSE)
  }
  out <- scores[idx, , drop = FALSE]
  attr(out, "cluster") <- NULL
  weights <- attr(scores, "weights")
  if (!is.null(weights)) attr(out, "weights") <- weights[idx]
  out
}

.gated_reliability <- function(reliability, association, rows) {
  if (is.null(reliability) || is.null(rows) || all(rows) || is.null(association$score_error_variance))
    return(reliability)
  attr(reliability, "error_var") <- association$score_error_variance
  reliability
}

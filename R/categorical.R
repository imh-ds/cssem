#' Compute a probability-scale marginal contrast for a structural outcome
#'
#' The contrast changes one declared locked-score predictor from `values[1]`
#' to `values[2]` for every supplied row and averages the fitted response.
#' For categorical outcomes the returned table includes one contrast per
#' declared category; `estimate` is the expected-category contrast.
#'
#' For an association with active [cssem_constraint()] declarations, every
#' bootstrap replicate refits all structural equations on the resampled rows
#' under the constraints. A replicate whose constrained system cannot be solved
#' counts as a failure; it is never refit without the constraints. A fixed path
#' has the contrast implied by its declared value, is not resampled, and has no
#' interval (`interval_status` is `"fixed_by_constraint"`).
#'
#' @param association A `cssem_association` object.
#' @param outcome A declared structural outcome.
#' @param predictor A main-effect predictor of `outcome`.
#' @param values A finite numeric vector of length two: low and high settings.
#' @param newdata Optional locked-score data frame. Defaults to the fitted
#'   complete structural score rows.
#' @param reps Number of row-bootstrap replicates for percentile intervals.
#'   Zero (the default) returns point contrasts without intervals.
#' @param level Confidence level for the percentile intervals.
#' @param seed Random seed for the bootstrap; the caller's random stream is
#'   restored after fitting.
#' @return A `cssem_marginal_contrast` object with expected and probability
#'   contrasts.
#' @export
marginal_contrast <- function(association, outcome, predictor, values,
                              newdata = NULL, reps = 0L, level = .95,
                              seed = 1L) {
  contrast_call <- match.call()
  .preserve_seed()
  reps <- .bootstrap_scalar_integer(reps, "reps", minimum = 0L)
  level <- .bootstrap_validate_level(level)
  seed <- .bootstrap_scalar_integer(seed, "seed", minimum = 0L)
  if (!inherits(association, "cssem_association"))
    stop("association must be a cssem_association.", call. = FALSE)
  if (length(outcome) != 1L || !outcome %in% names(association$full_models))
    stop("outcome must name one declared structural outcome.", call. = FALSE)
  model <- association$full_models[[outcome]]
  if (length(predictor) != 1L || !predictor %in% names(model$shapes) || .is_interaction(predictor))
    stop("predictor must name a declared main-effect structural predictor.", call. = FALSE)
  if (!is.numeric(values) || length(values) != 2L || any(!is.finite(values)))
    stop("values must be a finite numeric vector of length two (low, high).", call. = FALSE)
  data <- if (is.null(newdata)) association$scores[.equation_rows_of(association, outcome), , drop = FALSE] else newdata
  if (!is.data.frame(data) || !nrow(data)) stop("newdata must be a non-empty locked-score data frame.", call. = FALSE)
  required <- .prediction_constructs(model)
  if (!all(required %in% names(data)))
    stop(sprintf("newdata must contain locked predictors: %s.", paste(setdiff(required, names(data)), collapse = ", ")), call. = FALSE)
  if (!all(vapply(data[, required, drop = FALSE], is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(data[, required, drop = FALSE]))))
    stop("newdata must contain finite numeric locked scores for every structural predictor.", call. = FALSE)
  family <- .structural_family(model$family)
  # Survey weights average the contrast over the population; a supplied
  # `newdata` is the caller's own target and is averaged as it is.
  equation_weights <- if (is.null(association$design_weights)) NULL else
    association$design_weights[.equation_rows_of(association, outcome)]
  target_weights <- if (is.null(newdata)) equation_weights else NULL
  average <- function(x, weights) {
    if (is.null(weights)) return(if (is.matrix(x)) colMeans(x) else mean(x))
    if (is.matrix(x)) colSums(x * weights) / sum(weights) else stats::weighted.mean(x, weights)
  }
  evaluate <- function(fitted_model, target_data, weights = target_weights) {
    low_data <- target_data; high_data <- target_data
    low_data[[predictor]] <- values[[1L]]; high_data[[predictor]] <- values[[2L]]
    expected <- average(.predict_shape_model(fitted_model, high_data) -
      .predict_shape_model(fitted_model, low_data), weights)
    probabilities <- if (family$family == "gaussian") NULL else average(
      .predict_shape_model(fitted_model, high_data, "probability") -
        .predict_shape_model(fitted_model, low_data, "probability"), weights)
    c(expected = expected, probabilities)
  }
  point <- evaluate(model, data)
  expected <- unname(point[["expected"]])
  probabilities <- if (family$family == "gaussian") NULL else point[-1L]
  constrained <- isTRUE(association$constraints$active)
  edge <- paste(outcome, predictor, sep = "~")
  # A fixed path's contrast is set by its declaration, so there is nothing to
  # resample.
  fixed_path <- constrained && edge %in% names(association$constraints$fixed)
  if (fixed_path)
    expected <- unname(association$constraints$fixed[[edge]]) * (values[[2L]] - values[[1L]])
  resamples <- if (fixed_path) 0L else reps
  draws <- matrix(NA_real_, nrow = resamples,
    ncol = if (is.null(probabilities)) 1L else length(probabilities) + 1L,
    dimnames = list(NULL, c("expected", names(probabilities))))
  if (resamples > 0L) {
    set.seed(seed)
    training <- association$scores[.equation_rows_of(association, outcome), , drop = FALSE]
    for (b in seq_len(resamples)) {
      indices <- sample.int(nrow(training), nrow(training), replace = TRUE)
      bootstrap <- tryCatch({
        sample_rows <- training[indices, , drop = FALSE]
        sample_model <- if (constrained) .constrained_refit(association, sample_rows)[[outcome]] else
          .fit_shape_model(sample_rows, outcome, model$shapes, family,
            weights = if (is.null(equation_weights)) NULL else equation_weights[indices])
        if (any(!is.finite(sample_model$coefficient))) NULL else {
          target_data <- if (is.null(newdata)) training[indices, , drop = FALSE] else data
          statistic <- evaluate(sample_model, target_data,
            if (is.null(target_weights)) NULL else equation_weights[indices])
          if (any(!is.finite(statistic))) NULL else statistic
        }
      }, error = function(e) NULL)
      if (!is.null(bootstrap)) draws[b, ] <- bootstrap
    }
  }
  valid_draw <- if (resamples) apply(draws, 1L, function(x) all(is.finite(x))) else logical()
  successful <- sum(valid_draw)
  minimum_success <- max(5L, ceiling(reps / 2))
  interval_status <- if (!reps) "not_requested" else if (fixed_path) "fixed_by_constraint" else
    if (successful < minimum_success) "insufficient_successful_replicates" else "available"
  if (interval_status == "available") {
    limits <- t(apply(draws[valid_draw, , drop = FALSE], 2L, stats::quantile,
      probs = c((1 - level) / 2, (1 + level) / 2), names = FALSE))
    rownames(limits) <- colnames(draws)
    colnames(limits) <- c("lower", "upper")
  } else {
    limits <- matrix(NA_real_, nrow = ncol(draws), ncol = 2L,
      dimnames = list(colnames(draws), c("lower", "upper")))
  }
  interval_method <- if (interval_status == "available") "percentile pairs bootstrap" else
    if (interval_status == "not_requested") "not requested" else
    if (interval_status == "fixed_by_constraint") "unavailable (path is fixed by a constraint)" else
    "unavailable (too few successful bootstrap replicates)"
  if (family$family != "gaussian") {
    result <- data.frame(outcome = outcome, predictor = predictor, category = names(probabilities),
      estimate = rep(expected, length(probabilities)), probability_contrast = unname(probabilities),
      estimate_ci_low = rep(limits["expected", "lower"], length(probabilities)),
      estimate_ci_high = rep(limits["expected", "upper"], length(probabilities)),
      probability_contrast_ci_low = unname(limits[names(probabilities), "lower"]),
      probability_contrast_ci_high = unname(limits[names(probabilities), "upper"]),
      interval_method = interval_method, interval_status = interval_status,
      interval_reps = reps, successful_replicates = successful, level = level,
      low = values[[1L]], high = values[[2L]], n = nrow(data),
      stringsAsFactors = FALSE)
  } else {
    result <- data.frame(outcome = outcome, predictor = predictor, category = NA_character_,
      estimate = expected, probability_contrast = NA_real_, low = values[[1L]], high = values[[2L]],
      estimate_ci_low = limits["expected", "lower"], estimate_ci_high = limits["expected", "upper"],
      probability_contrast_ci_low = NA_real_, probability_contrast_ci_high = NA_real_,
      interval_method = interval_method, interval_status = interval_status,
      interval_reps = reps, successful_replicates = successful, level = level,
      n = nrow(data), stringsAsFactors = FALSE)
  }
  output <- structure(list(contrast = result, family = family, outcome = outcome,
    predictor = predictor, values = values, draws = draws,
    successful_replicates = successful, failure_count = resamples - successful,
    level = level, seed = seed, interval_status = interval_status),
    class = c("cssem_marginal_contrast", "list"))
  association_provenance <- association$provenance_record
  output$provenance_record <- .cssem_provenance_record("marginal_contrast",
    .cssem_provenance_call(contrast_call, c("association", "newdata")),
    settings = list(outcome = outcome, predictor = predictor, values = as.numeric(values),
      reps = reps, level = level, seed = seed,
      input_source = if (is.null(newdata)) "association_scores" else "newdata_locked_scores"),
    input = .cssem_provenance_input_summary(data, retained_rows = seq_len(nrow(data))),
    parent = if (is.null(association_provenance)) list() else list(association = association_provenance),
    packages = "stats")
  output
}

#' @export
as.data.frame.cssem_marginal_contrast <- function(x, row.names = NULL, optional = FALSE, ...) x$contrast

#' @export
print.cssem_marginal_contrast <- function(x, ...) {
  cat("CS-SEM marginal contrast: ", x$outcome, " by ", x$predictor, "\n", sep = "")
  print(x$contrast, row.names = FALSE)
  invisible(x)
}

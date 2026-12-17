# Unit-aware design metadata and validation helpers.

.resolve_cluster_ids <- function(cluster, input_data, label = "cluster") {
  if (is.null(cluster)) return(NULL)
  if (!is.data.frame(input_data)) stop("input_data must be a data frame.", call. = FALSE)
  if (length(cluster) == 1L && is.character(cluster) && cluster %in% names(input_data)) {
    ids <- input_data[[cluster]]
  } else if (length(cluster) == nrow(input_data)) {
    ids <- cluster
  } else {
    stop(sprintf("%s must be a column name or a vector with one value per input row.", label), call. = FALSE)
  }
  if (is.list(ids)) stop(sprintf("%s labels must be atomic values.", label), call. = FALSE)
  if (anyNA(ids)) stop(sprintf("%s contains missing labels.", label), call. = FALSE)
  if (is.numeric(ids) && any(!is.finite(ids)))
    stop(sprintf("%s contains non-finite labels.", label), call. = FALSE)
  if (!length(ids) && nrow(input_data)) stop(sprintf("%s cannot be empty.", label), call. = FALSE)
  ids
}

.validate_cluster_labels <- function(cluster_ids, n = NULL, label = "cluster") {
  if (is.null(cluster_ids)) return(invisible(NULL))
  if (!is.null(n) && length(cluster_ids) != n)
    stop(sprintf("%s must contain one value per row.", label), call. = FALSE)
  if (is.list(cluster_ids) || anyNA(cluster_ids))
    stop(sprintf("%s contains missing or unsupported labels.", label), call. = FALSE)
  if (is.numeric(cluster_ids) && any(!is.finite(cluster_ids)))
    stop(sprintf("%s contains non-finite labels.", label), call. = FALSE)
  invisible(cluster_ids)
}

.validate_cluster_assignment <- function(cluster_ids, assignment, context = "split") {
  .validate_cluster_labels(cluster_ids, length(assignment))
  if (length(cluster_ids) != length(assignment))
    stop(sprintf("%s must align with the supplied cluster labels.", context), call. = FALSE)
  per_unit <- tapply(as.integer(assignment), as.character(cluster_ids), function(x) length(unique(x)))
  if (any(per_unit != 1L))
    stop(sprintf("Each cluster must occur in exactly one %s fold; cluster leakage was detected.", context), call. = FALSE)
  invisible(TRUE)
}

.cluster_summary <- function(cluster_ids) {
  if (is.null(cluster_ids)) return(data.frame())
  .validate_cluster_labels(cluster_ids)
  units <- unique(cluster_ids)
  counts <- vapply(units, function(unit) sum(cluster_ids == unit), integer(1))
  data.frame(cluster_id = units, n_rows = counts, retained_rows = counts,
    stringsAsFactors = FALSE)
}

.anonymous_cluster_ids <- function(cluster_ids) {
  if (is.null(cluster_ids)) return(NULL)
  unit_index <- match(cluster_ids, unique(cluster_ids))
  paste0("unit_", unit_index)
}

.anonymize_unit_summary <- function(unit_summary) {
  if (!is.data.frame(unit_summary) || !nrow(unit_summary) || !"cluster_id" %in% names(unit_summary))
    return(unit_summary)
  unit_summary$cluster_id <- paste0("unit_", seq_len(nrow(unit_summary)))
  unit_summary
}

.sanitize_splits_for_retention <- function(split) {
  if (!is.list(split) || !inherits(split, "cssem_splits")) return(split)
  for (field in c("group_values", "time_values", "unit_values")) split[[field]] <- NULL
  if (!is.null(split$unit_summary)) split$unit_summary <- .anonymize_unit_summary(split$unit_summary)
  split
}

.require_retained_data <- function(fit, operation) {
  if (!is.data.frame(fit$data))
    stop(sprintf("%s() requires the original item rows; fit with retain_data = TRUE.", operation),
      call. = FALSE)
  invisible(fit$data)
}

.cluster_unit_n <- function(cluster_ids) {
  if (is.null(cluster_ids)) return(NA_integer_)
  as.integer(length(unique(cluster_ids)))
}

# Survey weights (design = list(weights = )): a column name or a vector over the
# input rows, strictly positive and finite, returned normalised to mean one.
.resolve_design_weights <- function(design, input_data) {
  w <- if (is.null(design)) NULL else design[["weights"]]
  if (is.null(w)) return(NULL)
  if (length(w) == 1L && is.character(w)) {
    if (!w %in% names(input_data)) stop(sprintf("design weights column '%s' is not in data.", w), call. = FALSE)
    w <- input_data[[w]]
  }
  if (!is.numeric(w) || length(w) != nrow(input_data))
    stop("design weights must be a column name or a numeric vector with one value per row of data.", call. = FALSE)
  if (any(!is.finite(w) | w <= 0))
    stop("design weights must be finite and strictly positive; drop rows with zero or missing weight first.", call. = FALSE)
  as.numeric(w) / mean(w)
}

.weighted_moments <- function(x, w) {
  ok <- is.finite(x) & is.finite(w)
  if (sum(ok) < 2L) return(c(mean = NA_real_, var = NA_real_))
  x <- x[ok]; w <- w[ok] / sum(w[ok])
  m <- sum(w * x)
  c(mean = m, var = sum(w * (x - m)^2) / (1 - sum(w^2)))
}

# Survey weights travel with a score frame as its "weights" attribute. Without
# one, every helper below reduces to the unweighted computation.
.weighted_mean <- function(x, weights = NULL) {
  if (is.null(weights)) return(mean(x, na.rm = TRUE))
  keep <- is.finite(x)
  sum(x[keep] * weights[keep]) / sum(weights[keep])
}

.score_spread <- function(scores, name) {
  weights <- attr(scores, "weights")
  if (is.null(weights)) return(.safe_scale(scores[[name]]))
  spread <- sqrt(.weighted_moments(scores[[name]], weights)[["var"]])
  if (!is.finite(spread) || spread == 0) 1 else spread
}

.weighted_lm <- function(formula, scores) {
  weights <- attr(scores, "weights")
  if (is.null(weights)) return(stats::lm(formula, scores))
  do.call(stats::lm, list(formula = formula, data = scores, weights = weights))
}

# Estimators that do not carry survey weights must say so rather than ignore them.
.refuse_design_weights <- function(object, what) {
  if (!is.null(object$design_weights) || !is.null(object$fit$design_weights))
    stop(sprintf("%s does not support survey weights yet.", what), call. = FALSE)
  invisible(object)
}

.reject_unsupported_design_fields <- function(design = NULL) {
  if (is.null(design)) return(invisible(NULL))
  if (!is.list(design) || is.null(names(design)) || any(!nzchar(names(design))))
    stop("design must be NULL or a named list of design metadata.", call. = FALSE)
  unsupported <- intersect(names(design), c(
    "weight", "sampling_weights", "survey_weights", "strata", "fpc",
    "finite_population_correction", "replicate_weights", "design_based_se",
    "design_based_standard_errors"
  ))
  if (length(unsupported)) {
    stop(sprintf(
      "Unsupported survey design metadata (%s): strata, finite-population corrections, replicate weights, and design-based standard errors are not implemented; survey weights are given as design = list(weights = ) and affect point estimates only. respondent_weighting = \"information\" remains posterior-information weighting, not a survey weight.",
      paste(unsupported, collapse = ", ")
    ), call. = FALSE)
  }
  invisible(design)
}

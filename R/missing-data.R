# Missing-data policy and effective-sample accounting.

.sample_row_names <- function(data) {
  if (!is.data.frame(data)) return(character())
  as.character(row.names(data))
}

.unit_accounting <- function(cluster_ids, input_n, retained_ids = integer(),
                             effective_ids = retained_ids) {
  if (is.null(cluster_ids)) return(list(independent_unit_n = NA_integer_,
    unit_summary = data.frame()))
  .validate_cluster_labels(cluster_ids, input_n, "cluster")
  units <- unique(cluster_ids)
  retained_ids <- unique(as.integer(retained_ids))
  effective_ids <- unique(as.integer(effective_ids))
  out <- data.frame(cluster_id = units,
    n_rows = vapply(units, function(unit) sum(cluster_ids == unit), integer(1)),
    retained_rows = vapply(units, function(unit) sum(cluster_ids[retained_ids] == unit), integer(1)),
    effective_rows = vapply(units, function(unit) sum(cluster_ids[effective_ids] == unit), integer(1)),
    stringsAsFactors = FALSE)
  list(independent_unit_n = as.integer(sum(out$retained_rows > 0L)), unit_summary = out)
}

.measurement_sample_ledger <- function(model, input_data, retained_ids,
                                       scores = NULL, policy = "partial", cluster_ids = NULL,
                                       eligibility = list()) {
  if (!is.data.frame(input_data)) stop("input_data must be a data frame.", call. = FALSE)
  input_n <- nrow(input_data)
  retained <- seq_len(input_n) %in% as.integer(retained_ids)
  row_ids <- seq_len(input_n)
  row_names <- .sample_row_names(input_data)
  construct_names <- .all_construct_names(model)
  score_matrix <- matrix(NA_real_, input_n, length(construct_names),
    dimnames = list(NULL, construct_names))
  if (!is.null(scores) && nrow(as.data.frame(scores)) == length(retained_ids))
    score_matrix[retained, ] <- as.matrix(scores)
  rows <- list(); summaries <- list()
  # A higher-order construct is accounted over every item of its block; a
  # component stays accounted over its own items, so a component with none of
  # its own items observed is prior_only even though the joint model scores it.
  for (nm in construct_names) {
    indicators <- .construct_indicators(model, nm)
    observed_n <- rowSums(!is.na(input_data[, indicators, drop = FALSE]))
    total_n <- length(indicators)
    status <- ifelse(!retained, "excluded",
      ifelse(observed_n == 0L, "prior_only",
        ifelse(observed_n < total_n, "partial", "complete")))
    finite_score <- is.finite(score_matrix[, nm])
    reason <- ifelse(!retained, "missing_indicator",
      ifelse(status == "prior_only", "missing_indicator",
        ifelse(status == "partial", "partial_indicator_observation", "")))
    reason[retained & !finite_score] <- ifelse(nzchar(reason[retained & !finite_score]),
      paste0(reason[retained & !finite_score], ";nonfinite_score"), "nonfinite_score")
    # Skip logic: a row not asked a gated construct is skipped by design (or
    # gate_unknown), not missing; it has no score by design, and its own items
    # do not count.
    gate <- eligibility[[nm]]
    if (!is.null(gate)) {
      skipped <- retained & gate %in% FALSE; unknown <- retained & is.na(gate)
      status[skipped] <- "skipped"; reason[skipped] <- "skipped_by_design"
      status[unknown] <- "gate_unknown"; reason[unknown] <- "gate_unknown"
      observed_n[skipped | unknown] <- 0L
    }
    rows[[nm]] <- data.frame(stage = "measurement", target = nm, row_id = row_ids,
      row_name = row_names,
      unit_id = if (is.null(cluster_ids)) rep(NA_character_, input_n) else as.character(cluster_ids),
      indicators_observed = as.integer(observed_n),
      indicators_total = as.integer(total_n), observed_fraction = observed_n / total_n,
      status = status, retained = retained, score_finite = finite_score,
      reason = reason, stringsAsFactors = FALSE)
    summaries[[nm]] <- data.frame(stage = "measurement", target = nm,
      n_total = input_n, n_retained = sum(retained),
      n_effective = sum(retained & status %in% c("complete", "partial")),
      n_score_finite = sum(retained & finite_score),
      n_complete = sum(retained & status == "complete"),
      n_partial = sum(retained & status == "partial"),
      n_prior_only = sum(retained & status == "prior_only"),
      n_skipped = sum(retained & status == "skipped"),
      n_gate_unknown = sum(retained & status == "gate_unknown"),
      independent_unit_n = if (is.null(cluster_ids)) NA_integer_ else
        length(unique(cluster_ids[retained])),
      n_excluded = sum(!retained), stringsAsFactors = FALSE)
  }
  units <- .unit_accounting(cluster_ids, input_n, retained_ids,
    retained_ids[retained[retained_ids]])
  list(summary = do.call(rbind, summaries), rows = do.call(rbind, rows),
    policy = policy, input_n = input_n, retained_n = sum(retained),
    retained_ids = as.integer(retained_ids), independent_unit_n = units$independent_unit_n,
    unit_summary = units$unit_summary)
}

.measurement_status <- function(fit, row_ids, required) {
  required <- unique(as.character(required))
  out <- matrix("complete", nrow = length(row_ids), ncol = length(required),
    dimnames = list(NULL, required))
  ledger <- fit$sample_ledger$rows
  if (is.null(ledger) || !length(required)) return(out)
  ledger <- ledger[ledger$stage == "measurement", , drop = FALSE]
  for (j in seq_along(required)) {
    one <- ledger[ledger$target == required[[j]], , drop = FALSE]
    if (!nrow(one)) next
    status <- stats::setNames(as.character(one$status), as.character(one$row_id))
    matched <- unname(status[as.character(row_ids)])
    matched[is.na(matched)] <- "excluded"
    out[, j] <- matched
  }
  out
}

.fit_input_n <- function(fit) {
  if (!is.null(fit$sample_ledger$input_n)) return(as.integer(fit$sample_ledger$input_n))
  source <- if (!is.null(fit$input_data)) fit$input_data else fit$data
  if (is.data.frame(source)) return(nrow(source))
  if (is.data.frame(fit$locked_scores)) return(nrow(fit$locked_scores))
  0L
}

.fit_sample_row_names <- function(fit, input_n = .fit_input_n(fit)) {
  source <- if (!is.null(fit$input_data)) fit$input_data else fit$data
  if (is.data.frame(source) && nrow(source) == input_n) return(.sample_row_names(source))
  ledger_rows <- fit$sample_ledger$rows
  if (is.data.frame(ledger_rows) && all(c("row_id", "row_name") %in% names(ledger_rows))) {
    ledger_rows <- ledger_rows[ledger_rows$stage == "measurement", , drop = FALSE]
    if (nrow(ledger_rows)) {
      ledger_rows <- ledger_rows[!duplicated(ledger_rows$row_id), , drop = FALSE]
      output <- as.character(seq_len(input_n))
      matched <- match(ledger_rows$row_id, seq_len(input_n))
      output[matched[!is.na(matched)]] <- as.character(ledger_rows$row_name[!is.na(matched)])
      return(output)
    }
  }
  as.character(seq_len(input_n))
}

.fit_sample_unit_ids <- function(fit, input_n = .fit_input_n(fit)) {
  ledger_rows <- fit$sample_ledger$rows
  if (is.data.frame(ledger_rows) && all(c("row_id", "unit_id") %in% names(ledger_rows))) {
    ledger_rows <- ledger_rows[ledger_rows$stage == "measurement", , drop = FALSE]
    if (nrow(ledger_rows)) {
      ledger_rows <- ledger_rows[!duplicated(ledger_rows$row_id), , drop = FALSE]
      ids <- rep(NA_character_, input_n)
      matched <- match(ledger_rows$row_id, seq_len(input_n))
      ids[matched[!is.na(matched)]] <- as.character(ledger_rows$unit_id[!is.na(matched)])
      if (all(is.na(ids))) return(NULL)
      return(ids)
    }
  }
  if (!is.null(fit$input_cluster_ids)) return(fit$input_cluster_ids)
  if (!is.null(fit$cluster_ids) && length(fit$cluster_ids) == input_n) return(fit$cluster_ids)
  NULL
}

.association_sample_ledger <- function(association) {
  scores <- as.data.frame(association$scores)
  fit <- association$fit
  input_n <- .fit_input_n(fit)
  input_names <- .fit_sample_row_names(fit, input_n)
  input_units <- .fit_sample_unit_ids(fit, input_n)
  fit_ids <- if (!is.null(fit$row_ids)) as.integer(fit$row_ids) else seq_len(nrow(fit$locked_scores))
  association_ids <- if (!is.null(association$row_ids)) as.integer(association$row_ids) else fit_ids
  available <- seq_len(input_n) %in% association_ids
  rows <- list(); summaries <- list()
  for (outcome in names(association$structure$effects)) {
    predictors <- names(association$structure$effects[[outcome]])
    required <- unique(c(outcome, unlist(lapply(predictors, .predictor_constructs), use.names = FALSE)))
    measurement_status <- .measurement_status(fit, association_ids, required)
    observed <- rep(FALSE, input_n)
    complete <- rep(FALSE, input_n)
    observed_n <- rep(0L, input_n)
    if (all(required %in% names(scores))) {
      values <- scores[, required, drop = FALSE]
      observed_status <- measurement_status == "complete" | measurement_status == "partial"
      observed_available <- rowSums(observed_status & is.finite(as.matrix(values)))
      complete_available <- stats::complete.cases(values) &
        apply(as.matrix(values), 1L, function(x) all(is.finite(x))) &
        apply(observed_status, 1L, all)
      complete[available] <- complete_available
      observed[available] <- TRUE
      observed_n[available] <- observed_available
    }
    input_status <- .measurement_status(fit, seq_len(input_n), required)
    prior_only <- if (ncol(input_status)) apply(input_status == "prior_only", 1L, any) else rep(FALSE, input_n)
    excluded_measurement <- if (ncol(input_status)) apply(input_status == "excluded", 1L, any) else rep(FALSE, input_n)
    skipped <- if (ncol(input_status)) apply(input_status == "skipped", 1L, any) else rep(FALSE, input_n)
    gate_unknown <- if (ncol(input_status)) apply(input_status == "gate_unknown", 1L, any) else rep(FALSE, input_n)
    required_observed <- if (ncol(input_status))
      apply(input_status == "complete" | input_status == "partial", 1L, all) else rep(TRUE, input_n)
    status <- ifelse(!available, "excluded", ifelse(complete, "included", "excluded"))
    # Under missing_policy = "complete", associate() applies one rule across
    # every declared construct, so a row can be excluded here although this
    # outcome's own constructs are observed. Under "available", and for a gated
    # construct that was not asked, a row is excluded only from the equations
    # that use the missing construct.
    reason <- ifelse(skipped, "skipped_by_design", ifelse(gate_unknown, "gate_unknown",
      ifelse(!complete & prior_only, "prior_only_measurement",
      ifelse(!available & excluded_measurement, "measurement_excluded",
        ifelse(!available & required_observed, "other_declared_construct_incomplete",
          ifelse(complete, "", "missing_score"))))))
    rows[[outcome]] <- data.frame(stage = "structural", target = outcome,
      row_id = seq_len(input_n), row_name = input_names,
      indicators_observed = as.integer(observed_n), indicators_total = length(required),
      observed_fraction = observed_n / length(required), status = status,
      retained = available, score_finite = complete, reason = reason,
      stringsAsFactors = FALSE)
    summaries[[outcome]] <- data.frame(stage = "structural", target = outcome,
      n_total = input_n, n_retained = sum(available), n_effective = sum(complete),
      n_score_finite = sum(complete), n_complete = sum(complete), n_partial = 0L,
      n_prior_only = sum(prior_only), n_skipped = sum(skipped & !complete), n_gate_unknown = sum(gate_unknown & !complete),
      independent_unit_n = if (is.null(input_units)) NA_integer_ else
        length(unique(input_units[which(complete)])),
      n_excluded = sum(!complete), stringsAsFactors = FALSE)
  }
  list(summary = if (length(summaries)) do.call(rbind, summaries) else data.frame(),
    rows = if (length(rows)) do.call(rbind, rows) else data.frame(),
    policy = association$missing_policy, input_n = input_n,
    retained_n = sum(available), retained_ids = association_ids)
}

.effect_sample_ledger <- function(effect, stage = "causal", target = NULL,
                                  required = character()) {
  association <- effect$association
  if (!inherits(association, "cssem_association"))
    stop("The effect object does not retain its source association; refit the effect to obtain sample accounting.", call. = FALSE)
  fit <- association$fit
  scores <- as.data.frame(association$scores)
  input_n <- .fit_input_n(fit)
  input_names <- .fit_sample_row_names(fit, input_n)
  input_units <- .fit_sample_unit_ids(fit, input_n)
  association_ids <- if (!is.null(association$row_ids)) as.integer(association$row_ids) else seq_len(nrow(scores))
  available <- seq_len(input_n) %in% association_ids
  required <- unique(required[required %in% names(scores)])
  observed_n <- rep(0L, input_n)
  complete <- rep(FALSE, input_n)
  if (length(required)) {
    values <- scores[, required, drop = FALSE]
    observed_available <- rowSums(is.finite(as.matrix(values)))
    complete_available <- stats::complete.cases(values) &
      apply(as.matrix(values), 1L, function(x) all(is.finite(x)))
    observed_n[available] <- observed_available
    complete[available] <- complete_available
  }
  target <- if (is.null(target)) "effect" else as.character(target)
  status <- ifelse(!available, "excluded", ifelse(complete, "included", "excluded"))
  reason <- ifelse(!available, "measurement_excluded",
    ifelse(complete, "", "missing_score"))
  rows <- data.frame(stage = stage, target = target, row_id = seq_len(input_n),
    row_name = input_names, indicators_observed = as.integer(observed_n),
    indicators_total = length(required), observed_fraction = if (length(required))
      observed_n / length(required) else 1,
    status = status, retained = available, score_finite = complete,
    reason = reason, stringsAsFactors = FALSE)
  summary <- data.frame(stage = stage, target = target, n_total = input_n,
    n_retained = sum(available), n_effective = sum(complete),
    n_score_finite = sum(complete), n_complete = sum(complete), n_partial = 0L,
    n_prior_only = 0L, n_skipped = 0L, n_gate_unknown = 0L, independent_unit_n = if (is.null(input_units)) NA_integer_ else
      length(unique(input_units[which(complete)])),
    n_excluded = sum(!complete), stringsAsFactors = FALSE)
  list(summary = summary, rows = rows, retained_n = sum(available),
    retained_ids = association_ids)
}

#' Report missing-data coverage and effective sample sizes
#'
#' Returns a stable sample ledger for measurement and structural stages. The
#' row table distinguishes complete, partial, prior-only, and excluded records;
#' the summary table reports per-target effective sample sizes. Partial item
#' responses remain valid in the default `partial` measurement policy, but a
#' prior-only state is identified explicitly rather than counted as observed
#' measurement evidence.
#'
#' @param object A `fit_states`, `cssem_association`, or derived effect object.
#' @param ... Unused.
#' @return An object of class `cssem_sample_accounting` with `summary`, `rows`,
#'   `policy`, `input_n`, `retained_n`, `independent_unit_n`, and `unit_summary`
#'   fields when cluster labels are available.
#' @examples
#' \donttest{
#' data <- simulate_states(n = 150, seed = 1)
#' model <- specify_measurement(
#'   A = ordinal(paste0("a", 1:4)),
#'   B = ordinal(paste0("b", 1:4)),
#'   folds = 3
#' )
#' fit <- fit_states(model, data, seed = 1, iterations = 30, diagnostics = FALSE)
#' sample_accounting(fit)
#' }
#' @export
sample_accounting <- function(object, ...) UseMethod("sample_accounting")

#' @export
sample_accounting.fit_states <- function(object, ...) {
  if (!inherits(object, "fit_states")) stop("object must be a fit_states object.", call. = FALSE)
  input_data <- if (!is.null(object$input_data)) object$input_data else object$data
  input_n <- .fit_input_n(object)
  retained_ids <- if (!is.null(object$row_ids)) object$row_ids else seq_len(nrow(object$locked_scores))
  policy <- if (is.null(object$missing_policy)) "partial" else object$missing_policy
  ledger <- if (!is.null(object$sample_ledger)) object$sample_ledger else {
    if (!is.data.frame(input_data))
      stop("sample_accounting() needs a stored sample ledger or retained training data.", call. = FALSE)
    .measurement_sample_ledger(object$model, input_data, retained_ids, object$locked_scores, policy,
      cluster_ids = .fit_sample_unit_ids(object, input_n))
  }
  # Anonymous unit keys are retained internally for downstream effective-unit
  # counts, but are not part of the public row-level accounting schema.
  if ("unit_id" %in% names(ledger$rows)) ledger$rows$unit_id <- NULL
  if (is.null(ledger$unit_summary) || !nrow(ledger$unit_summary)) {
    units <- .unit_accounting(.fit_sample_unit_ids(object, input_n), input_n, retained_ids)
    ledger$independent_unit_n <- units$independent_unit_n
    ledger$unit_summary <- units$unit_summary
  }
  class(ledger) <- c("cssem_sample_accounting", "list")
  ledger
}

#' @export
sample_accounting.cssem_association <- function(object, ...) {
  if (!inherits(object, "cssem_association")) stop("object must be a cssem_association object.", call. = FALSE)
  measurement <- sample_accounting(object$fit)
  structural <- .association_sample_ledger(object)
  units <- .unit_accounting(.fit_sample_unit_ids(object$fit, measurement$input_n), measurement$input_n,
    structural$retained_ids, structural$rows$row_id[structural$rows$score_finite])
  out <- list(summary = rbind(measurement$summary, structural$summary),
    rows = rbind(measurement$rows, structural$rows),
    policy = object$missing_policy, input_n = measurement$input_n,
    retained_n = structural$retained_n, independent_unit_n = units$independent_unit_n,
    unit_summary = units$unit_summary,
    retained_ids = structural$retained_ids)
  class(out) <- c("cssem_sample_accounting", "list")
  out
}

#' @export
sample_accounting.causal_effect <- function(object, ...) {
  if (!inherits(object, "causal_effect")) stop("object must be a causal_effect object.", call. = FALSE)
  measurement <- sample_accounting(object$association)
  effect <- .effect_sample_ledger(object, stage = "causal",
    target = paste(object$treatment, object$outcome, sep = " -> "),
    required = c(object$treatment, object$outcome, object$adjust))
  units <- .unit_accounting(.fit_sample_unit_ids(object$association$fit, measurement$input_n), measurement$input_n,
    effect$retained_ids, effect$rows$row_id[effect$rows$score_finite])
  out <- list(summary = rbind(measurement$summary, effect$summary),
    rows = rbind(measurement$rows, effect$rows),
    policy = object$association$missing_policy, input_n = measurement$input_n,
    retained_n = effect$retained_n, independent_unit_n = units$independent_unit_n,
    unit_summary = units$unit_summary, retained_ids = effect$retained_ids)
  class(out) <- c("cssem_sample_accounting", "list")
  out
}

#' @export
sample_accounting.indirect_effect <- function(object, ...) {
  if (!inherits(object, "indirect_effect")) stop("object must be an indirect_effect object.", call. = FALSE)
  measurement <- sample_accounting(object$association)
  effect <- .effect_sample_ledger(object, stage = "causal",
    target = paste(object$x, object$y, sep = " -> "),
    required = c(object$x, object$y, object$mediators))
  units <- .unit_accounting(.fit_sample_unit_ids(object$association$fit, measurement$input_n), measurement$input_n,
    effect$retained_ids, effect$rows$row_id[effect$rows$score_finite])
  out <- list(summary = rbind(measurement$summary, effect$summary),
    rows = rbind(measurement$rows, effect$rows), policy = object$association$missing_policy,
    input_n = measurement$input_n, retained_n = effect$retained_n,
    independent_unit_n = units$independent_unit_n,
    unit_summary = units$unit_summary, retained_ids = effect$retained_ids)
  class(out) <- c("cssem_sample_accounting", "list")
  out
}

#' @export
sample_accounting.conditional_slopes <- function(object, ...) {
  if (!inherits(object, "conditional_slopes")) stop("object must be a conditional_slopes object.", call. = FALSE)
  measurement <- sample_accounting(object$association)
  effect <- .effect_sample_ledger(object, stage = "causal",
    target = paste(object$predictor, object$outcome, sep = " -> "),
    required = c(object$predictor, object$outcome, object$moderator))
  units <- .unit_accounting(.fit_sample_unit_ids(object$association$fit, measurement$input_n), measurement$input_n,
    effect$retained_ids, effect$rows$row_id[effect$rows$score_finite])
  out <- list(summary = rbind(measurement$summary, effect$summary),
    rows = rbind(measurement$rows, effect$rows), policy = object$association$missing_policy,
    input_n = measurement$input_n, retained_n = effect$retained_n,
    independent_unit_n = units$independent_unit_n,
    unit_summary = units$unit_summary, retained_ids = effect$retained_ids)
  class(out) <- c("cssem_sample_accounting", "list")
  out
}

#' @export
sample_accounting.conditional_indirect_effect <- function(object, ...) {
  if (!inherits(object, "conditional_indirect_effect"))
    stop("object must be a conditional_indirect_effect object.", call. = FALSE)
  measurement <- sample_accounting(object$association)
  effect <- .effect_sample_ledger(object, stage = "causal",
    target = paste(object$x, object$y, sep = " -> "),
    required = c(object$x, object$y, object$moderator))
  units <- .unit_accounting(.fit_sample_unit_ids(object$association$fit, measurement$input_n), measurement$input_n,
    effect$retained_ids, effect$rows$row_id[effect$rows$score_finite])
  out <- list(summary = rbind(measurement$summary, effect$summary),
    rows = rbind(measurement$rows, effect$rows), policy = object$association$missing_policy,
    input_n = measurement$input_n, retained_n = effect$retained_n,
    independent_unit_n = units$independent_unit_n,
    unit_summary = units$unit_summary, retained_ids = effect$retained_ids)
  class(out) <- c("cssem_sample_accounting", "list")
  out
}

#' @export
print.cssem_sample_accounting <- function(x, ...) {
  cat("CS-SEM sample accounting: ", x$retained_n, "/", x$input_n,
    " rows retained (policy: ", x$policy, ")", sep = "")
  if (!is.null(x$independent_unit_n) && is.finite(x$independent_unit_n))
    cat("; independent units: ", x$independent_unit_n, sep = "")
  cat("\n")
  if (nrow(x$summary)) print(x$summary, row.names = FALSE)
  invisible(x)
}

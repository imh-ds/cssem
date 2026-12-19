#' Fit cross-fitted CS-SEM construct states
#'
#' Fits a scale-aware measurement encoder for every theory-declared construct.
#' Ordinal, continuous, and mixed-item constructs all share one marginal-ML/
#' EAP measurement model, dispatched per item (graded-response likelihood for
#' ordinal items, Gaussian likelihood for continuous items) on a common
#' quadrature grid. A [manifest()] construct instead passes its single
#' observed column through directly, with no fitted measurement model.
#' Each returned locked score is predicted by an encoder trained without that
#' respondent's fold (manifest constructs are standardized out-of-fold too,
#' from training-fold statistics only).
#'
#' @param model A `cssem_model` object.
#' @param data A data frame containing all declared indicator columns.
#' @param seed Integer random seed for fold assignment and experimental
#'   uncertainty draws.
#' @param draws Number of exploratory latent-state uncertainty draws. Set to
#'   zero to omit them. These draws are not release-validated inferential
#'   outputs.
#' @param iterations Iteration budget for each measurement fit: the EM loop
#'   stops at convergence or after `max(8, 2 * iterations)` iterations. A
#'   warning (class `cssem_nonconvergence`) lists any construct whose full-data
#'   or fold encoder stopped at the cap; per-construct status is in
#'   `fit$measurement_engine`.
#' @param tolerance Positive convergence tolerance for the maximum encoder
#'   parameter change.
#' @param quadrature Strictly increasing finite latent-node values used by the
#'   marginal measurement encoder. At least five nodes are required.
#' @param diagnostics Whether to calculate exploratory residual diagnostics and
#'   item warnings. Disable for high-throughput simulation benchmarks.
#' @param preset Runtime preset. Use `"exploratory"` for lighter-weight fitting
#'   defaults while iterating on a live project.
#' @param missing_policy How declared indicator missingness is handled. The
#'   default `"partial"` retains rows and lets each observed item contribute to
#'   the measurement posterior. `"listwise"` excludes rows missing any declared
#'   indicator before fitting. `"error"` rejects any missing declared indicator.
#'   See the Missing data section.
#' @param split Optional explicit measurement split. Supply a `cssem_splits`
#'   object from [make_splits()] or an integer fold assignment with one value
#'   per input row. Explicit assignments are retained in the fitted object's
#'   `measurement_split` metadata and are filtered alongside listwise exclusions.
#' @param cluster Optional column name or one-value-per-input-row vector
#'   identifying repeated observations from the same independent unit. When
#'   supplied, omitted measurement splits are grouped by unit and explicit
#'   assignments are checked for cluster leakage. This is a cluster-aware
#'   resampling contract, not a multilevel SEM estimator.
#' @param design Optional named design metadata. `weights` (a column name or
#'   one value per row, strictly positive; rescaled to mean one) gives survey
#'   weighted point estimates of the measurement model, scores and linear
#'   structural paths, including binary and ordinal outcomes, which get robust
#'   (sandwich) standard errors. Intervals and p-values do not account for strata
#'   or other features of the sampling design. With respondent weights alone,
#'   a simulation found intervals near their stated level for design effects up
#'   to about 1.5; `adjusted_dml` was weakest, at 500 cases with very unequal
#'   weights (about 93.5 percent for a 95 percent interval). Weights are refused with
#'   higher-order or gated constructs, nonlinear paths, constraints,
#'   within/between effects, `unique_effects()` and `bootstrap_model()`. The
#'   mediation, moderation, causal and group-comparison functions use the
#'   weights. Strata, finite-population corrections, replicate
#'   weights and design-based standard errors are unsupported and fail
#'   explicitly.
#' @param retain_data Whether to retain the original training frames and raw
#'   row-aligned cluster labels in the fitted object. Set to `FALSE` to keep
#'   locked scores and score-only workflows while omitting those raw inputs.
#' @param workers Number of worker processes for the measurement fits. The
#'   default `NULL` uses `getOption("cssem.workers", 1L)`, which is one process.
#'   Every construct is fitted once per fold and once on the full sample, and
#'   these fits are independent, so `workers` only changes the time taken: the
#'   scores, reliabilities and diagnostics are identical for any value. Workers
#'   are separate R processes (they work on Windows) that load the installed
#'   cssem package and receive only the columns of the construct they fit.
#'   The item diagnostics (`diagnostics = TRUE`) use the workers too.
#'   Higher-order blocks are still fitted one after another.
#' @param progress If `TRUE`, print a message as measurement fits finish.
#' @section Missing data:
#' Under `missing_policy = "partial"`, a respondent missing some items of a
#' multi-item construct is scored from the observed items' likelihood terms;
#' this is not imputation. A respondent missing every item of a construct
#' receives the prior mean (a score near zero) and is counted as `prior_only` in
#' [sample_accounting()]; [associate()] excludes such rows from the equations that
#' use that construct (under both its `"available"` default and `"complete"`). A missing manifest value has
#' no score (`NA`) and is likewise excluded structurally. In text columns, empty
#' or blank strings and the literal string `"NA"` are read as missing, as
#' [utils::read.csv()] does by default; any other non-numeric text in a
#' continuous or manifest column, or an ordinal code that is fractional or
#' outside the integer range, is an error. [score_states()] applies the same
#' rules to new records.
#'
#' @return An object of class `fit_states` containing locked scores, full-data
#'   encoders for future scoring, diagnostics, and measurement metadata.
#' @examples
#' data <- simulate_states(n = 80, seed = 1)
#' model <- specify_measurement(
#'   A = ordinal(paste0("a", 1:4)),
#'   B = ordinal(paste0("b", 1:4)),
#'   folds = 3
#' )
#' fit <- fit_states(model, data, seed = 1, iterations = 30, diagnostics = FALSE)
#' fit
#' sample_accounting(fit)
#' @family measurement fitting functions
#' @export
fit_states <- function(model, data, seed = 1L, draws = 0L, iterations = 15L,
                      tolerance = 1e-3, quadrature = seq(-4, 4, length.out = 31L),
                      diagnostics = TRUE, preset = c("default", "exploratory"),
                      missing_policy = c("partial", "listwise", "error"), split = NULL,
                      cluster = NULL, design = NULL, retain_data = TRUE,
                      workers = NULL, progress = FALSE) {
  fit_call <- match.call()
  .preserve_seed()
  workers <- .resolve_workers(workers)
  if (!is.logical(progress) || length(progress) != 1L || is.na(progress))
    stop("progress must be TRUE or FALSE.", call. = FALSE)
  if (!inherits(model, "cssem_model")) stop("model must be a cssem_model.", call. = FALSE)
  if (!is.data.frame(data)) stop("data must be a data frame.", call. = FALSE)
  preset <- match.arg(preset)
  missing_policy <- match.arg(missing_policy)
  if (!is.logical(retain_data) || length(retain_data) != 1L || is.na(retain_data))
    stop("retain_data must be TRUE or FALSE.", call. = FALSE)
  .reject_unsupported_design_fields(design)
  input_data <- data
  input_weights <- .resolve_design_weights(design, input_data)
  if (!is.null(input_weights) && (length(model$higher_order) || length(.gated_names(model))))
    stop("Survey weights do not support higher_order() or gated() constructs yet.", call. = FALSE)
  input_row_ids <- seq_len(nrow(input_data))
  # Skip logic (gated()): rows not asked a gated construct's items are skipped
  # by design. Their answers, if any, are ignored, so neither the encoder nor
  # the missing-data rules below see them.
  eligibility <- .gate_eligibility(model, data)
  for (nm in names(eligibility)) {
    indicators <- model$constructs[[nm]]$indicators
    answered <- rowSums(!is.na(data[, indicators, drop = FALSE])) > 0L
    stray <- eligibility[[nm]] %in% FALSE & answered
    if (any(stray))
      warning(sprintf(paste0("%d row(s) answered '%s' although its gate is FALSE; their answers are ignored ",
        "and the rows are counted as skipped (see sample_accounting())."), sum(stray), nm), call. = FALSE)
    data[!(eligibility[[nm]] %in% TRUE), indicators] <- NA
  }
  input_cluster_ids <- .resolve_cluster_ids(cluster, input_data)
  all_cluster_ids <- input_cluster_ids
  .preflight_stop(check_model(model), "Model preflight failed")
  .preflight_stop(check_data(data, model), "Data preflight failed")
  resolved_split <- .resolve_split_assignment(split, data, model$folds)
  if (length(iterations) != 1L || !is.numeric(iterations) || !is.finite(iterations) ||
      iterations != as.integer(iterations) || iterations < 1L)
    stop("iterations must be a positive whole-number.", call. = FALSE)
  if (length(tolerance) != 1L || !is.numeric(tolerance) || !is.finite(tolerance) || tolerance <= 0)
    stop("tolerance must be a positive numeric scalar.", call. = FALSE)
  if (!is.numeric(quadrature) || length(quadrature) < 5L || any(!is.finite(quadrature)) ||
      any(diff(quadrature) <= 0))
    stop("quadrature must contain at least five strictly increasing finite values.", call. = FALSE)
  quadrature <- as.numeric(quadrature)
  if (preset == "exploratory") {
    if (missing(iterations)) iterations <- 4L
    if (missing(draws)) draws <- 0L
  }
  needed <- unlist(lapply(model$constructs, `[[`, "indicators"), use.names = FALSE)
  if (!all(needed %in% names(data))) stop("data is missing declared indicators.", call. = FALSE)
  # A gated construct's items count as missing only on rows that were asked them.
  missing_rows <- Reduce(`|`, lapply(names(model$constructs), function(nm) {
    incomplete <- !stats::complete.cases(data[, model$constructs[[nm]]$indicators, drop = FALSE])
    if (is.null(eligibility[[nm]])) incomplete else incomplete & eligibility[[nm]] %in% TRUE
  }))
  if (missing_policy == "error" && any(missing_rows))
    stop(sprintf("missing_policy = \"error\" found %d row(s) with missing declared indicators; use `sample_accounting()` to inspect coverage or choose `partial`/`listwise`.",
      sum(missing_rows)), call. = FALSE)
  if (missing_policy == "listwise" && any(missing_rows)) {
    keep <- !missing_rows
    data <- data[keep, , drop = FALSE]
    eligibility <- lapply(eligibility, function(x) x[keep])
    input_row_ids <- which(keep)
    if (!is.null(input_cluster_ids)) input_cluster_ids <- input_cluster_ids[input_row_ids]
    if (!nrow(data)) stop("missing_policy = \"listwise\" removed every row; no observations remain.", call. = FALSE)
    .preflight_stop(check_data(data, model), "Preflight checks failed after listwise missing-data exclusion")
  }
  weights <- if (is.null(input_weights)) NULL else input_weights[input_row_ids] / mean(input_weights[input_row_ids])
  n <- nrow(data); if (n < model$folds * 4L) warning("Small folds may make construct states unstable.", call. = FALSE)
  if (is.null(resolved_split)) {
    if (is.null(input_cluster_ids)) {
      set.seed(seed); fold <- sample(rep(seq_len(model$folds), length.out = n))
      measurement_method <- "random"
      measurement_provenance <- data.frame(method = "random", folds = model$folds,
        seed = seed, group = NA_character_, time = NA_character_, stringsAsFactors = FALSE)
    } else {
      grouped <- make_splits(data, method = "group", folds = model$folds,
        group = input_cluster_ids, seed = seed)
      fold <- grouped$assignment
      measurement_method <- grouped$method
      measurement_provenance <- grouped$provenance
    }
  } else {
    fold <- resolved_split$assignment
    if (missing_policy == "listwise" && length(input_row_ids) != length(fold))
      fold <- resolved_split$assignment[input_row_ids]
    if (length(fold) != n || anyNA(fold) || length(unique(fold)) != model$folds)
      stop("split must retain every model fold after missing-data filtering.", call. = FALSE)
    measurement_method <- resolved_split$method
    measurement_provenance <- resolved_split$metadata$provenance
  }
  if (!is.null(input_cluster_ids)) .validate_cluster_assignment(input_cluster_ids, fold, "measurement split")
  .preflight_stop(check_data(data, model, folds = fold), "Data preflight failed for split assignment")
  measurement_split <- structure(list(method = measurement_method, folds = model$folds,
    assignment = as.integer(fold), row_ids = as.integer(input_row_ids),
    provenance = measurement_provenance, cluster_values = input_cluster_ids,
    unit_n = .cluster_unit_n(input_cluster_ids),
    unit_summary = .cluster_summary(input_cluster_ids)),
    class = c("cssem_splits", "list"))
  # Higher-order blocks (G16a) are fitted jointly below; their components are
  # skipped by the single-construct loop. Locked columns list first-order
  # constructs, then higher-order constructs.
  blocks <- if (is.null(model$higher_order)) list() else model$higher_order
  block_members <- unlist(lapply(blocks, `[[`, "components"), use.names = FALSE)
  construct_names <- .all_construct_names(model)
  locked <- matrix(NA_real_, n, length(construct_names), dimnames = list(NULL, construct_names))
  # Raw-scale out-of-fold posterior variance; NA for manifest constructs (no
  # latent grid - reliability is asserted, not estimated, for those).
  oof_variance <- matrix(NA_real_, n, length(construct_names), dimnames = list(NULL, construct_names))
  oof_posterior <- vector("list", length(construct_names)); names(oof_posterior) <- construct_names
  posterior_nodes <- NULL
  init_posterior_store <- function(nodes) {
    if (!is.null(posterior_nodes)) return(invisible())
    posterior_nodes <<- nodes
    oof_posterior <<- stats::setNames(lapply(construct_names, function(x) matrix(NA_real_, n, length(nodes))),
      construct_names)
  }
  full <- vector("list", length(model$constructs)); names(full) <- names(model$constructs)
  metric_list <- list(); stability <- stats::setNames(numeric(length(construct_names)), construct_names)
  # Converged fold encoders per construct; NA for manifest constructs, which fit
  # nothing iteratively.
  fold_converged <- stats::setNames(rep(NA_integer_, length(construct_names)), construct_names)
  # One job per construct and training fold, plus one full-sample fit per
  # construct. They are independent and draw no random numbers, so `workers`
  # cannot change a result; the pieces are assembled here in a fixed order.
  jobs <- list()
  for (nm in names(model$constructs)) {
    if (nm %in% block_members) next
    spec <- model$constructs[[nm]]
    if (!isTRUE(spec$manifest)) fold_converged[[nm]] <- 0L
    x <- data[spec$indicators]
    for (k in c(seq_len(model$folds), 0L))
      jobs[[length(jobs) + 1L]] <- list(construct = nm, k = k, spec = spec, x = x, fold = fold,
        weights = weights, cost = length(spec$indicators) * (if (k == 0L) 1.25 else 1),
        label = if (k == 0L) paste(nm, "full sample") else sprintf("%s fold %d", nm, k))
  }
  done <- .run_jobs(jobs, .measurement_job, iterations = iterations, tolerance = tolerance,
    quadrature = quadrature, workers = workers, progress = progress, what = "Measurement fits")
  for (res in done) {
    nm <- res$construct; spec <- model$constructs[[nm]]
    if (res$k == 0L) {
      full[[nm]] <- res$encoder
      asked <- if (is.null(eligibility[[nm]])) rep(TRUE, n) else eligibility[[nm]] %in% TRUE
      stability[nm] <- abs(stats::cor(locked[asked, nm], res$full_score[asked], use = "complete.obs"))
      next
    }
    k <- res$k
    if (isTRUE(res$converged)) fold_converged[[nm]] <- fold_converged[[nm]] + 1L
    locked[fold == k, nm] <- res$score
    if (!is.null(res$posterior)) {
      init_posterior_store(res$nodes)
      oof_variance[fold == k, nm] <- res$variance
      oof_posterior[[nm]][fold == k, ] <- res$posterior
    }
    if (nrow(res$item_metrics)) metric_list[[paste(nm, k)]] <- cbind(construct = nm, fold = k, res$item_metrics)
  }
  # Higher-order blocks: one joint encoder per training fold scores the held-out
  # fold for every component and the higher-order state (spec D2: component
  # locked scores come from the joint model).
  block_encoders <- list(); block_diagnostics <- list(); block_local_fit <- list(); block_noise <- list()
  for (h in names(blocks)) {
    comps <- blocks[[h]]$components
    levels_h <- stats::setNames(lapply(comps, function(cn) {
      spec <- model$constructs[[cn]]
      Map(function(x, scale, key) .prepare_item(x, scale, key)$levels, data[spec$indicators], spec$scales, spec$keys)
    }), comps)
    fold_converged[c(comps, h)] <- 0L
    items_only <- matrix(NA_real_, n, length(comps), dimnames = list(NULL, comps))
    every_fold <- matrix(NA_real_, n, model$folds)
    for (k in seq_len(model$folds)) {
      train <- data[fold != k, , drop = FALSE]; test <- data[fold == k, , drop = FALSE]
      enc <- .fit_block_encoder(train, model, h, iterations, levels_h, tolerance, quadrature)
      if (isTRUE(enc$converged)) fold_converged[c(comps, h)] <- fold_converged[c(comps, h)] + 1L
      post <- .block_posterior(enc, test)
      init_posterior_store(enc$nodes)
      for (j in seq_along(comps)) {
        cn <- comps[[j]]; moments <- .posterior_moments(post$components[[cn]], enc$nodes)
        locked[fold == k, cn] <- moments$mean
        oof_variance[fold == k, cn] <- moments$variance
        oof_posterior[[cn]][fold == k, ] <- post$components[[cn]]
        view <- .block_component_view(enc, j)
        items_only[fold == k, cn] <- .predict_encoder(view, test[, view$indicators, drop = FALSE])
        im <- .item_metrics(view, test)
        if (nrow(im)) metric_list[[paste(cn, k)]] <- cbind(construct = cn, fold = k, im)
      }
      moments <- .posterior_moments(post$eta, enc$nodes)
      locked[fold == k, h] <- moments$mean
      oof_variance[fold == k, h] <- moments$variance
      oof_posterior[[h]][fold == k, ] <- post$eta
      every_fold[, k] <- drop(.block_posterior(enc, data)$eta %*% enc$nodes)
    }
    full_block <- .fit_block_encoder(data, model, h, iterations, tolerance = tolerance, nodes = quadrature)
    block_encoders[[h]] <- full_block
    full_scores <- .block_scores(full_block, data)
    for (j in seq_along(comps)) full[[comps[[j]]]] <- .block_component_view(full_block, j)
    for (cn in c(comps, h)) stability[cn] <- abs(stats::cor(locked[, cn], full_scores[[cn]], use = "complete.obs"))
    gamma <- full_block$fitted$gamma
    block_diagnostics[[h]] <- data.frame(higher_order = h, component = comps, loading = gamma,
      equal_loadings = isTRUE(blocks[[h]]$equal_loadings),
      boundary_loading = full_block$fitted$boundary_loading,
      # Spec D2 stability check: how far borrowing strength through the
      # higher-order state moves each component away from its items-only score.
      items_only_correlation = vapply(comps, function(cn)
        stats::cor(locked[, cn], items_only[, cn], use = "complete.obs"), numeric(1)),
      converged = isTRUE(full_block$converged), row.names = NULL, stringsAsFactors = FALSE)
    # Estimation noise in the held-out higher-order score. Each fold's encoder
    # scores every respondent; two training sets share (F - 2) / (F - 1) of
    # their rows, so the spread of a respondent's scores across encoders is
    # 1 / (F - 1) of one encoder's estimation variance.
    noise <- (model$folds - 1L) * mean(apply(every_fold, 1L, stats::var), na.rm = TRUE)
    block_noise[[h]] <- noise
    block_diagnostics[[h]]$estimation_noise_share <- noise / stats::var(locked[, h], na.rm = TRUE)
    if (any(full_block$fitted$boundary_loading))
      warning(sprintf(paste0("Higher-order construct '%s': loading for %s reached the %.2f bound; ",
        "the component is indistinguishable from the higher-order state at this quadrature resolution."),
        h, paste(comps[full_block$fitted$boundary_loading], collapse = ", "), .higher_order_gamma_bound), call. = FALSE)
    local_fit <- .higher_order_local_fit(full_block, data)
    block_local_fit[[h]] <- local_fit
    if (any(local_fit$flagged)) {
      bad <- local_fit[local_fit$flagged, , drop = FALSE]
      warning(sprintf(paste0("Higher-order construct '%s' does not reproduce the correlation between %s: ",
        "|implied - saturated| exceeds %.2f beyond sampling error (see fit$higher_order_local_fit)."), h,
        paste(sprintf("%s and %s", bad$component_a, bad$component_b), collapse = "; "),
        .higher_order_local_fit_threshold), call. = FALSE)
    }
  }
  higher_order_diagnostics <- if (length(block_diagnostics)) do.call(rbind, unname(block_diagnostics)) else NULL
  higher_order_local_fit <- if (length(block_local_fit)) do.call(rbind, unname(block_local_fit)) else NULL
  # Reaching the EM cap is otherwise visible only in fit$measurement_engine, so
  # say so. The classed condition lets simulation harnesses, which record
  # convergence themselves, muffle it.
  unconverged <- construct_names[vapply(construct_names, function(nm)
    isFALSE(full[[nm]]$converged) || (!is.na(fold_converged[[nm]]) && fold_converged[[nm]] < model$folds), logical(1))]
  if (length(unconverged)) {
    warning(structure(class = c("cssem_nonconvergence", "warning", "condition"), list(
      message = sprintf(paste0("The measurement model reached its %d-iteration EM cap before converging for: %s. ",
        "Scores may still be moving; refit with a larger `iterations` (see fit$measurement_engine)."),
        max(8L, as.integer(iterations) * 2L), paste(unconverged, collapse = ", ")),
      call = NULL)))
  }
  # A gated construct does not exist on rows that were not asked it: no score,
  # and its centering, scaling, and reliability below use the asked rows only.
  for (nm in names(eligibility)) {
    skipped <- !(eligibility[[nm]] %in% TRUE)
    locked[skipped, nm] <- NA_real_; oof_variance[skipped, nm] <- NA_real_
  }
  # Marginal EAP reliability on the raw latent scale: signal variance over signal
  # plus mean posterior (measurement) variance. This is the disattenuation factor
  # used by the errors-in-variables structural correction.
  centers <- apply(locked, 2L, mean, na.rm = TRUE)
  scales_raw <- apply(locked, 2L, .safe_scale)
  if (!is.null(weights)) for (nm in construct_names) {
    moments <- .weighted_moments(locked[, nm], weights)
    centers[[nm]] <- moments[["mean"]]
    scales_raw[[nm]] <- if (is.finite(moments[["var"]]) && moments[["var"]] > 0) sqrt(moments[["var"]]) else 1
  }
  # A manifest() covariate with standardize = FALSE keeps its natural units:
  # a no-op center/scale rather than the mean/SD computed above.
  for (nm in construct_names) {
    spec <- model$constructs[[nm]]
    if (isTRUE(spec$manifest) && !isTRUE(spec$standardize)) { centers[[nm]] <- 0; scales_raw[[nm]] <- 1 }
  }
  reliability <- vapply(construct_names, function(nm) {
    spec <- model$constructs[[nm]]
    if (isTRUE(spec$manifest)) return(spec$reliability)
    signal <- stats::var(locked[, nm], na.rm = TRUE)
    error <- mean(oof_variance[, nm], na.rm = TRUE)
    if (!is.null(weights)) {
      signal <- .weighted_moments(locked[, nm], weights)[["var"]]
      ok <- is.finite(oof_variance[, nm])
      error <- stats::weighted.mean(oof_variance[ok, nm], weights[ok])
    }
    if (!is.finite(signal) || !is.finite(error) || signal <= 0) NA_real_ else signal / (signal + error)
  }, numeric(1))
  # Higher-order states: the model-based reliability assumes the loadings are
  # known, but each fold estimates them, and the noise this adds to the score
  # is not error the posterior knows about. Shrink by the share of the score's
  # variance that is estimation noise. With weak loadings (.5) and n = 200 the
  # uncorrected value overstated the squared correlation with the true state
  # by .04 to .08; corrected, by .00 to .05.
  for (h in names(block_noise)) {
    share <- block_noise[[h]] / stats::var(locked[, h], na.rm = TRUE)
    if (is.finite(share) && is.finite(reliability[[h]])) reliability[[h]] <- reliability[[h]] * max(0, 1 - share)
    # associate() and its bootstrap re-estimate reliability from the
    # per-respondent posterior variances, which do not contain this noise, so
    # they would undo the shrink. Add the constant that makes the
    # posterior-variance reliability equal the shrunk value.
    signal <- stats::var(locked[, h], na.rm = TRUE)
    extra <- signal / reliability[[h]] - signal - mean(oof_variance[, h], na.rm = TRUE)
    if (is.finite(extra) && extra > 0) oof_variance[, h] <- oof_variance[, h] + extra
  }
  # Per-respondent posterior SD on the standardized score scale (heteroskedastic
  # respondent information; NA where no latent grid was used).
  score_posterior_sd <- sweep(sqrt(oof_variance), 2L, scales_raw, "/")
  locked <- sweep(locked, 2L, centers, "-"); locked <- sweep(locked, 2L, scales_raw, "/")
  if (is.null(dim(locked))) locked <- matrix(locked, ncol = 1)
  colnames(locked) <- construct_names
  redundancy <- stats::cor(locked, use = "pairwise.complete.obs")
  residual_dependence <- if (isTRUE(diagnostics)) .residual_dependence(model, data, iterations,
      tolerance = tolerance, nodes = quadrature, workers = workers, progress = progress) else
    data.frame(construct=character(), item_a=character(), item_b=character(), residual_correlation=numeric())
  warnings <- if (isTRUE(diagnostics)) .diagnose(model, data, locked, redundancy) else
    data.frame(type=character(), target=character(), detail=character())
  bags <- NULL
  if (draws > 0L) {
    bags <- .plausible_values(oof_posterior, posterior_nodes, locked, centers, scales_raw, draws, seed)
    for (nm in names(eligibility)) bags[!(eligibility[[nm]] %in% TRUE), nm, ] <- NA_real_
  }
  sample_ledger <- .measurement_sample_ledger(model, input_data, input_row_ids,
    as.data.frame(locked), missing_policy, cluster_ids = all_cluster_ids,
    eligibility = .gate_eligibility(model, input_data))
  cluster_column <- if (length(cluster) == 1L && is.character(cluster) &&
      cluster %in% names(input_data)) cluster else NULL
  if (!retain_data) {
    sample_ledger$rows$row_name <- as.character(sample_ledger$rows$row_id)
    sample_ledger$rows$unit_id <- if (is.null(all_cluster_ids)) NA_character_ else
      .anonymous_cluster_ids(all_cluster_ids)[sample_ledger$rows$row_id]
    sample_ledger$unit_summary <- .anonymize_unit_summary(sample_ledger$unit_summary)
    measurement_split$cluster_values <- NULL
    measurement_split$unit_summary <- .anonymize_unit_summary(measurement_split$unit_summary)
  }
  fit_provenance <- .cssem_provenance_record("fit_states",
    .cssem_provenance_call(fit_call, c("data", "split", "cluster", "design")),
    settings = list(model = .cssem_provenance_model_specification(model), seed = seed,
      draws = draws, iterations = iterations, tolerance = tolerance, quadrature = quadrature,
      diagnostics = diagnostics, preset = preset, missing_policy = missing_policy,
      retain_data = retain_data,
      split = list(method = measurement_method, folds = model$folds,
        provenance = unclass(measurement_provenance)),
      cluster = list(supplied = !is.null(all_cluster_ids), column = cluster_column,
        unit_n = .cluster_unit_n(all_cluster_ids)),
      design_fields = if (is.null(design)) character() else names(design)),
    input = .cssem_provenance_input_summary(input_data, retained_rows = input_row_ids,
      split_ids = list(measurement_fold = as.integer(fold))), packages = "MASS")
  fit_settings <- list(seed = seed, draws = draws, iterations = iterations,
    tolerance = tolerance, quadrature = quadrature, diagnostics = diagnostics,
    preset = preset, missing_policy = missing_policy,
    split = if (retain_data) split else .sanitize_splits_for_retention(split),
    cluster = if (retain_data) cluster else cluster_column, design = design,
    retain_data = retain_data)
  structure(list(model = model, data = if (retain_data) data else NULL,
    locked_scores = as.data.frame(locked), full_encoders = full, folds = fold,
    item_metrics = do.call(rbind, metric_list), stability = stability, redundancy = redundancy,
    reliability = reliability, score_posterior_sd = as.data.frame(score_posterior_sd),
    warnings = warnings, residual_dependence = residual_dependence,
    uncertainty_draws = bags, seed = seed,
    # Joint encoders and loading diagnostics for higher_order() blocks (NULL
    # when the model declares none).
    higher_order_encoders = if (length(block_encoders)) block_encoders else NULL,
    higher_order_diagnostics = higher_order_diagnostics,
    higher_order_local_fit = higher_order_local_fit,
    # Skip logic: per gated construct, TRUE where the row was asked its items,
    # FALSE where it was skipped by design, NA where the gate is unknown
    # (aligned with locked_scores; empty when nothing is gated).
    eligibility = eligibility,
    # Survey weights (mean one) aligned with locked_scores; NULL when none.
    design_weights = weights,
    # The standardization applied to the out-of-fold scores, retained so that
    # score_states() can put new records on the same scale as locked_scores.
    score_center = centers, score_scale = scales_raw,
    input_data = if (retain_data) input_data else NULL, row_ids = as.integer(input_row_ids),
    input_cluster_ids = if (retain_data) all_cluster_ids else NULL,
    cluster_ids = if (retain_data) input_cluster_ids else NULL,
    cluster_summary = if (retain_data) .cluster_summary(input_cluster_ids) else
      .anonymize_unit_summary(.cluster_summary(input_cluster_ids)),
    independent_unit_n = .cluster_unit_n(input_cluster_ids),
    missing_policy = missing_policy, sample_ledger = sample_ledger,
    measurement_split = measurement_split,
    # Keep the inputs and resolved controls needed by update.fit_states().  A
    # refit is always a fresh call to fit_states(), so update() cannot mutate
    # the fitted object or silently reuse stale scores.
    numerical_diagnostics = .measurement_numerical_diagnostics(full, model, n = n),
    fit_settings = fit_settings,
    provenance_record = fit_provenance,
    measurement_engine = stats::setNames(lapply(construct_names, function(nm) {
      engine <- if (!is.null(full[[nm]])) full[[nm]] else {
        b <- block_encoders[[nm]]; list(estimator = b$estimator, converged = b$converged, iterations = b$fitted$iterations)
      }
      list(estimator = engine$estimator,
      converged = engine$converged, iterations = engine$iterations,
      folds_converged = unname(fold_converged[[nm]]), folds = model$folds)
    }), construct_names)), class = "fit_states")
}

# fit_states() for the simulation harnesses, which record convergence per job
# themselves: the user-facing non-convergence warning would otherwise repeat for
# every replication.
.fit_states_quiet <- function(...) withCallingHandlers(fit_states(...),
  cssem_nonconvergence = function(w) invokeRestart("muffleWarning"))

# Build the latent-state bag from real posterior draws. Each draw samples one
# plausible value per respondent from the construct's out-of-fold posterior,
# standardized with the same centering and scaling used for the locked scores so
# the draw cloud carries the construct's true (unshrunk) spread. Constructs
# without a latent grid reuse their locked score unchanged.
.plausible_values <- function(oof_posterior, nodes, locked, centers, scales_raw, draws, seed) {
  n <- nrow(locked); construct_names <- colnames(locked)
  bags <- array(NA_real_, c(n, ncol(locked), draws), dimnames = list(NULL, construct_names, NULL))
  set.seed(seed + 99L)
  for (b in seq_len(draws)) {
    for (j in seq_along(construct_names)) {
      nm <- construct_names[j]; posterior <- if (is.null(nodes)) NULL else oof_posterior[[nm]]
      if (is.null(posterior) || anyNA(posterior[, 1L])) {
        bags[, j, b] <- locked[, nm]
      } else {
        raw <- .draw_posterior_values(posterior, nodes)
        bags[, j, b] <- (raw - centers[[nm]]) / scales_raw[[nm]]
      }
    }
  }
  bags
}

# Per-respondent measurement-information weights from the posterior SD. A
# respondent with wide posteriors (e.g. careless responding) carries less
# information and receives a smaller weight. Weights are normalized to mean one;
# respondents or constructs without a posterior grid default to weight one.
.information_weights <- function(score_posterior_sd, ridge = .05) {
  sd <- as.matrix(score_posterior_sd)
  if (!nrow(sd) || !ncol(sd)) return(rep(1, nrow(sd)))
  variance <- rowMeans(sd^2, na.rm = TRUE)
  weight <- 1 / (ridge + variance)
  weight[!is.finite(weight)] <- NA_real_
  center <- mean(weight, na.rm = TRUE)
  if (!is.finite(center) || center <= 0) return(rep(1, nrow(sd)))
  weight <- weight / center
  weight[is.na(weight)] <- 1
  weight
}

#' Report per-respondent measurement information
#'
#' Returns each respondent's per-construct posterior SD and an overall
#' inverse-variance information weight (normalized to mean one). Respondents with
#' wide posteriors carry less measurement information; the weights are the basis
#' for the optional inverse-variance respondent weighting in
#' [associate()].
#'
#' @param fit A `fit_states` object.
#' @return A data frame with one row per respondent, per-construct posterior SD
#'   columns, and an `information_weight` column. Empty when no construct was
#'   scored with a latent grid.
#' @examples
#' \donttest{
#' data <- simulate_states(n = 150, seed = 1)
#' model <- specify_measurement(
#'   A = ordinal(paste0("a", 1:4)),
#'   B = ordinal(paste0("b", 1:4)),
#'   folds = 3
#' )
#' fit <- fit_states(model, data, seed = 1, iterations = 30, diagnostics = FALSE)
#' head(respondent_information(fit))
#' }
#' @export
respondent_information <- function(fit) {
  if (!inherits(fit, "fit_states")) stop("fit must be a fit_states.", call. = FALSE)
  sd <- fit$score_posterior_sd
  if (is.null(sd) || !ncol(as.data.frame(sd))) return(data.frame())
  out <- as.data.frame(sd)
  names(out) <- paste0(names(out), "_posterior_sd")
  out$information_weight <- .information_weights(sd)
  out
}

# Residuals of one item from a score that leaves that item out. One job per
# item, so the refits of a construct can run on different processes.
.loo_residual_job <- function(job, iterations, tolerance, nodes) {
  spec <- job$spec; x <- job$x; j <- job$j
  keep <- setdiff(seq_along(spec$indicators), j)
  reduced <- list(indicators = spec$indicators[keep], scales = spec$scales[keep], keys = spec$keys[keep])
  reduced_encoder <- .fit_encoder(x[, reduced$indicators, drop = FALSE], reduced, iterations,
    tolerance = tolerance, nodes = nodes)
  z <- .predict_encoder(reduced_encoder, x[, reduced$indicators, drop = FALSE])
  y <- .prepare_item(x[[spec$indicators[j]]], spec$scales[j], spec$keys[j])$y
  if (spec$scales[j] == "ordinal") {
    item_encoder <- .fit_ordinal(z, y)
    expected <- .ordinal_expected(item_encoder, z)
    (y - expected) / sqrt(stats::var(y - expected, na.rm = TRUE) + 1e-8)
  } else {
    item_encoder <- .fit_continuous(z, y)
    (y - item_encoder$intercept - item_encoder$slope * z) / item_encoder$sigma
  }
}

.residual_dependence <- function(model, data, iterations, tolerance = 1e-3,
                                 nodes = seq(-4, 4, length.out = 31L), workers = 1L, progress = FALSE) {
  # Each residual is based on a score that excludes its own item.  This avoids
  # the circular, spuriously correlated residuals produced by a score using all
  # items, and respects the ordinal response model. Constructs with fewer than
  # three items are skipped.
  jobs <- list()
  for (nm in names(model$constructs)) {
    spec <- model$constructs[[nm]]
    if (length(spec$indicators) < 3L) next
    x <- data[spec$indicators]
    for (j in seq_along(spec$indicators))
      jobs[[length(jobs) + 1L]] <- list(construct = nm, j = j, spec = spec, x = x,
        cost = length(spec$indicators), label = sprintf("%s without %s", nm, spec$indicators[[j]]))
  }
  done <- .run_jobs(jobs, .loo_residual_job, iterations = iterations, tolerance = tolerance,
    nodes = nodes, workers = workers, progress = progress, what = "Item diagnostics")
  rows <- list(); n <- 0L
  for (nm in unique(vapply(jobs, `[[`, character(1), "construct"))) {
    own <- which(vapply(jobs, function(job) identical(job$construct, nm), logical(1)))
    values <- stats::setNames(done[own], model$constructs[[nm]]$indicators)
    values <- as.data.frame(values)
    rc <- stats::cor(values, use = "pairwise.complete.obs")
    for (i in seq_len(ncol(rc) - 1L)) for (j in (i + 1L):ncol(rc)) {
      n <- n + 1L
      rows[[n]] <- data.frame(construct = nm, item_a = names(values)[i], item_b = names(values)[j],
        residual_correlation = rc[i, j], stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) data.frame(construct=character(), item_a=character(), item_b=character(), residual_correlation=numeric()) else do.call(rbind, rows)
}

.diagnose <- function(model, data, scores, redundancy) {
  out <- list(); n <- 0L
  for (nm in names(model$constructs)) {
    s <- model$constructs[[nm]]
    for (j in seq_along(s$indicators)) {
      x <- data[[s$indicators[j]]]
      if (s$scales[j] == "ordinal") { prop <- min(table(x, useNA = "no") / sum(!is.na(x))); if (is.finite(prop) && prop < .05) { n <- n + 1L; out[[n]] <- data.frame(type="sparse_category", target=s$indicators[j], detail="An observed category has under 5% support.") } }
      if (s$keys[j] < 0) { n <- n + 1L; out[[n]] <- data.frame(type="reverse_keyed", target=s$indicators[j], detail="Declared reverse key was applied.") }
    }
  }
  # A higher-order construct and its own components overlap by design; their
  # correlation is a loading, not redundancy.
  own_block <- function(a, b) any(vapply(names(model$higher_order), function(h)
    (a == h && b %in% model$higher_order[[h]]$components) || (b == h && a %in% model$higher_order[[h]]$components), logical(1)))
  if (ncol(scores) > 1L) for (i in seq_len(ncol(scores)-1L)) for (j in (i+1L):ncol(scores)) if (redundancy[i,j]^2 > .64 && !own_block(colnames(scores)[i], colnames(scores)[j])) { n <- n + 1L; out[[n]] <- data.frame(type="redundancy", target=paste(colnames(scores)[i], colnames(scores)[j], sep=" / "), detail="Squared construct correlation exceeds 0.64.") }
  if (!length(out)) data.frame(type=character(), target=character(), detail=character()) else do.call(rbind, out)
}

#' Score new compatible data
#'
#' Applies the full-data encoders retained in a [fit_states()] object and
#' standardizes the result with the same centering and scaling used for
#' `fit$locked_scores`, so new-record scores are on the scale the structural
#' estimates refer to. This is intended for new observations; use
#' `fit$locked_scores` for analyses of the estimation sample.
#'
#' @param fit A `fit_states` object.
#' @details Missing responses follow the rules in the Missing data section of
#'   [fit_states()]: partially observed constructs are scored from their observed
#'   items, a construct with no observed items receives the prior mean, and a
#'   missing manifest value is `NA`.
#' @param new_data A data frame whose columns exactly match all model indicators
#'   in their declared order.
#' @return A data frame of construct scores on the `locked_scores` scale.
#' @examples
#' # score_states(fit, new_survey_rows)
#' @export
score_states <- function(fit, new_data) {
  if (!inherits(fit, "fit_states")) stop("fit must be a fit_states.", call. = FALSE)
  expected <- unlist(lapply(fit$model$constructs, `[[`, "indicators"), use.names = FALSE)
  if (!identical(names(new_data), expected))
    stop("Scoring data columns must exactly match all declared indicators in their declared order.", call. = FALSE)
  ans <- as.data.frame(.raw_construct_scores(fit, new_data, .all_construct_names(fit$model)))
  if (is.null(fit$score_center) || is.null(fit$score_scale)) {
    warning("This fit predates stored score standardization; scores are returned on the raw posterior-mean ",
      "scale, not the locked_scores scale. Refit with fit_states() to score on the locked_scores scale.", call. = FALSE)
    return(ans)
  }
  for (nm in names(ans)) ans[[nm]] <- (ans[[nm]] - fit$score_center[[nm]]) / fit$score_scale[[nm]]
  .mask_skipped_scores(fit$model, new_data, ans)
}

# Skip logic for new records: a gated construct gets no score on a row that was
# not asked it. When the gate's columns are not among the scoring columns, a
# row with none of the construct's items observed is treated as not asked.
.mask_skipped_scores <- function(model, new_data, scores) {
  for (nm in names(model$constructs)) {
    gate <- model$constructs[[nm]]$gate
    if (is.null(gate)) next
    asked <- if (all(all.vars(gate) %in% names(new_data))) {
      .evaluate_gate(nm, gate, new_data) %in% TRUE
    } else {
      rowSums(!is.na(new_data[, model$constructs[[nm]]$indicators, drop = FALSE])) > 0L
    }
    scores[[nm]][!asked] <- NA_real_
  }
  scores
}

#' Create a construct evidence card
#'
#' @param fit A `fit_states` object.
#' @param construct Name of a declared construct.
#' @return A list containing measurement-engine metadata, held-out item metrics,
#'   stability, relevant warnings, exploratory residual dependence, and, for a
#'   [higher_order()] construct or one of its components, the block's
#'   second-order loadings and diagnostics (`NULL` otherwise).
#' @examples
#' # construct_card(fit, "Trust")
#' @export
construct_card <- function(fit, construct) {
  if (!inherits(fit, "fit_states") || length(construct) != 1L ||
      !construct %in% c(names(fit$full_encoders), names(fit$model$higher_order))) stop("Unknown construct.", call. = FALSE)
  indicators <- .construct_indicators(fit$model, construct)
  # Item-level warnings carry the exact indicator name as their target; match on
  # exact membership so item "a1" does not also capture a warning for "a10".
  relevant <- fit$warnings$target == construct | fit$warnings$target %in% indicators
  sd_col <- if (is.null(fit$score_posterior_sd)) NULL else fit$score_posterior_sd[[construct]]
  respondent_information <- if (is.null(sd_col) || all(is.na(sd_col))) NULL else data.frame(
    reliability = if (is.null(fit$reliability)) NA_real_ else unname(fit$reliability[[construct]]),
    median_posterior_sd = stats::median(sd_col, na.rm = TRUE),
    p90_posterior_sd = stats::quantile(sd_col, .9, na.rm = TRUE, names = FALSE),
    information_spread = stats::quantile(sd_col, .9, na.rm = TRUE, names = FALSE) / stats::median(sd_col, na.rm = TRUE),
    stringsAsFactors = FALSE)
  list(construct = construct, measurement_engine = fit$measurement_engine[[construct]], held_out_metrics = fit$item_metrics[fit$item_metrics$construct == construct, , drop = FALSE], stability = fit$stability[[construct]], warnings = fit$warnings[relevant, , drop = FALSE], residual_dependence = fit$residual_dependence[fit$residual_dependence$construct == construct, , drop = FALSE], respondent_information = respondent_information,
    higher_order = .construct_card_higher_order(fit, construct))
}

# The construct's higher-order block, if any: its loadings and diagnostics.
.construct_card_higher_order <- function(fit, construct) {
  h <- .higher_order_block(fit$model, construct)
  if (is.null(h) || is.null(fit$higher_order_diagnostics)) return(NULL)
  rows <- fit$higher_order_diagnostics[fit$higher_order_diagnostics$higher_order == h, , drop = FALSE]
  local_fit <- fit$higher_order_local_fit
  if (!is.null(local_fit)) {
    local_fit <- local_fit[local_fit$higher_order == h, , drop = FALSE]
    if (!identical(h, construct))
      local_fit <- local_fit[local_fit$component_a == construct | local_fit$component_b == construct, , drop = FALSE]
  }
  list(higher_order = h, role = if (identical(h, construct)) "higher_order" else "component",
    loadings = if (identical(h, construct)) rows else rows[rows$component == construct, , drop = FALSE],
    local_fit = local_fit)
}

#' Return exploratory leave-one-item-out residual correlations
#'
#' These values are reported for inspection and are not automatically treated
#' as warnings until the simulation calibration study establishes a threshold.
#'
#' @param fit A `fit_states` object.
#' @param construct Optional construct name. If `NULL`, returns diagnostics for
#'   all constructs.
#' @return A data frame of pairwise leave-one-item-out residual correlations.
#' @examples
#' # residual_diagnostics(fit, "Trust")
#' @export
residual_diagnostics <- function(fit, construct = NULL) {
  if (!inherits(fit, "fit_states")) stop("fit must be a fit_states.", call. = FALSE)
  if (is.null(construct)) return(fit$residual_dependence)
  fit$residual_dependence[fit$residual_dependence$construct == construct, , drop = FALSE]
}

#' Create the construct evidence ledger
#'
#' @param fit A `fit_states` object.
#' @return A data frame of construct stability, mean held-out loss, maximum
#'   redundancy, and warning count.
#' @examples
#' # evidence_ledger(fit)
#' @export
evidence_ledger <- function(fit) {
  average_loss <- vapply(names(fit$stability), function(nm) mean(fit$item_metrics$value[fit$item_metrics$construct == nm], na.rm = TRUE), numeric(1))
  warning_count <- vapply(names(fit$stability), function(nm) nrow(construct_card(fit, nm)$warnings), integer(1))
  data.frame(construct = names(fit$stability), stability = unname(fit$stability), held_out_loss = average_loss,
    redundancy_max = vapply(seq_along(fit$stability), function(i) if (length(fit$stability) == 1L) 0 else max(abs(fit$redundancy[i, -i]), na.rm = TRUE), numeric(1)),
    warnings = warning_count,
    stringsAsFactors = FALSE)
}

#' Plot CS-SEM measurement diagnostics
#'
#' @param x A `fit_states` object.
#' @param type Diagnostic to plot: locked construct `"scores"`, construct
#'   `"redundancy"`, held-out `"item_loss"`, or measurement-engine
#'   `"convergence"`.
#' @param ... Additional arguments passed to the underlying base graphics call.
#' @return `x`, invisibly.
#' @examples
#' # plot(fit, type = "redundancy")
#' @export
plot.fit_states <- function(x, type = c("scores", "redundancy", "item_loss", "convergence"), ...) {
  type <- match.arg(type)
  if (type == "scores") {
    graphics::pairs(x$locked_scores, main = "CS-SEM locked construct states", ...)
  } else if (type == "redundancy") {
    graphics::image(seq_len(ncol(x$redundancy)), seq_len(nrow(x$redundancy)), x$redundancy, axes = FALSE, col = grDevices::hcl.colors(20, "Blue-Red 3"), ...)
    graphics::axis(1, at = seq_len(ncol(x$redundancy)), labels = colnames(x$redundancy)); graphics::axis(2, at = seq_len(nrow(x$redundancy)), labels = rownames(x$redundancy))
    graphics::title("Construct correlations")
  } else if (type == "item_loss") {
    graphics::stripchart(value ~ item, data = x$item_metrics, method = "jitter", vertical = TRUE, ylab = "Held-out loss", xlab = "Indicator", ...)
  } else {
    data <- plot_data(x, type = "convergence")
    if (!any(is.finite(data$converged) | is.finite(data$fold_rate))) {
      graphics::plot.new()
      graphics::title(main = "Measurement optimizer convergence")
      graphics::text(.5, .55, labels = "Convergence is not applicable to the declared measurement engines.")
      return(invisible(x))
    }
    y <- rev(seq_len(nrow(data)))
    full <- as.numeric(data$converged)
    graphics::plot(full, y, xlim = c(-.05, 1.05), ylim = c(.5, nrow(data) + .5),
      yaxt = "n", ylab = "", xlab = "Converged (1 = yes, 0 = no)",
      main = "Measurement optimizer convergence", pch = 19, ...)
    graphics::axis(2, at = y, labels = data$construct, las = 1)
    finite <- is.finite(data$fold_rate)
    if (any(finite)) graphics::points(data$fold_rate[finite], y[finite], pch = 1, col = "#A65E00")
    graphics::axis(1, at = c(0, 1), labels = c("No", "Yes"))
    graphics::legend("bottom", legend = c("Full-data fit", "Cross-fitting folds"),
      pch = c(19, 1), col = c("#000000", "#A65E00"), horiz = TRUE, bty = "n", cex = .8, xpd = NA)
  }
  invisible(x)
}

#' Print a CS-SEM fit
#'
#' @param x A `fit_states` object.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.fit_states <- function(x, ...) { cat("CS-SEM fit: ", ncol(x$locked_scores), " locked construct state(s), ", length(unique(x$folds)), " folds\n", sep=""); invisible(x) }

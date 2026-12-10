# Calibration simulation for the multilevel interim (CSEM-30): within- and
# between-cluster effects of `associate(effect_level = )` against the latent
# within and between slopes of the generator.
#
# Generator: each construct is a cluster part (variance rho, the intraclass
# correlation) plus a within part (variance 1 - rho). X ~ Y have a within
# correlation `cw` and a between correlation `cb` (they may differ in sign).
# Four ordinal items per construct (loading .7). Targets are the latent
# within correlation and the latent between correlation, which is what the
# `"within"` and `"between"` estimators are meant to recover. The default
# (`"total"`) estimate is scored against both as a comparator: it mixes them.

.multilevel_validation_data <- function(clusters, size, icc, cw, cb, seed, items = 4L, loading = .7) {
  set.seed(seed)
  n <- clusters * size
  id <- rep(seq_len(clusters), each = size)
  between_x <- stats::rnorm(clusters, sd = sqrt(icc))
  between_y <- cb * between_x + sqrt(icc) * sqrt(1 - cb^2) * stats::rnorm(clusters)
  within_x <- stats::rnorm(n, sd = sqrt(1 - icc))
  within_y <- cw * within_x + sqrt(1 - icc) * sqrt(1 - cw^2) * stats::rnorm(n)
  x <- between_x[id] + within_x
  y <- between_y[id] + within_y
  data <- cbind(.higher_order_items(x, "x", loading, items), .higher_order_items(y, "y", loading, items))
  data$cluster <- id
  model <- do.call(specify_measurement, c(list(
    X = do.call(ordinal, as.list(paste0("x", seq_len(items)))),
    Y = do.call(ordinal, as.list(paste0("y", seq_len(items))))), list(folds = 3L)))
  list(data = data, model = model, structure = .build_structure(list(Y = "X"), order = c("X", "Y")),
    truth = c(within = cw, between = cb), total_cor = stats::cor(x, y))
}

.multilevel_effect_row <- function(association, engine, metric, target) {
  e <- association$corrected_effects
  e <- e[e$outcome == "Y" & e$predictor == "X", , drop = FALSE]
  if (!nrow(e)) return(.gated_row(engine, metric, target, status = "missing"))
  .gated_row(engine, metric, target, e$latent_standardized_estimate[[1L]], e$latent_standardized_ci_low[[1L]],
    e$latent_standardized_ci_high[[1L]], e$corrected_p[[1L]], nrow(association$scores))
}

.multilevel_validation_one <- function(job) {
  setting <- as.data.frame(job$setting, stringsAsFactors = FALSE)
  generated <- .multilevel_validation_data(setting$clusters, setting$size, setting$icc, setting$cw, setting$cb, job$seed)
  elapsed <- system.time({
    validation_fit <- suppressWarnings(.validation_fit_clustered(generated$model, generated$data, job$seed,
      job$folds, job$iterations, job$max_iterations))
    shapes <- list(Y = c(X = "linear"))
    run <- function(level) tryCatch(suppressWarnings(associate(validation_fit$fit, generated$structure,
      structural_repeats = 1L, seed = job$seed, shadow_scope = "temporal", eiv_bootstrap = job$eiv_bootstrap,
      fixed_shapes = shapes, effect_level = level)), error = function(e) e)
    scored <- function(level, engine, metric, target) {
      a <- run(level)
      if (inherits(a, "error")) return(.gated_row(engine, metric, target, status = "error"))
      .multilevel_effect_row(a, engine, metric, target)
    }
    rows <- list(scored("within", "cssem", "within", generated$truth[["within"]]),
      scored("between", "cssem", "between", generated$truth[["between"]]))
    if (isTRUE(job$comparators)) {
      total <- run("total")
      if (!inherits(total, "error")) rows <- c(rows, list(
        .multilevel_effect_row(total, "cssem_total", "within", generated$truth[["within"]]),
        .multilevel_effect_row(total, "cssem_total", "between", generated$truth[["between"]])))
    }
  })["elapsed"]
  out_rows <- do.call(rbind, rows)
  cbind(data.frame(scenario = setting$scenario, replication = job$replication, clusters = setting$clusters,
      size = setting$size, icc = setting$icc, cw = setting$cw, cb = setting$cb, stringsAsFactors = FALSE),
    out_rows, measurement_converged = validation_fit$converged, fit_attempts = validation_fit$attempts,
    runtime_seconds = unname(elapsed), worker_pid = Sys.getpid(), row.names = NULL)
}

# `.validation_fit()` for clustered data: grouped folds need the cluster column.
.validation_fit_clustered <- function(model, data, seed, folds, iterations, max_iterations) {
  model$folds <- folds
  fit <- .fit_states_quiet(model, data, seed = seed, iterations = iterations, diagnostics = FALSE, cluster = "cluster")
  converged <- .measurement_converged(fit)
  attempts <- 1L
  if (!converged && max_iterations > iterations) {
    fit <- .fit_states_quiet(model, data, seed = seed, iterations = max_iterations, diagnostics = FALSE, cluster = "cluster")
    converged <- .measurement_converged(fit)
    attempts <- 2L
  }
  list(fit = fit, converged = converged, attempts = attempts)
}

#' Create a multilevel calibration manifest
#'
#' Scenarios for [validate_multilevel()]. The `"full"` tier crosses the number
#' of clusters (30, 60, 150), the cluster size (5, 20), the intraclass
#' correlation (.1, .3) and two effect settings: no effect at either level, and
#' a within correlation of .4 with an opposite between correlation of -.4.
#'
#' @param tier `"screening"` for a compact local suite or `"full"` for the
#'   factorial confirmation manifest.
#' @return A scenario data frame.
#' @examples
#' multilevel_manifest("screening")
#' @export
multilevel_manifest <- function(tier = c("screening", "full")) {
  tier <- match.arg(tier)
  d <- if (tier == "screening") {
    data.frame(clusters = c(60, 60), size = 10, icc = .3, cw = c(0, .4), cb = c(0, -.4))
  } else {
    grid <- expand.grid(clusters = c(30, 60, 150), size = c(5, 20), icc = c(.1, .3), effect = c("null", "opposite"),
      stringsAsFactors = FALSE)
    grid$cw <- ifelse(grid$effect == "null", 0, .4)
    grid$cb <- ifelse(grid$effect == "null", 0, -.4)
    grid[, c("clusters", "size", "icc", "cw", "cb")]
  }
  d$scenario <- sprintf("ml_k%d_m%d_icc%s_cw%s_cb%s", as.integer(d$clusters), as.integer(d$size), d$icc, d$cw, d$cb)
  d[, c("scenario", "clusters", "size", "icc", "cw", "cb")]
}

#' Run multilevel calibration simulations
#'
#' Simulates the scenarios of [multilevel_manifest()] and scores the within and
#' between effects of `associate(effect_level = )` against the generator's
#' latent within and between correlations (bias, interval coverage, rejection
#' rate). With `comparators = TRUE` the default `"total"` estimate is scored
#' against the same targets to show how much it mixes the two levels.
#'
#' @inheritParams validate_higher_order
#' @param manifest A manifest from [multilevel_manifest()].
#' @param comparators Whether to score the total-effect comparator.
#' @return A long data frame with one row per scenario, replication, engine and
#'   metric (`"within"` or `"between"`); `target` is the latent correlation at
#'   that level and `n_used` the rows of the structural fit.
#' @examples
#' \donttest{
#' results <- validate_multilevel(multilevel_manifest("screening")[1, ], reps = 1, eiv_bootstrap = 50)
#' results[, c("engine", "metric", "target", "estimate")]
#' }
#' @export
validate_multilevel <- function(manifest, reps = 3L, seed = 1L, folds = 3L, iterations = 8L, max_iterations = 16L,
                                eiv_bootstrap = 200L, comparators = TRUE, workers = 1L) {
  .preserve_seed()
  required <- c("scenario", "clusters", "size", "icc", "cw", "cb")
  if (!is.data.frame(manifest) || !all(required %in% names(manifest)))
    stop("manifest is missing required multilevel scenario columns.", call. = FALSE)
  jobs <- vector("list", nrow(manifest) * reps); index <- 0L
  for (scenario_index in seq_len(nrow(manifest))) for (replication in seq_len(reps)) {
    index <- index + 1L
    jobs[[index]] <- list(setting = as.list(manifest[scenario_index, , drop = FALSE]), replication = replication,
      seed = seed + index, folds = folds, iterations = iterations, max_iterations = max_iterations,
      eiv_bootstrap = eiv_bootstrap, comparators = comparators)
  }
  do.call(rbind, .validation_map(jobs, .multilevel_validation_one, workers))
}

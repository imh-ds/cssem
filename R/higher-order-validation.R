# Validation harness for higher_order() constructs (G16 phase 4).
#
# Design: outline/internal_docs/superpowers/specs/2026-12-06-g16-higher-order-constructs-design.md,
# "Validation plan". The generating process is eta -> theta_k -> ordinal items,
# with a latent outcome Y = beta * eta + e measured by its own items. Each
# replication reports long-format rows (one per engine and quantity) so that a
# single combine script can summarize bias, RMSE, interval coverage, and
# rejection rates across engines:
#   cssem_joint   the joint hierarchical estimator (the design under test)
#   two_stage     score reuse: separate first-order fits, then a one-factor
#                 model on the component scores (the approach the design avoids)
#   lavaan_native lavaan second-order CFA / SEM (WLSMV, ordered)

.higher_order_gamma_patterns <- function(pattern, components) {
  if (components == 2L) return(rep(switch(pattern, low = .5, mixed = .7, high = .9), 2L))
  switch(pattern,
    low = rep(.5, components),
    high = rep(.9, components),
    mixed = rep(c(.9, .7, .5, .7), length.out = components))
}

# Five-category ordinal items, loading `loading` on z. `cross` adds a
# cross-loading on another state for the first item only.
.higher_order_items <- function(z, prefix, loading, items, missing = 0, cross = NULL, cross_loading = 0) {
  thresholds <- c(-Inf, -1.5, -.5, .5, 1.5, Inf)
  block <- lapply(seq_len(items), function(j) {
    signal <- loading * z
    if (j == 1L && !is.null(cross)) signal <- signal + cross_loading * cross
    latent <- signal + stats::rnorm(length(z), sd = sqrt(max(.05, 1 - loading^2)))
    value <- cut(latent, breaks = thresholds, labels = FALSE)
    if (missing > 0) value[stats::runif(length(z)) < missing] <- NA_integer_
    value
  })
  names(block) <- paste0(prefix, seq_len(items))
  as.data.frame(block)
}

# Generate one data set. misspecification:
#   "none"          the second-order model holds
#   "uncaused"      the last component is driven by the first component rather
#                   than by eta (a correlated-factors process that no single
#                   higher-order factor reproduces)
#   "cross_loading" the first item of component 2 also loads .4 on component 1
#   "two_factor"    the second half of the components is driven by a second
#                   state with correlation .4 with eta. The other two leave the
#                   component correlations close to a one-factor structure
#                   (population residual at most .055 for "uncaused", and an
#                   item-level change for "cross_loading"), so they test
#                   robustness; this one misfits by about .28 and tests
#                   detection by the local fit diagnostic.
.higher_order_validation_data <- function(n, components, gamma_pattern, beta, misspecification = "none",
                                          seed, loading = .7, items = 4L, missing = 0) {
  set.seed(seed)
  gamma <- .higher_order_gamma_patterns(gamma_pattern, components)
  eta <- stats::rnorm(n)
  theta <- vapply(gamma, function(g) g * eta + sqrt(1 - g^2) * stats::rnorm(n), numeric(n))
  if (identical(misspecification, "uncaused"))
    theta[, components] <- .7 * theta[, 1L] + sqrt(1 - .49) * stats::rnorm(n)
  if (identical(misspecification, "two_factor")) {
    second <- .4 * eta + sqrt(1 - .16) * stats::rnorm(n)
    for (k in (components %/% 2L + 1L):components)
      theta[, k] <- gamma[[k]] * second + sqrt(1 - gamma[[k]]^2) * stats::rnorm(n)
  }
  y <- beta * eta + sqrt(1 - beta^2) * stats::rnorm(n)
  names_k <- LETTERS[seq_len(components)]
  blocks <- lapply(seq_len(components), function(k) {
    cross <- if (identical(misspecification, "cross_loading") && k == 2L) theta[, 1L] else NULL
    .higher_order_items(theta[, k], tolower(names_k[[k]]), loading, items, missing,
      cross = cross, cross_loading = .4)
  })
  data <- do.call(cbind, c(blocks, list(.higher_order_items(y, "y", loading, items, missing))))
  specs <- lapply(c(names_k, "Y"), function(nm) list(indicators = paste0(tolower(nm), seq_len(items)),
    scales = rep("ordinal", items), keys = rep(1, items)))
  names(specs) <- c(names_k, "Y")
  model <- .attach_higher_order(.build_measurement(specs, folds = 5L),
    list(H = higher_order(names_k, equal_loadings = components == 2L)))
  colnames(theta) <- names_k
  list(data = data, model = model, structure = .build_structure(list(Y = "H"), order = c("H", "Y")),
    truth = list(gamma = stats::setNames(gamma, names_k), beta = beta, eta = eta, theta = theta, y = y),
    components = names_k)
}

.higher_order_row <- function(engine, metric, target, estimate, ci_low = NA_real_, ci_high = NA_real_,
                              p_value = NA_real_, status = "success") {
  covers <- if (is.finite(ci_low) && is.finite(ci_high) && is.finite(target)) target >= ci_low && target <= ci_high else NA
  data.frame(engine = engine, metric = metric, target = target, estimate = estimate,
    error = estimate - target, ci_low = ci_low, ci_high = ci_high, covers_target = covers,
    p_value = p_value, status = status, stringsAsFactors = FALSE)
}

# One-factor loadings of a correlation matrix: sqrt(r) for two variables,
# maximum likelihood otherwise (zero degrees of freedom at three).
.one_factor_loadings <- function(R, n) {
  if (ncol(R) == 2L) return(rep(sqrt(max(R[1L, 2L], 0)), 2L))
  loadings <- tryCatch(as.numeric(stats::factanal(covmat = R, factors = 1L, n.obs = n)$loadings),
    error = function(e) rep(NA_real_, ncol(R)))
  if (isTRUE(loadings[[1L]] < 0)) loadings <- -loadings
  loadings
}

# Two-stage score reuse: fit the components (and Y) as ordinary first-order
# constructs, then treat their locked scores as indicators of H.
.higher_order_two_stage <- function(generated, job) {
  first_order <- generated$model; first_order$higher_order <- NULL
  fit <- .fit_states_quiet(first_order, generated$data, seed = job$seed,
    iterations = job$iterations, diagnostics = FALSE)
  scores <- as.matrix(fit$locked_scores[, generated$components, drop = FALSE])
  gamma <- .one_factor_loadings(stats::cor(scores), nrow(scores))
  composite <- if (all(is.finite(gamma))) drop(scale(scores) %*% (gamma / (1 - pmin(gamma^2, .99)))) else rowMeans(scale(scores))
  list(gamma = stats::setNames(gamma, generated$components),
    eta_correlation = stats::cor(composite, generated$truth$eta),
    beta = stats::cor(composite, fit$locked_scores$Y))
}

.higher_order_lavaan <- function(generated) {
  if (!requireNamespace("lavaan", quietly = TRUE)) return(NULL)
  model <- generated$model
  syntax <- paste(c(vapply(names(model$constructs), function(nm)
      paste(nm, "=~", paste(model$constructs[[nm]]$indicators, collapse = " + ")), character(1)),
    .lavaan_higher_order_syntax(model), "Y ~ H"), collapse = "\n")
  tryCatch({
    fit <- lavaan::sem(syntax, data = generated$data, ordered = names(generated$data),
      estimator = "WLSMV", std.lv = TRUE)
    std <- lavaan::standardizedSolution(fit)
    loadings <- std[std$op == "=~" & std$lhs == "H", , drop = FALSE]
    path <- std[std$op == "~" & std$lhs == "Y" & std$rhs == "H", , drop = FALSE]
    list(gamma = stats::setNames(loadings$est.std, loadings$rhs), gamma_low = loadings$ci.lower,
      gamma_high = loadings$ci.upper, beta = path$est.std[[1L]], beta_low = path$ci.lower[[1L]],
      beta_high = path$ci.upper[[1L]], beta_p = path$pvalue[[1L]],
      converged = isTRUE(lavaan::lavInspect(fit, "converged")))
  }, error = function(e) list(error = conditionMessage(e)))
}

.higher_order_validation_one <- function(job) {
  setting <- as.data.frame(job$setting, stringsAsFactors = FALSE)
  generated <- .higher_order_validation_data(setting$n, setting$components, setting$gamma_pattern,
    setting$beta, setting$misspecification, job$seed, loading = setting$loading, items = setting$items)
  truth <- generated$truth; comps <- generated$components
  rows <- list()
  add <- function(...) rows[[length(rows) + 1L]] <<- .higher_order_row(...)

  elapsed <- system.time({
    validation_fit <- .validation_fit(generated$model, generated$data, job$seed, job$folds,
      job$iterations, job$max_iterations, FALSE)
    fit <- validation_fit$fit
    association <- associate(fit, generated$structure, structural_repeats = 1L, seed = job$seed,
      shadow_scope = "temporal", eiv_bootstrap = job$eiv_bootstrap, fixed_shapes = list(Y = c(H = "linear")))
  })["elapsed"]
  diagnostics <- fit$higher_order_diagnostics
  for (k in seq_along(comps)) {
    add("cssem_joint", paste0("gamma_", comps[[k]]), truth$gamma[[k]],
      diagnostics$loading[diagnostics$component == comps[[k]]])
    add("cssem_joint", paste0("component_recovery_", comps[[k]]), NA_real_,
      stats::cor(fit$locked_scores[[comps[[k]]]], truth$theta[, k]))
  }
  eta_correlation <- stats::cor(fit$locked_scores$H, truth$eta)
  add("cssem_joint", "eta_recovery", NA_real_, eta_correlation)
  # Reliability error: the reported marginal reliability against the squared
  # correlation of the out-of-fold score with the true state.
  add("cssem_joint", "reliability_H", eta_correlation^2, unname(fit$reliability[["H"]]))
  effect <- association$corrected_effects
  effect <- effect[effect$outcome == "Y" & effect$predictor == "H", , drop = FALSE]
  add("cssem_joint", "beta", truth$beta, effect$latent_standardized_estimate[[1L]],
    effect$latent_standardized_ci_low[[1L]], effect$latent_standardized_ci_high[[1L]], effect$corrected_p[[1L]])
  add("cssem_naive", "beta", truth$beta, effect$naive_estimate[[1L]])
  local_fit <- fit$higher_order_local_fit
  informative <- local_fit[local_fit$informative, , drop = FALSE]
  add("cssem_joint", "local_fit_max_residual", 0,
    if (nrow(informative)) max(abs(informative$residual), na.rm = TRUE) else NA_real_)
  add("cssem_joint", "local_fit_flagged", as.numeric(setting$misspecification != "none"),
    if (nrow(informative)) as.numeric(any(informative$flagged)) else NA_real_)

  if (isTRUE(job$comparators)) {
    two_stage <- tryCatch(.higher_order_two_stage(generated, job), error = function(e) NULL)
    if (!is.null(two_stage)) {
      for (k in seq_along(comps)) add("two_stage", paste0("gamma_", comps[[k]]), truth$gamma[[k]], two_stage$gamma[[k]])
      add("two_stage", "eta_recovery", NA_real_, two_stage$eta_correlation)
      add("two_stage", "beta", truth$beta, two_stage$beta)
    }
    lavaan_result <- .higher_order_lavaan(generated)
    if (!is.null(lavaan_result)) {
      if (!is.null(lavaan_result$error)) {
        add("lavaan_native", "beta", truth$beta, NA_real_, status = "error")
      } else {
        status <- if (lavaan_result$converged) "success" else "nonconverged"
        for (k in seq_along(comps)) add("lavaan_native", paste0("gamma_", comps[[k]]), truth$gamma[[k]],
          lavaan_result$gamma[[comps[[k]]]], lavaan_result$gamma_low[[k]], lavaan_result$gamma_high[[k]], status = status)
        add("lavaan_native", "beta", truth$beta, lavaan_result$beta, lavaan_result$beta_low,
          lavaan_result$beta_high, lavaan_result$beta_p, status = status)
      }
    }
  }
  out <- do.call(rbind, rows)
  cbind(data.frame(scenario = setting$scenario, replication = job$replication, n = setting$n,
      components = setting$components, gamma_pattern = setting$gamma_pattern, beta_true = setting$beta,
      misspecification = setting$misspecification, stringsAsFactors = FALSE),
    out, measurement_converged = validation_fit$converged, fit_attempts = validation_fit$attempts,
    boundary_loading = any(diagnostics$boundary_loading), runtime_seconds = unname(elapsed),
    worker_pid = Sys.getpid(), row.names = NULL)
}

#' Create a higher-order construct validation manifest
#'
#' Scenarios for [validate_higher_order()]. The `"full"` tier crosses the
#' number of components (2 with equal loadings, 3, 4), the pattern of
#' second-order loadings (all .5, mixed .9/.7/.5, all .9), sample size (200,
#' 500, 1000), and the structural effect of the higher-order state on an outcome
#' (0, .3), and adds six misspecified four-component scenarios: a component not
#' driven by the higher-order state and a cross-loading item (mild, for
#' robustness), and a block whose second half is driven by a second state (for
#' detection by the local fit diagnostic).
#'
#' @param tier `"screening"` for a compact local suite or `"full"` for the
#'   factorial confirmation manifest.
#' @return A scenario data frame.
#' @examples
#' higher_order_manifest("screening")
#' @export
higher_order_manifest <- function(tier = c("screening", "full")) {
  tier <- match.arg(tier)
  if (tier == "screening") return(data.frame(
    scenario = c("k3_mixed", "k2_equal", "k4_null_effect", "k4_uncaused", "k4_cross_loading", "k4_two_factor"),
    n = 500L, components = c(3L, 2L, 4L, 4L, 4L, 4L),
    gamma_pattern = "mixed", beta = c(.3, .3, 0, .3, .3, .3),
    misspecification = c("none", "none", "none", "uncaused", "cross_loading", "two_factor"),
    loading = .7, items = 4L, stringsAsFactors = FALSE))
  grid <- expand.grid(components = c(2L, 3L, 4L), gamma_pattern = c("low", "mixed", "high"),
    n = c(200L, 500L, 1000L), beta = c(0, .3), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  grid$misspecification <- "none"
  misspecified <- expand.grid(components = 4L, gamma_pattern = "mixed", n = c(500L, 1000L), beta = .3,
    misspecification = c("uncaused", "cross_loading", "two_factor"), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  grid <- rbind(grid, misspecified)
  grid$loading <- .7; grid$items <- 4L
  grid$scenario <- sprintf("k%d_%s_n%d_b%s_%s", grid$components, grid$gamma_pattern, grid$n,
    format(grid$beta), grid$misspecification)
  grid[, c("scenario", setdiff(names(grid), "scenario"))]
}

#' Run higher-order construct validation simulations
#'
#' Simulates data from a second-order process (a higher-order state driving
#' first-order components, each measured by ordinal items, plus a latent
#' outcome), fits it with [higher_order()], and reports recovery of the
#' second-order loadings, the higher-order and component states, the reported
#' reliability, the corrected structural effect with its bootstrap interval and
#' p-value, and the local fit diagnostic. With `comparators = TRUE`, two-stage
#' score reuse and a `lavaan` second-order model (when installed) are scored on
#' the same data.
#'
#' @param manifest A manifest from [higher_order_manifest()].
#' @param reps Replications per scenario.
#' @param seed Base seed.
#' @param folds Measurement cross-fitting folds.
#' @param iterations Measurement iterations per fit.
#' @param max_iterations Retry budget used if the initial fit has not converged.
#' @param eiv_bootstrap Bootstrap resamples for the corrected structural
#'   interval and p-value.
#' @param comparators Whether to score two-stage score reuse and `lavaan`.
#' @param workers Number of independent replications to run concurrently.
#' @return A long data frame with one row per scenario, replication, engine,
#'   and metric: the target, estimate, error, interval, coverage, p-value, and
#'   run metadata. Recovery metrics (`eta_recovery`, `component_recovery_*`)
#'   carry an `NA` target; their estimate is the correlation with the true
#'   state.
#' @examples
#' \donttest{
#' results <- validate_higher_order(
#'   higher_order_manifest("screening")[1, ], reps = 1,
#'   eiv_bootstrap = 50, comparators = FALSE
#' )
#' results[results$metric == "beta", c("engine", "target", "estimate")]
#' }
#' @export
validate_higher_order <- function(manifest, reps = 3L, seed = 1L, folds = 3L, iterations = 8L,
                                  max_iterations = 16L, eiv_bootstrap = 200L, comparators = TRUE,
                                  workers = 1L) {
  .preserve_seed()
  required <- c("scenario", "n", "components", "gamma_pattern", "beta", "misspecification", "loading", "items")
  if (!is.data.frame(manifest) || !all(required %in% names(manifest)))
    stop("manifest is missing required higher-order scenario columns.", call. = FALSE)
  jobs <- vector("list", nrow(manifest) * reps); index <- 0L
  for (scenario_index in seq_len(nrow(manifest))) for (replication in seq_len(reps)) {
    index <- index + 1L
    jobs[[index]] <- list(setting = as.list(manifest[scenario_index, , drop = FALSE]), replication = replication,
      seed = seed + index, folds = folds, iterations = iterations, max_iterations = max_iterations,
      eiv_bootstrap = eiv_bootstrap, comparators = comparators)
  }
  do.call(rbind, .validation_map(jobs, .higher_order_validation_one, workers))
}

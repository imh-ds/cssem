# Hierarchical (second-order) marginal-likelihood measurement model.
#
# Design: outline/internal_docs/superpowers/specs/2026-12-06-g16-higher-order-constructs-design.md
#
# Model, per respondent: eta ~ N(0, 1) is the higher-order state; each
# first-order component is theta_k = gamma_k * eta + sqrt(1 - gamma_k^2) * u_k
# with u_k ~ N(0, 1); items depend only on their own component through the
# existing graded-response / linear-Gaussian encoders. Given eta the
# components are independent, so the marginal likelihood needs only nested
# one-dimensional quadrature on the shared node grid:
#   L_k(i, r) = prod_j p(y_ij | theta_r)
#   W_k[q, r] = discretized N(theta_r; gamma_k eta_q, 1 - gamma_k^2)
#   M_k(i, q) = sum_r W_k[q, r] L_k(i, r)
#   L_i       = sum_q pi_q prod_k M_k(i, q)
# Phase 1 of the spec: the estimator and its posteriors only. Nothing in the
# public interface calls it yet.

# Largest admissible |gamma|. Beyond it the conditional SD sqrt(1 - gamma^2)
# drops below the spacing of the default 31-node grid and W degenerates.
.higher_order_gamma_bound <- .96

# Respondent-by-node log-likelihood of one component's observed items, without
# the prior. A respondent with no observed items gets a row of zeros
# (likelihood one), so the component is uninformative for them.
.component_log_likelihood <- function(encoders, Y, nodes) {
  out <- matrix(0, nrow(Y), length(nodes))
  for (j in seq_along(encoders)) {
    y <- Y[, j]; observed <- !is.na(y); if (!any(observed)) next
    e <- encoders[[j]]
    if (identical(e$type, "continuous")) {
      mu <- e$intercept + e$slope * nodes
      out[observed, ] <- out[observed, , drop = FALSE] +
        outer(y[observed], mu, function(yy, mm) stats::dnorm(yy, mm, e$sigma, log = TRUE))
    } else {
      p <- .ordinal_probability(e$a, e$tau, nodes, e$k)
      out[observed, ] <- out[observed, , drop = FALSE] + t(log(p[, y[observed], drop = FALSE] + 1e-12))
    }
  }
  out
}

# Row-normalized log transition matrix: row q is the discretized conditional
# distribution of theta given eta = nodes[q].
.higher_order_log_transition <- function(gamma, nodes) {
  sd <- sqrt(1 - gamma^2)
  logw <- outer(nodes, nodes, function(eta, theta) stats::dnorm(theta, gamma * eta, sd, log = TRUE))
  row_max <- apply(logw, 1L, max)
  logw - (row_max + log(rowSums(exp(logw - row_max))))
}

# E-step. Returns the eta posterior, each component's marginal posterior over
# its own grid, the per-component (Q x R) expected joint counts used by the
# gamma M-step, and the marginal log-likelihood.
.higher_order_estep <- function(log_lik, gamma, nodes, prior_weights) {
  K <- length(log_lik); n <- nrow(log_lik[[1L]])
  W <- lapply(gamma, function(g) exp(.higher_order_log_transition(g, nodes)))
  scaled <- lapply(log_lik, function(ll) { m <- apply(ll, 1L, max); list(L = exp(ll - m), max = m) })
  M <- lapply(seq_len(K), function(k) scaled[[k]]$L %*% t(W[[k]]))
  log_M <- lapply(seq_len(K), function(k) log(M[[k]]) + scaled[[k]]$max)
  log_eta <- matrix(log(prior_weights), n, length(nodes), byrow = TRUE) + Reduce(`+`, log_M)
  eta_max <- apply(log_eta, 1L, max)
  eta_un <- exp(log_eta - eta_max)
  eta_post <- eta_un / rowSums(eta_un)
  loglik <- sum(eta_max + log(rowSums(eta_un)))
  components <- vector("list", K); counts <- vector("list", K)
  for (k in seq_len(K)) {
    A <- eta_post / M[[k]]; A[!is.finite(A)] <- 0
    components[[k]] <- scaled[[k]]$L * (A %*% W[[k]])
    counts[[k]] <- W[[k]] * crossprod(A, scaled[[k]]$L)
  }
  list(eta = eta_post, components = components, counts = counts, loglik = loglik)
}

# ECME loading step: maximize the observed marginal log-likelihood over the
# loadings with the item encoders held fixed. The EM update it replaces
# (maximizing the expected complete-data log-likelihood from the posterior
# counts) moved slowly along a nearly flat ridge in the loadings; with a
# parameter-change stopping rule it stopped about .05 short of the optimum for
# a .9 loading in mixed blocks (validation run 47759920143). This step reaches
# the converged loadings in about a dozen iterations.
#
# The step maximizes the log-likelihood plus penalty * sum(log(1 - gamma^2)),
# the log of a prior proportional to (1 - gamma^2)^penalty on each loading.
# Without it, a just-identified block (three components) with weak loadings
# put one loading at the bound in about a quarter of fits at n = 133 (a Heywood
# case), and the higher-order state then collapsed onto that component and
# overstated its reliability.
.higher_order_gamma_penalty <- 1

.higher_order_gamma_ecme <- function(log_lik, gamma, nodes, prior_weights, equal_loadings, bound,
                                     penalty = .higher_order_gamma_penalty) {
  K <- length(gamma)
  objective <- function(g) {
    if (equal_loadings) g <- rep(g, K)
    -.higher_order_estep(log_lik, g, nodes, prior_weights)$loglik - penalty * sum(log(1 - g^2))
  }
  if (equal_loadings) return(rep(stats::optimize(objective, c(0, bound), tol = 1e-6)$minimum, K))
  lower <- c(0, rep(-bound, K - 1L))
  start <- pmin(pmax(gamma, lower), bound)
  out <- stats::optim(start, objective, method = "L-BFGS-B", lower = lower, upper = rep(bound, K),
    control = list(factr = 1e7, maxit = 50L))
  if (out$value <= objective(start)) out$par else start
}

# Starting loadings from the first principal component of the component
# score correlations, oriented so that the first loading is positive.
.higher_order_start_gamma <- function(scores, equal_loadings) {
  R <- stats::cor(scores, use = "pairwise.complete.obs")
  bound <- .higher_order_gamma_bound - .01
  if (equal_loadings) {
    r <- mean(R[upper.tri(R)])
    return(rep(min(sqrt(max(r, .01)), bound), ncol(scores)))
  }
  e <- eigen(R, symmetric = TRUE)
  g <- e$vectors[, 1L] * sqrt(max(e$values[1L], 0))
  if (g[1L] < 0) g <- -g
  pmin(pmax(g, -bound), bound)
}

# Fit one higher-order block.
#   Ys      list of K respondent-by-item matrices (prepared codes/values), same rows
#   scales  list of K scale vectors; k list of K category-count vectors
#   gamma_fixed  optional fixed loadings (testing and constrained refits)
.fit_hierarchical_mml <- function(Ys, scales, k, equal_loadings = FALSE, iterations = 30L,
                                  nodes = seq(-4, 4, length.out = 31L), tolerance = 1e-3,
                                  start_iterations = 5L, gamma_fixed = NULL) {
  K <- length(Ys)
  if (K < 2L) stop("A higher-order block needs at least two components.", call. = FALSE)
  if (K == 2L && !equal_loadings && is.null(gamma_fixed))
    stop("A two-component higher-order block requires equal_loadings = TRUE.", call. = FALSE)
  if (length(unique(vapply(Ys, nrow, integer(1)))) != 1L)
    stop("Every component must have the same respondents.", call. = FALSE)
  if (!is.null(gamma_fixed) && (length(gamma_fixed) != K || any(abs(gamma_fixed) > .higher_order_gamma_bound)))
    stop(sprintf("gamma_fixed must have one value per component within [-%.2f, %.2f].",
      .higher_order_gamma_bound, .higher_order_gamma_bound), call. = FALSE)
  prior_weights <- stats::dnorm(nodes); prior_weights <- prior_weights / sum(prior_weights)
  starts <- lapply(seq_len(K), function(j)
    .fit_construct_mml(Ys[[j]], scales[[j]], k[[j]], iterations = start_iterations,
      nodes = nodes, tolerance = tolerance))
  encoders <- lapply(starts, `[[`, "encoders")
  gamma <- if (is.null(gamma_fixed))
    .higher_order_start_gamma(do.call(cbind, lapply(starts, `[[`, "training_scores")), equal_loadings) else
    as.numeric(gamma_fixed)
  bound <- .higher_order_gamma_bound
  log_lik_of <- function(enc) lapply(seq_len(K), function(j) .component_log_likelihood(enc[[j]], Ys[[j]], nodes))
  estep <- .higher_order_estep(log_lik_of(encoders), gamma, nodes, prior_weights)
  objective_trace <- -estep$loglik; gamma_trace <- list(gamma); optimizer_trace <- list()
  converged <- FALSE; step <- 0L
  for (step in seq_len(iterations)) {
    updates <- lapply(seq_len(K), function(j)
      .update_item_encoders(encoders[[j]], Ys[[j]], nodes, estep$components[[j]]))
    next_encoders <- lapply(updates, `[[`, "encoders")
    next_log_lik <- log_lik_of(next_encoders)
    next_gamma <- if (!is.null(gamma_fixed)) gamma else
      .higher_order_gamma_ecme(next_log_lik, gamma, nodes, prior_weights, equal_loadings, bound)
    delta <- max(abs(next_gamma - gamma), vapply(seq_len(K), function(j)
      max(vapply(seq_along(encoders[[j]]), function(i)
        max(abs(.encoder_params(encoders[[j]][[i]]) - .encoder_params(next_encoders[[j]][[i]]))), numeric(1))),
      numeric(1)))
    encoders <- next_encoders; gamma <- next_gamma
    estep <- .higher_order_estep(next_log_lik, gamma, nodes, prior_weights)
    objective_trace <- c(objective_trace, -estep$loglik)
    gamma_trace[[step + 1L]] <- gamma
    optimizer_trace[[step]] <- lapply(updates, `[[`, "statuses")
    if (delta < tolerance) { converged <- TRUE; break }
  }
  scores <- drop(estep$eta %*% nodes)
  boundary <- is.null(gamma_fixed) & abs(gamma) >= bound - 1e-3
  list(type = "higher_order", encoders = encoders, gamma = gamma, equal_loadings = equal_loadings,
    gamma_fixed = !is.null(gamma_fixed), boundary_loading = boundary,
    nodes = nodes, prior_weights = prior_weights,
    training_scores = (scores - mean(scores)) / .safe_scale(scores),
    converged = converged, iterations = step, objective_trace = objective_trace,
    gamma_trace = do.call(rbind, gamma_trace), optimizer_trace = optimizer_trace,
    optimizer_status = if (length(optimizer_trace)) optimizer_trace[[length(optimizer_trace)]] else list(),
    tolerance = tolerance)
}

# Posteriors for (new or held-out) respondents under a fitted block: the eta
# posterior and each component's marginal posterior, both respondent-by-node.
.hierarchical_posterior <- function(fitted, Ys) {
  if (length(Ys) != length(fitted$encoders)) stop("Ys must have one matrix per component.", call. = FALSE)
  log_lik <- lapply(seq_along(Ys), function(j) .component_log_likelihood(fitted$encoders[[j]], Ys[[j]], fitted$nodes))
  estep <- .higher_order_estep(log_lik, fitted$gamma, fitted$nodes, fitted$prior_weights)
  list(eta = estep$eta, components = estep$components, loglik = estep$loglik)
}

# ---------------------------------------------------------------------------
# Phase 2: declaration and model helpers.

#' Declare a higher-order construct
#'
#' Declares a reflective second-order construct measured by first-order
#' constructs that are themselves declared with [ordinal()], [continuous()], or
#' [mixed_items()] in the same [specify_measurement()] call. The block is
#' estimated jointly: the higher-order state and its components share one
#' marginal-likelihood measurement model, and their locked scores come from that
#' joint model.
#'
#' Version 1 supports two levels only: a component cannot itself be
#' higher-order, belong to two higher-order constructs, or be a [manifest()]
#' covariate. Formative or composite higher-order constructs are not supported.
#'
#' @param ... Names of two or more first-order constructs (character strings).
#' @param equal_loadings Constrain every component's second-order loading to be
#'   equal. Required for a two-component construct, whose loadings are otherwise
#'   identified only as a product.
#' @return A higher-order declaration consumed by [specify_measurement()].
#' @examples
#' model <- specify_measurement(
#'   Emotional = ordinal("e1", "e2", "e3"),
#'   Social = ordinal("s1", "s2", "s3"),
#'   Psychological = ordinal("p1", "p2", "p3"),
#'   Wellbeing = higher_order("Emotional", "Social", "Psychological")
#' )
#' @family model specification functions
#' @export
higher_order <- function(..., equal_loadings = FALSE) {
  components <- c(...)
  if (!is.character(components) || length(components) < 2L || anyDuplicated(components) ||
      any(is.na(components) | !nzchar(components)))
    stop("higher_order() takes two or more unique first-order construct names.", call. = FALSE)
  if (!is.logical(equal_loadings) || length(equal_loadings) != 1L || is.na(equal_loadings))
    stop("equal_loadings must be TRUE or FALSE.", call. = FALSE)
  structure(list(components = unname(components), equal_loadings = equal_loadings),
    class = "cssem_higher_order")
}

# Validate higher-order declarations against the first-order model and attach
# them as model$higher_order (kept apart from model$constructs, whose entries
# all measure data columns).
.attach_higher_order <- function(model, blocks) {
  if (!length(blocks)) return(model)
  first <- names(model$constructs); used <- character()
  for (h in names(blocks)) {
    b <- blocks[[h]]
    if (h %in% first) stop(sprintf("Higher-order construct '%s' reuses a first-order construct name.", h), call. = FALSE)
    nested <- intersect(b$components, names(blocks))
    if (length(nested)) stop(sprintf("'%s' uses higher-order construct '%s' as a component; only two levels are supported.",
      h, nested[1L]), call. = FALSE)
    unknown <- setdiff(b$components, first)
    if (length(unknown)) stop(sprintf("'%s' names undeclared component(s): %s.", h, paste(unknown, collapse = ", ")), call. = FALSE)
    manifest <- b$components[vapply(b$components, function(x) isTRUE(model$constructs[[x]]$manifest), logical(1))]
    if (length(manifest)) stop(sprintf("'%s' uses manifest() construct '%s' as a component; components need fitted items.",
      h, manifest[1L]), call. = FALSE)
    gated_comp <- b$components[vapply(b$components, function(x) !is.null(model$constructs[[x]]$gate), logical(1))]
    if (length(gated_comp)) stop(sprintf(paste0("'%s' uses gated() construct '%s' as a component; a higher-order block ",
      "assumes one population, so gated components are not supported."), h, gated_comp[1L]), call. = FALSE)
    shared <- intersect(b$components, used)
    if (length(shared)) stop(sprintf("Component '%s' belongs to more than one higher-order construct.", shared[1L]), call. = FALSE)
    if (length(b$components) == 2L && !isTRUE(b$equal_loadings))
      stop(sprintf("'%s' has two components; declare higher_order(..., equal_loadings = TRUE).", h), call. = FALSE)
    used <- c(used, b$components)
  }
  model$higher_order <- lapply(blocks, function(b) list(components = b$components, equal_loadings = b$equal_loadings))
  model
}

# Every construct with a locked score: first-order constructs, then higher-order ones.
.all_construct_names <- function(model) c(names(model$constructs), names(model$higher_order))

# Data columns behind a construct; for a higher-order construct, every item of
# every component.
.construct_indicators <- function(model, construct) {
  if (!is.null(model$constructs[[construct]])) return(model$constructs[[construct]]$indicators)
  block <- model$higher_order[[construct]]
  if (is.null(block)) return(NULL)
  unlist(lapply(block$components, function(x) model$constructs[[x]]$indicators), use.names = FALSE)
}

# The higher-order block a construct belongs to (as itself or as a component), or NULL.
.higher_order_block <- function(model, construct) {
  if (!is.null(model$higher_order[[construct]])) return(construct)
  for (h in names(model$higher_order)) if (construct %in% model$higher_order[[h]]$components) return(h)
  NULL
}

# ---------------------------------------------------------------------------
# Phase 2: block fitting and scoring on data frames.

.block_component_specs <- function(model, h) {
  comps <- model$higher_order[[h]]$components
  stats::setNames(lapply(comps, function(x) model$constructs[[x]]), comps)
}

# Fit a higher-order block on data. category_levels: optional per-component
# lists of ordinal levels (as fit_states() fixes them on the full sample).
.fit_block_encoder <- function(data, model, h, iterations = 6L, category_levels = NULL,
                               tolerance = 1e-3, nodes = seq(-4, 4, length.out = 31L)) {
  specs <- .block_component_specs(model, h)
  prepared <- lapply(names(specs), function(cn) {
    spec <- specs[[cn]]
    levels <- if (is.null(category_levels)) vector("list", length(spec$indicators)) else category_levels[[cn]]
    items <- Map(.prepare_item, data[spec$indicators], spec$scales, spec$keys, levels)
    Y <- do.call(cbind, lapply(items, `[[`, "y")); colnames(Y) <- spec$indicators
    list(Y = Y, levels = lapply(items, `[[`, "levels"),
      k = vapply(items, function(x) if (is.null(x$levels)) NA_integer_ else length(x$levels), integer(1)))
  })
  names(prepared) <- names(specs)
  fitted <- .fit_hierarchical_mml(lapply(prepared, `[[`, "Y"), lapply(specs, `[[`, "scales"),
    lapply(prepared, `[[`, "k"), equal_loadings = isTRUE(model$higher_order[[h]]$equal_loadings),
    iterations = max(8L, iterations * 2L), nodes = nodes, tolerance = tolerance)
  meta <- lapply(names(specs), function(cn) list(indicators = specs[[cn]]$indicators,
    scales = specs[[cn]]$scales, keys = specs[[cn]]$keys, levels = prepared[[cn]]$levels))
  names(meta) <- names(specs)
  list(type = "higher_order", name = h, components = names(specs), fitted = fitted, meta = meta,
    nodes = nodes, prior_weights = fitted$prior_weights, converged = fitted$converged,
    estimator = "hierarchical_marginal")
}

# Posteriors under a fitted block for the rows of data. Component columns
# absent from data are treated as unobserved, so a component can be scored
# from the rest of its block.
.block_item_matrices <- function(block, data) {
  lapply(block$meta, function(m) {
    n <- nrow(data)
    Y <- do.call(cbind, lapply(seq_along(m$indicators), function(j) {
      col <- m$indicators[[j]]
      if (!col %in% names(data)) return(rep(NA_real_, n))
      .prepare_for_encoder(data[[col]], m$scales[[j]], m$keys[[j]], m$levels[[j]])
    }))
    if (is.null(dim(Y))) Y <- matrix(Y, ncol = length(m$indicators))
    Y
  })
}

.block_posterior <- function(block, data) {
  post <- .hierarchical_posterior(block$fitted, .block_item_matrices(block, data))
  names(post$components) <- block$components
  post
}

# Posterior-mean scores (raw latent scale) for the block's components and the
# higher-order construct.
.block_scores <- function(block, data) {
  post <- .block_posterior(block, data)
  out <- lapply(post$components, function(p) drop(p %*% block$nodes))
  out[[block$name]] <- drop(post$eta %*% block$nodes)
  out
}

# A single-construct-shaped encoder for one component of a fitted block, so
# item-level consumers (measurement_parameters(), item metrics, numerical
# diagnostics, group diagnostics) read the jointly estimated item parameters.
# Scoring through it (.predict_encoder) gives the items-only posterior under
# those parameters; locked scores use .block_posterior() instead.
.block_component_view <- function(block, j) {
  cn <- block$components[[j]]; m <- block$meta[[cn]]; f <- block$fitted
  scales <- m$scales
  estimator <- if (all(scales == "ordinal")) "marginal_graded_response"
    else if (all(scales == "continuous")) "marginal_linear_factor" else "marginal_mixed"
  list(encoders = f$encoders[[j]], nodes = f$nodes, prior_weights = f$prior_weights,
    converged = f$converged, iterations = f$iterations, objective_trace = f$objective_trace,
    optimizer_status = if (length(f$optimizer_status)) f$optimizer_status[[j]] else list(),
    optimizer_trace = lapply(f$optimizer_trace, `[[`, j), tolerance = f$tolerance,
    estimator = estimator, indicators = m$indicators, scales = scales, keys = m$keys,
    levels = m$levels, higher_order = block$name, higher_order_loading = f$gamma[[j]])
}

# Raw (unstandardized) posterior-mean scores for the named constructs,
# routing higher-order blocks through their joint posterior.
.raw_construct_scores <- function(fit, data, constructs) {
  out <- list(); block_cache <- list()
  for (cn in constructs) {
    h <- .higher_order_block(fit$model, cn)
    if (is.null(h)) {
      e <- fit$full_encoders[[cn]]
      out[[cn]] <- .predict_encoder(e, data[, e$indicators, drop = FALSE])
    } else {
      if (is.null(block_cache[[h]])) block_cache[[h]] <- .block_scores(fit$higher_order_encoders[[h]], data)
      out[[cn]] <- block_cache[[h]][[cn]]
    }
  }
  out
}

# ---------------------------------------------------------------------------
# Phase 3: structural and causal rules.

# Structural nodes of a declared graph (outcomes and predictor constructs,
# with interaction terms expanded).
.structure_nodes <- function(structure) {
  effects <- structure$effects
  unique(c(names(effects), unlist(lapply(effects, function(e)
    unlist(lapply(names(e), .predictor_constructs), use.names = FALSE)), use.names = FALSE)))
}

# Components of higher-order blocks that take no part in the structural graph.
# They are measurement parts of their higher-order state, so temporal order,
# shadow benchmarks and path propagation leave them out.
.unused_components <- function(model, structure) {
  if (is.null(model) || !length(model$higher_order) || is.null(structure)) return(character())
  comps <- unlist(lapply(model$higher_order, `[[`, "components"), use.names = FALSE)
  setdiff(comps, .structure_nodes(structure))
}

# Constructs that overlap the given one by construction: a higher-order
# state's own components, or a component's own higher-order state.
.own_block_partners <- function(model, construct) {
  if (is.null(model) || !length(model$higher_order)) return(character())
  if (!is.null(model$higher_order[[construct]])) return(model$higher_order[[construct]]$components)
  h <- .higher_order_block(model, construct)
  if (is.null(h)) character() else h
}

# Temporal order with unused higher-order components removed from both the
# candidate names and any declared order. Identical to
# .resolve_temporal_order() for models without higher-order blocks.
.structural_temporal_order <- function(structure, all_names, model = NULL) {
  unused <- .unused_components(model, structure)
  if (length(unused)) {
    all_names <- setdiff(all_names, unused)
    if (!is.null(structure$order)) structure$order <- setdiff(structure$order, unused)
  }
  .resolve_temporal_order(structure, all_names)
}

# Violations of the higher-order structural rules, one row each:
# * an edge between a higher-order state and its own component (either way);
# * a higher-order state and its own component predicting the same outcome.
.higher_order_structure_issues <- function(model, structure) {
  out <- data.frame(code = character(), outcome = character(), construct = character(),
    message = character(), stringsAsFactors = FALSE)
  if (is.null(model) || !length(model$higher_order) || is.null(structure$effects)) return(out)
  add <- function(code, outcome, construct, message)
    out[nrow(out) + 1L, ] <<- list(code, outcome, construct, message)
  for (outcome in names(structure$effects)) {
    preds <- unique(unlist(lapply(names(structure$effects[[outcome]]), .predictor_constructs), use.names = FALSE))
    for (h in names(model$higher_order)) {
      comps <- model$higher_order[[h]]$components
      if (identical(outcome, h) && any(preds %in% comps))
        add("higher_order_measurement_edge", outcome, preds[preds %in% comps][1L], sprintf(paste0(
          "'%s' cannot predict its own higher-order construct '%s': that relation is measurement, not structure."),
          preds[preds %in% comps][1L], h))
      if (outcome %in% comps && h %in% preds)
        add("higher_order_measurement_edge", outcome, h, sprintf(paste0(
          "Higher-order construct '%s' cannot predict its own component '%s': that relation is measurement, not structure."),
          h, outcome))
      if (h %in% preds && any(preds %in% comps))
        add("higher_order_overlapping_predictors", outcome, h, sprintf(paste0(
          "'%s' and its own component '%s' cannot both predict '%s': they overlap by construction. ",
          "Use one of them, or unique_effects(units = \"component\") for what the component adds beyond '%s'."),
          h, preds[preds %in% comps][1L], outcome, h))
    }
  }
  # Indirect routes: a directed path between a higher-order state and its own
  # component through other constructs would make the component cause, and be
  # measured into, the same state.
  for (h in names(model$higher_order)) for (comp in model$higher_order[[h]]$components) {
    for (pair in list(c(comp, h), c(h, comp))) {
      direct <- pair[2L] %in% names(structure$effects) &&
        pair[1L] %in% unlist(lapply(names(structure$effects[[pair[2L]]]), .predictor_constructs), use.names = FALSE)
      if (!direct && .structure_reaches(structure, pair[1L], pair[2L]))
        add("higher_order_measurement_path", pair[2L], pair[1L], sprintf(paste0(
          "The structure has a directed path from '%s' to '%s'; a higher-order construct and its own ",
          "component cannot be linked through other constructs, because the component is part of its measurement."),
          pair[1L], pair[2L]))
    }
  }
  out
}

# Whether a directed path leads from one construct to another in the graph.
.structure_reaches <- function(structure, from, to) {
  effects <- structure$effects
  children <- function(node) names(effects)[vapply(names(effects), function(o)
    node %in% unlist(lapply(names(effects[[o]]), .predictor_constructs), use.names = FALSE), logical(1))]
  seen <- character(); frontier <- from
  while (length(frontier)) {
    nxt <- setdiff(unique(unlist(lapply(frontier, children), use.names = FALSE)), seen)
    if (to %in% nxt) return(TRUE)
    seen <- c(seen, nxt); frontier <- nxt
  }
  FALSE
}

.stop_higher_order_structure <- function(model, structure) {
  issues <- .higher_order_structure_issues(model, structure)
  if (nrow(issues)) stop(issues$message[[1L]], call. = FALSE)
  invisible()
}

# Causal estimands may not mix a higher-order state with its own components
# among treatment, outcome, mediators, and adjusters.
.refuse_higher_order_overlap <- function(association, constructs, caller) {
  model <- association$fit$model
  if (is.null(model) || !length(model$higher_order)) return(invisible())
  constructs <- unique(constructs)
  for (h in intersect(constructs, names(model$higher_order))) {
    comps <- intersect(constructs, model$higher_order[[h]]$components)
    if (length(comps))
      stop(sprintf(paste0("%s() cannot combine higher-order construct '%s' with its own component '%s' ",
        "(as treatment, outcome, mediator, or adjuster): they overlap by construction, so no causal ",
        "contrast between them is defined."), caller, h, comps[1L]), call. = FALSE)
  }
  invisible()
}

# ---------------------------------------------------------------------------
# Phase 4: local fit diagnostic (spec "Local fit diagnostic").
#
# The second-order structure implies cor(theta_j, theta_k) = gamma_j gamma_k.
# For each component pair, a saturated correlation is estimated by maximizing
# the pairwise marginal likelihood
#   sum_i log sum_{r,s} L_j(i, r) P_rho(r, s) L_k(i, s)
# over rho, where P_rho is the bivariate standard normal with correlation rho
# discretized on the block's node grid and the item parameters are held at the
# joint estimates (a pseudo-likelihood: the item parameters were fitted under
# the higher-order constraint). The residual is the implied minus the
# saturated correlation. The block has K (K - 1) / 2 correlations and K free
# loadings (one when they are equal), so the residuals carry information only
# when that difference is positive: never for K = 2, and for K = 3 only with
# equal loadings.
#
# A residual is flagged when it is both material (|residual| above the
# threshold) and distinguishable from sampling error: |residual| / se above the
# Bonferroni critical value over the block's pairs at .05. The standard error
# is that of the saturated correlation, from the curvature of the pairwise
# pseudo-likelihood; it ignores the uncertainty of the item parameters and of
# the implied correlation, so it is somewhat small. The threshold alone flagged
# 12 to 22 per cent of correctly specified blocks at n = 200 (validation run
# 47759920143), where sampling error in a correlation is about .07.
.higher_order_local_fit_threshold <- .10

.pairwise_saturated_correlation <- function(lj, lk, nodes) {
  sj <- exp(lj - apply(lj, 1L, max)); sk <- exp(lk - apply(lk, 1L, max))
  grid <- expand.grid(a = nodes, b = nodes)
  objective <- function(rho) {
    logp <- -(grid$a^2 - 2 * rho * grid$a * grid$b + grid$b^2) / (2 * (1 - rho^2))
    P <- matrix(exp(logp - max(logp)), length(nodes)); P <- P / sum(P)
    -sum(log(pmax(rowSums((sj %*% P) * sk), 1e-300)))
  }
  rho <- stats::optimize(objective, c(-.99, .99), tol = 1e-5)$minimum
  h <- min(.01, (.99 - abs(rho)) / 2)
  curvature <- (objective(rho + h) - 2 * objective(rho) + objective(rho - h)) / h^2
  c(rho = rho, se = if (is.finite(curvature) && curvature > 0) 1 / sqrt(curvature) else NA_real_)
}

.higher_order_local_fit <- function(block, data, threshold = .higher_order_local_fit_threshold) {
  f <- block$fitted; comps <- block$components; K <- length(comps)
  Ys <- .block_item_matrices(block, data)
  log_lik <- lapply(seq_len(K), function(j) .component_log_likelihood(f$encoders[[j]], Ys[[j]], f$nodes))
  observed <- lapply(Ys, function(Y) rowSums(!is.na(Y)) > 0L)
  free <- if (isTRUE(f$equal_loadings)) 1L else K
  df <- K * (K - 1L) / 2L - free
  pairs <- utils::combn(K, 2L)
  critical <- stats::qnorm(1 - .05 / (2 * ncol(pairs)))
  rows <- lapply(seq_len(ncol(pairs)), function(p) {
    j <- pairs[1L, p]; k <- pairs[2L, p]; both <- observed[[j]] & observed[[k]]
    saturated <- if (sum(both) >= 10L)
      .pairwise_saturated_correlation(log_lik[[j]][both, , drop = FALSE], log_lik[[k]][both, , drop = FALSE], f$nodes) else
      c(rho = NA_real_, se = NA_real_)
    implied <- f$gamma[[j]] * f$gamma[[k]]
    residual <- implied - saturated[["rho"]]
    z <- residual / saturated[["se"]]
    data.frame(higher_order = block$name, component_a = comps[[j]], component_b = comps[[k]],
      implied_correlation = implied, saturated_correlation = saturated[["rho"]], residual = residual,
      se = saturated[["se"]], z = z, degrees_of_freedom = as.integer(df), informative = df > 0L,
      flagged = df > 0L && is.finite(residual) && abs(residual) > threshold && is.finite(z) && abs(z) > critical,
      stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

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

# Gamma M-step: maximize sum_{q,r} counts[q, r] * log W[q, r](gamma). With
# equal loadings the counts of all components share one gamma.
.higher_order_gamma_mstep <- function(counts, nodes, lower, upper) {
  objective <- function(g) -sum(counts * .higher_order_log_transition(g, nodes))
  stats::optimize(objective, c(lower, upper), tol = 1e-6)$minimum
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
    next_gamma <- if (!is.null(gamma_fixed)) gamma else if (equal_loadings) {
      rep(.higher_order_gamma_mstep(Reduce(`+`, estep$counts), nodes, 0, bound), K)
    } else {
      vapply(seq_len(K), function(j) .higher_order_gamma_mstep(estep$counts[[j]], nodes,
        if (j == 1L) 0 else -bound, bound), numeric(1))
    }
    delta <- max(abs(next_gamma - gamma), vapply(seq_len(K), function(j)
      max(vapply(seq_along(encoders[[j]]), function(i)
        max(abs(.encoder_params(encoders[[j]][[i]]) - .encoder_params(next_encoders[[j]][[i]]))), numeric(1))),
      numeric(1)))
    encoders <- next_encoders; gamma <- next_gamma
    estep <- .higher_order_estep(log_lik_of(encoders), gamma, nodes, prior_weights)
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

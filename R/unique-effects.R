# Unique effects of items beyond their construct (CSEM-29).
#
# Design: outline/internal_docs/superpowers/specs/2026-12-06-csem29-unique-effects-design.md
# (accepted D1-D5, Relay decision 008).
#
# Key result. If Y = beta X + gamma'Z + e with e independent of the items, then
# E[Y | items] = beta E[X | items] + gamma' E[Z | items]. The locked score of X
# is the out-of-fold EAP from all of X's items, so in Y ~ Xhat + Zhat + r_j the
# population coefficient of any item function r_j is zero under the null "Y
# depends on X's items only through X". No reliability correction is needed for
# the null test. r_j is item j's leave-one-item-out predictive residual under the
# fitted measurement model (D1), with out-of-fold item parameters (D2: the
# measurement encoders are refitted on fit$folds).

# Provisional; calibrated by the phase 4 simulations. Under local independence
# the statistic is near zero (|r| <= .05 at n = 1500); two correlated factors
# (r = .3 to .6) give .10 to .35 within factors.
.unique_multidimensionality_threshold <- .15

# Expected item response at each node: E[y | theta_r].
.item_expected_by_node <- function(encoder, nodes) {
  if (identical(encoder$type, "continuous")) return(encoder$intercept + encoder$slope * nodes)
  drop(.ordinal_probability(encoder$a, encoder$tau, nodes, encoder$k) %*% seq_len(encoder$k))
}

# Per-item log-likelihood matrices (respondent by node); zero where missing.
.item_log_likelihoods <- function(encoders, Y, nodes) {
  lapply(seq_along(encoders), function(j)
    .component_log_likelihood(encoders[j], Y[, j, drop = FALSE], nodes))
}

# Leave-one-item-out predictive residuals for the rows of Y under one fitted
# encoder: y_ij - E[y_ij | y_i,-j]. Unstandardized; NA where y_ij is missing.
.loo_predictive_residuals <- function(encoder, Y) {
  nodes <- encoder$nodes
  item_ll <- .item_log_likelihoods(encoder$encoders, Y, nodes)
  total <- Reduce(`+`, item_ll) + matrix(log(encoder$prior_weights), nrow(Y), length(nodes), byrow = TRUE)
  out <- matrix(NA_real_, nrow(Y), ncol(Y), dimnames = list(NULL, colnames(Y)))
  for (j in seq_len(ncol(Y))) {
    log_post <- total - item_ll[[j]]
    log_post <- log_post - apply(log_post, 1L, max)
    post <- exp(log_post); post <- post / rowSums(post)
    expected <- drop(post %*% .item_expected_by_node(encoder$encoders[[j]], nodes))
    out[, j] <- Y[, j] - expected
  }
  out
}

# Local-dependence statistic for each item pair (j, k): leave-two-out
# residuals e_j = y_j - E[y_j | y_-jk] and e_k likewise share the posterior
# uncertainty about theta, so their raw correlation is positive even under
# local independence. Subtracting the model-implied posterior covariance
# Cov(E[y_j | theta], E[y_k | theta] | y_-jk) removes that part. Returns the
# per-pair sums needed to pool folds: excess cross-products and squared
# residuals.
.pair_dependence_sums <- function(encoder, Y) {
  nodes <- encoder$nodes; J <- ncol(Y)
  item_ll <- .item_log_likelihoods(encoder$encoders, Y, nodes)
  total <- Reduce(`+`, item_ll) + matrix(log(encoder$prior_weights), nrow(Y), length(nodes), byrow = TRUE)
  m <- lapply(encoder$encoders, .item_expected_by_node, nodes = nodes)
  cross <- matrix(0, J, J); sq_a <- matrix(0, J, J); sq_b <- matrix(0, J, J); count <- matrix(0, J, J)
  for (j in seq_len(J - 1L)) for (k in (j + 1L):J) {
    log_post <- total - item_ll[[j]] - item_ll[[k]]
    log_post <- log_post - apply(log_post, 1L, max)
    post <- exp(log_post); post <- post / rowSums(post)
    mj <- drop(post %*% m[[j]]); mk <- drop(post %*% m[[k]])
    implied <- drop(post %*% (m[[j]] * m[[k]])) - mj * mk
    ej <- Y[, j] - mj; ek <- Y[, k] - mk; ok <- is.finite(ej) & is.finite(ek)
    cross[j, k] <- sum(ej[ok] * ek[ok] - implied[ok])
    sq_a[j, k] <- sum(ej[ok]^2); sq_b[j, k] <- sum(ek[ok]^2); count[j, k] <- sum(ok)
  }
  list(cross = cross, sq_a = sq_a, sq_b = sq_b, count = count)
}

# Out-of-fold leave-one-item-out residuals for one first-order construct,
# refitting its encoder on each measurement training fold (D2). Residuals are
# standardized within each held-out fold.
.construct_loo_residuals <- function(fit, construct) {
  spec <- fit$model$constructs[[construct]]
  data <- fit$data; fold <- fit$folds
  settings <- fit$fit_settings
  iterations <- if (is.null(settings$iterations)) 6L else settings$iterations
  tolerance <- if (is.null(settings$tolerance)) 1e-3 else settings$tolerance
  nodes <- if (is.null(settings$quadrature)) seq(-4, 4, length.out = 31L) else settings$quadrature
  category_levels <- Map(function(x, scale, key) .prepare_item(x, scale, key)$levels,
    data[spec$indicators], spec$scales, spec$keys)
  out <- matrix(NA_real_, nrow(data), length(spec$indicators), dimnames = list(NULL, spec$indicators))
  J <- length(spec$indicators); sums <- list(cross = matrix(0, J, J), sq_a = matrix(0, J, J), sq_b = matrix(0, J, J))
  for (k in sort(unique(fold))) {
    train <- data[fold != k, spec$indicators, drop = FALSE]
    test <- data[fold == k, spec$indicators, drop = FALSE]
    enc <- suppressWarnings(.fit_encoder(train, spec, iterations, category_levels, tolerance, nodes))
    Y <- do.call(cbind, Map(.prepare_for_encoder, test, enc$scales, enc$keys, enc$levels))
    if (is.null(dim(Y))) Y <- matrix(Y, ncol = length(spec$indicators))
    colnames(Y) <- spec$indicators
    r <- .loo_predictive_residuals(enc, Y)
    pair <- .pair_dependence_sums(enc, Y)
    for (nm in names(sums)) sums[[nm]] <- sums[[nm]] + pair[[nm]]
    out[fold == k, ] <- apply(r, 2L, function(x) {
      s <- stats::sd(x, na.rm = TRUE)
      if (is.finite(s) && s > 0) (x - mean(x, na.rm = TRUE)) / s else x * NA_real_
    })
  }
  dependence <- sums$cross / sqrt(sums$sq_a * sums$sq_b)
  dependence[lower.tri(dependence)] <- t(dependence)[lower.tri(dependence)]
  diag(dependence) <- NA_real_
  dimnames(dependence) <- list(spec$indicators, spec$indicators)
  attr(out, "dependence") <- dependence
  out
}

# Why a construct's items cannot be assessed against an outcome; NULL if they can.
.unique_item_ineligibility <- function(association, outcome, construct) {
  fit <- association$fit; model <- fit$model
  family <- .structural_family(association$response_families[[outcome]])
  if (family$family != "gaussian") return("categorical structural outcome (the conditional-expectation argument needs a linear Gaussian equation)")
  shapes <- association$full_models[[outcome]]$shapes
  if (any(vapply(names(shapes), .is_interaction, logical(1))))
    return("the outcome equation contains an interaction term")
  if (any(unlist(shapes) != "linear"))
    return(sprintf("the outcome equation has a nonlinear selected shape (%s); refit with fixed_shapes = linear",
      paste(sprintf("%s: %s", names(shapes)[unlist(shapes) != "linear"], unlist(shapes)[unlist(shapes) != "linear"]), collapse = ", ")))
  if (!is.null(model$higher_order) && !is.null(.higher_order_block(model, construct)))
    return("higher-order block constructs are handled at the component level (planned)")
  spec <- model$constructs[[construct]]
  if (isTRUE(spec$manifest)) return("manifest covariate (no items)")
  if (length(spec$indicators) < 3L) return("fewer than three items")
  NULL
}

.hc3_coefficient <- function(X, y, column) {
  fit <- stats::lm.fit(X, y)
  if (fit$rank < ncol(X)) return(c(estimate = NA_real_, se = NA_real_))
  XtX_inv <- chol2inv(qr.R(fit$qr))[order(fit$qr$pivot), order(fit$qr$pivot)]
  h <- rowSums((X %*% XtX_inv) * X)
  e <- fit$residuals / (1 - pmin(h, .9999))
  V <- XtX_inv %*% crossprod(X * e) %*% XtX_inv
  c(estimate = unname(fit$coefficients[[column]]), se = sqrt(V[column, column]))
}

.heldout_delta_r2 <- function(base, augmented, y, fold_sets) {
  vy <- stats::var(y)
  values <- unlist(lapply(fold_sets, function(folds) vapply(sort(unique(folds)), function(k) {
    train <- folds != k; test <- !train
    mse <- function(X) {
      b <- stats::lm.fit(X[train, , drop = FALSE], y[train])$coefficients; b[is.na(b)] <- 0
      mean((y[test] - X[test, , drop = FALSE] %*% b)^2)
    }
    (mse(base) - mse(augmented)) / vy
  }, numeric(1))))
  c(mean = mean(values), se = if (length(values) > 1L) stats::sd(values) / sqrt(length(values)) else NA_real_)
}

.unique_bootstrap <- function(X, y, column, replicates, seed, groups = NULL, level = .95) {
  set.seed(seed)
  units <- if (is.null(groups)) seq_len(nrow(X)) else unique(groups)
  draws <- vapply(seq_len(replicates), function(b) {
    pick <- sample(units, length(units), replace = TRUE)
    rows <- if (is.null(groups)) pick else unlist(lapply(pick, function(u) which(groups == u)), use.names = FALSE)
    fit <- stats::lm.fit(X[rows, , drop = FALSE], y[rows])
    if (fit$rank < ncol(X)) NA_real_ else unname(fit$coefficients[[column]])
  }, numeric(1))
  draws <- draws[is.finite(draws)]
  ci <- if (length(draws)) stats::quantile(draws, c((1 - level) / 2, (1 + level) / 2), names = FALSE) else c(NA_real_, NA_real_)
  list(ci = ci, p = .bootstrap_percentile_p(draws), se = if (length(draws) > 1L) stats::sd(draws) else NA_real_)
}

.unique_unavailable_row <- function(outcome, construct, unit, reason) {
  data.frame(outcome = outcome, construct = construct, unit = unit, level = "item",
    coefficient = NA_real_, se = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
    p_value = NA_real_, p_holm = NA_real_, delta_r2_heldout = NA_real_, delta_r2_se = NA_real_,
    residual_dependence_max = NA_real_, multidimensionality_flag = NA, n_used = NA_integer_,
    inference = NA_character_, status = "unavailable", reason = reason, stringsAsFactors = FALSE)
}

#' Estimate the unique effects of items beyond their construct
#'
#' For each item of a construct that linearly predicts a Gaussian outcome in an
#' association, tests whether the item predicts the outcome beyond the
#' construct. The item enters as its leave-one-item-out predictive residual:
#' the observed response minus the response the fitted measurement model
#' expects from the construct's other items, computed with item parameters
#' estimated out of fold. The residual is added to the outcome's equation
#' alongside the locked construct scores.
#'
#' The test of a zero unique effect does not need a measurement-error
#' correction. A locked score is the posterior mean of the construct given
#' all of its items, so when the outcome depends on the items only through the
#' construct, no function of the items, including the residual, improves on
#' it. Regressing the outcome on a sum score, or on a score that excludes the
#' item, together with the raw item does not have this property and finds
#' spurious unique effects whenever item loadings differ.
#'
#' The coefficient describes the residual, which mixes the item's specific
#' content with its random error. With one measurement occasion the two cannot
#' be separated, so the coefficient is a lower bound on any association of the
#' item's specific content with the outcome, not a disattenuated effect. A large
#' unique effect together with a large residual correlation between the item
#' and another item of the construct (`multidimensionality_flag`) more likely
#' indicates a second dimension than item-specific content. Results are
#' associational.
#'
#' @param association A `cssem_association` from [associate()], fitted from a
#'   [fit_states()] object made with `retain_data = TRUE`.
#' @param outcome Optional outcome names; defaults to every Gaussian outcome.
#' @param construct Optional construct names; defaults to every construct
#'   predicting the chosen outcomes.
#' @param bootstrap Respondent (or cluster) bootstrap replicates for the
#'   interval and p-value. `0` (default) uses the HC3 sandwich standard error
#'   and a normal interval.
#' @param level Interval coverage.
#' @param seed Seed for the bootstrap and the held-out fold repeats; defaults
#'   to the association's seed.
#' @return A `cssem_unique_effects` data frame with one row per outcome,
#'   construct, and item: the standardized `coefficient` on the residual (per
#'   standard deviation of the residual, outcome standardized), `se`, interval,
#'   `p_value`, `p_holm` (Holm-adjusted within outcome and construct),
#'   `delta_r2_heldout` (mean drop in held-out mean squared error from adding the
#'   residual, as a share of outcome variance, over the association's repeated
#'   structural folds) with `delta_r2_se`, `residual_dependence_max` and
#'   `multidimensionality_flag` (the largest absolute local-dependence
#'   correlation with another item of the construct, flagged at .15 or more
#'   (provisional):
#'   the out-of-fold correlation of leave-two-out residuals net of the
#'   covariance the measurement model implies for that pair, so near zero under
#'   local independence), `n_used`, and `status`/`reason`.
#'   Ineligible combinations have `status = "unavailable"` and a reason: a
#'   categorical outcome, a nonlinear or interaction term in the equation, a
#'   higher-order block construct, a manifest covariate, or fewer than three
#'   items.
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 300
#' trust <- stats::rnorm(n)
#' item <- function(x) cut(.7 * x + stats::rnorm(n, sd = .7),
#'   c(-Inf, -1, 0, 1, Inf), labels = FALSE)
#' data <- data.frame(t1 = item(trust), t2 = item(trust), t3 = item(trust),
#'   t4 = item(trust))
#' loyalty <- .5 * trust + stats::rnorm(n)
#' data[paste0("l", 1:3)] <- lapply(1:3, function(j) item(loyalty))
#' model <- specify_measurement(Trust = ordinal("t1", "t2", "t3", "t4"),
#'   Loyalty = ordinal("l1", "l2", "l3"), folds = 2)
#' fit <- fit_states(model, data, iterations = 4, retain_data = TRUE)
#' association <- associate(fit, specify_structure(Loyalty ~ Trust),
#'   structural_repeats = 1, fixed_shapes = list(Loyalty = c(Trust = "linear")))
#' unique_effects(association)
#' }
#' @export
unique_effects <- function(association, outcome = NULL, construct = NULL, bootstrap = 0L,
                           level = .95, seed = NULL) {
  if (!inherits(association, "cssem_association")) stop("association must be a cssem_association.", call. = FALSE)
  if (!is.null(association$constraints) && isTRUE(association$constraints$active))
    stop("unique_effects() does not support constrained associations.", call. = FALSE)
  fit <- association$fit
  if (is.null(fit$data)) stop("Item-level unique effects need the item rows; refit with fit_states(retain_data = TRUE).", call. = FALSE)
  bootstrap <- as.integer(bootstrap)
  if (is.na(bootstrap) || bootstrap < 0L) stop("bootstrap must be a non-negative integer.", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1) stop("level must be between zero and one.", call. = FALSE)
  seed <- if (is.null(seed)) { s <- association$association_settings$seed; if (is.null(s)) 1L else s } else seed
  .preserve_seed()
  outcomes <- names(association$structure$effects)
  if (!is.null(outcome)) {
    unknown <- setdiff(outcome, outcomes)
    if (length(unknown)) stop(sprintf("Unknown structural outcome(s): %s.", paste(unknown, collapse = ", ")), call. = FALSE)
    outcomes <- outcome
  }
  scores <- association$scores
  rows_in_fit <- match(association$row_ids, if (is.null(fit$row_ids)) seq_len(nrow(fit$locked_scores)) else fit$row_ids)
  groups <- if (!is.null(fit$cluster_ids) && length(fit$cluster_ids) == nrow(fit$locked_scores)) fit$cluster_ids[rows_in_fit] else NULL
  folds <- if (length(association$folds) == nrow(scores)) association$folds else fit$folds[rows_in_fit]
  repeats <- if (is.null(association$structural_repeats)) 1L else association$structural_repeats
  residual_cache <- list()
  out <- list()
  for (y_name in outcomes) {
    predictors <- names(association$structure$effects[[y_name]])
    focal <- unique(unlist(lapply(predictors, .predictor_constructs), use.names = FALSE))
    if (!is.null(construct)) focal <- intersect(focal, construct)
    for (x_name in focal) {
      units <- if (isTRUE(fit$model$constructs[[x_name]]$manifest) || is.null(fit$model$constructs[[x_name]]))
        x_name else fit$model$constructs[[x_name]]$indicators
      reason <- .unique_item_ineligibility(association, y_name, x_name)
      if (!is.null(reason)) {
        out[[length(out) + 1L]] <- do.call(rbind, lapply(units, function(u) .unique_unavailable_row(y_name, x_name, u, reason)))
        next
      }
      if (is.null(residual_cache[[x_name]])) residual_cache[[x_name]] <- .construct_loo_residuals(fit, x_name)
      rc <- attr(residual_cache[[x_name]], "dependence")
      residuals <- residual_cache[[x_name]][rows_in_fit, , drop = FALSE]
      y <- as.numeric(scale(scores[[y_name]]))
      base_terms <- as.matrix(scores[, predictors, drop = FALSE])
      rows <- lapply(seq_along(units), function(j) {
        r <- residuals[, j]; keep <- is.finite(r) & is.finite(y) & apply(is.finite(base_terms), 1L, all)
        base <- cbind(1, base_terms[keep, , drop = FALSE]); augmented <- cbind(base, r[keep])
        column <- ncol(augmented)
        if (sum(keep) < ncol(augmented) + 10L)
          return(.unique_unavailable_row(y_name, x_name, units[[j]], "too few complete rows"))
        if (bootstrap > 0L) {
          boot <- .unique_bootstrap(augmented, y[keep], column, bootstrap, seed + j,
            if (is.null(groups)) NULL else groups[keep], level)
          est <- stats::lm.fit(augmented, y[keep])$coefficients[[column]]
          se <- boot$se; ci <- boot$ci; p <- boot$p; inference <- "bootstrap_percentile"
        } else {
          hc <- .hc3_coefficient(augmented, y[keep], column)
          est <- hc[["estimate"]]; se <- hc[["se"]]
          z <- stats::qnorm((1 + level) / 2)
          ci <- c(est - z * se, est + z * se); p <- 2 * stats::pnorm(-abs(est / se)); inference <- "hc3"
        }
        fold_sets <- .structural_fold_sets(folds[keep], repeats, seed, groups = if (is.null(groups)) NULL else groups[keep])
        dr2 <- .heldout_delta_r2(base, augmented, y[keep], fold_sets)
        dependence <- suppressWarnings(max(abs(rc[j, ]), na.rm = TRUE))
        data.frame(outcome = y_name, construct = x_name, unit = units[[j]], level = "item",
          coefficient = unname(est), se = unname(se), ci_low = ci[[1L]], ci_high = ci[[2L]],
          p_value = unname(p), p_holm = NA_real_, delta_r2_heldout = dr2[["mean"]], delta_r2_se = dr2[["se"]],
          residual_dependence_max = if (is.finite(dependence)) dependence else NA_real_,
          multidimensionality_flag = is.finite(dependence) && dependence >= .unique_multidimensionality_threshold,
          n_used = sum(keep), inference = inference, status = "available", reason = NA_character_,
          stringsAsFactors = FALSE)
      })
      block <- do.call(rbind, rows)
      ok <- block$status == "available" & is.finite(block$p_value)
      block$p_holm[ok] <- stats::p.adjust(block$p_value[ok], "holm")
      out[[length(out) + 1L]] <- block
    }
  }
  result <- if (length(out)) do.call(rbind, out) else .unique_unavailable_row(character(), character(), character(), character())
  rownames(result) <- NULL
  structure(result, class = c("cssem_unique_effects", "data.frame"),
    level_ci = level, bootstrap = bootstrap)
}

#' @export
print.cssem_unique_effects <- function(x, digits = 3L, ...) {
  cat("CS-SEM unique effects of items beyond their construct\n")
  df <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  if (!nrow(df)) { cat("(no rows)\n"); return(invisible(x)) }
  shown <- df[, c("outcome", "construct", "unit", "coefficient", "ci_low", "ci_high", "p_holm",
    "delta_r2_heldout", "multidimensionality_flag", "status")]
  print(shown, digits = digits, row.names = FALSE)
  if (any(df$status == "unavailable")) {
    reasons <- unique(df[df$status == "unavailable", c("construct", "reason")])
    cat("\nUnavailable:\n"); for (i in seq_len(nrow(reasons))) cat(sprintf("  %s: %s\n", reasons$construct[[i]], reasons$reason[[i]]))
  }
  cat("\nCoefficients are per SD of the item's leave-one-item-out residual (outcome standardized).",
    "They mix specific content with random error, so they are lower bounds, not disattenuated effects.",
    "A flagged item (local-dependence correlation >= .15 with another item) may indicate a second dimension.",
    "Results are associational.\n", sep = "\n")
  invisible(x)
}

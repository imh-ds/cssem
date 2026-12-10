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

# Why an outcome equation cannot carry unique effects; NULL if it can. Every
# term must be a linear main effect of a Gaussian outcome: the
# conditional-expectation argument needs the equation to be correctly specified.
.unique_equation_ineligibility <- function(association, outcome) {
  family <- .structural_family(association$response_families[[outcome]])
  if (family$family != "gaussian") return("categorical structural outcome (the conditional-expectation argument needs a linear Gaussian equation)")
  shapes <- association$full_models[[outcome]]$shapes
  if (any(vapply(names(shapes), .is_interaction, logical(1))))
    return("the outcome equation contains an interaction term")
  if (any(unlist(shapes) != "linear"))
    return(sprintf("the outcome equation has a nonlinear selected shape (%s); refit with fixed_shapes = linear",
      paste(sprintf("%s: %s", names(shapes)[unlist(shapes) != "linear"], unlist(shapes)[unlist(shapes) != "linear"]), collapse = ", ")))
  NULL
}

# Why a construct's items cannot be assessed against an outcome; NULL if they can.
.unique_item_ineligibility <- function(association, outcome, construct) {
  reason <- .unique_equation_ineligibility(association, outcome)
  if (!is.null(reason)) return(reason)
  model <- association$fit$model
  if (!is.null(model$higher_order) && !is.null(.higher_order_block(model, construct)))
    return("item level is not available for higher-order blocks; use units = \"component\" for the components of a higher-order construct")
  spec <- model$constructs[[construct]]
  if (isTRUE(spec$manifest)) return("manifest covariate (no items)")
  if (length(spec$indicators) < 3L) return("fewer than three items")
  if (is.null(association$fit$data)) return("the fit has no item rows; refit with fit_states(retain_data = TRUE)")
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

.hc3_vcov <- function(X, y) {
  fit <- stats::lm.fit(X, y)
  if (fit$rank < ncol(X)) return(NULL)
  XtX_inv <- chol2inv(qr.R(fit$qr))[order(fit$qr$pivot), order(fit$qr$pivot)]
  h <- rowSums((X %*% XtX_inv) * X)
  e <- fit$residuals / (1 - pmin(h, .9999))
  list(coefficients = fit$coefficients, vcov = XtX_inv %*% crossprod(X * e) %*% XtX_inv)
}

# Omnibus test that the block adds nothing beyond the construct. A block of J
# units plus the construct score has J + 1 terms but only J dimensions of item
# (or component) information, so the units' effects are jointly identified only
# up to one constraint: the test uses J - 1 of them (all but the last) and has
# J - 1 degrees of freedom. HC3 Wald statistic; held-out increment of the same
# model. The asymptotic chi-square reference over-rejected at n = 300 (about
# .066 at alpha .05 in the CSEM-29 validation run), so the p-value is a
# restricted wild bootstrap (Rademacher draws on the null-model residuals),
# the standard small-sample reference for heteroskedasticity-robust Wald tests.
.unique_omnibus_draws <- 399L

.hc3_wald <- function(X, y, index) {
  hc <- .hc3_vcov(X, y)
  if (is.null(hc)) return(NA_real_)
  b <- hc$coefficients[index]; V <- hc$vcov[index, index, drop = FALSE]
  tryCatch(drop(t(b) %*% solve(V, b)), error = function(e) NA_real_)
}

.unique_omnibus <- function(y, base_terms, R, folds, groups, repeats, seed, draws = .unique_omnibus_draws) {
  R <- R[, -ncol(R), drop = FALSE]
  if (!ncol(R)) return(NULL)
  keep <- is.finite(y) & apply(is.finite(base_terms), 1L, all) & apply(is.finite(R), 1L, all)
  base <- cbind(1, base_terms[keep, , drop = FALSE]); augmented <- cbind(base, R[keep, , drop = FALSE])
  if (sum(keep) < ncol(augmented) + 10L) return(NULL)
  if (is.null(.hc3_vcov(augmented, y[keep]))) return(NULL)
  index <- (ncol(base) + 1L):ncol(augmented)
  statistic <- .hc3_wald(augmented, y[keep], index)
  g <- if (is.null(groups)) NULL else groups[keep]
  p_boot <- NA_real_
  if (is.finite(statistic)) {
    null_fit <- stats::lm.fit(base, y[keep])
    fitted0 <- y[keep] - null_fit$residuals; e0 <- null_fit$residuals
    # Draws are shared within a cluster so the reference respects the
    # clustering the folds already respect.
    unit <- if (is.null(g)) seq_along(e0) else match(g, unique(g))
    set.seed(seed + 7919L)
    sims <- vapply(seq_len(draws), function(d) {
      v <- sample(c(-1, 1), max(unit), replace = TRUE)[unit]
      .hc3_wald(augmented, fitted0 + e0 * v, index)
    }, numeric(1))
    sims <- sims[is.finite(sims)]
    if (length(sims)) p_boot <- (1 + sum(sims >= statistic)) / (length(sims) + 1)
  }
  dr2 <- .heldout_delta_r2(base, augmented, y[keep], .structural_fold_sets(folds[keep], repeats, seed, groups = g))
  list(statistic = statistic, df = length(index), p = p_boot,
    p_asymptotic = if (is.finite(statistic)) stats::pchisq(statistic, length(index), lower.tail = FALSE) else NA_real_,
    draws = draws, delta_r2 = dr2, n = sum(keep))
}

.unique_omnibus_row <- function(outcome, construct, level, o) {
  row <- .unique_unavailable_row(outcome, construct, "(omnibus)", NA_character_, level)
  row$status <- "available"; row$p_value <- o$p; row$p_holm <- o$p
  row$delta_r2_heldout <- o$delta_r2[["mean"]]; row$delta_r2_se <- o$delta_r2[["se"]]
  row$n_used <- o$n; row$inference <- sprintf("hc3_wald_df%d_wild_bootstrap_%d", o$df, o$draws)
  row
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

.unique_unavailable_row <- function(outcome, construct, unit, reason, level = "item") {
  data.frame(outcome = outcome, construct = construct, unit = unit, level = rep(level, length(unit)),
    coefficient = NA_real_, se = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
    p_value = NA_real_, p_holm = NA_real_, delta_r2_heldout = NA_real_, delta_r2_se = NA_real_,
    latent_estimate = NA_real_, latent_ci_low = NA_real_, latent_ci_high = NA_real_, unit_reliability = NA_real_,
    residual_dependence_max = NA_real_, multidimensionality_flag = NA, n_used = rep(NA_integer_, length(unit)),
    inference = NA_character_, status = "unavailable", reason = reason, stringsAsFactors = FALSE)
}

# Fit y ~ base + r: the coefficient on r with its interval and p-value, and the
# held-out increment. Returns NULL when there are too few complete rows.
.unique_estimate <- function(y, base_terms, r, folds, groups, repeats, bootstrap, seed, level) {
  keep <- is.finite(r) & is.finite(y) & apply(is.finite(base_terms), 1L, all)
  base <- cbind(1, base_terms[keep, , drop = FALSE]); augmented <- cbind(base, r[keep])
  column <- ncol(augmented)
  if (sum(keep) < ncol(augmented) + 10L) return(NULL)
  g <- if (is.null(groups)) NULL else groups[keep]
  if (bootstrap > 0L) {
    boot <- .unique_bootstrap(augmented, y[keep], column, bootstrap, seed, g, level)
    est <- stats::lm.fit(augmented, y[keep])$coefficients[[column]]
    se <- boot$se; ci <- boot$ci; p <- boot$p; inference <- "bootstrap_percentile"
  } else {
    hc <- .hc3_coefficient(augmented, y[keep], column)
    est <- hc[["estimate"]]; se <- hc[["se"]]
    z <- stats::qnorm((1 + level) / 2)
    ci <- c(est - z * se, est + z * se); p <- 2 * stats::pnorm(-abs(est / se)); inference <- "hc3"
  }
  dr2 <- .heldout_delta_r2(base, augmented, y[keep], .structural_fold_sets(folds[keep], repeats, seed, groups = g))
  list(estimate = unname(est), se = unname(se), ci = ci, p = unname(p), inference = inference,
    delta_r2 = dr2, n = sum(keep))
}

.unique_available_row <- function(outcome, construct, unit, level, e) {
  data.frame(outcome = outcome, construct = construct, unit = unit, level = level,
    coefficient = e$estimate, se = e$se, ci_low = e$ci[[1L]], ci_high = e$ci[[2L]],
    p_value = e$p, p_holm = NA_real_, delta_r2_heldout = e$delta_r2[["mean"]], delta_r2_se = e$delta_r2[["se"]],
    latent_estimate = NA_real_, latent_ci_low = NA_real_, latent_ci_high = NA_real_, unit_reliability = NA_real_,
    residual_dependence_max = NA_real_, multidimensionality_flag = NA, n_used = e$n,
    inference = e$inference, status = "available", reason = NA_character_, stringsAsFactors = FALSE)
}

.holm_within <- function(block) {
  ok <- block$status == "available" & is.finite(block$p_value)
  block$p_holm[ok] <- stats::p.adjust(block$p_value[ok], "holm")
  block
}

# Raw-scale (latent-unit) out-of-fold scores for the association's rows.
.raw_locked <- function(fit, rows, construct) {
  fit$locked_scores[[construct]][rows] * fit$score_scale[[construct]] + fit$score_center[[construct]]
}

# Component-level unique effects of a higher-order construct h for one outcome.
# The specific factor u_k = (theta_k - gamma_k eta) / sqrt(1 - gamma_k^2) is
# estimated by its posterior mean, (E[theta_k | items] - gamma_k E[eta | items])
# / sqrt(1 - gamma_k^2), from the out-of-fold joint posterior means. Hhat and
# uhat_k are posterior means under the same joint posterior, so their
# measurement errors are orthogonal to both scores (Berkson form): regressing
# the raw outcome score on raw Hhat and uhat_k needs no errors-in-variables
# correction for the predictors (a diagonal classical correction would be wrong,
# because the two errors are correlated). The raw outcome score is shrunk by
# its reliability, so the latent coefficient is the raw coefficient divided by
# the outcome reliability. Other constructs in the equation are scored from
# their own items only; with them correlated with the block, this is an
# approximation the validation covers.
.unique_component_rows <- function(association, y_name, h, predictors, rows_in_fit, folds, groups,
                                   repeats, bootstrap, seed, level) {
  fit <- association$fit
  comps <- fit$model$higher_order[[h]]$components
  reason <- .unique_equation_ineligibility(association, y_name)
  if (is.null(fit$higher_order_diagnostics)) reason <- "the fit has no higher-order diagnostics"
  if (!is.null(reason)) return(.unique_unavailable_row(y_name, h, comps, reason, "component"))
  diagnostics <- fit$higher_order_diagnostics[fit$higher_order_diagnostics$higher_order == h, , drop = FALSE]
  y_raw <- .raw_locked(fit, rows_in_fit, y_name)
  base_raw <- vapply(predictors, function(p) .raw_locked(fit, rows_in_fit, p), numeric(length(rows_in_fit)))
  if (is.null(dim(base_raw))) base_raw <- matrix(base_raw, ncol = length(predictors))
  h_raw <- .raw_locked(fit, rows_in_fit, h)
  outcome_reliability <- unname(fit$reliability[[y_name]])
  # A gated equation's rows have their own score variance, so the reliability is
  # re-derived on them from the error variance, as associate() does.
  eq <- .equation_rows_of(association, y_name)
  if (!all(eq)) {
    e <- association$score_error_variance[[y_name]]
    v <- stats::var(association$scores[[y_name]][eq], na.rm = TRUE)
    if (is.finite(v) && v > 0 && length(e) && is.finite(e)) outcome_reliability <- 1 - e / v
  }
  sd_y <- stats::sd(y_raw, na.rm = TRUE)
  U <- vapply(seq_along(comps), function(k) {
    gamma <- diagnostics$loading[diagnostics$component == comps[[k]]]
    (.raw_locked(fit, rows_in_fit, comps[[k]]) - gamma * h_raw) / sqrt(1 - gamma^2)
  }, numeric(length(rows_in_fit)))
  if (is.null(dim(U))) U <- matrix(U, ncol = length(comps))
  block <- do.call(rbind, lapply(seq_along(comps), function(k) {
    u <- U[, k]
    e <- .unique_estimate(y_raw, base_raw, u, folds, groups, repeats, bootstrap, seed + k, level)
    if (is.null(e)) return(.unique_unavailable_row(y_name, h, comps[[k]], "too few complete rows", "component"))
    sd_u <- stats::sd(u, na.rm = TRUE)
    latent <- if (is.finite(outcome_reliability) && outcome_reliability > 0)
      c(e$estimate, e$ci) / outcome_reliability else rep(NA_real_, 3L)
    # Report the observed-scale coefficient per SD of uhat with the outcome
    # standardized, matching the item rows; the held-out increment was computed
    # on the raw outcome, so rescale it to a share of standardized variance (it
    # is already a share of Var(y)).
    standardized <- e; scale_factor <- sd_u / sd_y
    standardized$estimate <- e$estimate * scale_factor; standardized$se <- e$se * scale_factor
    standardized$ci <- e$ci * scale_factor
    row <- .unique_available_row(y_name, h, comps[[k]], "component", standardized)
    row$latent_estimate <- latent[[1L]]; row$latent_ci_low <- latent[[2L]]; row$latent_ci_high <- latent[[3L]]
    row$unit_reliability <- stats::var(u, na.rm = TRUE)
    row
  }))
  block <- .holm_within(block)
  omnibus <- .unique_omnibus(y_raw, base_raw, U, folds, groups, repeats, seed)
  if (!is.null(omnibus)) block <- rbind(.unique_omnibus_row(y_name, h, "component", omnibus), block)
  block
}

#' Estimate the unique effects of items and components beyond their construct
#'
#' For a construct that linearly predicts a Gaussian outcome in an association,
#' tests whether each of its items predicts the outcome beyond the construct
#' (`units = "item"`) and, for a [higher_order()] construct, whether each
#' first-order component does (`units = "component"`).
#'
#' **Items.** An item enters as its leave-one-item-out predictive residual: the
#' observed response minus the response the fitted measurement model expects
#' from the construct's other items, computed with item parameters estimated
#' out of fold. The residual is added to the outcome's equation alongside the
#' locked construct scores.
#'
#' The test of a zero unique effect does not need a measurement-error
#' correction. A locked score is the posterior mean of the construct given
#' all of its items, so when the outcome depends on the items only through the
#' construct, no function of the items, including the residual, improves on
#' it. Regressing the outcome on a sum score, or on a score that excludes the
#' item, together with the raw item does not have this property and finds
#' spurious unique effects whenever item loadings differ.
#'
#' The item coefficient describes the residual, which mixes the item's
#' specific content with its random error. With one measurement occasion the
#' two cannot be separated, so the coefficient is a lower bound on any
#' association of the item's specific content with the outcome, not a
#' disattenuated effect. A large unique effect together with local dependence
#' between the item and another item of the construct
#' (`multidimensionality_flag`) more likely indicates a second dimension than
#' item-specific content.
#'
#' **Components.** A component's specific factor, the part of the component
#' not explained by the higher-order state, enters through its out-of-fold
#' posterior mean from the joint higher-order model. Because the higher-order
#' score and the specific-factor score are posterior means from the same
#' model, the regression on them needs no measurement-error correction for the
#' predictors, and `latent_estimate` (the raw coefficient divided by the
#' outcome's reliability) estimates the effect of the latent specific factor on
#' the latent outcome, both standardized. Its interval treats the outcome
#' reliability as fixed. Other constructs in the equation are scored from their
#' own items, so with them correlated with the higher-order block the latent
#' estimate is approximate. Component-level effects do not need item rows.
#'
#' **Which unit, and the omnibus row.** A construct score plus one term per
#' unit (item residual or specific factor) has one more term than the block has
#' dimensions of information, so the units' effects are not jointly identified.
#' Each unit's row is estimated one at a time, as if the other units had no
#' unique effect. Each is a valid test of the null that the outcome depends on
#' the block only through the construct, but when one unit has a real effect
#' its siblings show smaller, opposite-signed estimates. These are an artifact
#' of the identification, not effects of their own. The first row of each
#' block, unit `"(omnibus)"`, is the identified question: an HC3 Wald test
#' that the block adds anything beyond the construct (degrees of freedom one
#' fewer than the units), with its held-out increment. Its p-value comes from
#' a restricted wild bootstrap (399 Rademacher draws on the residuals of the
#' model without the block, shared within clusters); the chi-square reference
#' rejected too often at n = 300. Read the per-unit rows
#' as locating the effect under the assumption that one unit carries it.
#'
#' Results are associational.
#'
#' @param association A `cssem_association` from [associate()]. Item-level
#'   effects need a [fit_states()] object made with `retain_data = TRUE`.
#' @param outcome Optional outcome names; defaults to every outcome.
#' @param construct Optional construct names; defaults to every construct
#'   predicting the chosen outcomes.
#' @param units `"item"`, `"component"`, or both (the default).
#' @param bootstrap Respondent (or cluster) bootstrap replicates for the
#'   interval and p-value. `0` (default) uses the HC3 sandwich standard error
#'   and a normal interval.
#' @param level Interval coverage.
#' @param seed Seed for the bootstrap and the held-out fold repeats; defaults
#'   to the association's seed.
#' @return A `cssem_unique_effects` data frame with one row per outcome,
#'   construct, and unit (item or component), preceded for each outcome and
#'   construct by an `"(omnibus)"` row (see Details): `level`; the standardized
#'   `coefficient` (per standard deviation of the residual or specific-factor
#'   score, outcome standardized), `se`, interval, `p_value`, `p_holm`
#'   (Holm-adjusted within outcome and construct); `delta_r2_heldout` (mean
#'   drop in held-out mean squared error from adding the unit, as a share of
#'   outcome variance, over the association's repeated structural folds) with
#'   `delta_r2_se`; for components, `latent_estimate` with `latent_ci_low` and
#'   `latent_ci_high` and `unit_reliability` (the variance of the
#'   specific-factor posterior mean, its marginal reliability); for items,
#'   `residual_dependence_max` and `multidimensionality_flag` (the largest
#'   absolute local-dependence correlation with another item of the construct,
#'   flagged at .15 or more, provisional: the out-of-fold correlation of
#'   leave-two-out residuals net of the covariance the measurement model implies
#'   for that pair, so near zero under local independence); `n_used`; and
#'   `status`/`reason`. Ineligible combinations have `status = "unavailable"`
#'   and a reason: a categorical outcome, a nonlinear or interaction term in
#'   the equation, items of a higher-order block, a manifest covariate, fewer
#'   than three items, or a fit without item rows.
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
unique_effects <- function(association, outcome = NULL, construct = NULL,
                           units = c("item", "component"), bootstrap = 0L,
                           level = .95, seed = NULL) {
  if (!inherits(association, "cssem_association")) stop("association must be a cssem_association.", call. = FALSE)
  .refuse_design_weights(association, "unique_effects()")
  .refuse_level_effects(association, "unique_effects()")
  if (!is.null(association$constraints) && isTRUE(association$constraints$active))
    stop("unique_effects() does not support constrained associations.", call. = FALSE)
  units <- match.arg(units, several.ok = TRUE)
  fit <- association$fit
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
  higher_order <- names(fit$model$higher_order)
  residual_cache <- list()
  out <- list()
  all_rows_in_fit <- rows_in_fit; all_scores <- scores; all_folds <- folds; all_groups <- groups
  for (y_name in outcomes) {
    # A gated equation's unique effects use only the rows that equation used, so
    # they describe its eligible population.
    eq <- .equation_rows_of(association, y_name)
    rows_in_fit <- all_rows_in_fit[eq]; scores <- all_scores[eq, , drop = FALSE]; folds <- all_folds[eq]
    groups <- if (is.null(all_groups)) NULL else all_groups[eq]
    predictors <- names(association$structure$effects[[y_name]])
    focal <- unique(unlist(lapply(predictors, .predictor_constructs), use.names = FALSE))
    if (!is.null(construct)) focal <- intersect(focal, construct)
    for (x_name in focal) {
      if ("component" %in% units && x_name %in% higher_order) {
        out[[length(out) + 1L]] <- .unique_component_rows(association, y_name, x_name,
          intersect(predictors, names(scores)), rows_in_fit, folds, groups, repeats, bootstrap, seed, level)
      }
      if (!"item" %in% units || (x_name %in% higher_order && "component" %in% units)) next
      item_units <- if (isTRUE(fit$model$constructs[[x_name]]$manifest) || is.null(fit$model$constructs[[x_name]]))
        x_name else fit$model$constructs[[x_name]]$indicators
      reason <- .unique_item_ineligibility(association, y_name, x_name)
      if (!is.null(reason)) {
        out[[length(out) + 1L]] <- .unique_unavailable_row(y_name, x_name, item_units, reason)
        next
      }
      if (is.null(residual_cache[[x_name]])) residual_cache[[x_name]] <- .construct_loo_residuals(fit, x_name)
      rc <- attr(residual_cache[[x_name]], "dependence")
      residuals <- residual_cache[[x_name]][rows_in_fit, , drop = FALSE]
      y <- as.numeric(scale(scores[[y_name]]))
      base_terms <- as.matrix(scores[, predictors, drop = FALSE])
      block <- do.call(rbind, lapply(seq_along(item_units), function(j) {
        e <- .unique_estimate(y, base_terms, residuals[, j], folds, groups, repeats, bootstrap, seed + j, level)
        if (is.null(e)) return(.unique_unavailable_row(y_name, x_name, item_units[[j]], "too few complete rows"))
        row <- .unique_available_row(y_name, x_name, item_units[[j]], "item", e)
        dependence <- suppressWarnings(max(abs(rc[j, ]), na.rm = TRUE))
        row$residual_dependence_max <- if (is.finite(dependence)) dependence else NA_real_
        row$multidimensionality_flag <- is.finite(dependence) && dependence >= .unique_multidimensionality_threshold
        row
      }))
      block <- .holm_within(block)
      omnibus <- .unique_omnibus(y, base_terms, residuals, folds, groups, repeats, seed)
      if (!is.null(omnibus)) block <- rbind(.unique_omnibus_row(y_name, x_name, "item", omnibus), block)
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
  cat("CS-SEM unique effects beyond the construct\n")
  df <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  if (!nrow(df)) { cat("(no rows)\n"); return(invisible(x)) }
  columns <- c("outcome", "construct", "unit", "level", "coefficient", "ci_low", "ci_high", "p_holm", "delta_r2_heldout")
  if (any(df$level == "component")) columns <- c(columns, "latent_estimate")
  if (any(df$level == "item")) columns <- c(columns, "multidimensionality_flag")
  if (!all(c("level", "status") %in% names(df))) {
    print(df, digits = digits, row.names = FALSE); return(invisible(x))
  }
  print(df[, intersect(c(columns, "status"), names(df))], digits = digits, row.names = FALSE)
  if (any(df$status == "unavailable")) {
    reasons <- unique(df[df$status == "unavailable", c("construct", "reason")])
    cat("\nUnavailable:\n"); for (i in seq_len(nrow(reasons))) cat(sprintf("  %s: %s\n", reasons$construct[[i]], reasons$reason[[i]]))
  }
  if (any(df$level == "item"))
    cat("\nItem coefficients are per SD of the item's leave-one-item-out residual (outcome standardized).",
      "They mix specific content with random error, so they are lower bounds, not disattenuated effects.",
      "A flagged item (local-dependence correlation >= .15 with another item) may indicate a second dimension.", sep = "\n")
  if (any(df$level == "component"))
    cat("\nComponent latent_estimate is the effect of the component's specific factor (beyond the higher-order",
      "state) on the latent outcome, both standardized.", sep = "\n")
  if (any(df$unit == "(omnibus)"))
    cat("\n(omnibus) rows test whether the block adds anything beyond the construct. Per-unit rows are",
      "estimated one at a time; when one unit has an effect, siblings show small opposite-signed estimates.", sep = "\n")
  cat("Results are associational.\n")
  invisible(x)
}

# ---------------------------------------------------------------------------
# Phase 3: reporting.

.unique_units_label <- function(level) ifelse(level == "component",
  "latent standardized outcome per SD of the latent specific factor",
  "standardized outcome per SD of the item's leave-one-item-out residual")

#' @export
parameter_table.cssem_unique_effects <- function(x, ...) {
  df <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  if (!nrow(df)) return(data.frame())
  rows <- lapply(seq_len(nrow(df)), function(i) {
    row <- df[i, , drop = FALSE]
    omnibus <- identical(row$unit[[1L]], "(omnibus)")
    component <- if (omnibus) "unique_omnibus" else paste0("unique_", row$level[[1L]])
    path <- paste(row$outcome[[1L]], row$construct[[1L]], row$unit[[1L]], sep = ":")
    available <- identical(row$status[[1L]], "available")
    component_level <- identical(row$level[[1L]], "component")
    estimate <- if (omnibus) NA_real_ else if (component_level) row$latent_estimate[[1L]] else row$coefficient[[1L]]
    basis <- if (omnibus) "omnibus_wald" else if (component_level) "latent_berkson" else "observed_residual"
    ci <- if (component_level) c(row$latent_ci_low[[1L]], row$latent_ci_high[[1L]]) else c(row$ci_low[[1L]], row$ci_high[[1L]])
    reason <- if (!available) row$reason[[1L]] else if (omnibus)
      "The omnibus test has a p-value and held-out increment, not a scalar estimate." else if (!component_level)
      "Observed-residual coefficient: a lower bound, not a disattenuated specific-content effect." else ""
    .cssem_effect_row(component, estimate, basis, row$n_used[[1L]], ci_low = if (omnibus) NA_real_ else ci[[1L]],
      ci_high = if (omnibus) NA_real_ else ci[[2L]], path = path, outcome = row$outcome[[1L]],
      predictor = row$construct[[1L]], naive_estimate = if (omnibus) NA_real_ else row$coefficient[[1L]],
      reason = reason, units = if (omnibus) "Wald test (wild bootstrap)" else .unique_units_label(row$level[[1L]]),
      se = if (component_level || omnibus) NA_real_ else row$se[[1L]],
      uncertainty_method = if (is.na(row$inference[[1L]])) "unavailable" else row$inference[[1L]],
      p_value = row$p_value[[1L]])
  })
  .cssem_finalize_parameter_table(do.call(rbind, rows))
}

#' @export
plot_data.cssem_unique_effects <- function(x, ...) {
  df <- as.data.frame(unclass(x), stringsAsFactors = FALSE)
  df <- df[df$unit != "(omnibus)", , drop = FALSE]
  df$estimate <- df$coefficient
  df$label <- paste0(df$outcome, " ~ ", df$construct, ": ", df$unit)
  df$available <- df$status == "available" & is.finite(df$estimate)
  df$significant <- df$available & is.finite(df$p_holm) & df$p_holm < .05
  df$flagged <- df$multidimensionality_flag %in% TRUE
  df$units <- .unique_units_label("item")
  df$units[df$level == "component"] <- "standardized outcome per SD of the specific-factor score"
  df[, c("outcome", "construct", "unit", "level", "label", "estimate", "ci_low", "ci_high", "p_holm",
    "significant", "flagged", "units", "status", "available")]
}

#' Plot unique effects of items and components
#'
#' Dot-and-interval plot of the observed-scale coefficients from
#' [unique_effects()], one row per item or component. Filled points are
#' Holm-significant at .05 within their block; triangles mark items flagged for
#' local dependence (a possible second dimension); crosses mark unavailable
#' rows. Omnibus rows are not plotted: see the printed table.
#'
#' @param x A `cssem_unique_effects` object.
#' @param ... Additional arguments passed to base graphics.
#' @return x, invisibly. Use plot_data() to customize the plotted values.
#' @export
plot.cssem_unique_effects <- function(x, ...) {
  data <- plot_data(x)
  if (!nrow(data)) stop("There are no unit rows to plot.", call. = FALSE)
  y <- rev(seq_len(nrow(data)))
  finite <- c(data$estimate[data$available], data$ci_low[is.finite(data$ci_low)], data$ci_high[is.finite(data$ci_high)], 0)
  x_range <- range(finite, finite = TRUE)
  if (diff(x_range) == 0) x_range <- x_range + c(-.5, .5)
  pch <- ifelse(!data$available, 4, ifelse(data$flagged, ifelse(data$significant, 17, 2), ifelse(data$significant, 19, 1)))
  graphics::plot(ifelse(data$available, data$estimate, 0), y, xlim = x_range, ylim = c(.5, nrow(data) + .5),
    yaxt = "n", ylab = "", xlab = "Unique coefficient (standardized outcome per SD of the unit score)",
    main = "Unique effects beyond the construct (associational)", pch = pch, ...)
  graphics::axis(2, at = y, labels = data$label, las = 1, cex.axis = .75)
  graphics::abline(v = 0, col = "#666666", lty = "dashed")
  interval <- data$available & is.finite(data$ci_low) & is.finite(data$ci_high)
  if (any(interval)) graphics::segments(data$ci_low[interval], y[interval], data$ci_high[interval], y[interval], lwd = 1.5)
  graphics::mtext("Filled: Holm p < .05; triangle: local-dependence flag; per-unit rows are estimated one at a time.",
    side = 3, line = .25, cex = .7)
  invisible(x)
}

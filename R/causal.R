# Associational-to-causal estimation for a single declared edge. CS-SEM does not
# let a path be interpreted causally by default: a causal label requires a
# declared adjustment set and temporal order, and every effect ships with
# identification diagnostics and sensitivity analysis. The estimator is the
# errors-in-variables adjusted coefficient or, for flexible estimands, a
# cross-fitted nuisance estimator. Optional DAG and assumption declarations add
# a backdoor audit; neither these checks nor support proxies verify assumptions.

# Cinelli-Hazlett robustness value: the minimum share of residual variance in
# both treatment and outcome that an unmeasured confounder would need to explain
# to drive the adjusted effect to zero.
.robustness_value <- function(t_value, df) {
  if (!is.finite(t_value) || !is.finite(df) || df <= 0) return(NA_real_)
  f <- abs(t_value) / sqrt(df)
  0.5 * (sqrt(f^4 + 4 * f^2) - f^2)
}

.eiv_adjusted <- function(scores, outcome, treatment, adjust, reliability) {
  coefficients <- .eiv_coefficients(scores, outcome, c(treatment, adjust), reliability,
    weights = attr(scores, "weights"))
  list(naive = unname(coefficients$naive[[treatment]]), corrected = unname(coefficients$corrected[[treatment]]),
       stable = isTRUE(coefficients$stable))
}

# Identification for a flexible estimand is the treatment variation left after
# the same nonlinear nuisance fit used by the estimator. The ratio is bounded
# to [0, 1] so cross-fitting noise cannot report more residual variation than
# the observed treatment variance.
.flexible_identification <- function(scores, treatment, x_residual) {
  keep <- is.finite(x_residual) & is.finite(scores[[treatment]])
  if (sum(keep) < 2L) return(list(strength = 0, treatment_r2 = 1,
    residual_variance = NA_real_, treatment_variance = NA_real_))
  weights <- attr(scores, "weights")
  residual_variance <- .weighted_mean(x_residual[keep]^2, weights[keep])
  treatment_variance <- if (is.null(weights)) stats::var(scores[[treatment]][keep]) else
    .weighted_moments(scores[[treatment]][keep], weights[keep])[["var"]]
  strength <- if (!is.finite(residual_variance) || !is.finite(treatment_variance) ||
      treatment_variance <= .Machine$double.eps) 0 else
    max(0, min(1, residual_variance / treatment_variance))
  list(strength = strength, treatment_r2 = 1 - strength,
    residual_variance = residual_variance, treatment_variance = treatment_variance)
}

.causal_rmse <- function(x, weights = NULL) {
  if (!length(x) || any(!is.finite(x))) return(NA_real_)
  sqrt(.weighted_mean(x^2, weights))
}

# Splits for the flexible estimands. They are drawn afresh, five of them, rather
# than reusing the measurement folds: with the usual three, each nuisance fit sees
# two thirds of the rows and the estimate varies more than its standard error
# says. Rows of one group (a cluster, or copies of one resampled row) stay
# together.
.dml_folds <- function(n, seed, groups = NULL, k = 5L) {
  if (length(groups) != n) groups <- NULL
  units <- if (is.null(groups)) seq_len(n) else unique(as.character(groups))
  k <- min(k, length(units))
  if (k < 2L) stop("Flexible estimands need at least two rows or clusters to split.", call. = FALSE)
  set.seed(seed)
  fold <- sample(rep_len(seq_len(k), length(units)))
  if (is.null(groups)) fold else fold[match(as.character(groups), units)]
}

# Cross-fitted partially-linear DML: flexible spline nuisances remove nonlinear
# confounding (which a linear adjustment cannot), and the orthogonal score yields
# an analytic interval. Estimated on the denoised construct states; not
# disattenuated, since the correction over-corrects in the nonlinear setting.
.dml_partial_linear <- function(scores, outcome, treatment, adjust, folds, spline_df = 5L) {
  n <- nrow(scores)
  nuisance <- paste(sprintf("splines::ns(%s, df = %d)", adjust, spline_df), collapse = " + ")
  formula_x <- stats::as.formula(paste(treatment, "~", nuisance))
  formula_y <- stats::as.formula(paste(outcome, "~", nuisance))
  x_residual <- y_residual <- rep(NA_real_, n)
  weights <- attr(scores, "weights")
  w <- if (is.null(weights)) rep(1, n) else weights
  for (fold in sort(unique(folds))) {
    train <- folds != fold; test <- folds == fold
    training <- scores[train, , drop = FALSE]; attr(training, "weights") <- weights[train]
    model_x <- .weighted_lm(formula_x, training)
    model_y <- .weighted_lm(formula_y, training)
    x_residual[test] <- scores[[treatment]][test] - stats::predict(model_x, scores[test, , drop = FALSE])
    y_residual[test] <- scores[[outcome]][test] - stats::predict(model_y, scores[test, , drop = FALSE])
  }
  keep <- is.finite(x_residual) & is.finite(y_residual)
  x_residual <- x_residual[keep]; y_residual <- y_residual[keep]; m <- length(x_residual)
  w <- w[keep]
  identification <- .flexible_identification(scores, treatment,
    { residual <- rep(NA_real_, n); residual[keep] <- x_residual; residual })
  nuisance_diagnostics <- list(method = "cross_fitted_spline_nuisance",
    treatment_rmse = .causal_rmse(x_residual, w), outcome_rmse = .causal_rmse(y_residual, w),
    folds = length(unique(folds)), evaluated_n = m, spline_df = spline_df)
  denominator <- sum(w * x_residual^2)
  invalid <- m < 2L || !is.finite(denominator) || denominator <=
    .Machine$double.eps * max(1, sum(y_residual^2))
  if (invalid) return(list(estimate = NA_real_, se = NA_real_, ci_low = NA_real_,
    ci_high = NA_real_, df = m - spline_df * length(adjust) - 2L,
    identification_strength = identification$strength, treatment_r2 = identification$treatment_r2,
    stable = FALSE, nuisance_diagnostics = nuisance_diagnostics))
  theta <- sum(w * x_residual * y_residual) / denominator
  score <- x_residual * (y_residual - theta * x_residual)
  se <- sqrt(sum(w^2 * score^2)) / denominator
  stable <- is.finite(theta) && is.finite(se) && identification$strength >= .10
  list(estimate = theta, se = se, ci_low = theta - 1.96 * se, ci_high = theta + 1.96 * se,
    df = m - spline_df * length(adjust) - 2L, identification_strength = identification$strength,
    treatment_r2 = identification$treatment_r2, stable = stable,
    nuisance_diagnostics = nuisance_diagnostics)
}

# Thresholds for the Riesz-representer diagnostic below. Under a Gaussian,
# homoskedastic treatment residual the sample skewness and excess kurtosis have
# standard errors near sqrt(6/n) and sqrt(24/n), so at n >= 200 these bounds sit
# beyond about three standard errors; the heteroskedasticity bound is a share of
# squared-residual variance explained by the fitted treatment mean.
.RIESZ_MAX_ABS_SKEW <- 0.5
.RIESZ_MAX_ABS_EXCESS_KURTOSIS <- 1
.RIESZ_MAX_HETEROSKEDASTICITY_R2 <- 0.05

# Whether the treatment residual looks Gaussian and homoskedastic, the
# conditions under which (X - m(C)) / Var(X | C) is the average derivative's
# Riesz representer (minus the derivative of the log conditional density).
.riesz_diagnostic <- function(x_residual, predicted_x, weights = NULL) {
  keep <- is.finite(x_residual) & is.finite(predicted_x)
  r <- x_residual[keep]; m <- predicted_x[keep]
  w <- weights[keep]
  if (length(r) < 10L || stats::sd(r) <= 0) return(list(skewness = NA_real_, excess_kurtosis = NA_real_,
    heteroskedasticity_r2 = NA_real_, status = "unavailable"))
  z <- (r - .weighted_mean(r, w)) / (if (is.null(w)) stats::sd(r) else sqrt(.weighted_moments(r, w)[["var"]]))
  skewness <- .weighted_mean(z^3, w); excess_kurtosis <- .weighted_mean(z^4, w) - 3
  squared <- data.frame(r2 = r^2, m = m); attr(squared, "weights") <- w
  hetero <- if (stats::sd(m) > 0) summary(.weighted_lm(r2 ~ m, squared))$r.squared else 0
  ok <- abs(skewness) <= .RIESZ_MAX_ABS_SKEW && abs(excess_kurtosis) <= .RIESZ_MAX_ABS_EXCESS_KURTOSIS &&
    hetero <= .RIESZ_MAX_HETEROSKEDASTICITY_R2
  list(skewness = skewness, excess_kurtosis = excess_kurtosis, heteroskedasticity_r2 = hetero,
    status = if (ok) "consistent" else "questionable")
}

# Cross-fitted doubly-robust average marginal effect (average derivative):
# E[d/dx E[Y | X = x, C]], the mean slope of the causal dose-response. Unlike the
# partially-linear estimand it does not assume a constant slope, so it is correct
# when the treatment effect is nonlinear in X. The influence-function correction
# adds (X - m_X(C)) / Var(X | C) times the outcome residual to the fitted
# derivative; its empirical spread gives the interval. That term is the Riesz
# representer only when X given C is Gaussian with constant variance (and the
# treatment density vanishes at the boundary of its support); otherwise
# consistency rests on the outcome model alone. `.riesz_diagnostic()` reports
# whether the cross-fitted treatment residuals are compatible with that
# assumption. The outcome model is additive in a treatment spline and
# confounder splines, so the derivative is read off the treatment spline by
# finite difference. Estimated on the denoised construct states; not
# disattenuated (correction over-corrects here).
.dml_average_derivative <- function(scores, outcome, treatment, adjust, folds, spline_df = 5L, step = 1e-3) {
  n <- nrow(scores)
  confounders <- paste(sprintf("splines::ns(%s, df = %d)", adjust, spline_df), collapse = " + ")
  formula_y <- stats::as.formula(sprintf("%s ~ splines::ns(%s, df = %d) + %s", outcome, treatment, spline_df, confounders))
  formula_x <- stats::as.formula(paste(treatment, "~", confounders))
  score <- rep(NA_real_, n)
  x_residual <- rep(NA_real_, n)
  outcome_residual <- rep(NA_real_, n)
  weights <- attr(scores, "weights")
  w <- if (is.null(weights)) rep(1, n) else weights
  for (fold in sort(unique(folds))) {
    train <- folds != fold; test <- folds == fold
    training <- scores[train, , drop = FALSE]; attr(training, "weights") <- weights[train]
    model_y <- .weighted_lm(formula_y, training)
    model_x <- .weighted_lm(formula_x, training)
    residual_variance <- .weighted_mean(stats::residuals(model_x)^2, weights[train])
    predicted_x <- stats::predict(model_x, scores[test, , drop = FALSE])
    x_residual[test] <- scores[[treatment]][test] - predicted_x
    if (!is.finite(residual_variance) || residual_variance <=
        .Machine$double.eps * max(1, stats::var(scores[[treatment]][train], na.rm = TRUE))) next
    high <- low <- scores[test, , drop = FALSE]
    high[[treatment]] <- high[[treatment]] + step; low[[treatment]] <- low[[treatment]] - step
    derivative <- (stats::predict(model_y, high) - stats::predict(model_y, low)) / (2 * step)
    fitted_y <- stats::predict(model_y, scores[test, , drop = FALSE])
    outcome_residual[test] <- scores[[outcome]][test] - fitted_y
    riesz <- (scores[[treatment]][test] - predicted_x) / residual_variance
    score[test] <- derivative + riesz * (scores[[outcome]][test] - fitted_y)
  }
  identification <- .flexible_identification(scores, treatment, x_residual)
  riesz <- .riesz_diagnostic(x_residual, scores[[treatment]] - x_residual, weights)
  keep <- is.finite(score) & is.finite(x_residual) & is.finite(outcome_residual)
  score <- score[keep]; m <- length(score); w <- w[keep]
  nuisance_diagnostics <- list(method = "cross_fitted_spline_nuisance",
    treatment_rmse = .causal_rmse(x_residual[keep], w),
    outcome_rmse = .causal_rmse(outcome_residual[keep], w),
    folds = length(unique(folds)), evaluated_n = m, spline_df = spline_df)
  if (m < 2L) return(list(estimate = NA_real_, se = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
    df = m - spline_df * (length(adjust) + 1L) - 1L,
    identification_strength = identification$strength, treatment_r2 = identification$treatment_r2,
    stable = FALSE, nuisance_diagnostics = nuisance_diagnostics, riesz_diagnostic = riesz))
  estimate <- sum(w * score) / sum(w)
  se <- sqrt(sum(w^2 * (score - estimate)^2) * m / (m - 1)) / sum(w)
  stable <- is.finite(estimate) && is.finite(se) && identification$strength >= .10
  list(estimate = estimate, se = se, ci_low = estimate - 1.96 * se, ci_high = estimate + 1.96 * se,
       df = m - spline_df * (length(adjust) + 1L) - 1L,
       identification_strength = identification$strength, treatment_r2 = identification$treatment_r2,
       stable = stable, nuisance_diagnostics = nuisance_diagnostics, riesz_diagnostic = riesz)
}

#' Estimate a declared causal effect on locked construct states
#'
#' Estimates the effect of a `treatment` construct on an `outcome` construct
#' adjusting for a declared `adjust` set, using the errors-in-variables corrected
#' coefficient: disattenuated for measurement error and adjusted for (linear)
#' confounding. The result reports the unadjusted, adjusted-naive, and
#' adjusted-disattenuated estimates, an identification and sensitivity panel, and
#' an explicit causal-admissibility label. A causal label requires both an
#' adjustment set and a declared temporal order; otherwise the effect is reported
#' as an association.
#' When a causal design is supplied, the label additionally requires the
#' declared DAG to satisfy the backdoor criterion and every required assumption
#' to be declared assumed. These assumption declarations remain unverifiable.
#'
#' An association fitted with an active [cssem_constraint()] is refused: this
#' function estimates its own adjusted models from the locked scores and would
#' not apply the constraints. Rerun [associate()] without constraints.
#'
#' @param association A `cssem_association` from [associate()].
#' @param treatment Treatment construct name.
#' @param outcome Outcome construct name.
#' @param adjust Character vector of adjustment-set construct names.
#' @param estimand Adjustment strategy. `"adjusted_linear"` (default) is the
#'   errors-in-variables corrected coefficient: disattenuated and adjusted for
#'   *linear* confounding. `"adjusted_dml"` is a cross-fitted partially-linear
#'   double-machine-learning estimate with flexible spline nuisances, which
#'   removes *nonlinear* confounding that a linear adjustment leaves behind (a
#'   gain over CB-SEM's linear structural adjustment). `"adjusted_ame"` is the
#'   cross-fitted doubly-robust average marginal effect (average derivative
#'   `E[d/dx E[Y | X = x, C]]`): unlike the partially-linear estimand it does not
#'   assume a constant slope, so it is the right summary when the treatment effect
#'   is nonlinear in the treatment. Both flexible estimands are computed on the
#'   denoised construct states; `"adjusted_ame"` is then disattenuated when
#'   `disattenuate = TRUE` (see that argument). Both cross-fit on five splits of
#'   their own, drawn from `seed`, keeping each cluster in one split. The average
#'   derivative's influence-function correction assumes the treatment is
#'   Gaussian with constant variance given the adjustment set, an outcome model
#'   additive in treatment and confounder splines, and a treatment density that
#'   vanishes at the edges of its support; a `riesz_diagnostic` reports the
#'   treatment residuals' skewness, excess kurtosis, and heteroskedasticity, and
#'   a causal label additionally requires that diagnostic to be `"consistent"`.
#' @param temporal_order Optional character vector asserting the temporal order
#'   of the constructs; required (with `adjust`) for a causal label.
#' @param disattenuate Whether to disattenuate using the association
#'   reliability. Applies to `"adjusted_linear"` and `"adjusted_ame"`. The
#'   average derivative is rescaled by the linear attenuation ratio (corrected
#'   divided by naive adjusted coefficient): under Gaussian classical error in
#'   the treatment and a treatment that is Gaussian given the adjustment set,
#'   the score-scale average derivative is attenuated by exactly that factor.
#'   `"adjusted_dml"` is not disattenuated.
#' @param eiv_bootstrap Percentile-bootstrap resamples for the interval
#'   (`"adjusted_linear"` only; the flexible estimands use the analytic
#'   orthogonal-score / influence-function interval).
#' @param reliability_grid Assumed treatment reliabilities for the reliability
#'   sensitivity curve (`"adjusted_linear"` only).
#' @param spline_df Spline degrees of freedom per confounder (and per treatment,
#'   for `"adjusted_ame"`) for the flexible-estimand nuisances.
#' @param seed Seed for the bootstrap and for the splits of the flexible
#'   estimands.
#' @param design Optional [causal_design()] for graph and assumption auditing.
#'   When supplied, a causal label additionally requires an admissible backdoor
#'   design and all required assumptions to be explicitly declared assumed.
#' @return An object of class `causal_effect`. It includes an optional
#'   `design_audit`, an `overlap_diagnostic` with a continuous-treatment
#'   residual-variance support proxy, and `nuisance_diagnostics` (cross-fitted
#'   RMSE for flexible estimands; linear fit quality for adjusted linear).
#'   The support proxy is not a positivity test, and declared assumptions are
#'   not verified by the function.
#' @examples
#' # causal_effect(association, "Satisfaction", "Loyalty",
#' #   adjust = c("Trust", "PriorLoyalty"),
#' #   temporal_order = c("Trust", "PriorLoyalty", "Satisfaction", "Loyalty"),
#' #   eiv_bootstrap = 500)
#' # # Flexible adjustment for nonlinear confounding:
#' # causal_effect(association, "Satisfaction", "Loyalty",
#' #   adjust = "Trust", estimand = "adjusted_dml",
#' #   temporal_order = c("Trust", "Satisfaction", "Loyalty"))
#' @export
causal_effect <- function(association, treatment, outcome, adjust = character(0),
                                estimand = c("adjusted_linear", "adjusted_dml", "adjusted_ame"),
                                temporal_order = NULL, disattenuate = TRUE, eiv_bootstrap = 0L,
                                reliability_grid = c(.5, .6, .7, .8, .9, 1), spline_df = 5L, seed = 1L,
                                design = NULL) {
  causal_call <- match.call()
  .preserve_seed()
  estimand <- match.arg(estimand)
  flexible <- estimand %in% c("adjusted_dml", "adjusted_ame")
  if (!inherits(association, "cssem_association")) stop("association must be a cssem_association.", call. = FALSE)
  .refuse_level_effects(association, "causal_effect()")
  .refuse_categorical_interaction(association, "causal_effect()")
  .refuse_constrained(association, "causal_effect")
  scores <- association$scores
  if (is.null(scores)) stop("association does not carry locked scores; re-run associate().", call. = FALSE)
  constructs <- c(treatment, outcome, adjust)
  if (!all(constructs %in% names(scores))) stop("treatment, outcome, and adjust must be locked construct names.", call. = FALSE)
  # Under missing_policy = "available" some rows lack a score on these constructs.
  causal_rows <- apply(is.finite(as.matrix(scores[, constructs, drop = FALSE])), 1L, all)
  scores <- scores[causal_rows, , drop = FALSE]
  weights <- if (is.null(association$design_weights)) NULL else association$design_weights[causal_rows]
  attr(scores, "weights") <- weights
  if (treatment %in% c(outcome, adjust) || outcome %in% adjust) stop("treatment, outcome, and adjust must be distinct.", call. = FALSE)
  .refuse_higher_order_overlap(association, constructs, "causal_effect")
  .refuse_gated_causal(association, constructs, "causal_effect")
  association <- .continuous_categorical(association, "causal_effect()", outcome)
  design_audit <- NULL
  if (!is.null(design)) {
    if (!inherits(design, "cssem_causal_design")) stop("design must be a cssem_causal_design.", call. = FALSE)
    if (!identical(design$treatment, treatment) || !identical(design$outcome, outcome) ||
        !setequal(design$adjust, adjust))
      stop("design treatment, outcome, and adjustment set must match causal_effect().", call. = FALSE)
    design_audit <- validate_causal_design(design, adjust = adjust, estimand = "effect")
  }
  eiv_bootstrap <- as.integer(eiv_bootstrap)
  if (is.na(eiv_bootstrap) || eiv_bootstrap < 0L) stop("eiv_bootstrap must be a non-negative integer.", call. = FALSE)
  if (flexible && !length(adjust)) stop(sprintf("estimand = \"%s\" requires an adjustment set to residualize against.", estimand), call. = FALSE)
  if (!is.null(temporal_order)) {
    if (!all(constructs %in% temporal_order)) stop("temporal_order must contain the treatment, outcome, and adjust constructs.", call. = FALSE)
    if (match(treatment, temporal_order) >= match(outcome, temporal_order)) stop("treatment must precede outcome in temporal_order.", call. = FALSE)
    # Post-treatment adjustment guard: conditioning on a construct that follows
    # the treatment in the declared order blocks part of the effect or opens
    # collider paths, so it must never earn a causal label silently.
    post <- adjust[match(adjust, temporal_order) >= match(treatment, temporal_order)]
    if (length(post)) stop(sprintf(
      paste0("Adjustment set contains post-treatment construct(s): %s. ",
        "Conditioning on variables that follow the treatment in temporal_order ",
        "induces post-treatment bias; remove them, or analyze mediators with ",
        "causal_indirect_effect()."),
      paste(post, collapse = ", ")), call. = FALSE)
    if (!is.null(design)) {
      causal_edges <- design$edges[design$edges$type == "causal", , drop = FALSE]
      in_order <- causal_edges$from %in% temporal_order & causal_edges$to %in% temporal_order
      if (any(match(causal_edges$from[in_order], temporal_order) >=
          match(causal_edges$to[in_order], temporal_order)))
        stop("temporal_order contradicts a causal edge in design.", call. = FALSE)
    }
  }

  # Identification: how much treatment variation survives adjustment, and how
  # well the adjustment set predicts each. Little residual treatment variation
  # means the effect is weakly identified. (Common to both estimands.)
  treatment_r2 <- if (length(adjust)) summary(.weighted_lm(stats::reformulate(adjust, treatment), scores))$r.squared else 0
  outcome_r2 <- if (length(adjust)) summary(.weighted_lm(stats::reformulate(adjust, outcome), scores))$r.squared else 0
  identification_strength <- 1 - treatment_r2
  treatment_nuisance <- if (length(adjust)) .weighted_lm(stats::reformulate(adjust, treatment), scores) else
    .weighted_lm(stats::reformulate(character(0), treatment), scores)
  outcome_nuisance <- .weighted_lm(stats::reformulate(c(treatment, adjust), outcome), scores)
  nuisance_diagnostics <- list(method = "linear_adjustment",
    adjustment_treatment_r2 = treatment_r2, adjustment_outcome_r2 = outcome_r2,
    outcome_model_r2 = summary(outcome_nuisance)$r.squared,
    treatment_rmse = .causal_rmse(stats::residuals(treatment_nuisance), weights),
    outcome_rmse = .causal_rmse(stats::residuals(outcome_nuisance), weights), evaluated_n = nrow(scores))

  if (flexible) {
    groups <- association$fit$resample_source_ids
    if (length(groups) != length(causal_rows)) groups <- association$cluster_rows
    folds <- .dml_folds(nrow(scores), seed, groups[causal_rows])
    fit_flexible <- if (estimand == "adjusted_ame") .dml_average_derivative(scores, outcome, treatment, adjust, folds, spline_df)
      else .dml_partial_linear(scores, outcome, treatment, adjust, folds, spline_df)
    unadjusted <- unname(stats::coef(.weighted_lm(stats::reformulate(treatment, outcome), scores))[treatment])
    adjusted_naive <- unname(stats::coef(.weighted_lm(stats::reformulate(c(treatment, adjust), outcome), scores))[treatment])
    adjusted_effect <- fit_flexible$estimate; interval <- c(fit_flexible$ci_low, fit_flexible$ci_high)
    identification_strength <- fit_flexible$identification_strength
    treatment_r2 <- fit_flexible$treatment_r2
    nuisance_diagnostics <- fit_flexible$nuisance_diagnostics
    riesz_diagnostic <- fit_flexible$riesz_diagnostic
    disattenuated <- FALSE; stable <- isTRUE(fit_flexible$stable)
    attenuation_ratio <- NA_real_
    # Average derivative on error-laden scores: rescale by the linear
    # attenuation ratio of the same adjusted regression. The ratio is applied
    # only when the linear correction is stable and finite, and at least one.
    if (estimand == "adjusted_ame" && isTRUE(disattenuate) && !is.null(association$reliability) &&
        !all(is.na(association$reliability))) {
      linear <- .eiv_adjusted(scores, outcome, treatment, adjust, association$reliability)
      ratio <- linear$corrected / linear$naive
      if (isTRUE(linear$stable) && is.finite(ratio) && ratio >= 1) {
        attenuation_ratio <- ratio
        # Rescaling leaves the t statistic, and so the robustness value, unchanged.
        adjusted_effect <- adjusted_effect * ratio; interval <- interval * ratio
        disattenuated <- TRUE
      }
    }
    robustness_value <- .robustness_value(fit_flexible$estimate / fit_flexible$se, fit_flexible$df)
    reliability_sensitivity <- NULL
  } else {
    riesz_diagnostic <- NULL; attenuation_ratio <- NA_real_
    reliability <- if (isTRUE(disattenuate)) association$reliability else NULL
    if (!is.null(reliability) && all(is.na(reliability))) reliability <- NULL
    disattenuated <- !is.null(reliability)
    identity_reliability <- stats::setNames(rep(1, length(names(scores))), names(scores))
    used_reliability <- if (disattenuated) reliability else identity_reliability

    unadjusted_fit <- .eiv_adjusted(scores, outcome, treatment, character(0), used_reliability)
    adjusted_fit <- .eiv_adjusted(scores, outcome, treatment, adjust, used_reliability)
    unadjusted <- unadjusted_fit$corrected; adjusted_naive <- adjusted_fit$naive
    adjusted_effect <- adjusted_fit$corrected; stable <- adjusted_fit$stable

    interval <- c(NA_real_, NA_real_)
    if (eiv_bootstrap > 0L) {
      draws <- .eiv_bootstrap(scores, outcome, c(treatment, adjust), used_reliability, eiv_bootstrap, seed,
        weights = weights)
      if (!is.null(draws) && any(is.finite(draws[, treatment]))) interval <- stats::quantile(draws[, treatment], c(.025, .975), na.rm = TRUE, names = FALSE)
    }

    # Sensitivity: robustness value from the adjusted OLS t-statistic.
    adjusted_ols <- .weighted_lm(stats::reformulate(c(treatment, adjust), outcome), scores)
    coefficient_table <- summary(adjusted_ols)$coefficients
    robustness_value <- .robustness_value(coefficient_table[treatment, "t value"], adjusted_ols$df.residual)

    # Reliability sensitivity: the adjusted-disattenuated effect under a range of
    # assumed treatment reliabilities.
    reliability_sensitivity <- data.frame(reliability = reliability_grid,
      effect = vapply(reliability_grid, function(rho) {
        trial <- used_reliability; trial[[treatment]] <- rho
        .eiv_adjusted(scores, outcome, treatment, adjust, trial)$corrected
      }, numeric(1)), stringsAsFactors = FALSE)
  }

  # What kind of contrast this is follows from the adjustment set, not from the
  # estimand name. Adjusting only pre-treatment covariates leaves every
  # mediating path open, so the estimate is a total-effect contrast; adjusting a
  # declared mediator of this pair blocks those paths and makes it a direct one.
  mediators <- setdiff(unique(unlist(.structure_paths(association$structure, treatment, outcome),
    use.names = FALSE)), c(treatment, outcome))
  adjusted_mediators <- intersect(adjust, mediators)
  claim_type <- if (length(adjusted_mediators)) "direct (adjusted)" else "total (adjusted)"

  has_adjust <- length(adjust) > 0L
  has_order <- !is.null(temporal_order) || !is.null(design)
  estimand_stable <- !flexible || isTRUE(stable)
  riesz_ok <- is.null(riesz_diagnostic) || identical(riesz_diagnostic$status, "consistent")
  design_admissible <- is.null(design) || isTRUE(design_audit$causal_admissible)
  overlap_status <- if (!is.finite(identification_strength) || identification_strength < .10) "weak" else
    if (identification_strength < .20) "limited" else "adequate"
  overlap_diagnostic <- list(
    method = if (flexible) "cross_fitted_residual_variance_ratio" else
      "linear_adjustment_residual_variance_ratio",
    residual_variance_ratio = identification_strength, status = overlap_status,
    scope = "Continuous-treatment residual variation is a support proxy, not a positivity proof.")
  label <- if (has_adjust && has_order && identification_strength >= .10 && estimand_stable && design_admissible && riesz_ok) "causal_under_assumptions"
    else if (has_adjust) "adjusted_association" else "unadjusted_association"
  # The first failed condition, in the order the label checks them, so printers
  # and routing state the actual reason a declared effect is not causal.
  label_reason <- if (identical(label, "causal_under_assumptions")) "none"
    else if (!has_adjust) "no_adjustment_set"
    else if (!design_admissible) "design_audit_unmet"
    else if (!has_order) "no_temporal_order"
    else if (!is.finite(identification_strength) || identification_strength < .10) "weak_identification"
    else if (!estimand_stable) "unstable_flexible_estimate"
    else "riesz_assumption_unmet"

  result <- structure(list(treatment = treatment, outcome = outcome, adjust = adjust, estimand = estimand,
    association = association,
    claim_type = claim_type, adjusted_mediators = adjusted_mediators,
    unadjusted = unadjusted, adjusted_naive = adjusted_naive, adjusted_effect = adjusted_effect,
    ci_low = interval[[1L]], ci_high = interval[[2L]], disattenuated = disattenuated, stable = stable,
    bootstrap = eiv_bootstrap, n = nrow(scores), temporal_order_declared = has_order,
    identification_strength = identification_strength, treatment_r2 = treatment_r2, outcome_r2 = outcome_r2,
    robustness_value = robustness_value, reliability_sensitivity = reliability_sensitivity,
    overlap_diagnostic = overlap_diagnostic, nuisance_diagnostics = nuisance_diagnostics,
    riesz_diagnostic = riesz_diagnostic, attenuation_ratio = attenuation_ratio,
    design_audit = design_audit, label = label, label_reason = label_reason, status = label), class = "causal_effect")
  result$continuous_outcomes <- association$continuous_outcomes
  result$provenance_record <- .cssem_provenance_association_result("causal_effect", causal_call,
    settings = list(treatment = treatment, outcome = outcome, adjust = as.character(adjust),
      estimand = estimand, temporal_order = temporal_order, disattenuate = isTRUE(disattenuate),
      eiv_bootstrap = eiv_bootstrap, reliability_grid = as.numeric(reliability_grid),
      spline_df = spline_df, seed = seed,
      causal_design = if (is.null(design)) NULL else list(edges = design$edges,
        assumptions = design$assumptions)), association = association,
    packages = c("MASS", "splines"))
  result
}

# Plain-language interpretation of a causal_effect's label and its reason.
.causal_label_text <- function(effect) {
  reason <- effect$label_reason
  if (is.null(reason)) reason <- if (identical(effect$label, "causal_under_assumptions")) "none"
    else if (identical(effect$label, "unadjusted_association")) "no_adjustment_set"
    else if (!is.null(effect$design_audit) && !isTRUE(effect$design_audit$causal_admissible)) "design_audit_unmet"
    else if (!isTRUE(effect$temporal_order_declared)) "no_temporal_order" else "weak_identification"
  switch(reason,
    none = "Causal under assumptions",
    no_adjustment_set = "Unadjusted association (not causal: no adjustment set)",
    design_audit_unmet = "Adjusted association (not causal: design assumptions or graph audit unmet)",
    no_temporal_order = "Adjusted association (not causal: no declared temporal order)",
    weak_identification = sprintf("Adjusted association (not causal: weak identification, strength %.2f)",
      effect$identification_strength),
    unstable_flexible_estimate = "Adjusted association (not causal: flexible estimate or its standard error is not finite)",
    riesz_assumption_unmet = "Adjusted association (not causal: treatment residuals depart from the Gaussian, constant-variance assumption of the average-derivative correction)")
}

#' Print a declared causal effect
#'
#' @param x A `causal_effect` object.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.causal_effect <- function(x, ...) {
  cat(sprintf("CS-SEM effect: %s -> %s  (n = %d)\n", x$treatment, x$outcome, x$n))
  .print_continuous_note(x)
  interpretation <- .causal_label_text(x)
  cat("Interpretation: ", interpretation, "\n", sep = "")
  cat("Adjustment set: ", if (length(x$adjust)) paste(x$adjust, collapse = ", ") else "(none)", "\n")
  flexible <- x$estimand %in% c("adjusted_dml", "adjusted_ame")
  ame <- identical(x$estimand, "adjusted_ame")
  estimand_label <- switch(x$estimand,
    adjusted_dml = "adjusted_dml (flexible spline adjustment for nonlinear confounding)",
    adjusted_ame = "adjusted_ame (average marginal effect; doubly-robust average derivative)",
    "adjusted_linear (disattenuated, linear adjustment)")
  cat("Estimand:       ", estimand_label, "\n\n", sep = "")
  basis <- if (flexible && isTRUE(x$disattenuated)) sprintf("flexible-adjusted, disattenuated by linear attenuation ratio %.3f", x$attenuation_ratio)
    else if (flexible) "flexible-adjusted, not disattenuated" else if (isTRUE(x$disattenuated)) "disattenuated" else "naive"
  format_effect <- function(effect, low, high) if (is.na(low)) sprintf("% .3f", effect) else sprintf("% .3f  [% .3f, % .3f]", effect, low, high)
  cat(sprintf("  unadjusted effect     % .3f  (confounded if the adjustment set matters)\n", x$unadjusted))
  if (ame) cat(sprintf("  linear-adjusted       % .3f  (constant-slope estimand)\n", x$adjusted_naive))
  else if (flexible) cat(sprintf("  linear-adjusted       % .3f  (leaves residual nonlinear confounding)\n", x$adjusted_naive))
  else cat(sprintf("  adjusted, attenuated  % .3f  (adjusted but not disattenuated)\n", x$adjusted_naive))
  final_label <- if (ame) "avg marginal effect  " else "adjusted effect      "
  cat(sprintf("  %s%s  (%s)\n", final_label, format_effect(x$adjusted_effect, x$ci_low, x$ci_high), basis))
  cat("\n  identification strength ", sprintf("%.2f", x$identification_strength),
    " (residual treatment variation after adjustment)\n", sep = "")
  if (!is.null(x$overlap_diagnostic))
    cat(sprintf("  support proxy            %s  (%s; not a positivity proof)\n",
      x$overlap_diagnostic$status, x$overlap_diagnostic$method))
  if (!is.null(x$nuisance_diagnostics))
    cat(sprintf("  nuisance diagnostics     %s  (treatment RMSE %.3f; outcome RMSE %.3f)\n",
      x$nuisance_diagnostics$method, x$nuisance_diagnostics$treatment_rmse,
      x$nuisance_diagnostics$outcome_rmse))
  if (!is.null(x$riesz_diagnostic) && !identical(x$riesz_diagnostic$status, "unavailable"))
    cat(sprintf("  Riesz diagnostic         %s  (treatment residual skewness %.2f, excess kurtosis %.2f, heteroskedasticity R^2 %.3f)\n",
      x$riesz_diagnostic$status, x$riesz_diagnostic$skewness, x$riesz_diagnostic$excess_kurtosis,
      x$riesz_diagnostic$heteroskedasticity_r2))
  if (is.finite(x$robustness_value)) cat(sprintf("  robustness value        %.2f  (an unmeasured confounder explaining %.0f%% of residual variance in both treatment and outcome would null the effect)\n",
    x$robustness_value, 100 * x$robustness_value))
  if (x$identification_strength < .10) cat("  WARNING: treatment is largely explained by the adjustment set; the effect is weakly identified.\n")
  cat("\nAssociational-to-causal estimate under declared assumptions; not a randomized-experiment guarantee.\n")
  invisible(x)
}

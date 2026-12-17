# Coverage study for survey-weighted intervals (CSEM-31, stage 5). Design:
# docs/superpowers/specs/2026-12-16-survey-weight-coverage.md. Internal; run by
# inst/scripts/run-survey-weight-shard.R.
#
# Selection depends on three independent coin flips: g changes the slopes on X,
# k changes the slope of Y on M, and h changes no slope. k is separate from g so
# that X and W have exactly no direct effect on Y in the population. A
# respondent's weight is the inverse of their selection probability. Targets are each estimator's own value in the
# unweighted population, so coverage is not mixed with attenuation bias.

.swc_manifest <- function() {
  d <- expand.grid(n = c(500L, 1500L), ratio = c(1, 3, 9))
  d$scenario <- sprintf("ratio%d_n%d", d$ratio, d$n)
  d[, c("scenario", "n", "ratio")]
}

# Population standard deviations of M and Y, so that item loadings do not
# depend on the sample drawn.
.swc_scales <- function() {
  .preserve_seed()
  set.seed(20261216L)
  p <- .swc_latent(2e6L, .5, .5, .5)
  c(m = stats::sd(p$m), y = stats::sd(p$y))
}

.swc_latent <- function(n, share_g, share_k, share_h) {
  g <- stats::rbinom(n, 1L, share_g); k <- stats::rbinom(n, 1L, share_k); h <- stats::rbinom(n, 1L, share_h)
  x <- stats::rnorm(n); w <- stats::rnorm(n)
  slope <- ifelse(g == 1L, .6, .2)
  m <- slope * x + .2 * w + ifelse(g == 1L, .3, .1) * x * w + stats::rnorm(n)
  y <- ifelse(k == 1L, .6, .2) * m + stats::rnorm(n)
  list(g = g, k = k, h = h, x = x, w = w, m = m, y = y, slope = slope)
}

# `ratio` is the largest weight over the smallest, split equally between g, k
# and h on the log scale. ratio = 1 is an equal-probability sample.
.swc_data <- function(n, ratio, scales, seed, loading = .75) {
  set.seed(seed)
  s <- ratio^(1 / 3); share <- s / (1 + s)
  p <- .swc_latent(n, share, share, share)
  block <- function(z, prefix) {
    out <- lapply(1:4, function(j) findInterval(
      loading * z + sqrt(1 - loading^2) * stats::rnorm(n), c(-1.5, -.5, .5, 1.5)) + 1L)
    names(out) <- paste0(prefix, 1:4)
    as.data.frame(out)
  }
  cbind(block(p$x, "x"), block(p$w, "w"), block(p$m / scales[["m"]], "m"), block(p$y / scales[["y"]], "y"),
    data.frame(z = findInterval(p$slope * p$x + stats::rlogis(n), c(-1, 0, 1)) + 1L,
      weight = 1 / s^(p$g + p$k + p$h), group_g = c("a", "b")[p$g + 1L], group_h = c("a", "b")[p$h + 1L],
      stringsAsFactors = FALSE))
}

.swc_model <- function() {
  items <- function(prefix) do.call(ordinal, as.list(paste0(prefix, 1:4)))
  specify_measurement(X = items("x"), W = items("w"), M = items("m"), Y = items("y"),
    Z = manifest("z", standardize = FALSE), folds = 3L)
}

.swc_structure <- function() specify_structure(
  M ~ linear(X) + linear(W) + X:W, Y ~ linear(M) + linear(X) + linear(W), Z ~ linear(X) + linear(W),
  families = list(Z = ordinal_outcome()), order = c("X", "W", "M", "Y", "Z"))

# Paths with no effect in the population.
.swc_null <- c("path Y~X", "path Y~W", "path Z~W")

.swc_row <- function(quantity, estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
                     p_value = NA_real_, se = NA_real_, status = "success") {
  data.frame(quantity = quantity, estimate = estimate, se = se, ci_low = ci_low, ci_high = ci_high,
    p_value = p_value, status = status, stringsAsFactors = FALSE)
}

# Weighted least squares slope with its robust standard error: the benchmark a
# design-based regression on the same scores would give.
.swc_benchmark <- function(scores, weights) {
  design <- cbind(1, scores$M, scores$X, scores$W)
  if (is.null(weights)) weights <- rep(1, nrow(design))
  bread <- solve(crossprod(design * weights, design))
  coefficient <- drop(bread %*% crossprod(design * weights, scores$Y))
  meat <- crossprod(design * (weights * drop(scores$Y - design %*% coefficient)))
  variance <- bread %*% meat %*% bread * nrow(design) / (nrow(design) - 1L)
  se <- sqrt(variance[2L, 2L]); estimate <- coefficient[[2L]]
  .swc_row("benchmark robust Y~M", estimate, estimate - 1.96 * se, estimate + 1.96 * se,
    2 * stats::pnorm(-abs(estimate / se)), se)
}

# Every gated quantity from one association. With `replicates = 0` only the
# point estimates are computed, which is what the population targets need.
.swc_quantities <- function(association, replicates, permutations, seed) {
  safe <- function(label, expr) tryCatch(expr, error = function(e)
    .swc_row(label, status = paste("error:", gsub("[\r\n,]+", " ", conditionMessage(e)))))
  paths <- safe("paths", {
    t <- parameter_table(association)
    name <- paste0("path ", t$outcome, "~", t$predictor)
    .swc_row(name, t$estimate, t$ci_low, t$ci_high, t$p_value, t$se)
  })
  slopes <- safe("conditional slope", {
    s <- conditional_slopes(association, "M", "X", "W", eiv_bootstrap = replicates, seed = seed)$slopes
    .swc_row(paste("conditional slope W =", c(-1, 0, 1)), s$slope,
      if (replicates) s$ci_low else NA_real_, if (replicates) s$ci_high else NA_real_)
  })
  indirect <- safe("indirect X~Y", {
    s <- indirect_effect(association, "X", "Y", eiv_bootstrap = replicates, seed = seed)$summary
    s <- s[s$component == "indirect_total", ]
    .swc_row("indirect X~Y", s$disattenuated_effect,
      if (replicates) s$disattenuated_ci_low else NA_real_,
      if (replicates) s$disattenuated_ci_high else NA_real_)
  })
  causal <- lapply(c("adjusted_linear", "adjusted_dml"), function(estimand) safe(paste("causal", estimand), {
    e <- causal_effect(association, "M", "Y", adjust = c("X", "W"), estimand = estimand,
      eiv_bootstrap = if (estimand == "adjusted_linear") replicates else 0L, seed = seed)
    .swc_row(paste("causal", estimand), e$adjusted_effect, e$ci_low, e$ci_high)
  }))
  groups <- lapply(c("group_g", "group_h"), function(group) safe(group, {
    k <- group_comparison(association, group, reference = "a", permutations = permutations,
      seed = seed)$contrasts
    k <- k[paste(k$outcome, k$predictor) %in% c("M X", "Y M"), ]
    .swc_row(paste0(group, " ", k$outcome, "~", k$predictor), k$difference, p_value = k$p_value)
  }))
  do.call(rbind, c(list(paths, slopes, indirect), causal, groups,
    list(safe("benchmark robust Y~M", .swc_benchmark(association$scores, association$design_weights)))))
}

.swc_one <- function(job) {
  elapsed <- system.time({
    data <- .swc_data(job$n, job$ratio, job$scales, job$seed)
    fitted <- .validation_fit_design(.swc_model(), data, job$seed, list(weights = "weight"),
      job$iterations, job$max_iterations)
    rows <- suppressWarnings({
      association <- associate(fitted$fit, .swc_structure(), structural_repeats = 1L, seed = job$seed,
        shadow_scope = "temporal", eiv_bootstrap = job$replicates)
      .swc_quantities(association, job$replicates, job$permutations, job$seed)
    })
  })[["elapsed"]]
  cbind(data.frame(scenario = job$scenario, replication = job$replication, n = job$n, ratio = job$ratio,
      stringsAsFactors = FALSE), rows, measurement_converged = fitted$converged,
    runtime_seconds = elapsed, row.names = NULL)
}

.validation_fit_design <- function(model, data, seed, design, iterations, max_iterations) {
  fit_at <- function(k) suppressWarnings(fit_states(model, data, seed = seed, iterations = k,
    diagnostics = FALSE, design = design))
  fit <- fit_at(iterations)
  converged <- .measurement_converged(fit)
  if (!converged && max_iterations > iterations) {
    fit <- fit_at(max_iterations)
    converged <- .measurement_converged(fit)
  }
  list(fit = fit, converged = converged)
}

# Point estimates on one large equal-probability sample of the population, where
# g, k and h are each 1 for half of the respondents.
.swc_target <- function(n, seed, scales = .swc_scales(), iterations = 10L, max_iterations = 20L) {
  data <- .swc_data(n, 1, scales, seed)
  fitted <- .validation_fit_design(.swc_model(), data, seed, NULL, iterations, max_iterations)
  rows <- suppressWarnings({
    association <- associate(fitted$fit, .swc_structure(), structural_repeats = 1L, seed = seed,
      shadow_scope = "temporal")
    .swc_quantities(association, 0L, 0L, seed)
  })
  cbind(data.frame(seed = seed, n = n), rows[, c("quantity", "estimate", "status")],
    measurement_converged = fitted$converged)
}

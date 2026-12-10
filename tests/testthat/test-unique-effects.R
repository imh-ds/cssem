# CSEM-29 unique effects (phase 1: item level).

.ue_gaussian_encoder <- function(slopes, intercepts = rep(0, length(slopes)), sigmas = rep(.6, length(slopes))) {
  nodes <- seq(-5, 5, length.out = 81L)
  prior <- stats::dnorm(nodes); prior <- prior / sum(prior)
  list(nodes = nodes, prior_weights = prior,
    encoders = lapply(seq_along(slopes), function(j) list(type = "continuous", intercept = intercepts[[j]],
      slope = slopes[[j]], sigma = sigmas[[j]])))
}

test_that("leave-one-item-out predictive residuals match the Gaussian closed form", {
  slopes <- c(.5, .8, 1.1, .7); sigmas <- c(.6, .5, .7, .9); intercepts <- c(.2, -.1, 0, .3)
  enc <- .ue_gaussian_encoder(slopes, intercepts, sigmas)
  set.seed(4); theta <- stats::rnorm(200)
  Y <- sapply(seq_along(slopes), function(j) intercepts[j] + slopes[j] * theta + stats::rnorm(200, sd = sigmas[j]))
  Y[3, 2] <- NA
  r <- .loo_predictive_residuals(enc, Y)
  closed <- sapply(seq_along(slopes), function(j) {
    others <- setdiff(seq_along(slopes), j); w <- slopes[others] / sigmas[others]^2
    centred <- sweep(Y[, others, drop = FALSE], 2L, intercepts[others])
    centred[is.na(centred)] <- 0
    precision <- 1 + (!is.na(Y[, others, drop = FALSE])) %*% (slopes[others]^2 / sigmas[others]^2)
    post_mean <- drop(centred %*% w) / drop(precision)
    Y[, j] - (intercepts[j] + slopes[j] * post_mean)
  })
  expect_equal(r, closed, tolerance = 1e-3, ignore_attr = TRUE)
  expect_true(is.na(r[3, 2]) && all(is.finite(r[3, -2])))
})

test_that("the local-dependence statistic is near zero under local independence and positive under shared specific variance", {
  enc <- .ue_gaussian_encoder(rep(.8, 5), sigmas = rep(.6, 5))
  set.seed(8); n <- 3000L; theta <- stats::rnorm(n); s <- stats::rnorm(n)
  independent <- sapply(1:5, function(j) .8 * theta + stats::rnorm(n, sd = .6))
  p <- .pair_dependence_sums(enc, independent)
  dep <- (p$cross / sqrt(p$sq_a * p$sq_b))[upper.tri(p$cross)]
  expect_true(all(abs(dep) < .06))
  dependent <- independent; dependent[, 4:5] <- dependent[, 4:5] + .5 * s
  p <- .pair_dependence_sums(enc, dependent)
  expect_gt(p$cross[4, 5] / sqrt(p$sq_a[4, 5] * p$sq_b[4, 5]), .15)
})

.ue_frame <- function(n = 500L, delta = .6, seed = 12L) {
  set.seed(seed); x <- stats::rnorm(n); s <- stats::rnorm(n)
  item <- function(z) cut(z, c(-Inf, -1.5, -.5, .5, 1.5, Inf), labels = FALSE)
  lam <- c(.5, .6, .7, .8)
  data <- as.data.frame(sapply(1:4, function(j)
    item(lam[j] * x + (if (j == 1L) .7 * s else 0) + stats::rnorm(n, sd = sqrt(1 - lam[j]^2)))))
  names(data) <- paste0("x", 1:4)
  y <- .5 * x + delta * s + stats::rnorm(n, sd = .7)
  data[paste0("y", 1:3)] <- lapply(1:3, function(j) item(.8 * y / stats::sd(y) + stats::rnorm(n, sd = .6)))
  data$m <- stats::rnorm(n)
  data
}

ue_association <- local({
  data <- .ue_frame()
  model <- specify_measurement(X = ordinal("x1", "x2", "x3", "x4"), Y = ordinal("y1", "y2", "y3"),
    M = manifest("m"), folds = 2L)
  fit <- suppressWarnings(fit_states(model, data, seed = 3L, iterations = 3L, retain_data = TRUE))
  associate(fit, specify_structure(Y ~ X + M), structural_repeats = 1L, seed = 3L,
    fixed_shapes = list(Y = c(X = "linear", M = "linear")))
})

test_that("unique_effects() detects an item-specific effect and reports every item", {
  out <- unique_effects(ue_association)
  expect_s3_class(out, "cssem_unique_effects")
  expect_true(all(c("outcome", "construct", "unit", "coefficient", "se", "ci_low", "ci_high", "p_value",
    "p_holm", "delta_r2_heldout", "delta_r2_se", "residual_dependence_max", "multidimensionality_flag",
    "n_used", "inference", "status", "reason") %in% names(out)))
  items <- out[out$construct == "X" & out$unit != "(omnibus)", , drop = FALSE]
  expect_identical(items$unit, paste0("x", 1:4))
  omnibus <- out[out$construct == "X" & out$unit == "(omnibus)", , drop = FALSE]
  expect_equal(nrow(omnibus), 1L)
  expect_identical(omnibus$inference, "hc3_wald_df3_wild_bootstrap_399")
  expect_lt(omnibus$p_value, .01)
  expect_gt(omnibus$delta_r2_heldout, 0)
  expect_true(all(items$status == "available"))
  expect_identical(which.min(items$p_value), 1L)
  expect_lt(items$p_holm[[1L]], .01)
  expect_gt(items$coefficient[[1L]], 0)
  expect_gt(items$delta_r2_heldout[[1L]], 0)
  expect_true(all(items$p_holm >= items$p_value - 1e-12))
  expect_true(all(items$inference == "hc3"))
  manifest_row <- out[out$construct == "M", , drop = FALSE]
  expect_identical(manifest_row$status, "unavailable")
  expect_match(manifest_row$reason, "manifest")
  expect_output(print(out), "lower bounds")
})

test_that("unique_effects() supports the bootstrap and filters by construct", {
  out <- unique_effects(ue_association, construct = "X", bootstrap = 49L, seed = 5L)
  expect_identical(unique(out$construct), "X")
  out <- out[out$unit != "(omnibus)", , drop = FALSE]
  expect_true(all(out$inference == "bootstrap_percentile"))
  expect_true(all(out$ci_low <= out$coefficient & out$coefficient <= out$ci_high))
  expect_error(unique_effects(ue_association, outcome = "Nope"), "Unknown structural outcome")
  expect_error(unique_effects(ue_association, bootstrap = -1), "non-negative")
})

test_that("unique_effects() refuses nonlinear equations and fits without item rows", {
  fit <- ue_association$fit
  smooth <- associate(fit, specify_structure(Y ~ X + M), structural_repeats = 1L, seed = 3L,
    fixed_shapes = list(Y = c(X = "smooth_df3", M = "linear")))
  out <- unique_effects(smooth)
  expect_true(all(out$status == "unavailable"))
  expect_match(out$reason[out$construct == "X"][[1L]], "nonlinear")
  no_data <- ue_association; no_data$fit$data <- NULL
  expect_match(unique_effects(no_data, units = "item")$reason[[1L]], "retain_data")
  expect_error(unique_effects(list()), "cssem_association")
})

# Phase 2: component level.

ue_ho_association <- local({
  set.seed(21); n <- 500L; gamma <- c(.8, .7, .6)
  eta <- stats::rnorm(n); u <- matrix(stats::rnorm(n * 3L), n)
  theta <- sapply(1:3, function(k) gamma[k] * eta + sqrt(1 - gamma[k]^2) * u[, k])
  y <- .4 * eta + .6 * u[, 1L] + stats::rnorm(n, sd = .5)
  data <- do.call(cbind, c(lapply(1:3, function(k) .higher_order_items(theta[, k], letters[k], .75, 4L)),
    list(.higher_order_items(y / stats::sd(y), "y", .75, 4L))))
  model <- specify_measurement(A = ordinal(paste0("a", 1:4)), B = ordinal(paste0("b", 1:4)),
    C = ordinal(paste0("c", 1:4)), Y = ordinal(paste0("y", 1:4)), H = higher_order("A", "B", "C"), folds = 2L)
  fit <- suppressWarnings(fit_states(model, data, seed = 4L, iterations = 3L, retain_data = FALSE))
  associate(fit, specify_structure(Y ~ H), structural_repeats = 1L, seed = 4L,
    fixed_shapes = list(Y = c(H = "linear")))
})

test_that("component-level unique effects find the component with a specific effect", {
  all_rows <- unique_effects(ue_ho_association)
  expect_identical(all_rows$unit[[1L]], "(omnibus)")
  expect_lt(all_rows$p_value[[1L]], .01)
  expect_identical(all_rows$inference[[1L]], "hc3_wald_df2_wild_bootstrap_399")
  out <- all_rows[-1L, , drop = FALSE]
  expect_identical(out$level, rep("component", 3L))
  expect_identical(out$unit, c("A", "B", "C"))
  expect_true(all(out$status == "available"))
  expect_identical(which.min(out$p_value), 1L)
  expect_lt(out$p_holm[[1L]], .01)
  expect_gt(out$latent_estimate[[1L]], 0)
  expect_true(all(out$latent_ci_low <= out$latent_estimate & out$latent_estimate <= out$latent_ci_high))
  expect_true(all(out$unit_reliability > 0 & out$unit_reliability < 1))
  expect_true(all(is.na(out$multidimensionality_flag)))
  expect_output(print(all_rows), "specific factor")
  expect_output(print(all_rows), "omnibus")
})

test_that("item-level requests for a higher-order construct are refused with a pointer to components", {
  out <- unique_effects(ue_ho_association, units = "item")
  expect_true(all(out$status == "unavailable"))
  expect_match(out$reason[[1L]], "units = \"component\"")
  fit <- ue_ho_association$fit
  expect_error(associate(fit, specify_structure(Y ~ H + A), structural_repeats = 1L),
    'unique_effects(units = "component")', fixed = TRUE)
})

# Phase 3: reporting.

test_that("parameter_table() reports unique effects with stable ids and bases", {
  table <- parameter_table(unique_effects(ue_association, construct = "X"))
  expect_true(all(c("unique_omnibus", "unique_item") %in% table$component))
  expect_false(anyDuplicated(table$parameter_id) > 0L)
  omnibus <- table[table$component == "unique_omnibus", , drop = FALSE]
  expect_true(is.na(omnibus$estimate) && is.finite(omnibus$p_value))
  items <- table[table$component == "unique_item", , drop = FALSE]
  expect_true(all(items$basis == "observed_residual"))
  expect_true(all(is.finite(items$se)))
  expect_match(items$availability_reason[[1L]], "lower bound")
  components <- parameter_table(unique_effects(ue_ho_association))
  rows <- components[components$component == "unique_component", , drop = FALSE]
  expect_true(all(rows$basis == "latent_berkson"))
  expect_equal(rows$estimate, unique_effects(ue_ho_association)$latent_estimate[-1L])
})

test_that("plot data and plot cover unit rows only", {
  out <- unique_effects(ue_association, construct = "X")
  data <- plot_data(out)
  expect_identical(data$unit, paste0("x", 1:4))
  expect_true(data$significant[[1L]])
  expect_true(all(c("label", "estimate", "ci_low", "ci_high", "flagged", "available") %in% names(data)))
  path <- tempfile(fileext = ".pdf"); grDevices::pdf(path)
  on.exit({ grDevices::dev.off(); unlink(path) }, add = TRUE)
  expect_invisible(plot(out))
})

test_that("evidence_report() adds a unique-effects section", {
  report <- evidence_report(ue_association, unique = unique_effects(ue_association, construct = "X"))
  section <- report$unique_effects
  expect_equal(nrow(section), 1L)
  expect_identical(section$construct, "X")
  expect_lt(section$omnibus_p, .01)
  expect_match(section$significant_units, "x1")
  expect_identical(section$verdict, "block adds beyond the construct")
  expect_output(print(report), "Unique effects beyond the construct")
  expect_null(evidence_report(ue_association)$unique_effects)
  expect_error(evidence_report(ue_association, unique = data.frame()), "cssem_unique_effects")
})

# Phase 4: validation harness (generators and manifest only; simulations run on CI).

test_that("the unique-effects manifest has both families and the declared grid", {
  screening <- unique_effects_manifest("screening")
  full <- unique_effects_manifest("full")
  required <- c("scenario", "family", "n", "delta", "beta", "psi", "loading_pattern", "stress")
  expect_true(all(required %in% names(screening)) && all(required %in% names(full)))
  expect_false(anyDuplicated(full$scenario) > 0L)
  expect_equal(sum(full$family == "item"), 56L)
  expect_equal(sum(full$family == "component"), 6L)
  expect_setequal(unique(full$stress), c("none", "correlated_predictor", "continuous", "skewed", "multidimensional"))
  expect_error(validate_unique_effects(screening[, -2L]), "missing required")
})

test_that("validation generators label carriers, siblings and null units", {
  item <- .unique_item_validation_data(200L, delta = .3, beta = .4, psi = .3, seed = 1L)
  expect_identical(unname(item$roles), c("carrier", rep("sibling", 5L)))
  expect_true(item$block_effect)
  expect_true(all(vapply(item$data[item$units], function(x) all(x %in% 1:5), logical(1))))
  no_specific <- .unique_item_validation_data(200L, delta = .3, beta = .4, psi = 0, seed = 1L)
  expect_identical(unname(no_specific$roles), rep("null", 6L))
  expect_false(no_specific$block_effect)
  z <- .unique_item_validation_data(200L, 0, .4, .3, stress = "correlated_predictor", seed = 2L)
  expect_identical(z$predictors, c("X", "Z"))
  expect_true("Z" %in% names(z$model$constructs))
  multi <- .unique_item_validation_data(200L, 0, .4, .3, stress = "multidimensional", seed = 3L)
  expect_identical(unname(multi$roles), rep(c("f1", "f2"), each = 3L))
  expect_true(multi$block_effect)
  continuous <- .unique_item_validation_data(200L, 0, .4, .3, stress = "continuous", seed = 4L)
  expect_false(all(continuous$data$x1 %in% 1:5))
  component <- .unique_component_validation_data(200L, delta = .2, beta = .4, seed = 5L)
  expect_identical(unname(component$roles), c("carrier", rep("sibling", 3L)))
  expect_identical(component$model$higher_order$H$components, LETTERS[1:4])
})

test_that("the gated validation tier scores both families on the gated equation", {
  skip_on_cran()
  m <- unique_effects_manifest("gated")
  expect_equal(nrow(m), 12L)
  expect_false(anyDuplicated(m$scenario) > 0)
  r <- suppressWarnings(validate_unique_effects(m[c(1L, 6L), ], reps = 1, seed = 3, comparators = TRUE))
  expect_setequal(unique(r$engine), c("cssem", "cssem_raw"))
  expect_true(all(r$status == "success"))
  expect_equal(sum(r$unit != "(omnibus)" & r$engine == "cssem"), 8L)
})

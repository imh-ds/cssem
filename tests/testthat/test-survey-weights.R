weighted_fixture <- function(n = 600, seed = 3) {
  set.seed(seed)
  N <- 40000
  g <- stats::rbinom(N, 1, .5); x <- stats::rnorm(N)
  slope <- ifelse(g == 1, .6, .1)
  y <- slope * x + sqrt(1 - slope^2) * stats::rnorm(N)
  p <- ifelse(g == 1, .9, .1)
  pick <- sample(N, n, prob = p)
  d <- cbind(.higher_order_items(x[pick], "x", .7, 4), .higher_order_items(y[pick], "y", .7, 4))
  d$w <- 1 / p[pick]
  model <- specify_measurement(X = do.call(ordinal, as.list(paste0("x", 1:4))),
    Y = do.call(ordinal, as.list(paste0("y", 1:4))), folds = 3)
  list(data = d, model = model, truth = stats::cor(x, y))
}
weighted_effect <- function(fx, design) {
  fit <- suppressWarnings(fit_states(fx$model, fx$data, seed = 1, iterations = 3, diagnostics = FALSE, design = design))
  a <- suppressWarnings(associate(fit, specify_structure(Y ~ X), structural_repeats = 1, seed = 1,
    shadow_scope = "temporal", fixed_shapes = list(Y = c(X = "linear"))))
  list(fit = fit, a = a, latent = a$corrected_effects$latent_standardized_estimate)
}

test_that("survey weights recover the population slope under unequal selection", {
  skip_on_cran()
  fx <- weighted_fixture(1200)
  plain <- weighted_effect(fx, NULL)
  weighted <- weighted_effect(fx, list(weights = "w"))
  expect_gt(plain$latent - fx$truth, .12)
  expect_lt(abs(weighted$latent - fx$truth), .08)
  expect_equal(mean(weighted$fit$design_weights), 1)
  expect_match(paste(weighted$a$design_note, collapse = " "), "not.*design-based")
  expect_output(print(weighted$a), "Kish")
})

test_that("unit weights reproduce the unweighted scores", {
  skip_on_cran()
  fx <- weighted_fixture(300)
  plain <- weighted_effect(fx, NULL)
  unit <- weighted_effect(fx, list(weights = rep(5, nrow(fx$data))))
  expect_equal(unit$fit$locked_scores, plain$fit$locked_scores, tolerance = 1e-8)
  expect_equal(unit$latent, plain$latent, tolerance = 1e-6)
})

test_that("invalid weights and unsupported combinations are refused", {
  fx <- weighted_fixture(120)
  fit <- function(w) fit_states(fx$model, fx$data, iterations = 2, diagnostics = FALSE, design = list(weights = w))
  expect_error(fit("nope"), "not in data")
  expect_error(fit(rep(1, 5)), "one value per row")
  expect_error(fit(c(0, rep(1, 119))), "strictly positive")
  expect_error(fit_states(fx$model, fx$data, design = list(strata = 1)), "not implemented")
  skip_on_cran()
  w <- suppressWarnings(fit_states(fx$model, fx$data, seed = 1, iterations = 2, diagnostics = FALSE,
    design = list(weights = "w")))
  s <- specify_structure(Y ~ X)
  expect_error(associate(w, s, respondent_weighting = "information"), "cannot be combined")
  expect_error(bootstrap_model(w, function(f) 1), "survey weights")
  a <- suppressWarnings(associate(w, s, structural_repeats = 1, seed = 1))
})

# Manifest scores, so the population logit slope is the truth to recover.
weighted_categorical_fixture <- function(n = 900, seed = 5) {
  set.seed(seed)
  N <- 40000
  g <- stats::rbinom(N, 1, .5); x <- stats::rnorm(N)
  eta <- ifelse(g == 1, 2, .2) * x
  y <- as.integer(cut(eta + stats::rlogis(N), c(-Inf, -1, 1, Inf)))
  z <- as.integer(eta + stats::rlogis(N) > 0)
  p <- ifelse(g == 1, .9, .1)
  pick <- sample(N, n, prob = p)
  list(data = data.frame(x = x[pick], y = y[pick], z = z[pick], w = 1 / p[pick]),
    model = specify_measurement(X = manifest("x", standardize = FALSE),
      Y = manifest("y", standardize = FALSE), Z = manifest("z", standardize = FALSE), folds = 3),
    truth = c(Y = unname(MASS::polr(ordered(y) ~ x)$coefficients),
      Z = unname(stats::coef(stats::glm(z ~ x, family = stats::binomial()))[2])))
}
weighted_categorical_structure <- function() specify_structure(Y ~ linear(X), Z ~ linear(X),
  families = list(Y = ordinal_outcome(), Z = binary_outcome()), order = c("X", "Y", "Z"))

test_that("weighted binary and ordinal paths recover the population with robust errors", {
  fx <- weighted_categorical_fixture()
  run <- function(design) {
    fit <- suppressWarnings(fit_states(fx$model, fx$data, seed = 1, diagnostics = FALSE, design = design))
    suppressWarnings(associate(fit, weighted_categorical_structure(), structural_repeats = 1, seed = 1))
  }
  plain <- run(NULL); weighted <- run(list(weights = "w"))
  table <- parameter_table(weighted)
  estimate <- stats::setNames(table$estimate, table$outcome)[c("Y", "Z")]
  plain_estimate <- stats::setNames(parameter_table(plain)$estimate, parameter_table(plain)$outcome)[c("Y", "Z")]
  expect_true(all(plain_estimate - fx$truth > .25))
  expect_true(all(abs(estimate - fx$truth) < .2))
  expect_match(table$uncertainty_method, "sandwich")
  expect_equal(table$p_value, 2 * stats::pnorm(-abs(table$estimate / table$se)))
  expect_match(weighted$design_note, "sandwich")

  # The binary sandwich, written out: bread (X'WDX)^-1, meat from weighted scores.
  w <- weighted$design_weights; X <- cbind(1, weighted$scores$X); z <- weighted$scores$Z
  mu <- stats::plogis(drop(X %*% weighted$full_models$Z$coefficient))
  bread <- solve(crossprod(X * (w * mu * (1 - mu)), X))
  meat <- crossprod(X * (w * (z - mu))) * length(z) / (length(z) - 1)
  expect_equal(table$se[table$outcome == "Z"], sqrt((bread %*% meat %*% bread)[2, 2]), tolerance = 1e-5)

  # The average contrast is taken over the weighted population.
  contrast <- marginal_contrast(weighted, "Z", "X", c(-1, 1), reps = 20)
  step <- diff(stats::plogis(drop(cbind(1, c(-1, 1)) %*% weighted$full_models$Z$coefficient)))
  expect_equal(unique(contrast$contrast$estimate), step, tolerance = 1e-6)
})

test_that("weighted equations keep their own rows when outcomes are missing", {
  fx <- weighted_categorical_fixture(400)
  fx$data$y[1:60] <- NA
  fx$data$z[61:90] <- NA
  fit <- suppressWarnings(fit_states(fx$model, fx$data, seed = 1, diagnostics = FALSE, design = list(weights = "w")))
  association <- suppressWarnings(associate(fit, weighted_categorical_structure(), structural_repeats = 1, seed = 1))
  table <- parameter_table(association)
  expect_equal(table$n[table$outcome == "Y"], 340)
  expect_equal(table$n[table$outcome == "Z"], 370)
  keep <- is.finite(association$scores$Y)
  reference <- suppressWarnings(MASS::polr(ordered(association$scores$Y[keep]) ~ association$scores$X[keep],
    weights = association$design_weights[keep]))
  expect_equal(table$estimate[table$outcome == "Y"], unname(reference$coefficients), tolerance = 1e-4)

  gaussian <- suppressWarnings(associate(fit, specify_structure(Z ~ linear(X), Y ~ linear(X)),
    structural_repeats = 1, seed = 1))
  expect_true(all(is.finite(parameter_table(gaussian)$estimate)))

})

test_that("weighted Gaussian equations fit when outcomes are missing", {
  fx <- weighted_fixture(300)
  fx$data[1:40, paste0("y", 1:4)] <- NA
  result <- weighted_effect(fx, list(weights = "w"))
  expect_equal(parameter_table(result$a)$n, 260)
  expect_true(is.finite(result$latent))
})

# The interaction differs between a heavily and a lightly sampled group, so
# ignoring the weights overstates it.
weighted_interaction_fixture <- function(n = 900, seed = 7) {
  set.seed(seed)
  N <- 40000
  g <- stats::rbinom(N, 1, .5); a <- stats::rnorm(N); b <- stats::rnorm(N)
  y <- .2 * a + .2 * b + ifelse(g == 1, .6, 0) * a * b + stats::rnorm(N)
  z <- as.integer(a + stats::rlogis(N) > 0)
  p <- ifelse(g == 1, .9, .1)
  pick <- sample(N, n, prob = p)
  list(data = data.frame(a = a[pick], b = b[pick], y = y[pick], z = z[pick], w = 1 / p[pick]),
    model = specify_measurement(A = manifest("a", standardize = FALSE), B = manifest("b", standardize = FALSE),
      Y = manifest("y", standardize = FALSE), Z = manifest("z", standardize = FALSE), folds = 3),
    truth = unname(stats::coef(stats::lm(y ~ a * b))["a:b"]))
}

test_that("weighted interactions and conditional slopes recover the population", {
  fx <- weighted_interaction_fixture()
  structure <- specify_structure(Y ~ A + B + A:B, order = c("A", "B", "Y", "Z"))
  run <- function(design) {
    fit <- suppressWarnings(fit_states(fx$model, fx$data, seed = 1, diagnostics = FALSE, design = design))
    suppressWarnings(associate(fit, structure, structural_repeats = 1, seed = 1, eiv_bootstrap = 50))
  }
  plain <- run(NULL); weighted <- run(list(weights = "w"))
  term <- function(x) { t <- parameter_table(x); t[t$predictor == "A:B", ] }
  expect_gt(term(plain)$estimate - fx$truth, .15)
  expect_lt(abs(term(weighted)$estimate - fx$truth), .12)
  expect_true(is.finite(term(weighted)$p_value))

  slopes <- conditional_slopes(weighted, "Y", "A", "B", eiv_bootstrap = 50)
  table <- parameter_table(weighted)
  expect_equal(slopes$interaction, term(weighted)$estimate, tolerance = 1e-6)
  w <- weighted$design_weights; moderator <- weighted$scores$B
  centre <- stats::weighted.mean(moderator, w)
  expect_equal(slopes$slopes$moderator_value[[2L]], centre, tolerance = 1e-8)
  expect_equal(slopes$slopes$slope[[2L]],
    table$estimate[table$predictor == "A"] + term(weighted)$estimate * centre, tolerance = 1e-6)
  expect_true(all(is.finite(slopes$slopes$ci_low)))
})

test_that("a mixed model reports p-values for both kinds of outcome", {
  fx <- weighted_interaction_fixture(400)
  structure <- specify_structure(Y ~ linear(A), Z ~ linear(A),
    families = list(Z = binary_outcome()), order = c("A", "B", "Y", "Z"))
  for (design in list(NULL, list(weights = "w"))) {
    fit <- suppressWarnings(fit_states(fx$model, fx$data, seed = 1, diagnostics = FALSE, design = design))
    a <- suppressWarnings(associate(fit, structure, structural_repeats = 1, seed = 1, eiv_bootstrap = 50))
    table <- parameter_table(a)
    expect_setequal(table$outcome, c("Y", "Z"))
    expect_true(all(is.finite(table$p_value)))
  }
  expect_error(associate(fit, specify_structure(Z ~ linear(A), families = list(Z = binary_outcome()),
    order = c("A", "B", "Y", "Z")), eiv_bootstrap = 10), "no continuous outcome")
})

# X affects M and M affects Y more strongly in the heavily sampled group.
weighted_effects_fixture <- function(n = 900, seed = 9) {
  set.seed(seed)
  N <- 40000
  g <- stats::rbinom(N, 1, .5); c1 <- stats::rnorm(N); w1 <- stats::rnorm(N)
  x <- .4 * c1 + stats::rnorm(N)
  m <- ifelse(g == 1, .8, .2) * x + .3 * c1 + .2 * w1 + stats::rnorm(N)
  y <- ifelse(g == 1, .8, .2) * m + .2 * x + .3 * c1 + stats::rnorm(N)
  p <- ifelse(g == 1, .9, .1)
  pick <- sample(N, n, prob = p)
  population <- data.frame(c1, x, m, y)
  slope <- function(formula, name) unname(stats::coef(stats::lm(formula, population))[name])
  list(data = data.frame(c1 = c1[pick], w1 = w1[pick], x = x[pick], m = m[pick], y = y[pick],
      half = rep(c("a", "b"), length.out = n), w = 1 / p[pick]),
    model = specify_measurement(C = manifest("c1", standardize = FALSE), W = manifest("w1", standardize = FALSE),
      X = manifest("x", standardize = FALSE), M = manifest("m", standardize = FALSE),
      Y = manifest("y", standardize = FALSE), folds = 3),
    indirect = slope(m ~ x + c1, "x") * slope(y ~ m + x + c1, "m"),
    total = slope(y ~ x + c1, "x"))
}
weighted_effects_association <- function(fx, design, moderated = FALSE) {
  fit <- suppressWarnings(fit_states(fx$model, fx$data, seed = 1, diagnostics = FALSE, design = design))
  structure <- if (moderated)
    specify_structure(M ~ linear(C) + linear(X) + linear(W) + X:W, Y ~ linear(C) + linear(X) + linear(M),
      order = c("C", "W", "X", "M", "Y")) else
    specify_structure(M ~ linear(C) + linear(X), Y ~ linear(C) + linear(X) + linear(M),
      order = c("C", "W", "X", "M", "Y"))
  suppressWarnings(associate(fit, structure, structural_repeats = 1, seed = 1))
}
weighted_effects_results <- function(a, moderated) {
  quiet <- suppressWarnings
  causal <- lapply(c("adjusted_linear", "adjusted_dml", "adjusted_ame"), function(estimand)
    quiet(causal_effect(a, "X", "Y", adjust = "C", estimand = estimand, eiv_bootstrap = 20)))
  list(
    indirect = quiet(indirect_effect(a, "X", "Y", eiv_bootstrap = 20))$summary,
    causal = vapply(causal, function(x) c(x$adjusted_effect, x$ci_low, x$ci_high, x$robustness_value,
      x$identification_strength), numeric(5)),
    causal_indirect = quiet(causal_indirect_effect(a, "X", "Y", adjust = "C", eiv_bootstrap = 20))$summary,
    groups = quiet(group_comparison(a, "half", permutations = 20))$contrasts,
    conditional = if (moderated) quiet(conditional_indirect_effect(a, "X", "Y", "W", eiv_bootstrap = 20))$conditional)
}

test_that("unit weights reproduce every effect function", {
  skip_on_cran()
  fx <- weighted_effects_fixture(300)
  for (moderated in c(FALSE, TRUE)) {
    plain <- weighted_effects_association(fx, NULL, moderated)
    unit <- weighted_effects_association(fx, list(weights = rep(2, nrow(fx$data))), moderated)
    if (moderated) {
      expect_equal(suppressWarnings(conditional_indirect_effect(unit, "X", "Y", "W", eiv_bootstrap = 20))$conditional,
        suppressWarnings(conditional_indirect_effect(plain, "X", "Y", "W", eiv_bootstrap = 20))$conditional,
        tolerance = 1e-6)
    } else {
      expect_equal(weighted_effects_results(unit, FALSE), weighted_effects_results(plain, FALSE), tolerance = 1e-6)
    }
  }
})

test_that("weighted effects recover the population under unequal selection", {
  skip_on_cran()
  fx <- weighted_effects_fixture(1500)
  plain <- weighted_effects_association(fx, NULL)
  weighted <- weighted_effects_association(fx, list(weights = "w"))
  indirect <- function(a) {
    s <- suppressWarnings(indirect_effect(a, "X", "Y"))$summary
    s$naive_effect[s$component == "indirect_total"]
  }
  expect_gt(indirect(plain) - fx$indirect, .12)
  expect_lt(abs(indirect(weighted) - fx$indirect), .1)
  for (estimand in c("adjusted_linear", "adjusted_dml", "adjusted_ame")) {
    total <- function(a) suppressWarnings(causal_effect(a, "X", "Y", adjust = "C", estimand = estimand))$adjusted_effect
    expect_gt(total(plain) - fx$total, .15)
    expect_lt(abs(total(weighted) - fx$total), .12)
  }
  # Each group's path is the weighted slope on that group's rows.
  groups <- suppressWarnings(group_comparison(weighted, "half", permutations = 0))$group_effects
  rows <- weighted$fit$input_data$half
  if (is.null(rows)) rows <- fx$data$half
  keep <- rows == "a"
  reference <- stats::lm(M ~ C + X, weighted$scores[keep, ], weights = weighted$design_weights[keep])
  expect_equal(groups$estimate[groups$outcome == "M" & groups$predictor == "X" & groups$group == "a"],
    unname(stats::coef(reference)["X"]), tolerance = 1e-6)
})

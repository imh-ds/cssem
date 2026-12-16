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
  expect_error(indirect_effect(a, "X", "Y"), "survey weights")
})

test_that("weighted equations keep their own rows when outcomes are missing", {
  fx <- weighted_fixture(300)
  fx$data[1:40, paste0("y", 1:4)] <- NA
  result <- weighted_effect(fx, list(weights = "w"))
  expect_equal(parameter_table(result$a)$n, 260)
  expect_true(is.finite(result$latent))
})

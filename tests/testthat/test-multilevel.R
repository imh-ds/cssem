multilevel_fixture <- function(K = 50, m = 12, seed = 5) {
  set.seed(seed); N <- K * m; cl <- rep(seq_len(K), each = m)
  bx <- rnorm(K)[cl]; by <- -.8 * bx + .6 * rnorm(K)[cl]
  wx <- rnorm(N); wy <- .5 * wx + sqrt(.75) * rnorm(N)
  d <- cbind(.higher_order_items(bx + wx, "x", .7, 4), .higher_order_items(by + wy, "y", .7, 4)); d$g <- cl
  model <- specify_measurement(X = do.call(ordinal, as.list(paste0("x", 1:4))),
    Y = do.call(ordinal, as.list(paste0("y", 1:4))), folds = 3)
  list(fit = suppressWarnings(fit_states(model, d, cluster = "g", seed = 1, iterations = 3, diagnostics = FALSE)),
    within_cor = stats::cor(wx, wy))
}

test_that("effect_level = 'within' recovers the within-cluster slope", {
  skip_on_cran()
  fx <- multilevel_fixture()
  shapes <- list(Y = c(X = "linear"))
  a <- suppressWarnings(associate(fx$fit, specify_structure(Y ~ X), structural_repeats = 1, seed = 1,
    eiv_bootstrap = 60, shadow_scope = "temporal", fixed_shapes = shapes, effect_level = "within"))
  expect_identical(a$effect_level, "within")
  ce <- a$corrected_effects
  expect_lt(abs(ce$latent_standardized_estimate - fx$within_cor), .12)
  expect_true(ce$latent_standardized_ci_low < fx$within_cor && fx$within_cor < ce$latent_standardized_ci_high)
  total <- suppressWarnings(associate(fx$fit, specify_structure(Y ~ X), structural_repeats = 1, seed = 1,
    eiv_bootstrap = 0, shadow_scope = "temporal", fixed_shapes = shapes))
  expect_identical(total$effect_level, "total")
  # the between-cluster slope is negative, so the total slope sits well below the within one
  expect_lt(total$corrected_effects$naive_estimate, a$corrected_effects$naive_estimate - .2)
})

test_that("cluster structure is reported and within needs clusters", {
  skip_on_cran()
  fx <- multilevel_fixture(K = 30, m = 8)
  a <- suppressWarnings(associate(fx$fit, specify_structure(Y ~ X), structural_repeats = 1, seed = 1,
    fixed_shapes = list(Y = c(X = "linear"))))
  cs <- a$cluster_structure
  expect_equal(cs$n_clusters, 30); expect_equal(cs$mean_cluster_size, 8)
  expect_true(all(cs$icc > .2))
  unclustered <- fx$fit; unclustered$cluster_ids <- NULL
  expect_error(associate(unclustered, specify_structure(Y ~ X), structural_repeats = 1, seed = 1,
    effect_level = "within"), "needs clusters")
})

test_that("the corrected-effect bootstrap resamples whole clusters", {
  groups <- rep(1:4, each = 5)
  scores <- data.frame(X = rnorm(20), Y = rnorm(20))
  draws <- .eiv_bootstrap(scores, "Y", "X", c(X = .8, Y = .8), 20L, 1L, groups = groups)
  expect_equal(dim(draws), c(20L, 1L))
  jack <- .eiv_jackknife(scores, "Y", "X", c(X = .8, Y = .8), 1L, groups = groups)
  expect_equal(nrow(jack), 4L)
})

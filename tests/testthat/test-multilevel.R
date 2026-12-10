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

test_that("mediation and moderation bootstraps resample whole clusters", {
  skip_on_cran()
  scores <- data.frame(X = rnorm(12), Y = rnorm(12))
  tagged <- structure(scores, cluster = rep(1:3, each = 4))
  set.seed(2)
  draw <- .resample_scores(tagged)
  expect_equal(nrow(draw) %% 4L, 0L)
  expect_null(attr(draw, "cluster"))
  expect_equal(nrow(.resample_scores(scores)), 12L)
  fx <- multilevel_fixture(K = 30, m = 8)
  a <- suppressWarnings(associate(fx$fit, specify_structure(Y ~ X), structural_repeats = 1, seed = 1,
    fixed_shapes = list(Y = c(X = "linear")), effect_level = "within"))
  expect_length(a$cluster_rows, nrow(a$scores))
  ie <- suppressWarnings(indirect_effect(a, "X", "Y", eiv_bootstrap = 20))
  expect_s3_class(ie, "indirect_effect")
})

test_that("effect_level = 'between' regresses cluster means with a reliability correction", {
  skip_on_cran()
  set.seed(11); K <- 80; m <- 10; N <- K * m; cl <- rep(seq_len(K), each = m)
  bxk <- rnorm(K); byk <- -.8 * bxk + .6 * rnorm(K)
  d <- cbind(.higher_order_items(bxk[cl] + rnorm(N), "x", .7, 4),
    .higher_order_items(byk[cl] + .5 * rnorm(N), "y", .7, 4)); d$g <- cl
  model <- specify_measurement(X = do.call(ordinal, as.list(paste0("x", 1:4))),
    Y = do.call(ordinal, as.list(paste0("y", 1:4))), folds = 3)
  fit <- suppressWarnings(fit_states(model, d, cluster = "g", seed = 1, iterations = 3, diagnostics = FALSE))
  a <- suppressWarnings(associate(fit, specify_structure(Y ~ X), structural_repeats = 1, seed = 1,
    eiv_bootstrap = 40, shadow_scope = "temporal", fixed_shapes = list(Y = c(X = "linear")), effect_level = "between"))
  expect_equal(nrow(a$scores), K)
  expect_identical(a$effect_level, "between")
  expect_lt(a$corrected_effects$latent_standardized_estimate, -.5)
  expect_error(associate(fit, specify_structure(Y ~ X), structural_repeats = 1, seed = 1,
    effect_level = "between", folds = rep(1:3, length.out = N)[seq_len(N)]), NA)
})

test_that("the multilevel calibration manifest and generator are consistent", {
  m <- multilevel_manifest("full")
  expect_equal(nrow(m), 24L)
  expect_false(anyDuplicated(m$scenario) > 0)
  g <- .multilevel_validation_data(200, 10, .3, .4, -.4, seed = 3)
  expect_equal(nrow(g$data), 2000L)
  expect_equal(g$truth[["between"]], -.4)
  # a few hundred clusters recover the generator's levels in the raw latent scale
  expect_true(abs(g$total_cor) < .4)
})

test_that("validate_multilevel scores one replication at both levels", {
  skip_on_cran()
  r <- validate_multilevel(multilevel_manifest("screening")[2, ], reps = 1, eiv_bootstrap = 20, seed = 4)
  expect_setequal(paste(r$engine, r$metric), c("cssem within", "cssem between", "cssem_total within", "cssem_total between"))
  expect_true(all(r$status == "success"))
})

test_that("estimators that would mix levels refuse within and between associations", {
  skip_on_cran()
  fx <- multilevel_fixture(K = 30, m = 8)
  for (level in c("within", "between")) {
    a <- suppressWarnings(associate(fx$fit, specify_structure(Y ~ X), structural_repeats = 1, seed = 1,
      fixed_shapes = list(Y = c(X = "linear")), effect_level = level))
    expect_error(unique_effects(a), "effect_level")
    expect_error(causal_effect(a, "X", "Y"), "effect_level")
    expect_error(causal_indirect_effect(a, "X", "Y", "X"), "effect_level")
    expect_error(group_comparison(a, "g"), "effect_level")
    expect_error(predict(a, data.frame()), "effect_level|newdata")
  }
})

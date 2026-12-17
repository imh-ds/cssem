test_that("flexible estimands draw five splits and keep groups together", {
  folds <- .dml_folds(103L, seed = 1L)
  expect_identical(sort(unique(folds)), 1:5)
  expect_lte(diff(range(table(folds))), 1L)
  groups <- rep(seq_len(20L), times = 5L)
  grouped <- .dml_folds(100L, seed = 1L, groups = groups)
  expect_identical(sort(unique(grouped)), 1:5)
  expect_true(all(tapply(grouped, groups, function(x) length(unique(x))) == 1L))
  expect_identical(sort(unique(.dml_folds(9L, seed = 1L, groups = rep(1:3, 3L)))), 1:3)
  expect_error(.dml_folds(4L, seed = 1L, groups = rep(1L, 4L)), "at least two")
})

test_that("flexible estimands do not depend on the measurement folds", {
  set.seed(2)
  n <- 300L; c1 <- stats::rnorm(n); x <- .5 * c1 + stats::rnorm(n); y <- .4 * x + .3 * c1 + stats::rnorm(n)
  model <- specify_measurement(C = manifest("c1", standardize = FALSE), X = manifest("x", standardize = FALSE),
    Y = manifest("y", standardize = FALSE), folds = 3)
  fit <- fit_states(model, data.frame(c1, x, y), seed = 1, diagnostics = FALSE)
  association <- associate(fit, specify_structure(Y ~ linear(C) + linear(X), order = c("C", "X", "Y")),
    structural_repeats = 1, seed = 1)
  other <- association; other$folds <- rep_len(1:2, n)
  for (estimand in c("adjusted_dml", "adjusted_ame")) {
    run <- function(a, seed) suppressWarnings(causal_effect(a, "X", "Y", adjust = "C", estimand = estimand,
      seed = seed))$adjusted_effect
    expect_identical(run(association, 1L), run(other, 1L))
    expect_false(identical(run(association, 1L), run(association, 2L)))
  }
})

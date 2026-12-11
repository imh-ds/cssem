.available_case_fit <- function(n = 600L, seed = 21L, missing = TRUE) {
  set.seed(seed)
  a <- stats::rnorm(n); b <- stats::rnorm(n)
  item <- function(x) as.integer(cut(x, c(-Inf, -1, 0, 1, Inf)))
  d <- data.frame(a1 = item(a + stats::rnorm(n, sd = .5)), a2 = item(a + stats::rnorm(n, sd = .5)),
    b1 = item(b + stats::rnorm(n, sd = .5)), b2 = item(b + stats::rnorm(n, sd = .5)),
    y1 = .6 * a + .2 * b + stats::rnorm(n), y2 = .2 * a + .6 * b + stats::rnorm(n))
  if (missing) { d$y1[sample(n, 120)] <- NA; d$y2[sample(n, 120)] <- NA }
  model <- specify_measurement(A = ordinal("a1", "a2"), B = ordinal("b1", "b2"),
    Y1 = manifest("y1"), Y2 = manifest("y2"), folds = 3L)
  list(data = d, fit = fit_states(model, d, seed = 3L, iterations = 4L, diagnostics = FALSE))
}

.available_case_structure <- function()
  specify_structure(Y1 ~ linear(A) + linear(B), Y2 ~ linear(A) + linear(B), order = c("A", "B", "Y1", "Y2"))

test_that("available is the default and each equation uses its own respondents", {
  skip_on_cran()
  setup <- .available_case_fit()
  expect_equal(eval(formals(associate)$missing_policy)[[1L]], "available")
  available <- associate(setup$fit, .available_case_structure(), seed = 1L, structural_repeats = 1L)
  complete <- associate(setup$fit, .available_case_structure(), seed = 1L, structural_repeats = 1L,
    missing_policy = "complete")
  answered <- vapply(c("y1", "y2"), function(v) sum(!is.na(setup$data[[v]])), integer(1))
  expect_equal(unname(vapply(c("Y1", "Y2"), function(o) sum(available$equation_rows[[o]]), integer(1))),
    unname(answered))
  expect_equal(unname(vapply(c("Y1", "Y2"), function(o) sum(complete$equation_rows[[o]]), integer(1))),
    rep(sum(stats::complete.cases(setup$data[c("y1", "y2")])), 2L))
  expect_equal(available$missing_policy, "available")

  # Each equation matches a regression on the rows where its own scores exist.
  scores <- setup$fit$locked_scores
  rows <- !is.na(setup$data$y2)
  reference <- stats::lm(Y2 ~ A + B, data = scores[rows, , drop = FALSE])
  expect_equal(unname(available$full_models$Y2$coefficient[2:3]),
    unname(stats::coef(reference)[c("A", "B")]), tolerance = 1e-6)

  expect_output(print(available), "fitted on .* of .* retained respondents")
  accounting <- sample_accounting(available)$summary
  expect_equal(accounting$n_effective[accounting$target == "Y2" & accounting$n_excluded > 0], unname(answered[["y2"]]))
})

test_that("available and complete agree when nothing is missing, and error still stops", {
  skip_on_cran()
  setup <- .available_case_fit(missing = FALSE)
  structure <- .available_case_structure()
  a <- associate(setup$fit, structure, seed = 1L, structural_repeats = 1L)
  b <- associate(setup$fit, structure, seed = 1L, structural_repeats = 1L, missing_policy = "complete")
  expect_equal(a$full_models$Y1$coefficient, b$full_models$Y1$coefficient)
  missing <- .available_case_fit()
  expect_error(associate(missing$fit, structure, missing_policy = "error"), "missing_policy = \"error\"")
})

test_that("effect functions use the respondents observed on their own constructs", {
  skip_on_cran()
  setup <- .available_case_fit()
  association <- associate(setup$fit, specify_structure(Y1 ~ linear(A) + linear(B),
    Y2 ~ linear(A) + linear(B) + linear(Y1), order = c("A", "B", "Y1", "Y2")),
    seed = 1L, structural_repeats = 1L)
  both <- sum(stats::complete.cases(setup$data[c("y1", "y2")]))
  expect_equal(indirect_effect(association, "A", "Y2")$n, both)
  expect_equal(causal_effect(association, "Y1", "Y2", adjust = c("A", "B"))$n, both)
  expect_equal(causal_indirect_effect(association, "A", "Y2", adjust = "B")$n, both)
})

test_that("contrast bootstraps keep each equation's own respondents", {
  skip_on_cran()
  setup <- .available_case_fit()
  association <- associate(setup$fit, .available_case_structure(), seed = 1L, structural_repeats = 1L)
  boot_fit <- cssem:::.association_bootstrap_fit(association)
  expect_equal(sum(is.finite(boot_fit$locked_scores$Y2)), sum(!is.na(setup$data$y2)))
  result <- contrast(association, contrast_spec(list(slope = "edge:Y2~A")), reps = 5L, seed = 2L)
  expect_equal(result$successful_replicates, 5L)
})

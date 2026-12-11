.interaction_test_data <- function(n = 400L, seed = 11L) {
  set.seed(seed)
  a <- stats::rnorm(n); b <- stats::rnorm(n)
  item <- function(x) as.integer(cut(x, c(-Inf, -1, 0, 1, Inf)))
  eta <- .8 * a + .5 * b + .8 * a * b
  data.frame(a1 = item(a + stats::rnorm(n, sd = .5)), a2 = item(a + stats::rnorm(n, sd = .5)),
    b1 = item(b + stats::rnorm(n, sd = .5)), b2 = item(b + stats::rnorm(n, sd = .5)),
    y = item(eta + stats::rlogis(n, scale = .5)), z = as.integer(eta + stats::rlogis(n) > 0))
}

.categorical_interaction_fit <- function(data) {
  model <- specify_measurement(A = ordinal("a1", "a2"), B = ordinal("b1", "b2"),
    Y = manifest("y", standardize = FALSE), Z = manifest("z", standardize = FALSE), folds = 2L)
  fit_states(model, data, seed = 3L, iterations = 4L, diagnostics = FALSE)
}

test_that("ordinal and binary outcomes fit an interaction like MASS and glm", {
  fit <- .categorical_interaction_fit(.interaction_test_data())
  scores <- fit$locked_scores
  # The interaction is declared before one main effect on purpose: terms must
  # stay matched to their coefficients whatever the order.
  association <- associate(fit, specify_structure(
    Y ~ linear(A) + A:B + linear(B), Z ~ linear(A) + A:B + linear(B),
    families = list(Y = ordinal_outcome(), Z = binary_outcome()),
    order = c("A", "B", "Y", "Z")))

  frame <- data.frame(y = ordered(scores$Y), z = scores$Z, A = scores$A, B = scores$B, AB = scores$A * scores$B)
  reference <- MASS::polr(y ~ A + AB + B, data = frame, Hess = TRUE)
  ordinal_model <- association$full_models$Y
  expect_equal(unname(ordinal_model$coefficient[c("A", "A:B", "B")]),
    unname(stats::coef(reference)[c("A", "AB", "B")]), tolerance = 1e-4)
  expect_equal(unname(ordinal_model$coefficient_se[c("A", "A:B", "B")]),
    unname(sqrt(diag(stats::vcov(reference)))[c("A", "AB", "B")]), tolerance = 1e-3)

  binary <- stats::glm(z ~ A + AB + B, family = stats::binomial(), data = frame)
  expect_equal(unname(association$full_models$Z$coefficient[c("(Intercept)", "A", "A:B", "B")]),
    unname(stats::coef(binary)), tolerance = 1e-4)

  # Predictions rebuild the product, including for a single row.
  contrast <- marginal_contrast(association, "Y", "A", c(-1, 1), newdata = data.frame(A = 0, B = 1))
  row <- function(a) stats::predict(reference, newdata = data.frame(A = a, B = 1, AB = a), type = "probs")
  expect_equal(contrast$contrast$probability_contrast, unname(row(1) - row(-1)), tolerance = 1e-4)

  table <- parameter_table(association)
  interaction <- table[table$outcome == "Y" & table$predictor == "A:B", ]
  expect_equal(interaction$units, "cumulative log-odds per product of constituent locked-score units")
  expect_true(is.finite(interaction$se))
  curve <- plot_data(association, type = "curve", outcome = "Y", predictor = "A", at = c(B = 1))
  expect_true(all(is.finite(curve$predicted)))

  expect_error(conditional_slopes(association, "Y", "A", "B"), "categorical outcome 'Y'")
  expect_error(indirect_effect(association, "A", "Y"), "categorical outcome")
  expect_error(causal_effect(association, "A", "Y", adjust = "B"), "categorical outcome")
  expect_error(causal_indirect_effect(association, "A", "Y", adjust = "B"), "categorical outcome")
  expect_error(conditional_indirect_effect(association, "A", "Y", "B"), "categorical outcome")
  expect_error(group_comparison(association, rep(c("g", "h"), length.out = nrow(scores))), "categorical outcome")
})

test_that("categorical outcomes still refuse curved shapes", {
  fit <- .categorical_interaction_fit(.interaction_test_data())
  expect_error(associate(fit, specify_structure(Y ~ A + A:B + B,
    families = list(Y = ordinal_outcome()), order = c("A", "B", "Y", "Z"))),
    "declare each main effect with linear")
})

test_that("the validation harness covers its design and runs a replication", {
  full <- categorical_interaction_manifest("full")
  expect_equal(nrow(full), 22L)
  expect_false(anyDuplicated(full$scenario) > 0L)
  shares <- .categorical_interaction_data(4000L, "topheavy", 0, seed = 1L)$data$y
  expect_equal(as.numeric(prop.table(table(shares))), c(.05, .10, .25, .60), tolerance = .1)
  skip_on_cran()
  one <- validate_categorical_interaction(categorical_interaction_manifest("screening")[4L, ], reps = 1L)
  expect_equal(one$engine, c("cssem", "gaussian"))
  expect_true(all(one$status == "success"))
  expect_true(all(is.finite(one$p_value)))
  expect_true(all(one$n_used < 1000L))
})

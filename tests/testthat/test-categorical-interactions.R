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
  # Wald z p-values, the same as summary() of the fitted likelihood models.
  expect_equal(interaction$p_value, 2 * stats::pnorm(-abs(interaction$estimate / interaction$se)))
  ordinal_rows <- table[table$outcome == "Y" & table$predictor %in% c("A", "B"), ]
  expect_equal(ordinal_rows$p_value,
    unname(2 * stats::pnorm(-abs(stats::coef(reference) / sqrt(diag(stats::vcov(reference))[names(stats::coef(reference))])))[c("A", "B")]),
    tolerance = 1e-3)
  binary_rows <- table[table$outcome == "Z" & table$predictor %in% c("A", "B"), ]
  expect_equal(binary_rows$p_value, unname(2 * stats::pnorm(-abs(summary(binary)$coefficients[c("A", "B"), "z value"]))),
    tolerance = 1e-3)
  curve <- plot_data(association, type = "curve", outcome = "Y", predictor = "A", at = c(B = 1))
  expect_true(all(is.finite(curve$predicted)))

  expect_error(conditional_slopes(association, "Y", "A", "B"), "categorical outcome 'Y'")
  expect_error(indirect_effect(association, "A", "Y"), "categorical outcome")
  expect_error(causal_effect(association, "A", "Y", adjust = "B"), "categorical outcome")
  expect_error(causal_indirect_effect(association, "A", "Y", adjust = "B"), "categorical outcome")
  expect_error(conditional_indirect_effect(association, "A", "Y", "B"), "categorical outcome")
  expect_error(group_comparison(association, rep(c("g", "h"), length.out = nrow(scores))), "categorical outcome")
})

test_that("effect functions treat a categorical outcome as continuous and say so", {
  fit <- .categorical_interaction_fit(.interaction_test_data())
  build <- function(...) associate(fit, specify_structure(Z ~ linear(A) + linear(B),
    Y ~ linear(Z) + linear(A) + linear(B), order = c("A", "B", "Z", "Y"), ...))
  ordinal_association <- build(families = list(Y = ordinal_outcome()))
  linear_association <- build()
  note <- "'Y' treated as continuous"

  # Point estimates, intervals and the correction all come from the linear fit.
  expect_warning(mediation <- indirect_effect(ordinal_association, "A", "Y", eiv_bootstrap = 20), note)
  reference <- indirect_effect(linear_association, "A", "Y", eiv_bootstrap = 20)
  expect_equal(mediation$summary, reference$summary)
  expect_equal(mediation$continuous_outcomes, "Y")
  expect_output(print(mediation), note)
  expect_output(print(summary(mediation)), note)

  expect_warning(causal_mediation <- causal_indirect_effect(ordinal_association, "A", "Y", adjust = "B"), note)
  expect_equal(causal_mediation$summary,
    causal_indirect_effect(linear_association, "A", "Y", adjust = "B")$summary)
  expect_output(print(causal_mediation), note)

  expect_warning(effect <- causal_effect(ordinal_association, "Z", "Y", adjust = "A"), note)
  expect_equal(effect$adjusted_effect,
    causal_effect(linear_association, "Z", "Y", adjust = "A")$adjusted_effect)
  expect_output(print(effect), note)

  group <- rep(c("g", "h"), length.out = nrow(fit$locked_scores))
  expect_warning(comparison <- group_comparison(ordinal_association, group, permutations = 0), note)
  expect_output(print(comparison), note)

  # The association itself keeps its ordinal coefficients, and a continuous
  # outcome is not flagged.
  expect_equal(ordinal_association$full_models$Y$family$family, "ordinal")
  expect_null(reference$continuous_outcomes)

  moderated <- associate(fit, specify_structure(Z ~ linear(A) + linear(B) + A:B,
    Y ~ linear(Z) + linear(A), families = list(Y = ordinal_outcome()), order = c("A", "B", "Z", "Y")))
  expect_warning(conditional <- conditional_indirect_effect(moderated, "A", "Y", "B"), note)
  expect_output(print(conditional), note)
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

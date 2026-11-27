test_that("linear equality constraints pool selected structural coefficients", {
  n <- 80L; set.seed(19)
  A <- rnorm(n); B <- 1.5 * A + rnorm(n, sd = .2); C <- 1.5 * A + rnorm(n, sd = .2)
  fit <- structure(list(locked_scores = data.frame(A = A, B = B, C = C),
    folds = rep(1:4, length.out = n), reliability = c(A = NA_real_, B = NA_real_, C = NA_real_)), class = "fit_states")
  structure <- specify_structure(B ~ linear(A), C ~ linear(A), order = c("A", "B", "C"))
  result <- associate(fit, structure, structural_repeats = 1L, seed = 4L,
    constraints = cssem_constraint(equal = list(c("B~A", "C~A"))))
  expect_s3_class(result, "cssem_association")
  expect_true(isTRUE(result$constraints$active))
  b <- result$full_models$B$coefficient[result$full_models$B$maps$A][1L]
  c <- result$full_models$C$coefficient[result$full_models$C$maps$A][1L]
  expect_equal(b, c, tolerance = 1e-10)
  expect_true(is.finite(result$constraint_diagnostics$condition_number))
  expect_true(all(is.na(result$candidate_metrics$rmse)))
  expect_true(all(is.na(result$predictions$B$theory)))
})

test_that("constrained fits report no errors-in-variables corrected estimates", {
  n <- 120L; set.seed(23)
  A <- rnorm(n); B <- .4 * A + rnorm(n); C <- .5 * A + .3 * B + rnorm(n)
  fit <- structure(list(locked_scores = data.frame(A = A, B = B, C = C),
    folds = rep(1:4, length.out = n), reliability = c(A = .7, B = .7, C = .7)), class = "fit_states")
  structure <- specify_structure(C ~ linear(A) + linear(B), order = c("A", "B", "C"))
  free <- associate(fit, structure, structural_repeats = 1L, seed = 4L)
  expect_true(all(free$corrected_effects$eiv_applicable))
  expect_true(all(is.finite(free$corrected_effects$latent_standardized_estimate)))

  result <- associate(fit, structure, structural_repeats = 1L, seed = 4L,
    constraints = cssem_constraint(fixed = c("C~A" = 0)))
  corrected <- result$corrected_effects
  model <- result$full_models$C
  constrained <- vapply(corrected$predictor, function(predictor)
    unname(model$coefficient[model$maps[[predictor]]][1L]), numeric(1))
  expect_equal(corrected$naive_estimate, unname(constrained), tolerance = 1e-10)
  expect_equal(corrected$naive_estimate[corrected$predictor == "A"], 0, tolerance = 1e-10)
  for (column in c("corrected_estimate", "corrected_ci_low", "corrected_ci_high",
      "corrected_se", "corrected_p",
      "latent_standardized_estimate", "latent_standardized_ci_low", "latent_standardized_ci_high")) {
    expect_true(column %in% names(corrected), info = column)
    expect_true(all(is.na(corrected[[column]])), info = column)
  }
  expect_false(any(corrected$eiv_applicable))
  expect_match(corrected$eiv_diagnostic, "disabled for constrained")

  diagnostics <- result$numerical_diagnostics
  expect_match(diagnostics$message, "disabled for constrained")
  for (column in c("rank", "condition_number", "corrected_condition_number", "singular",
      "correction_shrink", "correction_strength", "reliability_floor_applied", "stable"))
    expect_true(all(is.na(diagnostics[[column]])), info = column)

  table <- parameter_table(result)
  table <- table[match(corrected$predictor, table$predictor), ]
  expect_equal(table$estimate, unname(constrained), tolerance = 1e-10)
  expect_equal(table$estimate_basis, rep("naive", 2L))
  expect_true(all(is.na(table$corrected_estimate)))
  for (column in c("se", "p_value")) {
    expect_true(column %in% names(table), info = column)
    expect_true(all(is.na(table[[column]])), info = column)
  }
  expect_match(table$availability_reason, "disabled for constrained")
})

test_that("indirect effects from constrained fits are naive and respect the constraints", {
  n <- 120L; set.seed(23)
  A <- rnorm(n); B <- .4 * A + rnorm(n); C <- .5 * A + .3 * B + rnorm(n)
  fit <- structure(list(locked_scores = data.frame(A = A, B = B, C = C),
    folds = rep(1:4, length.out = n), reliability = c(A = .7, B = .7, C = .7)), class = "fit_states")
  structure <- specify_structure(B ~ linear(A), C ~ linear(A) + linear(B), order = c("A", "B", "C"))
  free <- indirect_effect(associate(fit, structure, structural_repeats = 1L, seed = 4L), "A", "C")
  expect_true(free$disattenuated)

  association <- associate(fit, structure, structural_repeats = 1L, seed = 4L,
    constraints = cssem_constraint(fixed = c("C~A" = 0)))
  result <- indirect_effect(association, "A", "C")
  expect_false(result$disattenuated)
  expect_true(all(is.na(result$summary$disattenuated_effect)))
  expect_true(all(is.na(result$path_specific$disattenuated_effect)))
  table <- parameter_table(result)
  expect_equal(table$estimate[table$component == "direct"], 0, tolerance = 1e-10)
  expect_true(all(table$estimate_basis == "naive"))
  expect_output(print(result), "disabled for constrained")
  expect_error(indirect_effect(association, "A", "C", eiv_bootstrap = 20L), "constrained")
})

test_that("fixed constraints and unsupported settings fail explicitly", {
  n <- 40L; scores <- data.frame(A = seq_len(n) / n, B = seq_len(n)^2 / n)
  fit <- structure(list(locked_scores = scores, folds = rep(1:4, length.out = n),
    reliability = c(A = NA_real_, B = NA_real_)), class = "fit_states")
  structure <- specify_structure(B ~ linear(A), order = c("A", "B"))
  fixed <- associate(fit, structure, structural_repeats = 1L,
    constraints = cssem_constraint(fixed = c("B~A" = 0)))
  expect_equal(unname(fixed$full_models$B$coefficient[fixed$full_models$B$maps$A][1L]), 0, tolerance = 1e-10)
  expect_error(cssem_constraint(equal = list(c("B~A", "B~A"))), "duplicate")
  expect_error(associate(fit, structure, structural_repeats = 1L,
    constraints = cssem_constraint(fixed = c("B~A" = 0)), respondent_weighting = "information"), "information weighting")
  expect_error(associate(fit, structure, structural_repeats = 1L,
    constraints = cssem_constraint(fixed = c("B~A" = 0)), reliability = c(A = .8)), "EIV")
  nonlinear <- specify_structure(B ~ linear(A), C ~ smooth(A), order = c("A", "B", "C"))
  fit_three <- structure(list(locked_scores = cbind(scores, C = scores$A),
    folds = rep(1:4, length.out = n), reliability = c(A = NA_real_, B = NA_real_, C = NA_real_)), class = "fit_states")
  expect_error(associate(fit_three, nonlinear, structural_repeats = 1L,
    fixed_shapes = list(B = c(A = "linear"), C = c(A = "smooth_df3")),
    constraints = cssem_constraint(fixed = c("B~A" = 0))), "every selected structural edge")
})

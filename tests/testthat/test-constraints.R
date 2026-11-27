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

test_that("causal functions, causal routing, and reports refuse constrained fits", {
  n <- 120L; set.seed(23)
  W <- rnorm(n); A <- .4 * W + rnorm(n); B <- .4 * A + .3 * W + rnorm(n); C <- .5 * A + .3 * B + .3 * W + rnorm(n)
  fit <- structure(list(locked_scores = data.frame(W = W, A = A, B = B, C = C),
    folds = rep(1:4, length.out = n), reliability = c(W = .7, A = .7, B = .7, C = .7)), class = "fit_states")
  order <- c("W", "A", "B", "C")
  structure <- specify_structure(B ~ linear(W) + linear(A), C ~ linear(W) + linear(A) + linear(B), order = order)
  free <- associate(fit, structure, structural_repeats = 1L, seed = 4L)
  constrained <- associate(fit, structure, structural_repeats = 1L, seed = 4L,
    constraints = cssem_constraint(fixed = c("C~A" = 0)))

  expect_error(causal_effect(constrained, "A", "C"), "causal_effect\\(\\).*constrain")
  for (estimand in c("adjusted_linear", "adjusted_dml", "adjusted_ame"))
    expect_error(causal_effect(constrained, "A", "C", adjust = "W", estimand = estimand,
      temporal_order = order), "constrain", info = estimand)
  expect_error(causal_indirect_effect(constrained, "A", "C", adjust = "W"),
    "causal_indirect_effect\\(\\).*constrain")
  edge <- causal_edge("A", "C", adjust = "W")
  expect_error(route(constrained, causal = list(edge), temporal_order = order), "constrain")

  routed <- route(constrained)
  rows <- constrained$corrected_effects
  expect_equal(routed$table$effect[match(paste(rows$predictor, rows$outcome),
    sub("→", " ", routed$table$path))], rows$naive_estimate, tolerance = 1e-10)
  report <- evidence_report(constrained, routing = routed)
  expect_equal(report$effects$estimate[report$effects$path == "A→C"], 0, tolerance = 1e-10)
  expect_null(report$causal_claims)

  # Causal results from another association must not enter a constrained report.
  free_routed <- route(free, causal = list(edge), temporal_order = order)
  direct <- causal_effect(free, "A", "C", adjust = "W", temporal_order = order)
  indirect <- causal_indirect_effect(free, "A", "C", adjust = "W", temporal_order = order)
  expect_error(evidence_report(constrained, routing = free_routed), "constrain")
  expect_error(evidence_report(constrained, causal = list(direct)), "constrain")
  expect_error(evidence_report(constrained, causal = indirect), "constrain")
  # Nor may a causal object that was estimated on a constrained fit by an earlier version.
  stale <- direct; stale$association <- constrained
  expect_error(evidence_report(free, causal = stale), "constrain")
  expect_s3_class(evidence_report(free, routing = free_routed, causal = indirect), "evidence_report")
})

test_that("group comparisons refuse constrained fits and still refit unconstrained ones", {
  n <- 120L; set.seed(23)
  A <- rnorm(n); B <- .4 * A + rnorm(n); C <- .5 * A + .3 * B + rnorm(n)
  scores <- data.frame(A = A, B = B, C = C); group <- rep(c("g1", "g2"), length.out = n)
  fit <- structure(list(locked_scores = scores, folds = rep(1:4, length.out = n),
    reliability = c(A = .7, B = .7, C = .7), row_ids = seq_len(n)), class = "fit_states")
  structure <- specify_structure(B ~ linear(A), C ~ linear(A) + linear(B), order = c("A", "B", "C"))
  constrained <- associate(fit, structure, structural_repeats = 1L, seed = 4L,
    constraints = cssem_constraint(fixed = c("C~A" = 0)))
  expect_error(group_comparison(constrained, group, permutations = 0L), "group_comparison\\(\\).*constraints")

  # No constraints, or a declaration that restricts nothing, still compares groups.
  for (constraints in list(NULL, cssem_constraint())) {
    association <- associate(fit, structure, structural_repeats = 1L, seed = 4L, constraints = constraints)
    effects <- group_comparison(association, group, permutations = 0L)$group_effects
    own <- effects[effects$outcome == "C" & effects$group == "g1", ]
    expect_equal(own$estimate[match(c("A", "B"), own$predictor)],
      unname(stats::coef(stats::lm(C ~ A + B, scores[group == "g1", ]))[c("A", "B")]), tolerance = 1e-6)
  }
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

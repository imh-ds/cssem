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

# Locked scores for within-group constraint tests: path slopes differ by group.
group_constraint_fit <- function(n = 160L) {
  set.seed(23)
  group <- rep(c("g1", "g2"), length.out = n); first <- group == "g1"
  A <- stats::rnorm(n); B <- ifelse(first, .2, .8) * A + stats::rnorm(n)
  C <- ifelse(first, .7, .3) * A + ifelse(first, .2, .5) * B + stats::rnorm(n)
  scores <- data.frame(A = A, B = B, C = C)
  list(scores = scores, group = group, fit = structure(list(locked_scores = scores, folds = rep(1:4, length.out = n),
    reliability = c(A = .7, B = .7, C = .7), row_ids = seq_len(n)), class = "fit_states"))
}

group_constraint_association <- function(fit, constraints) {
  associate(fit, specify_structure(B ~ linear(A), C ~ linear(A) + linear(B), order = c("A", "B", "C")),
    structural_repeats = 1L, seed = 4L, constraints = constraints)
}

# Independent solve of B~A = C~A by reparameterising to one shared column.
solve_shared_slope <- function(d) {
  X <- rbind(cbind(1, 0, d$A, 0), cbind(0, 1, d$A, d$B))
  beta <- unname(stats::lm.fit(X, c(d$B, d$C))$coefficients)
  c("B~A" = beta[[3L]], "C~A" = beta[[3L]], "C~B" = beta[[4L]])
}

edge_names <- function(rows) paste(rows$outcome, rows$predictor, sep = "~")

test_that("equality constraints hold within each group and in every permutation refit", {
  data <- group_constraint_fit()
  association <- group_constraint_association(data$fit, cssem_constraint(equal = list(c("B~A", "C~A"))))
  result <- group_comparison(association, data$group, reference = "g1", permutations = 39L, seed = 7L)

  effects <- result$group_effects
  for (g in c("g1", "g2")) {
    own <- effects[effects$group == g, ]
    expected <- solve_shared_slope(data$scores[data$group == g, ])
    expect_equal(own$estimate, unname(expected[edge_names(own)]), tolerance = 1e-8, info = g)
    expect_identical(own$estimate[edge_names(own) == "B~A"], own$estimate[edge_names(own) == "C~A"])
  }
  # The shared value is not forced to be equal across groups.
  expect_gt(abs(diff(effects$estimate[edge_names(effects) == "B~A"])), .01)

  contrasts <- result$contrasts
  set.seed(7L)
  null <- t(vapply(seq_len(39L), function(b) {
    permuted <- sample(data$group, length(data$group), replace = FALSE)
    solve_shared_slope(data$scores[permuted == "g2", ]) - solve_shared_slope(data$scores[permuted == "g1", ])
  }, numeric(3L)))
  for (edge in colnames(null)) {
    row <- contrasts[edge_names(contrasts) == edge, ]
    expect_equal(row$difference, row$estimate - row$reference_estimate, tolerance = 1e-12, info = edge)
    expect_equal(c(row$null_low, row$null_high),
      unname(stats::quantile(null[, edge], c(.025, .975))), tolerance = 1e-8, info = edge)
    expect_equal(row$p_value, (1 + sum(abs(null[, edge]) >= abs(row$difference))) / 40, info = edge)
    expect_equal(row$successful_permutations, 39L, info = edge)
  }
  linked <- contrasts[edge_names(contrasts) %in% c("B~A", "C~A"), ]
  for (column in c("difference", "null_low", "null_high", "p_value"))
    expect_identical(linked[[column]][[1L]], linked[[column]][[2L]], info = column)
  expect_equal(linked$constraint, rep("equal: B~A = C~A", 2L))
  expect_equal(contrasts$constraint[edge_names(contrasts) == "C~B"], "none")
  expect_match(paste(result$limitations, collapse = " "), "within each group")
})

test_that("a fixed path takes its value in every group and has no contrast", {
  data <- group_constraint_fit()
  association <- group_constraint_association(data$fit, cssem_constraint(fixed = c("C~A" = .2)))
  result <- group_comparison(association, data$group, reference = "g1", permutations = 19L, seed = 7L)

  effects <- result$group_effects
  expect_identical(effects$estimate[edge_names(effects) == "C~A"], c(.2, .2))
  for (g in c("g1", "g2")) {
    d <- data$scores[data$group == g, ]; own <- effects[effects$group == g, ]
    expect_equal(own$estimate[edge_names(own) == "B~A"], unname(stats::coef(stats::lm(B ~ A, d))[["A"]]), tolerance = 1e-8)
    expect_equal(own$estimate[edge_names(own) == "C~B"],
      unname(stats::coef(stats::lm(I(C - .2 * A) ~ B, d))[["B"]]), tolerance = 1e-8)
  }
  fixed <- result$contrasts[edge_names(result$contrasts) == "C~A", ]
  expect_false(fixed$available)
  for (column in c("estimate", "reference_estimate", "difference", "null_low", "null_high", "p_value"))
    expect_true(is.na(fixed[[column]]), info = column)
  expect_match(fixed$availability_reason, "[Ff]ixed")
  expect_equal(fixed$successful_permutations, 0L)
  free <- result$contrasts[edge_names(result$contrasts) != "C~A", ]
  expect_true(all(free$available)); expect_true(all(is.finite(free$p_value)))
})

test_that("groups that cannot be solved under the constraints are unavailable", {
  data <- group_constraint_fit()
  group <- data$group
  group[1:3] <- "small"; group[4:23] <- "flat"
  data$fit$locked_scores$B[group == "flat"] <- 1
  association <- group_constraint_association(data$fit, cssem_constraint(equal = list(c("B~A", "C~A"))))
  expect_warning(result <- group_comparison(association, group, reference = "g1", permutations = 9L, seed = 7L),
    "below min_group_size")

  effects <- result$group_effects
  unsolved <- effects[effects$group %in% c("small", "flat"), ]
  expect_false(any(unsolved$available)); expect_true(all(is.na(unsolved$estimate)))
  expect_match(unsolved$availability_reason[unsolved$group == "small"], "Too few complete rows")
  expect_match(unsolved$availability_reason[unsolved$group == "flat"], "rank deficient")
  bad <- result$contrasts[result$contrasts$group %in% c("small", "flat"), ]
  expect_false(any(bad$available))
  for (column in c("difference", "null_low", "null_high", "p_value"))
    expect_true(all(is.na(bad[[column]])), info = column)
  expect_true(all(bad$successful_permutations == 0L))
  expect_true(all(result$contrasts$available[result$contrasts$group == "g2"]))
})

test_that("permutation draws that cannot be solved are excluded, not counted as zero", {
  data <- group_constraint_fit(80L)
  # Four rows carry D, so some relabelings leave one group without variation in D.
  D <- numeric(80L); D[1:4] <- 1
  data$scores$D <- D; data$fit$locked_scores$D <- D; data$fit$reliability <- c(data$fit$reliability, D = .7)
  association <- associate(data$fit,
    specify_structure(B ~ linear(A), C ~ linear(A) + linear(D), order = c("D", "A", "B", "C")),
    structural_repeats = 1L, seed = 4L, constraints = cssem_constraint(equal = list(c("B~A", "C~A"))))
  result <- group_comparison(association, data$group, reference = "g1", permutations = 199L, seed = 7L)
  solve_d <- function(d) {
    if (stats::var(d$D) == 0) return(NA_real_)
    X <- rbind(cbind(1, 0, d$A, 0), cbind(0, 1, d$A, d$D))
    unname(stats::lm.fit(X, c(d$B, d$C))$coefficients)[[4L]]
  }
  set.seed(7L)
  null <- vapply(seq_len(199L), function(b) {
    permuted <- sample(data$group, length(data$group), replace = FALSE)
    solve_d(data$scores[permuted == "g2", ]) - solve_d(data$scores[permuted == "g1", ])
  }, numeric(1L))
  solved <- null[is.finite(null)]
  row <- result$contrasts[edge_names(result$contrasts) == "C~D", ]
  expect_gt(length(solved), 0L); expect_lt(length(solved), 199L)
  expect_equal(row$successful_permutations, length(solved))
  expect_equal(row$p_value, (1 + sum(abs(solved) >= abs(row$difference))) / (length(solved) + 1))
  expect_equal(c(row$null_low, row$null_high), unname(stats::quantile(solved, c(.025, .975))), tolerance = 1e-8)
})

test_that("unconstrained group comparisons refit each group without constraint columns", {
  data <- group_constraint_fit()
  # No constraints, or a declaration that restricts nothing.
  for (constraints in list(NULL, cssem_constraint())) {
    result <- group_comparison(group_constraint_association(data$fit, constraints), data$group, permutations = 0L)
    effects <- result$group_effects
    own <- effects[effects$outcome == "C" & effects$group == "g1", ]
    expect_equal(own$estimate[match(c("A", "B"), own$predictor)],
      unname(stats::coef(stats::lm(C ~ A + B, data$scores[data$group == "g1", ]))[c("A", "B")]), tolerance = 1e-6)
    expect_false("constraint" %in% c(names(effects), names(result$contrasts)))
    expect_false("successful_permutations" %in% names(result$contrasts))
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

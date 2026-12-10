# Phase 1 of the higher-order design (G16a): the hierarchical estimator only.

.ho_simulate <- function(n, gamma, items = 4L, a = 1.7, seed = 1L) {
  set.seed(seed); eta <- stats::rnorm(n); tau <- c(-1.5, -.5, .5, 1.5)
  Ys <- lapply(gamma, function(g) {
    theta <- g * eta + sqrt(1 - g^2) * stats::rnorm(n)
    sapply(seq_len(items), function(j) {
      p <- stats::plogis(outer(a * theta, tau, "-"))
      1L + rowSums(matrix(stats::runif(n * 4L), n, 4L) < p)
    })
  })
  list(eta = eta, Ys = Ys)
}
.ho_scales <- function(K, items = 4L) rep(list(rep("ordinal", items)), K)
.ho_k <- function(K, items = 4L) rep(list(rep(5L, items)), K)

test_that("the nested-quadrature likelihood matches the exact Gaussian likelihood", {
  set.seed(3); n <- 50L; gamma <- c(.8, .5, .7); slope <- c(.9, .7, 1.1); sigma <- .6
  eta <- stats::rnorm(n)
  Ys <- lapply(gamma, function(g) {
    theta <- g * eta + sqrt(1 - g^2) * stats::rnorm(n)
    sapply(slope, function(s) s * theta + stats::rnorm(n, 0, sigma))
  })
  encoders <- lapply(1:3, function(k) lapply(slope, function(s)
    list(type = "continuous", intercept = 0, slope = s, sigma = sigma)))
  nodes <- seq(-4, 4, length.out = 31L); prior <- stats::dnorm(nodes); prior <- prior / sum(prior)
  log_lik <- lapply(1:3, function(k) cssem:::.component_log_likelihood(encoders[[k]], Ys[[k]], nodes))
  quadrature <- cssem:::.higher_order_estep(log_lik, gamma, nodes, prior)$loglik
  lambda <- kronecker(diag(3), matrix(slope)); phi <- outer(gamma, gamma); diag(phi) <- 1
  S <- lambda %*% phi %*% t(lambda) + diag(sigma^2, 9L)
  C <- chol(S); z <- backsolve(C, t(do.call(cbind, Ys)), transpose = TRUE)
  exact <- sum(-.5 * colSums(z^2) - sum(log(diag(C))) - 4.5 * log(2 * pi))
  expect_equal(quadrature, exact, tolerance = .05 / abs(exact))
})

test_that("zero loadings reduce component posteriors to the single-construct posterior", {
  d <- .ho_simulate(200L, c(.7, .7, .7), seed = 4L)
  nodes <- seq(-4, 4, length.out = 31L); prior <- stats::dnorm(nodes); prior <- prior / sum(prior)
  fits <- lapply(d$Ys, function(Y) cssem:::.fit_construct_mml(Y, rep("ordinal", 4L), rep(5L, 4L),
    iterations = 3L, nodes = nodes))
  log_lik <- lapply(seq_along(fits), function(k)
    cssem:::.component_log_likelihood(fits[[k]]$encoders, d$Ys[[k]], nodes))
  estep <- cssem:::.higher_order_estep(log_lik, c(0, 0, 0), nodes, prior)
  for (k in seq_along(fits)) {
    standalone <- cssem:::.eap_posterior(fits[[k]]$encoders, d$Ys[[k]], nodes, prior)
    expect_equal(estep$components[[k]], standalone, tolerance = 1e-8)
  }
  expect_equal(estep$eta, matrix(prior, nrow(estep$eta), length(nodes), byrow = TRUE), tolerance = 1e-8)
})

test_that("fixed zero loadings reproduce independent single-construct fits", {
  d <- .ho_simulate(300L, c(.7, .7, .7), seed = 5L)
  joint <- cssem:::.fit_hierarchical_mml(d$Ys, .ho_scales(3L), .ho_k(3L), gamma_fixed = c(0, 0, 0),
    iterations = 60L, tolerance = 1e-4)
  for (k in 1:3) {
    alone <- cssem:::.fit_construct_mml(d$Ys[[k]], rep("ordinal", 4L), rep(5L, 4L),
      iterations = 60L, tolerance = 1e-4)
    expect_equal(vapply(joint$encoders[[k]], `[[`, numeric(1), "a"),
      vapply(alone$encoders, `[[`, numeric(1), "a"), tolerance = 5e-3)
  }
  expect_true(joint$gamma_fixed)
  expect_false(any(joint$boundary_loading))
})

test_that("the estimator recovers second-order loadings and the higher-order state", {
  d <- .ho_simulate(800L, c(.8, .5, .7), seed = 6L)
  fit <- cssem:::.fit_hierarchical_mml(d$Ys, .ho_scales(3L), .ho_k(3L), tolerance = 2e-3)
  expect_true(fit$converged)
  expect_equal(fit$gamma, c(.8, .5, .7), tolerance = .1)
  expect_gt(stats::cor(fit$training_scores, d$eta), .7)
  # EM never worsens the marginal likelihood beyond the ridge-penalty slack.
  expect_lt(max(diff(fit$objective_trace)), 1e-6 * abs(fit$objective_trace[1L]))
  expect_equal(nrow(fit$gamma_trace), fit$iterations + 1L)
})

test_that("two components require and honor equal loadings", {
  d <- .ho_simulate(600L, c(.7, .7), seed = 7L)
  expect_error(cssem:::.fit_hierarchical_mml(d$Ys, .ho_scales(2L), .ho_k(2L)), "equal_loadings = TRUE")
  fit <- cssem:::.fit_hierarchical_mml(d$Ys, .ho_scales(2L), .ho_k(2L), equal_loadings = TRUE,
    tolerance = 2e-3)
  expect_identical(fit$gamma[1L], fit$gamma[2L])
  expect_equal(fit$gamma[1L], .7, tolerance = .1)
})

test_that("loadings at the grid bound are flagged, not silently clipped", {
  d <- .ho_simulate(400L, c(.995, .995, .995), seed = 8L)
  fit <- cssem:::.fit_hierarchical_mml(d$Ys, .ho_scales(3L), .ho_k(3L), tolerance = 2e-3)
  expect_true(any(fit$boundary_loading))
  expect_true(all(abs(fit$gamma) <= cssem:::.higher_order_gamma_bound))
})

test_that("a respondent missing a whole component is still scored from the others", {
  d <- .ho_simulate(300L, c(.8, .6, .7), seed = 9L)
  d$Ys[[2L]][1:20, ] <- NA_integer_
  fit <- cssem:::.fit_hierarchical_mml(d$Ys, .ho_scales(3L), .ho_k(3L), iterations = 10L, tolerance = 5e-3)
  post <- cssem:::.hierarchical_posterior(fit, d$Ys)
  expect_true(all(is.finite(post$eta)))
  expect_equal(rowSums(post$components[[2L]]), rep(1, 300L), tolerance = 1e-10)
  # With component 2 unobserved, its posterior follows eta through gamma_2 only,
  # so its mean is gamma_2 times the eta posterior mean.
  nodes <- fit$nodes
  expect_equal(drop(post$components[[2L]][1:20, ] %*% nodes),
    fit$gamma[2L] * drop(post$eta[1:20, ] %*% nodes), tolerance = .05)
  expect_true(all(is.finite(fit$training_scores)))
})

test_that("invalid declarations fail early", {
  d <- .ho_simulate(50L, c(.7, .7, .7), seed = 10L)
  expect_error(cssem:::.fit_hierarchical_mml(d$Ys[1L], .ho_scales(1L), .ho_k(1L)), "at least two")
  bad <- d$Ys; bad[[3L]] <- bad[[3L]][-1L, ]
  expect_error(cssem:::.fit_hierarchical_mml(bad, .ho_scales(3L), .ho_k(3L)), "same respondents")
  expect_error(cssem:::.fit_hierarchical_mml(d$Ys, .ho_scales(3L), .ho_k(3L), gamma_fixed = c(.99, 0, 0)),
    "gamma_fixed")
})

# ---------------------------------------------------------------------------
# Phase 2: declaration, preflight, and fit_states() integration.

.ho_frame <- function(n = 300L, gamma = c(.8, .6, .7), seed = 21L) {
  set.seed(seed); eta <- stats::rnorm(n); tau <- c(-1.5, -.5, .5, 1.5)
  items <- function(theta, prefix) {
    out <- sapply(1:3, function(j) {
      p <- stats::plogis(outer(1.7 * theta, tau, "-"))
      1L + rowSums(matrix(stats::runif(n * 4L), n, 4L) < p)
    })
    colnames(out) <- paste0(prefix, 1:3); out
  }
  theta <- lapply(gamma, function(g) g * eta + sqrt(1 - g^2) * stats::rnorm(n))
  x <- stats::rnorm(n)
  y <- .5 * eta + .3 * x + stats::rnorm(n, 0, .8)
  data <- data.frame(items(x, "x"), items(theta[[1L]], "a"), items(theta[[2L]], "b"),
    items(theta[[3L]], "c"), items(y, "y"))
  list(data = data, eta = eta)
}
.ho_model <- function(...) specify_measurement(
  X = ordinal("x1", "x2", "x3"), A = ordinal("a1", "a2", "a3"), B = ordinal("b1", "b2", "b3"),
  C = ordinal("c1", "c2", "c3"), Y = ordinal("y1", "y2", "y3"),
  H = higher_order("A", "B", "C"), folds = 2L, ...)

ho_fixture <- local({
  sim <- .ho_frame()
  sim$data$a1[1:10] <- NA
  sim$data[11:15, c("b1", "b2", "b3")] <- NA
  sim$data[16:18, c(paste0("a", 1:3), paste0("b", 1:3), paste0("c", 1:3))] <- NA
  fit <- suppressWarnings(fit_states(.ho_model(), sim$data, iterations = 4L, diagnostics = TRUE))
  list(sim = sim, fit = fit)
})

test_that("higher_order() validates its arguments", {
  expect_s3_class(higher_order("A", "B", "C"), "cssem_higher_order")
  expect_error(higher_order("A"), "two or more")
  expect_error(higher_order("A", "A"), "two or more")
  expect_error(higher_order("A", "B", equal_loadings = NA), "TRUE or FALSE")
})

test_that("specify_measurement() attaches higher-order blocks and rejects invalid ones", {
  m <- .ho_model()
  expect_identical(m$higher_order$H$components, c("A", "B", "C"))
  expect_identical(names(m$constructs), c("X", "A", "B", "C", "Y"))
  expect_output(print(m), "Higher-order H <- A, B, C")
  expect_identical(cssem:::.all_construct_names(m), c("X", "A", "B", "C", "Y", "H"))
  expect_identical(cssem:::.construct_indicators(m, "H"), c(paste0("a", 1:3), paste0("b", 1:3), paste0("c", 1:3)))
  expect_identical(cssem:::.higher_order_block(m, "B"), "H")
  expect_null(cssem:::.higher_order_block(m, "X"))
  A <- ordinal("a1", "a2"); B <- ordinal("b1", "b2"); C <- ordinal("c1", "c2")
  expect_error(specify_measurement(A = A, B = B, H = higher_order("A", "B")), "equal_loadings = TRUE")
  expect_error(specify_measurement(A = A, B = B, H = higher_order("A", "Z", "B")), "undeclared")
  expect_error(specify_measurement(A = A, B = B, C = C, H = higher_order("A", "B"),
    G = higher_order("B", "C", equal_loadings = TRUE)), "equal_loadings|more than one")
  expect_error(specify_measurement(A = A, B = B, C = C, H = higher_order("A", "B", equal_loadings = TRUE),
    G = higher_order("H", "C", equal_loadings = TRUE)), "two levels")
  expect_error(specify_measurement(A = A, B = B, M = manifest("m"), H = higher_order("A", "B", "M")), "manifest")
  expect_error(specify_measurement(H = higher_order("A", "B", "C")), "first-order components")
  expect_s3_class(specify_measurement(A = A, B = B, H = higher_order("A", "B", equal_loadings = TRUE)), "cssem_model")
})

test_that("check_model() reports invalid hand-built higher-order declarations", {
  m <- .ho_model()
  m$higher_order$G <- list(components = c("B", "X"), equal_loadings = FALSE)
  m$higher_order$A <- list(components = c("Z", "H", "Y"), equal_loadings = FALSE)
  codes <- check_model(m)$code
  expect_true(all(c("higher_order_two_components", "higher_order_shared_component", "higher_order_name_clash",
    "higher_order_nested", "higher_order_unknown_component") %in% codes))
  expect_equal(nrow(check_model(.ho_model())), 0L)
})

test_that("fit_states() fits a higher-order block jointly and locks every state", {
  fit <- ho_fixture$fit
  expect_identical(names(fit$locked_scores), c("X", "A", "B", "C", "Y", "H"))
  for (field in c("reliability", "stability")) expect_true(all(is.finite(fit[[field]][c("A", "B", "C", "H")])))
  expect_true(all(is.finite(fit$score_posterior_sd$H)))
  expect_gt(stats::cor(fit$locked_scores$H, ho_fixture$sim$eta), .6)
  diag <- fit$higher_order_diagnostics
  expect_identical(diag$component, c("A", "B", "C"))
  expect_true(all(abs(diag$loading) > .3 & abs(diag$loading) <= cssem:::.higher_order_gamma_bound))
  expect_true(all(diag$items_only_correlation > .8))
  # The higher-order reliability is shrunk by the share of the held-out score
  # that is estimation noise from the fold-specific loadings.
  expect_true(all(diag$estimation_noise_share >= 0 & diag$estimation_noise_share < .5))
  expect_lt(fit$reliability[["H"]], 1)
  expect_identical(fit$full_encoders$B$higher_order, "H")
  expect_identical(names(fit$full_encoders), c("X", "A", "B", "C", "Y"))
  expect_identical(fit$measurement_engine$H$estimator, "hierarchical_marginal")
  # Own-block correlations are loadings, not redundancy warnings.
  expect_false(any(grepl("(^H / )|( / H$)", fit$warnings$target[fit$warnings$type == "redundancy"])))
  expect_true(all(c("A", "B", "C") %in% unique(fit$item_metrics$construct)))
})

test_that("sample accounting treats components by their own items and H by its block", {
  rows <- sample_accounting(ho_fixture$fit)$rows
  status <- function(target, ids) rows$status[rows$target == target][ids]
  expect_true(all(status("A", 1:10) == "partial"))
  expect_true(all(status("B", 11:15) == "prior_only"))
  expect_true(all(status("H", 11:15) == "partial"))
  expect_true(all(status("H", 16:18) == "prior_only"))
  expect_true(all(status("A", 16:18) == "prior_only"))
})

test_that("score_states() scores a higher-order block through its joint encoder", {
  fit <- ho_fixture$fit
  indicators <- unlist(lapply(fit$model$constructs, `[[`, "indicators"), use.names = FALSE)
  scored <- score_states(fit, ho_fixture$sim$data[, indicators])
  expect_identical(names(scored), names(fit$locked_scores))
  for (nm in c("A", "H")) expect_gt(stats::cor(scored[[nm]], fit$locked_scores[[nm]]), .95)
  raw <- cssem:::.raw_construct_scores(fit, ho_fixture$sim$data[1:5, indicators[1:6]], "A")
  expect_true(all(is.finite(raw$A)))
})

test_that("measurement_parameters() and construct_card() report the block", {
  fit <- ho_fixture$fit
  loadings <- measurement_parameters(fit, "H")
  expect_identical(loadings$item, c("A", "B", "C"))
  expect_true(all(loadings$parameter == "higher_order_loading"))
  expect_equal(loadings$estimate, fit$higher_order_diagnostics$loading)
  all_rows <- measurement_parameters(fit)
  expect_true(all(c("discrimination", "higher_order_loading") %in% all_rows$parameter))
  card <- construct_card(fit, "H")
  expect_identical(card$higher_order$role, "higher_order")
  expect_equal(nrow(card$higher_order$loadings), 3L)
  expect_identical(construct_card(fit, "B")$higher_order$role, "component")
  expect_null(construct_card(fit, "X")$higher_order)
})

test_that("a higher-order construct works as a structural predictor and in prediction", {
  fit <- ho_fixture$fit
  st <- specify_structure(Y ~ H + X, order = c("X", "A", "B", "C", "H", "Y"))
  assoc <- suppressWarnings(associate(fit, st, structural_repeats = 1L))
  expect_true(all(is.finite(coef(assoc))))
  expect_gt(coef(assoc)[["Y~H"]], 0)
  pred <- predict(assoc, ho_fixture$sim$data[c(1:20, 101:140), ], missing_policy = "na")$predictions
  # Rows 16-18 have no item of the H block, so H is prior-only there.
  expect_identical(pred$status[16:18], rep("prior_only", 3L))
  expect_true(all(is.na(pred$prediction[16:18])))
  ok <- 21:60
  expect_true(all(is.finite(pred$prediction[ok])))
  # Full-data block scoring and the cross-fitted locked scores give closely
  # agreeing predictions for complete rows.
  locked <- fit$locked_scores[101:140, ]
  b <- coef(assoc)
  expect_gt(stats::cor(pred$prediction[ok], b[["Y~H"]] * locked$H + b[["Y~X"]] * locked$X), .95)
})

test_that("lavaan comparator syntax declares second-order factors", {
  m <- .ho_model()
  expect_match(cssem:::.lavaan_measurement_syntax(m), "H =~ A \\+ B \\+ C")
  two <- specify_measurement(A = ordinal("a1", "a2"), B = ordinal("b1", "b2"),
    H = higher_order("A", "B", equal_loadings = TRUE))
  expect_match(cssem:::.lavaan_measurement_syntax(two), "H =~ g_H\\*A \\+ g_H\\*B")
  plain <- specify_measurement(A = ordinal("a1", "a2"))
  expect_false(grepl("=~.*=~", cssem:::.lavaan_measurement_syntax(plain)))
})

test_that("provenance records higher-order declarations only when present", {
  expect_identical(cssem:::.cssem_provenance_model_specification(.ho_model())$higher_order$H$components,
    c("A", "B", "C"))
  expect_null(cssem:::.cssem_provenance_model_specification(
    specify_measurement(A = ordinal("a1", "a2")))$higher_order)
})

# ---------------------------------------------------------------------------
# Phase 3: structural and causal rules.

test_that("structural rules flag measurement edges, paths, and overlapping predictors", {
  m <- .ho_model()
  issues <- function(...) cssem:::.higher_order_structure_issues(m, specify_structure(...))$code
  expect_length(issues(Y ~ H + X), 0L)
  expect_length(issues(Y ~ A + X, X ~ H), 0L)
  expect_identical(issues(H ~ A + X), "higher_order_measurement_edge")
  expect_identical(issues(A ~ H), "higher_order_measurement_edge")
  expect_identical(issues(Y ~ H + B), "higher_order_overlapping_predictors")
  expect_true("higher_order_overlapping_predictors" %in% issues(Y ~ H + X + H:B))
  expect_identical(issues(Y ~ A, H ~ Y), "higher_order_measurement_path")
  expect_identical(issues(X ~ H, C ~ X), "higher_order_measurement_path")
})

test_that("check_model() reports structural higher-order violations and tolerates unordered components", {
  m <- .ho_model()
  expect_true("higher_order_overlapping_predictors" %in% check_model(m, specify_structure(Y ~ H + A))$code)
  expect_true("higher_order_measurement_edge" %in% check_model(m, specify_structure(H ~ A))$code)
  clean <- check_model(m, specify_structure(Y ~ H + X, order = c("X", "H", "Y")))
  expect_false("incomplete_temporal_order" %in% clean$code)
  expect_equal(nrow(clean), 0L)
  expect_identical(cssem:::.unused_components(m, specify_structure(Y ~ H + X, A ~ X)), c("B", "C"))
})

test_that("associate() enforces the rules and drops unused components from order and shadows", {
  fit <- ho_fixture$fit
  expect_error(associate(fit, specify_structure(Y ~ H + A)), "overlap by construction")
  expect_error(associate(fit, specify_structure(A ~ H + X)), "measurement, not structure")
  # No order needed: A, B, C take no part in the graph.
  assoc <- suppressWarnings(associate(fit, specify_structure(Y ~ H + X), structural_repeats = 1L))
  expect_identical(assoc$temporal_order, c("X", "H", "Y"))
  shadow <- function(gaps, outcome, scope)
    strsplit(gaps$eligible_predictors[gaps$outcome == outcome & gaps$shadow_scope == scope], " + ", fixed = TRUE)[[1L]]
  gaps <- assoc$specification_gap
  for (scope in c("temporal", "unrestricted"))
    expect_false(any(c("A", "B", "C") %in% shadow(gaps, "Y", scope)))
  expect_setequal(shadow(gaps, "Y", "unrestricted"), c("X", "H"))
  # A component used structurally stays a shadow candidate except for its own block.
  assoc2 <- suppressWarnings(associate(fit, specify_structure(Y ~ H, A ~ X), structural_repeats = 1L))
  g2 <- assoc2$specification_gap
  expect_setequal(shadow(g2, "A", "unrestricted"), c("X", "Y"))
  expect_setequal(shadow(g2, "Y", "unrestricted"), c("X", "A", "H"))
})

test_that("mediation through a higher-order construct runs; causal estimands refuse own-block overlap", {
  fit <- ho_fixture$fit
  assoc <- suppressWarnings(associate(fit, specify_structure(X ~ H, Y ~ X + H), structural_repeats = 1L))
  ie <- suppressWarnings(indirect_effect(assoc, "H", "Y"))
  expect_true(any(is.finite(unlist(ie$path_specific[vapply(ie$path_specific, is.numeric, logical(1))]))))
  expect_error(causal_effect(assoc, treatment = "H", outcome = "Y", adjust = "A"),
    "cannot combine higher-order construct 'H' with its own component 'A'")
  expect_error(causal_indirect_effect(assoc, x = "H", y = "Y", adjust = "B"),
    "cannot combine higher-order construct 'H' with its own component 'B'")
  expect_silent(cssem:::.refuse_higher_order_overlap(assoc, c("H", "Y", "X"), "causal_effect"))
})

# ---------------------------------------------------------------------------
# Phase 4: local fit diagnostic and validation harness.

test_that("the loading step keeps a weak just-identified block off the bound", {
  # Unpenalized, about a quarter of three-component blocks with loadings .5 at
  # n = 133 put one loading at the bound (a Heywood case).
  at_bound <- vapply(c(1L, 13L, 15L), function(seed) {
    g <- .higher_order_validation_data(133L, 3L, "low", .3, seed = seed)
    f <- .fit_block_encoder(g$data, g$model, "H", iterations = 4L)$fitted
    any(f$boundary_loading) || max(abs(f$gamma)) > .85
  }, logical(1))
  expect_false(any(at_bound))
})

test_that("the pairwise saturated correlation recovers a known correlation", {
  set.seed(3); n <- 3000L; rho <- .6; nodes <- seq(-4, 4, length.out = 31L)
  a <- stats::rnorm(n); b <- rho * a + sqrt(1 - rho^2) * stats::rnorm(n)
  lik <- function(theta) {
    x <- cbind(theta + stats::rnorm(n, sd = .5), theta + stats::rnorm(n, sd = .5))
    stats::dnorm(x[, 1L], outer(rep(1, n), nodes), .5, log = TRUE) +
      stats::dnorm(x[, 2L], outer(rep(1, n), nodes), .5, log = TRUE)
  }
  saturated <- .pairwise_saturated_correlation(lik(a), lik(b), nodes)
  expect_equal(saturated[["rho"]], rho, tolerance = .05)
  expect_true(saturated[["se"]] > 0 && saturated[["se"]] < .1)
})

test_that("the local fit diagnostic reports residuals and flags only identified misfit", {
  fit <- ho_fixture$fit
  local_fit <- fit$higher_order_local_fit
  expect_named(local_fit, c("higher_order", "component_a", "component_b", "implied_correlation",
    "saturated_correlation", "residual", "se", "z", "degrees_of_freedom", "informative", "flagged"))
  expect_equal(nrow(local_fit), 3L)
  # Three free loadings reproduce three correlations exactly: nothing to test.
  expect_true(all(local_fit$degrees_of_freedom == 0L) && !any(local_fit$informative | local_fit$flagged))
  expect_equal(local_fit$residual, local_fit$implied_correlation - local_fit$saturated_correlation)
  expect_true(all(abs(local_fit$saturated_correlation - local_fit$implied_correlation) < .2))
  expect_equal(nrow(construct_card(fit, "A")$higher_order$local_fit), 2L)

  # Equal loadings far below the data's correlations leave two degrees of
  # freedom and large residuals.
  block <- fit$higher_order_encoders$H
  block$fitted$equal_loadings <- TRUE; block$fitted$gamma <- rep(.2, 3L)
  misfit <- .higher_order_local_fit(block, ho_fixture$sim$data)
  expect_true(all(misfit$informative) && all(misfit$degrees_of_freedom == 2L))
  expect_true(all(misfit$flagged))
  expect_true(all(abs(misfit$z) > 3))
})

test_that("the higher-order validation manifest and generator are well formed", {
  screening <- higher_order_manifest("screening")
  full <- higher_order_manifest("full")
  expect_true(all(c("scenario", "n", "components", "gamma_pattern", "beta", "misspecification",
    "loading", "items") %in% names(full)))
  expect_equal(nrow(full), 3L * 3L * 3L * 2L + 6L)
  expect_false(anyDuplicated(full$scenario) > 0L)
  expect_true(all(screening$scenario %in% c("k3_mixed", "k2_equal", "k4_null_effect", "k4_uncaused", "k4_cross_loading",
    "k4_two_factor")))
  two_factor <- .higher_order_validation_data(4000L, 4L, "mixed", .3, "two_factor", seed = 6L)
  r <- stats::cor(two_factor$truth$theta)
  expect_lt(r["A", "C"], .26); expect_gt(r["C", "D"], .28)
  generated <- .higher_order_validation_data(400L, 4L, "mixed", .3, "none", seed = 5L)
  expect_identical(generated$components, c("A", "B", "C", "D"))
  expect_equal(unname(generated$truth$gamma), c(.9, .7, .5, .7))
  expect_true(all(unlist(generated$data) %in% 1:5))
  expect_identical(generated$model$higher_order$H$components, generated$components)
  expect_equal(stats::cor(generated$truth$eta, generated$truth$theta[, 1L]), .9, tolerance = .05)
  expect_true(generated$model$higher_order$H$equal_loadings == FALSE)
  expect_true(.higher_order_validation_data(200L, 2L, "high", 0, seed = 1L)$model$higher_order$H$equal_loadings)
  expect_error(validate_higher_order(data.frame(scenario = "x")), "missing required")
})

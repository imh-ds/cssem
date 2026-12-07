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

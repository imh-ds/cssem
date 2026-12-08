# CSEM-32 gated constructs (skip logic), phase 1: declaration and measurement.

.gate_frame <- function(n = 400L, seed = 7L, stray = 0L, unknown = 0L) {
  set.seed(seed)
  item <- function(z) cut(z, c(-Inf, -1.5, -.5, .5, 1.5, Inf), labels = FALSE)
  a <- stats::rnorm(n); b <- .5 * a + sqrt(.75) * stats::rnorm(n)
  used <- as.integer(.8 * b + stats::rnorm(n) > 0)
  d <- .4 * b + sqrt(.84) * stats::rnorm(n)
  data <- data.frame(
    a1 = item(.8 * a + stats::rnorm(n, sd = .6)), a2 = item(.8 * a + stats::rnorm(n, sd = .6)),
    a3 = item(.8 * a + stats::rnorm(n, sd = .6)), used = used,
    d1 = item(.8 * d + stats::rnorm(n, sd = .6)), d2 = item(.8 * d + stats::rnorm(n, sd = .6)),
    d3 = item(.8 * d + stats::rnorm(n, sd = .6)))
  asked <- used == 1L
  if (stray > 0L) asked[which(!asked)[seq_len(stray)]] <- TRUE
  data[!asked, c("d1", "d2", "d3")] <- NA
  if (unknown > 0L) data$used[seq_len(unknown)] <- NA
  data
}

.gate_model <- function() specify_measurement(A = ordinal("a1", "a2", "a3"), Use = manifest("used"),
  D = gated(ordinal("d1", "d2", "d3"), given = ~ used == 1), folds = 2L)

test_that("gated() validates its condition and refuses unsupported gates", {
  expect_error(gated(ordinal("d1", "d2"), given = "used == 1"), "one-sided formula")
  expect_error(gated(ordinal("d1", "d2"), given = y ~ used), "one-sided formula")
  expect_error(gated(ordinal("d1", "d2"), given = ~ 1), "at least one data column")
  expect_error(gated(gated(ordinal("d1", "d2"), ~ u == 1), ~ v == 1), "only one gate")
  expect_error(gated(higher_order("A", "B"), ~ u == 1), "cannot wrap higher_order")
  expect_error(specify_measurement(A = ordinal("a1", "a2"), D = gated(ordinal("d1", "d2"), ~ u == 1),
    F = gated(ordinal("f1", "f2"), ~ d1 > 3)), "Nested gates are not supported")
  expect_error(specify_measurement(A = ordinal("a1", "a2"), D = gated(ordinal("d1", "d2"), ~ d1 > 3)),
    "Nested gates")
  expect_error(specify_measurement(A = ordinal("a1", "a2"), B = gated(ordinal("b1", "b2"), ~ u == 1),
    C = ordinal("c1", "c2"), H = higher_order("A", "B", "C")), "gated\\(\\) construct 'B' as a component")
  model <- .gate_model()
  expect_true(inherits(model$constructs$D$gate, "formula"))
  expect_null(model$constructs$A$gate)
})

gate_fit <- local({
  data <- .gate_frame()
  list(data = data, fit = suppressWarnings(fit_states(.gate_model(), data, seed = 3L, iterations = 4L)))
})

test_that("skipped rows get no score and are counted apart from nonresponse", {
  fit <- gate_fit$fit; data <- gate_fit$data
  asked <- data$used == 1L
  expect_identical(unname(fit$eligibility$D), asked)
  expect_true(all(is.na(fit$locked_scores$D[!asked])))
  expect_true(all(is.finite(fit$locked_scores$D[asked])))
  expect_true(all(is.na(fit$score_posterior_sd$D[!asked])))
  expect_true(all(is.finite(fit$locked_scores$A)))
  ledger <- fit$sample_ledger
  d_rows <- ledger$rows[ledger$rows$target == "D", , drop = FALSE]
  expect_identical(d_rows$status[!asked], rep("skipped", sum(!asked)))
  expect_true(all(d_rows$reason[!asked] == "skipped_by_design"))
  d_summary <- ledger$summary[ledger$summary$target == "D", , drop = FALSE]
  expect_equal(d_summary$n_skipped, sum(!asked))
  expect_equal(d_summary$n_prior_only, 0L)
  expect_equal(d_summary$n_effective, sum(asked))
  expect_equal(ledger$summary$n_skipped[ledger$summary$target == "A"], 0L)
  expect_identical(fit$provenance_record$settings$model$constructs$D$gate, "~used == 1")
})

test_that("a gated construct is scaled and its reliability estimated on the rows that were asked", {
  fit <- gate_fit$fit; asked <- gate_fit$data$used == 1L
  expect_equal(mean(fit$locked_scores$D[asked]), 0, tolerance = 1e-8)
  expect_equal(stats::sd(fit$locked_scores$D[asked]), 1, tolerance = 1e-8)
  # The same items scored without the gate: skipped rows sit at the prior mean
  # as nonresponse, which lowers the reliability and, because the scale is set
  # over all rows, stretches the asked rows' scores.
  ungated <- suppressWarnings(fit_states(specify_measurement(A = ordinal("a1", "a2", "a3"), Use = manifest("used"),
    D = ordinal("d1", "d2", "d3"), folds = 2L), gate_fit$data, seed = 3L, iterations = 4L))
  expect_lt(ungated$reliability[["D"]], fit$reliability[["D"]] - .1)
  expect_gt(stats::sd(ungated$locked_scores$D[asked]), 1.2)
  # Fitting the asked rows alone gives about the same reliability.
  alone <- suppressWarnings(fit_states(specify_measurement(D = ordinal("d1", "d2", "d3"), folds = 2L),
    gate_fit$data[asked, ], seed = 3L, iterations = 4L))
  expect_equal(fit$reliability[["D"]], alone$reliability[["D"]], tolerance = .03)
})

test_that("score_states() gives no score to new rows that were not asked", {
  fit <- gate_fit$fit; data <- gate_fit$data
  scored <- score_states(fit, data[1:40, c("a1", "a2", "a3", "used", "d1", "d2", "d3")])
  expect_true(all(is.na(scored$D[data$used[1:40] != 1L])))
  expect_equal(scored$D[data$used[1:40] == 1L], fit$locked_scores$D[1:40][data$used[1:40] == 1L], tolerance = .5)
  expect_true(all(is.finite(scored$A)))
})

test_that("answers on a skipped row are ignored with a warning", {
  data <- .gate_frame(stray = 6L)
  expect_warning(fit <- .fit_states_quiet(.gate_model(), data, seed = 3L, iterations = 4L, diagnostics = FALSE),
    "6 row\\(s\\) answered 'D' although its gate is FALSE")
  clean <- data; clean[clean$used != 1L, c("d1", "d2", "d3")] <- NA
  reference <- suppressWarnings(fit_states(.gate_model(), clean, seed = 3L, iterations = 4L, diagnostics = FALSE))
  expect_equal(fit$locked_scores$D, reference$locked_scores$D)
  d_rows <- fit$sample_ledger$rows[fit$sample_ledger$rows$target == "D", , drop = FALSE]
  expect_true(all(d_rows$status[data$used != 1L] == "skipped"))
})

test_that("an unknown gate is counted as gate_unknown and listwise keeps skipped rows", {
  data <- .gate_frame(unknown = 5L)
  fit <- suppressWarnings(fit_states(.gate_model(), data, seed = 3L, iterations = 4L, diagnostics = FALSE,
    missing_policy = "listwise"))
  # Listwise drops the five rows whose manifest gate column is missing, but
  # not the rows that were skipped by design.
  expect_equal(nrow(fit$locked_scores), nrow(data) - 5L)
  expect_equal(sum(fit$sample_ledger$summary$n_excluded[fit$sample_ledger$summary$target == "D"]), 5L)
  partial <- suppressWarnings(fit_states(.gate_model(), data, seed = 3L, iterations = 4L, diagnostics = FALSE))
  d_summary <- partial$sample_ledger$summary[partial$sample_ledger$summary$target == "D", , drop = FALSE]
  expect_equal(d_summary$n_gate_unknown, 5L)
  expect_true(all(is.na(partial$locked_scores$D[1:5])))
})

test_that("check_data() does not report skipped rows as nonresponse and flags a bad gate", {
  data <- .gate_frame()
  check <- check_data(data, .gate_model())
  expect_false(any(check$code == "zero_information_row" & check$construct == "D", na.rm = TRUE))
  bad <- data; bad$used <- NULL
  check <- check_data(bad, specify_measurement(A = ordinal("a1", "a2", "a3"),
    D = gated(ordinal("d1", "d2", "d3"), given = ~ used == 1), folds = 2L))
  expect_true("invalid_gate" %in% check$code)
  expect_error(fit_states(specify_measurement(A = ordinal("a1", "a2", "a3"),
    D = gated(ordinal("d1", "d2", "d3"), given = ~ used == 1), folds = 2L), bad), "not in the data")
})

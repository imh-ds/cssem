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

# Phase 2: per-equation structural samples.

gate_association <- local(associate(gate_fit$fit, specify_structure(Use ~ A, D ~ A), structural_repeats = 2L))

test_that("each equation uses the rows on which its constructs were asked", {
  association <- gate_association; asked <- gate_fit$data$used == 1L
  expect_equal(nrow(association$scores), nrow(gate_fit$data))
  expect_true(all(association$equation_rows$Use))
  expect_identical(unname(association$equation_rows$D), asked)
  expect_length(association$predictions$Use$observed, nrow(gate_fit$data))
  expect_length(association$predictions$D$observed, sum(asked))
  effects <- association$effects
  expect_identical(effects$population[effects$outcome == "Use"], "all")
  expect_identical(effects$population[effects$outcome == "D"], "used == 1")
  expect_equal(effects$n_used[effects$outcome == "D"], sum(asked))
  corrected <- association$corrected_effects
  expect_identical(corrected$population[corrected$outcome == "D"], "used == 1")
  expect_identical(unname(association$equation_population), c("all", "used == 1"))
})

test_that("an equation's sample accounting counts skipped rows apart", {
  asked <- gate_fit$data$used == 1L
  summary <- sample_accounting(gate_association)$summary
  structural <- summary[summary$stage == "structural", , drop = FALSE]
  expect_equal(structural$n_effective[structural$target == "Use"], nrow(gate_fit$data))
  expect_equal(structural$n_effective[structural$target == "D"], sum(asked))
  expect_equal(structural$n_skipped[structural$target == "D"], sum(!asked))
  rows <- sample_accounting(gate_association)$rows
  d_rows <- rows[rows$stage == "structural" & rows$target == "D", , drop = FALSE]
  expect_true(all(d_rows$reason[!asked] == "skipped_by_design"))
})

test_that("the gated equation re-estimates reliability on its own rows", {
  fit <- gate_fit$fit; asked <- gate_fit$data$used == 1L
  association <- associate(fit, specify_structure(D ~ A), structural_repeats = 1L, eiv_bootstrap = 5L,
    shadow_scope = "unrestricted")
  # The error variance A has over all its rows stays fixed; the variance on
  # the asked rows is the subset's.
  all_rows <- association$reliability[["A"]]
  error <- (1 - all_rows) * stats::var(fit$locked_scores$A)
  expect_equal(association$score_error_variance[["A"]], error, tolerance = 1e-8)
  corrected <- association$corrected_effects
  expect_equal(corrected$predictor_reliability, 1 - error / stats::var(fit$locked_scores$A[asked]), tolerance = 1e-8)
  expect_gt(abs(corrected$predictor_reliability - fit$reliability[["A"]]), .005)
  expect_equal(corrected$eiv_n, sum(asked))
})

test_that("the gate's own column cannot predict inside its gated equation (D3)", {
  expect_error(associate(gate_fit$fit, specify_structure(D ~ A + Use)), "built from the gate column 'used'")
  expect_error(associate(gate_fit$fit, specify_structure(Use ~ A, D ~ A),
    constraints = cssem_constraint(fixed = c("D~A" = 0))), "Constraints are not supported with gated")
})

# Phase 3: downstream rules (D5).

gate_downstream <- local({
  data <- .gate_frame(); set.seed(11); data$z <- .5 * data$a1 + stats::rnorm(nrow(data))
  model <- specify_measurement(A = ordinal("a1", "a2", "a3"), Use = manifest("used"), Z = manifest("z"),
    D = gated(ordinal("d1", "d2", "d3"), given = ~ used == 1), folds = 2L)
  fit <- suppressWarnings(fit_states(model, data, seed = 3L, iterations = 4L))
  list(data = data, fit = fit,
    simple = associate(fit, specify_structure(Use ~ A, D ~ A, order = c("A", "Z", "Use", "D")), structural_repeats = 1L),
    mixed = associate(fit, specify_structure(Z ~ A, D ~ Z + A, order = c("A", "Z", "Use", "D")), structural_repeats = 1L))
})

test_that("causal functions refuse gated constructs and name the gate", {
  a <- gate_downstream$simple
  expect_error(causal_effect(a, "A", "D"), "does not support gated\\(\\) constructs: 'D' was asked only of respondents with used == 1")
  expect_s3_class(causal_effect(a, "A", "Use"), "causal_effect")
  expect_error(causal_indirect_effect(gate_downstream$mixed, "A", "D", adjust = "Use"), "causal_indirect_effect\\(\\) does not support gated")
})

test_that("indirect effects need one population along the path and are labelled with it", {
  expect_error(indirect_effect(gate_downstream$mixed, "A", "D"), "cannot combine equations fitted on different respondents")
  shared <- indirect_effect(gate_downstream$simple, "A", "D")
  expect_identical(shared$population, "used == 1")
  expect_equal(shared$n, sum(gate_downstream$data$used == 1L))
  expect_identical(indirect_effect(gate_downstream$simple, "A", "Use")$population, "all")
})

test_that("fitted values, residuals, and the parameter table follow each equation's rows", {
  a <- gate_downstream$simple; asked <- gate_downstream$data$used == 1L
  expect_true(all(is.na(fitted(a)$D[!asked])))
  expect_true(all(is.finite(fitted(a)$D[asked])))
  expect_true(all(is.na(residuals(a)$D[!asked])))
  table <- parameter_table(a)
  expect_equal(table$n[table$outcome == "D"], sum(asked))
  expect_identical(table$population[table$outcome == "D"], "used == 1")
  expect_output(print(a), "D: fitted on respondents with used == 1 \\(n = 181 of 400\\)")
  expect_output(print(evidence_report(a)), "Effects on D are fitted on respondents with used == 1")
})

test_that("prediction on new data predicts a gated outcome only for eligible rows", {
  data <- gate_downstream$data[1:30, ]
  data$used[1:2] <- NA
  prediction <- predict(gate_downstream$simple, newdata = data, outcomes = "D")$predictions
  expect_identical(prediction$status[1:2], rep("gate_unknown", 2L))
  skipped <- which(data$used %in% 0L)
  expect_true(all(prediction$status[skipped] == "not_eligible"))
  expect_true(all(is.na(prediction$prediction[c(1:2, skipped)])))
  asked <- which(data$used %in% 1L)
  expect_true(all(is.finite(prediction$prediction[asked])))
})

test_that("unique effects use the gated equation's eligible rows", {
  out <- unique_effects(gate_downstream$simple, outcome = "D", construct = "A")
  expect_true(all(out$status == "available"))
  eligible <- sum(gate_downstream$simple$equation_rows[["D"]])
  expect_true(all(out$n_used <= eligible))
})

test_that("group comparison declines gated equations with a reason", {
  expect_error(group_comparison(gate_downstream$simple, group = rep(1:2, length.out = 400L)),
    "does not support gated\\(\\) constructs yet \\('D'\\)")
})

# Phase 4: validation harness.

test_that("the gated validation manifest has the planned grid and stress scenarios", {
  screening <- gated_manifest("screening")
  full <- gated_manifest("full")
  expect_true(all(c("scenario", "n", "beta", "rho_u", "gate_rate", "stress") %in% names(full)))
  expect_equal(nrow(full), 2 * 2 * 2 * 3 + 2 * 3)
  expect_false(anyDuplicated(full$scenario) > 0)
  expect_setequal(unique(full$stress), c("none", "gated_predictor", "mar_nonresponse", "stray_answers"))
  expect_true(all(screening$scenario %in% full$scenario))
  expect_error(validate_gated(full[, -2L]), "missing required")
  bad <- screening[1, ]; bad$stress <- "other"
  expect_error(validate_gated(bad), "stress must be")
})

test_that("the gated generator hides D outside the gate and hits its gate rate", {
  g <- .gated_validation_data(4000, .4, 0, .3, seed = 11L)
  d_items <- paste0("d", 1:4)
  expect_equal(mean(g$asked), .3, tolerance = .03)
  expect_true(all(is.na(as.matrix(g$data[!g$asked, d_items]))))
  expect_true(all(!is.na(as.matrix(g$data[g$asked, d_items]))))
  expect_identical(g$data$c == 1L, g$asked)
  stray <- .gated_validation_data(4000, .4, 0, .5, "stray_answers", seed = 11L)
  expect_lt(abs(mean(stray$stray[!stray$asked]) - .05), .015)
  expect_true(all(!is.na(as.matrix(stray$data[stray$stray, d_items]))))
  mar <- .gated_validation_data(4000, .4, 0, .5, "mar_nonresponse", seed = 11L)
  expect_lt(abs(mean(mar$nonresponse[mar$asked]) - .2), .03)
  expect_false(any(mar$nonresponse & !mar$asked))
  expect_gt(mean(mar$truth$a[mar$nonresponse]), mean(mar$truth$a[mar$asked & !mar$nonresponse]))
  expect_identical(.gated_validation_data(300, .4, 0, .5, "gated_predictor", seed = 1L)$paths,
    c("D_E", "A_B", "B_Use", "B_D"))
})

test_that("gated targets are standardized slopes in each path's population", {
  t0 <- .gated_targets(0, 0, .5)
  expect_equal(t0[["A_B"]], .5, tolerance = .01)
  expect_equal(t0[["B_D"]], 0, tolerance = .01)
  t4 <- .gated_targets(.4, 0, .5)
  # Selection on B shrinks its spread among the eligible, so the standardized
  # slope sits below beta although the raw slope is beta.
  expect_lt(t4[["B_D"]], .4)
  expect_equal(t4[["rate"]], .5, tolerance = .01)
  # Selection on an unmeasured cause of D biases the conditional slope away
  # from the no-confounding value.
  expect_gt(abs(.gated_targets(0, .5, .5)[["B_D"]]), .05)
})

test_that("validate_gated() scores the gated fit on the eligible rows", {
  skip_on_cran()
  setting <- gated_manifest("screening")[1, ]
  out <- validate_gated(setting, reps = 1L, iterations = 4L, max_iterations = 4L, eiv_bootstrap = 0L,
    comparators = FALSE)
  expect_true(all(out$engine == "cssem"))
  expect_setequal(out$metric, c("A_B", "B_Use", "B_D", "reliability_D", "scored_outside_gate",
    "ledger_skipped", "ledger_nonresponse"))
  bd <- out[out$metric == "B_D", ]
  expect_equal(bd$n_used, bd$n_eligible)
  expect_equal(out$n_used[out$metric == "A_B"], setting$n)
  expect_equal(out$estimate[out$metric == "scored_outside_gate"], 0)
  expect_equal(out$estimate[out$metric %in% c("ledger_skipped", "ledger_nonresponse")], c(1, 1))
  expect_lt(abs(bd$error), .4)
})

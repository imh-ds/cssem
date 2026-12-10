# Validation harness for unique_effects() (CSEM-29 phase 4).
#
# Design: outline/internal_docs/superpowers/specs/2026-12-06-csem29-unique-effects-design.md,
# "Validation plan" and the phase 2 notes (omnibus and sibling-artifact rates).
# Two families:
#   item       a construct X with six items; item 1 carries a specific factor s
#              (share psi of its non-construct variance); Y = beta X + delta s + e.
#   component  a higher-order block (K = 4, the G16 generator); Y = beta eta +
#              delta u_A + e, where u_A is component A's specific factor
#              (second-order loadings .7, .9, .7, .5; A loads .7).
# Each replication reports one row per engine and unit. `role` says what the
# unit is under the generating process:
#   carrier    the unit that carries the specific effect (item 1, component A)
#   sibling    another unit of a block that has a carrier
#   null       a unit of a block with no specific effect
#   f1, f2     items of the first or second factor under the multidimensional
#              stress scenario (Y depends on factor 2 only)
#   omnibus    the block-level test
# Engines:
#   cssem          unique_effects(): items report the observed residual
#                  coefficient, components the latent (Berkson) estimate
#   cssem_raw      components only: the raw-scale coefficient (no outcome
#                  reliability correction)
#   sum_score      item: Y sum score ~ X sum score + raw item (HC3)
#   rest_score     item: Y sum score ~ leave-one-out sum score + raw item (HC3)
#   two_stage      component: Y score ~ one-factor composite of first-order
#                  component scores + raw component score (HC3)
#   lavaan_native  item: item 1 both indicator of X and predictor of Y (MLR);
#                  component: Y ~ H + the disturbance of A (WLSMV)

.unique_cut5 <- function(z) cut(z, c(-Inf, -1.5, -.5, .5, 1.5, Inf), labels = FALSE)

.unique_item_loadings <- function(pattern, items)
  if (identical(pattern, "unequal")) seq(.4, .85, length.out = items) else rep(.7, items)

# Item family. stress is one of "none", "correlated_predictor" (a manifest Z
# with cor .5 with X and effect .3 on Y), "continuous" (items left continuous),
# "skewed" (X is a standardized chi-square(3)), or "multidimensional" (items
# 4-6 measure a second factor with cor .6 with the first; Y depends on it, not
# on the first).
.unique_item_validation_data <- function(n, delta, beta, psi, loading_pattern = "equal", stress = "none",
                                         seed, items = 6L) {
  set.seed(seed)
  loadings <- .unique_item_loadings(loading_pattern, items)
  x <- if (identical(stress, "skewed")) (stats::rchisq(n, 3) - 3) / sqrt(6) else stats::rnorm(n)
  state <- matrix(x, n, items)
  second <- NULL
  if (identical(stress, "multidimensional")) {
    second <- .6 * x + .8 * stats::rnorm(n)
    state[, (items %/% 2L + 1L):items] <- second
  }
  s <- stats::rnorm(n)
  latent <- vapply(seq_len(items), function(j) {
    specific <- if (j == 1L) sqrt(psi) * s + sqrt(1 - psi) * stats::rnorm(n) else stats::rnorm(n)
    loadings[[j]] * state[, j] + sqrt(1 - loadings[[j]]^2) * specific
  }, numeric(n))
  x_items <- if (identical(stress, "continuous")) latent else apply(latent, 2L, .unique_cut5)
  x_names <- paste0("x", seq_len(items))
  data <- as.data.frame(x_items); names(data) <- x_names
  driver <- if (is.null(second)) x else second
  z <- if (identical(stress, "correlated_predictor")) .5 * x + sqrt(.75) * stats::rnorm(n) else NULL
  signal <- beta * driver + delta * s + (if (is.null(z)) 0 else .3 * z)
  y <- signal + stats::rnorm(n, sd = sqrt(max(.1, 1 - stats::var(signal))))
  data <- cbind(data, .higher_order_items(as.numeric(scale(y)), "y", .8, 4L))
  x_spec <- do.call(if (identical(stress, "continuous")) continuous else ordinal, as.list(x_names))
  specs <- list(X = x_spec, Y = do.call(ordinal, as.list(paste0("y", 1:4))))
  predictors <- "X"
  if (!is.null(z)) { data$z <- z; specs$Z <- manifest("z"); predictors <- c("X", "Z") }
  model <- do.call(specify_measurement, c(specs, list(folds = 3L)))
  structure <- specify_structure(stats::as.formula(paste("Y ~", paste(predictors, collapse = " + "))))
  carrier <- delta > 0 && psi > 0 && !identical(stress, "multidimensional")
  roles <- if (identical(stress, "multidimensional")) {
    ifelse(seq_len(items) <= items %/% 2L, "f1", "f2")
  } else if (carrier) c("carrier", rep("sibling", items - 1L)) else rep("null", items)
  list(data = data, model = model, structure = structure, predictors = predictors, units = x_names,
    roles = stats::setNames(roles, x_names),
    block_effect = carrier || (identical(stress, "multidimensional") && beta > 0),
    fixed_shapes = list(Y = stats::setNames(rep("linear", length(predictors)), predictors)))
}

.unique_component_validation_data <- function(n, delta, beta, seed, components = 4L, loading = .7, items = 4L) {
  set.seed(seed)
  # Second-order loadings .7, .9, .7, .5: the carrier (A) loads .7, so half of
  # its variance is specific. At .9 the specific factor would carry .19 of the
  # component's variance and be barely measurable.
  gamma <- rep(c(.7, .9, .7, .5), length.out = components)
  eta <- stats::rnorm(n)
  u <- matrix(stats::rnorm(n * components), n)
  theta <- vapply(seq_len(components), function(k) gamma[[k]] * eta + sqrt(1 - gamma[[k]]^2) * u[, k], numeric(n))
  y <- beta * eta + delta * u[, 1L] + stats::rnorm(n, sd = sqrt(max(.1, 1 - beta^2 - delta^2)))
  names_k <- LETTERS[seq_len(components)]
  blocks <- lapply(seq_len(components), function(k) .higher_order_items(theta[, k], tolower(names_k[[k]]), loading, items))
  data <- do.call(cbind, c(blocks, list(.higher_order_items(y, "y", loading, items))))
  specs <- lapply(c(names_k, "Y"), function(nm) list(indicators = paste0(tolower(nm), seq_len(items)),
    scales = rep("ordinal", items), keys = rep(1, items)))
  names(specs) <- c(names_k, "Y")
  model <- .attach_higher_order(.build_measurement(specs, folds = 3L), list(H = higher_order(names_k)))
  roles <- if (delta > 0) c("carrier", rep("sibling", components - 1L)) else rep("null", components)
  list(data = data, model = model, structure = .build_structure(list(Y = "H"), order = c("H", "Y")),
    units = names_k, roles = stats::setNames(roles, names_k), block_effect = delta > 0,
    fixed_shapes = list(Y = c(H = "linear")))
}

# Gated outcome equations. Item: the B items against the gated D of the gated
# generator, whose gate depends on B's latent (selection on the predictor), with
# no specific effect. Component: the component generator with Y asked only of
# rows whose gate column is 1, drawn with probability rising in the
# higher-order state. The component target is delta in units of the latent
# outcome's SD among the asked rows, the scale the gated outcome is scored on.
.unique_gated_item_data <- function(n, beta, gate_rate, seed) {
  generated <- .gated_validation_data(n, beta, 0, gate_rate, "none", seed)
  effects <- generated$structure$effects
  units <- paste0("b", 1:4)
  list(data = generated$data, model = generated$model, structure = generated$structure, units = units,
    construct = "B", outcome = "D", roles = stats::setNames(rep("null", 4L), units), block_effect = FALSE,
    fixed_shapes = lapply(stats::setNames(nm = names(effects)), function(o)
      stats::setNames(rep("linear", length(effects[[o]])), names(effects[[o]]))))
}

.unique_gated_component_data <- function(n, delta, beta, gate_rate, seed, items = 4L, loading = .7) {
  set.seed(seed)
  gamma <- c(.7, .9, .7, .5); names_k <- LETTERS[1:4]
  eta <- stats::rnorm(n)
  u <- matrix(stats::rnorm(n * 4L), n)
  theta <- vapply(1:4, function(k) gamma[[k]] * eta + sqrt(1 - gamma[[k]]^2) * u[, k], numeric(n))
  y <- beta * eta + delta * u[, 1L] + stats::rnorm(n, sd = sqrt(max(.1, 1 - beta^2 - delta^2)))
  asked <- stats::runif(n) < stats::plogis(stats::qlogis(gate_rate) + eta)
  blocks <- lapply(1:4, function(k) .higher_order_items(theta[, k], tolower(names_k[[k]]), loading, items))
  y_items <- .higher_order_items(y, "y", loading, items)
  y_items[!asked, ] <- NA
  data <- do.call(cbind, c(blocks, list(y_items, data.frame(c = as.integer(asked)))))
  item_list <- function(prefix) do.call(ordinal, as.list(paste0(prefix, seq_len(items))))
  specs <- lapply(stats::setNames(tolower(names_k), names_k), item_list)
  model <- do.call(specify_measurement, c(specs,
    list(Y = gated(item_list("y"), given = ~ c == 1), H = higher_order(names_k), folds = 3L)))
  roles <- if (delta > 0) c("carrier", rep("sibling", 3L)) else rep("null", 4L)
  list(data = data, model = model, structure = .build_structure(list(Y = "H"), order = c("H", "Y")),
    units = names_k, construct = "H", outcome = "Y", roles = stats::setNames(roles, names_k),
    block_effect = delta > 0, target_delta = delta / stats::sd(y[asked]),
    fixed_shapes = list(Y = c(H = "linear")))
}

.unique_validation_row <- function(engine, unit, role, target = NA_real_, estimate = NA_real_, se = NA_real_,
                                   ci_low = NA_real_, ci_high = NA_real_, p_value = NA_real_, p_holm = NA_real_,
                                   delta_r2 = NA_real_, flag = NA, status = "success") {
  covers <- if (is.finite(ci_low) && is.finite(ci_high) && is.finite(target)) target >= ci_low && target <= ci_high else NA
  data.frame(engine = engine, unit = unit, role = role, target = target, estimate = estimate,
    error = estimate - target, se = se, ci_low = ci_low, ci_high = ci_high, covers_target = covers,
    p_value = p_value, p_holm = p_holm, delta_r2_heldout = delta_r2, multidimensionality_flag = flag,
    status = status, stringsAsFactors = FALSE)
}

.unique_hc3_test <- function(X, y, column) {
  ok <- stats::complete.cases(X, y)
  est <- .hc3_coefficient(cbind(1, X[ok, , drop = FALSE]), y[ok], column + 1L)
  c(est, p = unname(2 * stats::pnorm(-abs(est[["estimate"]] / est[["se"]]))))
}

# Naive item comparators: the raw item next to the sum score or the
# leave-one-out sum score, with the outcome's sum score.
.unique_item_naive_rows <- function(generated) {
  data <- generated$data; units <- generated$units
  y_sum <- rowSums(data[paste0("y", 1:4)])
  extra <- if ("z" %in% names(data)) cbind(z = data$z) else NULL
  x_sum <- rowSums(data[units])
  do.call(rbind, lapply(c("sum_score", "rest_score"), function(engine) {
    tests <- t(vapply(units, function(j) {
      score <- if (engine == "sum_score") x_sum else x_sum - data[[j]]
      .unique_hc3_test(cbind(score, data[[j]], extra), y_sum, 2L)
    }, numeric(3)))
    holm <- stats::p.adjust(tests[, "p"], "holm")
    do.call(rbind, lapply(seq_along(units), function(k) .unique_validation_row(engine, units[[k]],
      generated$roles[[k]], if (generated$roles[[k]] == "null") 0 else NA_real_, tests[k, "estimate"],
      tests[k, "se"], p_value = tests[k, "p"], p_holm = holm[[k]])))
  }))
}

.unique_item_lavaan_row <- function(generated) {
  if (!requireNamespace("lavaan", quietly = TRUE)) return(NULL)
  units <- generated$units; j <- units[[1L]]
  rhs <- c("X", j, if ("z" %in% names(generated$data)) "z")
  syntax <- paste(c(paste("X =~", paste(units, collapse = " + ")), paste("Y =~", paste0("y", 1:4, collapse = " + ")),
    paste("Y ~", paste(rhs, collapse = " + "))), collapse = "\n")
  role <- generated$roles[[1L]]
  tryCatch({
    fit <- lavaan::sem(syntax, data = generated$data, estimator = "MLR", std.lv = TRUE)
    est <- lavaan::standardizedSolution(fit)
    path <- est[est$op == "~" & est$lhs == "Y" & est$rhs == j, , drop = FALSE]
    .unique_validation_row("lavaan_native", j, role, if (role == "null") 0 else NA_real_, path$est.std[[1L]],
      path$se[[1L]], path$ci.lower[[1L]], path$ci.upper[[1L]], path$pvalue[[1L]], path$pvalue[[1L]],
      status = if (isTRUE(lavaan::lavInspect(fit, "converged"))) "success" else "nonconverged")
  }, error = function(e) .unique_validation_row("lavaan_native", j, role, status = "error"))
}

.unique_component_two_stage_rows <- function(generated, job) {
  first_order <- generated$model; first_order$higher_order <- NULL
  fit <- .fit_states_quiet(first_order, generated$data, seed = job$seed, iterations = job$iterations,
    diagnostics = FALSE, retain_data = FALSE)
  scores <- as.matrix(fit$locked_scores[, generated$units, drop = FALSE])
  gamma <- .one_factor_loadings(stats::cor(scores), nrow(scores))
  composite <- if (all(is.finite(gamma))) drop(scale(scores) %*% (gamma / (1 - pmin(gamma^2, .99)))) else rowMeans(scale(scores))
  composite <- as.numeric(scale(composite))
  y <- fit$locked_scores$Y
  tests <- t(vapply(generated$units, function(k) .unique_hc3_test(cbind(composite, scores[, k]), y, 2L), numeric(3)))
  holm <- stats::p.adjust(tests[, "p"], "holm")
  do.call(rbind, lapply(seq_along(generated$units), function(k) {
    role <- generated$roles[[k]]
    .unique_validation_row("two_stage", generated$units[[k]], role,
      if (role == "carrier") generated$delta else 0, tests[k, "estimate"], tests[k, "se"],
      p_value = tests[k, "p"], p_holm = holm[[k]])
  }))
}

.unique_component_lavaan_row <- function(generated) {
  if (!requireNamespace("lavaan", quietly = TRUE)) return(NULL)
  comps <- generated$units; a <- comps[[1L]]
  syntax <- paste(c(vapply(c(comps, "Y"), function(nm) paste(nm, "=~", paste0(tolower(nm), 1:4, collapse = " + ")), character(1)),
    paste("H =~", paste(comps, collapse = " + ")), paste0("u", a, " =~ 1*", a), paste0(a, " ~~ 0*", a),
    paste0("H ~~ 0*u", a), paste0("Y ~ H + u", a)), collapse = "\n")
  role <- generated$roles[[1L]]; target <- if (role == "carrier") generated$delta else 0
  tryCatch({
    fit <- lavaan::sem(syntax, data = generated$data, ordered = names(generated$data), estimator = "WLSMV", std.lv = TRUE)
    est <- lavaan::standardizedSolution(fit)
    path <- est[est$op == "~" & est$lhs == "Y" & est$rhs == paste0("u", a), , drop = FALSE]
    # The standardized solution has no standard errors here (A's residual
    # variance is fixed at zero), so the test of zero comes from the
    # unstandardized path, which has the same null.
    raw <- lavaan::parameterEstimates(fit)
    p <- raw$pvalue[raw$op == "~" & raw$lhs == "Y" & raw$rhs == paste0("u", a)][[1L]]
    .unique_validation_row("lavaan_native", a, role, target, path$est.std[[1L]], path$se[[1L]],
      path$ci.lower[[1L]], path$ci.upper[[1L]], p, p,
      status = if (isTRUE(lavaan::lavInspect(fit, "converged"))) "success" else "nonconverged")
  }, error = function(e) .unique_validation_row("lavaan_native", a, role, target, status = "error"))
}

# unique_effects() rows to validation rows. Item rows carry no population
# target except under the null (zero); component rows target delta for the
# carrier and zero otherwise (siblings' identification artifacts are then
# visible as bias and undercoverage, which the combine step reports apart).
.unique_cssem_rows <- function(out, generated, family) {
  construct <- if (!is.null(generated$construct)) generated$construct else if (family == "item") "X" else "H"
  out <- out[out$construct == construct, , drop = FALSE]
  rows <- list()
  for (i in seq_len(nrow(out))) {
    r <- out[i, ]
    status <- if (identical(r$status, "available")) "success" else paste0("unavailable: ", r$reason)
    if (r$unit == "(omnibus)") {
      rows[[length(rows) + 1L]] <- .unique_validation_row("cssem", "(omnibus)", "omnibus",
        p_value = r$p_value, p_holm = r$p_value, delta_r2 = r$delta_r2_heldout, status = status)
      next
    }
    role <- generated$roles[[r$unit]]
    if (family == "item") {
      rows[[length(rows) + 1L]] <- .unique_validation_row("cssem", r$unit, role, if (role == "null") 0 else NA_real_,
        r$coefficient, r$se, r$ci_low, r$ci_high, r$p_value, r$p_holm, r$delta_r2_heldout,
        r$multidimensionality_flag, status)
    } else {
      target <- if (role == "carrier") generated$delta else 0
      rows[[length(rows) + 1L]] <- .unique_validation_row("cssem", r$unit, role, target, r$latent_estimate,
        NA_real_, r$latent_ci_low, r$latent_ci_high, r$p_value, r$p_holm, r$delta_r2_heldout, status = status)
      rows[[length(rows) + 1L]] <- .unique_validation_row("cssem_raw", r$unit, role, target, r$coefficient,
        r$se, r$ci_low, r$ci_high, r$p_value, r$p_holm, status = status)
    }
  }
  do.call(rbind, rows)
}

.unique_validation_one <- function(job) {
  setting <- as.data.frame(job$setting, stringsAsFactors = FALSE)
  family <- setting$family
  gated_cell <- !is.null(setting$gate_rate)
  generated <- if (gated_cell && family == "item") {
    .unique_gated_item_data(setting$n, setting$beta, setting$gate_rate, job$seed)
  } else if (gated_cell) {
    .unique_gated_component_data(setting$n, setting$delta, setting$beta, setting$gate_rate, job$seed)
  } else if (family == "item") {
    .unique_item_validation_data(setting$n, setting$delta, setting$beta, setting$psi, setting$loading_pattern,
      setting$stress, job$seed)
  } else .unique_component_validation_data(setting$n, setting$delta, setting$beta, job$seed)
  generated$delta <- if (is.null(generated$target_delta)) setting$delta else generated$target_delta
  outcome <- if (is.null(generated$outcome)) "Y" else generated$outcome
  elapsed <- system.time({
    validation_fit <- .validation_fit(generated$model, generated$data, job$seed, job$folds, job$iterations,
      job$max_iterations, FALSE)
    association <- associate(validation_fit$fit, generated$structure, structural_repeats = 1L, seed = job$seed,
      shadow_scope = "temporal", fixed_shapes = generated$fixed_shapes)
    out <- unique_effects(association, outcome = outcome, units = family, seed = job$seed)
  })["elapsed"]
  rows <- list(.unique_cssem_rows(out, generated, family))
  # The comparators ignore the gate, so gated cells score cssem only.
  if (isTRUE(job$comparators) && !gated_cell) {
    if (family == "item") {
      rows <- c(rows, list(.unique_item_naive_rows(generated), .unique_item_lavaan_row(generated)))
    } else {
      rows <- c(rows, list(tryCatch(.unique_component_two_stage_rows(generated, job), error = function(e) NULL),
        .unique_component_lavaan_row(generated)))
    }
  }
  out_rows <- do.call(rbind, Filter(Negate(is.null), rows))
  cbind(data.frame(scenario = setting$scenario, family = family, replication = job$replication, n = setting$n,
      delta = setting$delta, beta_true = setting$beta, psi = setting$psi, loading_pattern = setting$loading_pattern,
      stress = setting$stress, block_effect = generated$block_effect, stringsAsFactors = FALSE),
    out_rows, measurement_converged = validation_fit$converged, fit_attempts = validation_fit$attempts,
    runtime_seconds = unname(elapsed), worker_pid = Sys.getpid(), row.names = NULL)
}

#' Create a unique-effects validation manifest
#'
#' Scenarios for [validate_unique_effects()]. The `"full"` tier has two
#' families. The item family crosses the item-specific effect (0, .15, .3), the
#' construct effect (0, .4), the share of item 1's non-construct variance that is
#' specific (0, .3), sample size (300, 1000) and the loading pattern (all .7, or
#' unequal from .4 to .85), and adds four stress scenarios at n = 1000 (a
#' correlated second predictor, continuous items, a skewed latent construct, and
#' a two-factor construct), each with and without an item effect. The component
#' family uses a four-component higher-order block and crosses the effect of
#' component A's specific factor (0, .2, .3) with sample size (500, 1000).
#'
#' @param tier `"screening"` for a compact local suite, `"full"` for the
#'   factorial confirmation manifest, or `"gated"` for outcome equations asked
#'   only of some respondents (item cells without a specific effect, component
#'   cells with and without one), which adds a `gate_rate` column.
#' @return A scenario data frame.
#' @examples
#' unique_effects_manifest("screening")
#' @export
unique_effects_manifest <- function(tier = c("screening", "full", "gated")) {
  tier <- match.arg(tier)
  columns <- c("scenario", "family", "n", "delta", "beta", "psi", "loading_pattern", "stress")
  name <- function(d) ifelse(d$family == "item",
    sprintf("item_%s_n%d_d%s_b%s_p%s_%s", d$stress, d$n, format(d$delta), format(d$beta), format(d$psi), d$loading_pattern),
    sprintf("component_n%d_d%s_b%s", d$n, format(d$delta), format(d$beta)))
  if (tier == "gated") {
    items <- expand.grid(gate_rate = c(.3, .5), n = c(500L, 1000L), KEEP.OUT.ATTRS = FALSE)
    items <- data.frame(family = "item", n = items$n, delta = 0, beta = .4, psi = 0, loading_pattern = "equal",
      stress = "none", gate_rate = items$gate_rate, stringsAsFactors = FALSE)
    components <- expand.grid(delta = c(0, .3), gate_rate = c(.3, .5), n = c(500L, 1000L), KEEP.OUT.ATTRS = FALSE)
    components <- data.frame(family = "component", n = components$n, delta = components$delta, beta = .4,
      psi = NA_real_, loading_pattern = NA_character_, stress = "none", gate_rate = components$gate_rate,
      stringsAsFactors = FALSE)
    d <- rbind(items, components)
    d$scenario <- sprintf("gated_%s_n%d_d%s_g%s", d$family, d$n, format(d$delta), format(d$gate_rate))
    return(d[, c(columns, "gate_rate")])
  }
  if (tier == "screening") {
    d <- data.frame(family = c("item", "item", "item", "component", "component"),
      n = c(500L, 500L, 500L, 500L, 500L), delta = c(0, .3, 0, 0, .3), beta = c(.4, .4, .4, .4, .4),
      psi = c(.3, .3, 0, NA, NA), loading_pattern = c("unequal", "equal", "equal", NA, NA),
      stress = c("none", "none", "multidimensional", "none", "none"), stringsAsFactors = FALSE)
    d$scenario <- name(d)
    return(d[, columns])
  }
  items <- expand.grid(delta = c(0, .15, .3), beta = c(0, .4), psi = c(0, .3), n = c(300L, 1000L),
    loading_pattern = c("equal", "unequal"), KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  items$stress <- "none"
  stress <- expand.grid(delta = c(0, .3), beta = .4, psi = .3, n = 1000L, loading_pattern = "equal",
    stress = c("correlated_predictor", "continuous", "skewed", "multidimensional"),
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  items <- rbind(items, stress); items$family <- "item"
  components <- expand.grid(delta = c(0, .2, .3), n = c(500L, 1000L), KEEP.OUT.ATTRS = FALSE)
  components <- data.frame(family = "component", n = components$n, delta = components$delta, beta = .4,
    psi = NA_real_, loading_pattern = NA_character_, stress = "none", stringsAsFactors = FALSE)
  d <- rbind(items[, setdiff(columns, "scenario")], components)
  d$scenario <- name(d)
  d[, columns]
}

#' Run unique-effects validation simulations
#'
#' Simulates the scenarios of [unique_effects_manifest()], fits them, and scores
#' [unique_effects()] against the generating process: type I error per unit and
#' familywise (Holm) when no unit has a specific effect, power, the omnibus
#' test, the opposite-signed estimates of sibling units, the multidimensionality
#' flag, and for components the recovery and interval coverage of the latent
#' specific-factor effect. With `comparators = TRUE`, naive sum-score and
#' leave-one-out sum-score regressions, two-stage score reuse for components,
#' and `lavaan` models (when installed) are scored on the same data.
#'
#' @inheritParams validate_higher_order
#' @param manifest A manifest from [unique_effects_manifest()].
#' @param comparators Whether to score the naive, two-stage and `lavaan`
#'   comparators.
#' @return A long data frame with one row per scenario, replication, engine and
#'   unit. `role` says whether the unit carries the specific effect
#'   (`"carrier"`), belongs to a block that has one (`"sibling"`), belongs to a
#'   block with none (`"null"`), is one factor's item under the two-factor
#'   stress scenario (`"f1"`, `"f2"`), or is the block-level test
#'   (`"omnibus"`). `target` is the generating effect where one is defined
#'   (zero for null units; delta or zero for components) and `NA` otherwise.
#' @examples
#' \donttest{
#' results <- validate_unique_effects(
#'   unique_effects_manifest("screening")[2, ], reps = 1, comparators = FALSE
#' )
#' results[, c("engine", "unit", "role", "estimate", "p_holm")]
#' }
#' @export
validate_unique_effects <- function(manifest, reps = 3L, seed = 1L, folds = 3L, iterations = 8L,
                                    max_iterations = 16L, comparators = TRUE, workers = 1L) {
  .preserve_seed()
  required <- c("scenario", "family", "n", "delta", "beta", "psi", "loading_pattern", "stress")
  if (!is.data.frame(manifest) || !all(required %in% names(manifest)))
    stop("manifest is missing required unique-effects scenario columns.", call. = FALSE)
  if (!all(manifest$family %in% c("item", "component"))) stop("family must be 'item' or 'component'.", call. = FALSE)
  jobs <- vector("list", nrow(manifest) * reps); index <- 0L
  for (scenario_index in seq_len(nrow(manifest))) for (replication in seq_len(reps)) {
    index <- index + 1L
    jobs[[index]] <- list(setting = as.list(manifest[scenario_index, , drop = FALSE]), replication = replication,
      seed = seed + index, folds = folds, iterations = iterations, max_iterations = max_iterations,
      comparators = comparators)
  }
  do.call(rbind, .validation_map(jobs, .unique_validation_one, workers))
}

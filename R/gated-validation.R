# Validation harness for gated() constructs (CSEM-32 phase 4).
#
# Design: outline/internal_docs/superpowers/specs/2026-12-07-csem32-gated-outcomes-design.md,
# "Validation plan". The generating process is
#   A ~ N(0, 1); B = .5 A + e
#   U ~ N(0, 1), an unmeasured cause shared by selection and D (rho_U)
#   gate C = 1{.8 B + rho_U U + e > q}, q set for the gate rate
#   D = beta B + rho_U U + e (unit variance), measured by four ordinal items
#       only on rows with C = 1
# A, B and D have four five-category items (loading .7); C is the manifest
# gate column `c`. The structure is B ~ A, Use ~ B, D ~ B. Each replication
# reports one row per engine and path. Targets are standardized slopes in the
# population each path is defined in, computed once per scenario from a large
# draw of the latent process: A -> B and B -> Use over all rows, B -> D (and
# D -> E) among rows with C = 1. When rho_U > 0 the conditional target differs
# from beta (selection on U); it is still the estimand of a within-population
# analysis, but the release gates leave those cells out.
# Stress scenarios:
#   gated_predictor  E = .3 D + e, measured on everyone; E ~ D is estimated on
#                    D's rows
#   mar_nonresponse  20% of the eligible rows skip D entirely, more often when
#                    A is high (missing at random given A)
#   stray_answers    5% of the ineligible rows answer D although C = 0
# Engines:
#   cssem           the gated fit: each equation on the rows where its
#                   constructs were asked
#   cssem_listwise  the same items declared without the gate; associate()
#                   then drops rows without D (listwise), so every path uses D's rows
#   lavaan_fiml     lavaan SEM, items treated as continuous, MLR with FIML
#   pairwise_sum    sum-score correlations with pairwise deletion

.gated_rate_threshold <- function(rate, rho_u) stats::qnorm(1 - rate) * sqrt(.64 * 1 + rho_u^2 + 1)

.gated_latent <- function(n, beta, rho_u, gate_rate) {
  a <- stats::rnorm(n); b <- .5 * a + sqrt(.75) * stats::rnorm(n); u <- stats::rnorm(n)
  selection <- .8 * b + rho_u * u + stats::rnorm(n)
  gate <- as.integer(selection > .gated_rate_threshold(gate_rate, rho_u))
  d <- beta * b + rho_u * u + sqrt(max(.05, 1 - beta^2 - rho_u^2)) * stats::rnorm(n)
  e <- .3 * d + sqrt(1 - .09) * stats::rnorm(n)
  list(a = a, b = b, u = u, gate = gate, d = d, e = e)
}

# Population targets for one scenario: standardized slopes (correlations, one
# predictor per equation) in each path's population. Cached per process.
.gated_target_cache <- new.env(parent = emptyenv())
.gated_targets <- function(beta, rho_u, gate_rate, stress = "none", n = 200000L) {
  key <- paste(beta, rho_u, gate_rate, stress, sep = "_")
  if (!is.null(.gated_target_cache[[key]])) return(.gated_target_cache[[key]])
  .preserve_seed()
  set.seed(20261207L)
  z <- .gated_latent(n, beta, rho_u, gate_rate)
  asked <- z$gate == 1L
  out <- c(A_B = stats::cor(z$a, z$b), B_Use = stats::cor(z$b, z$gate),
    B_D = stats::cor(z$b[asked], z$d[asked]), D_E = stats::cor(z$d[asked], z$e[asked]),
    D_sd_eligible = stats::sd(z$d[asked]), rate = mean(asked))
  if (identical(stress, "mar_nonresponse")) {
    # A person who skips every D item leaves all equations (the whole-row rule),
    # and that happens more often at high A. The paths that do not involve D are
    # therefore estimated on the retained population, not on everyone.
    p <- .gated_mar_probability(z$a, asked)
    kept <- !(asked & stats::runif(n) < p)
    out[["A_B"]] <- stats::cor(z$a[kept], z$b[kept])
    out[["B_Use"]] <- stats::cor(z$b[kept], z$gate[kept])
  }
  assign(key, out, envir = .gated_target_cache)
  out
}

# Skip-all probability: .2 on average among the eligible, rising with A.
.gated_mar_probability <- function(a, asked) {
  intercept <- stats::uniroot(function(b0) mean(stats::plogis(b0 + .8 * a[asked])) - .2, c(-10, 10))$root
  stats::plogis(intercept + .8 * a)
}

.gated_validation_data <- function(n, beta, rho_u, gate_rate, stress = "none", seed, items = 4L, loading = .7) {
  set.seed(seed)
  z <- .gated_latent(n, beta, rho_u, gate_rate)
  block <- function(v, prefix) .higher_order_items(v, prefix, loading, items)
  data <- cbind(block(z$a, "a"), block(z$b, "b"), data.frame(c = z$gate), block(z$d, "d"))
  d_items <- paste0("d", seq_len(items))
  asked <- z$gate == 1L
  answered <- asked
  if (identical(stress, "stray_answers")) {
    ineligible <- which(!asked)
    answered[ineligible[stats::runif(length(ineligible)) < .05]] <- TRUE
  }
  nonresponse <- rep(FALSE, n)
  if (identical(stress, "mar_nonresponse")) {
    # Probability .2 on average among the eligible, rising with A.
    p <- .gated_mar_probability(z$a, asked)
    nonresponse <- asked & stats::runif(n) < p
    answered[nonresponse] <- FALSE
  }
  data[!answered, d_items] <- NA
  structure_terms <- list(B = "A", Use = "B", D = "B")
  order <- c("A", "B", "Use", "D")
  extra <- list()
  if (identical(stress, "gated_predictor")) {
    data <- cbind(data, block(z$e, "e"))
    extra$E <- ordinal(paste0("e", seq_len(items)))
    structure_terms$E <- "D"; order <- c(order, "E")
  }
  item_list <- function(prefix) do.call(ordinal, as.list(paste0(prefix, seq_len(items))))
  declare <- function(gate) {
    d <- item_list("d")
    if (gate) d <- gated(d, given = ~ c == 1)
    do.call(specify_measurement, c(list(A = item_list("a"), B = item_list("b"), Use = manifest("c"), D = d),
      if (length(extra)) list(E = item_list("e")), list(folds = 3L)))
  }
  list(data = data, model = declare(TRUE), ungated_model = declare(FALSE),
    structure = .build_structure(structure_terms, order = order),
    truth = z, asked = asked, nonresponse = nonresponse, stray = answered & !asked,
    paths = c(if (identical(stress, "gated_predictor")) "D_E", "A_B", "B_Use", "B_D"))
}

.gated_row <- function(engine, metric, target, estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
                       p_value = NA_real_, n_used = NA_real_, status = "success") {
  covers <- if (is.finite(ci_low) && is.finite(ci_high) && is.finite(target)) target >= ci_low && target <= ci_high else NA
  data.frame(engine = engine, metric = metric, target = target, estimate = estimate, error = estimate - target,
    ci_low = ci_low, ci_high = ci_high, covers_target = covers, p_value = p_value, n_used = n_used,
    status = status, stringsAsFactors = FALSE)
}

.gated_path_parts <- function(path) strsplit(path, "_", fixed = TRUE)[[1L]]

# Corrected-effect rows of an association for the scenario's paths.
.gated_cssem_rows <- function(association, engine, generated, targets) {
  effects <- association$corrected_effects
  do.call(rbind, lapply(generated$paths, function(path) {
    parts <- .gated_path_parts(path)
    e <- effects[effects$outcome == parts[[2L]] & effects$predictor == parts[[1L]], , drop = FALSE]
    if (!nrow(e)) return(.gated_row(engine, path, targets[[path]], status = "missing"))
    n_used <- if ("n_used" %in% names(e)) e$n_used[[1L]] else NA_real_
    .gated_row(engine, path, targets[[path]], e$latent_standardized_estimate[[1L]],
      e$latent_standardized_ci_low[[1L]], e$latent_standardized_ci_high[[1L]], e$corrected_p[[1L]], n_used)
  }))
}

.gated_lavaan_rows <- function(generated, targets) {
  if (!requireNamespace("lavaan", quietly = TRUE)) return(NULL)
  data <- generated$data
  measure <- function(nm, prefix) paste(nm, "=~", paste(grep(paste0("^", prefix, "[0-9]+$"), names(data), value = TRUE),
    collapse = " + "))
  has_e <- "D_E" %in% generated$paths
  syntax <- paste(c(measure("A", "a"), measure("B", "b"), measure("D", "d"), if (has_e) measure("E", "e"),
    "B ~ A", "c ~ B", "D ~ B", if (has_e) "E ~ D"), collapse = "\n")
  lhs_rhs <- list(A_B = c("B", "A"), B_Use = c("c", "B"), B_D = c("D", "B"), D_E = c("E", "D"))
  tryCatch({
    fit <- suppressWarnings(lavaan::sem(syntax, data = data, estimator = "MLR", missing = "ml", std.lv = TRUE))
    est <- lavaan::standardizedSolution(fit)
    status <- if (isTRUE(lavaan::lavInspect(fit, "converged"))) "success" else "nonconverged"
    do.call(rbind, lapply(generated$paths, function(path) {
      lr <- lhs_rhs[[path]]
      e <- est[est$op == "~" & est$lhs == lr[[1L]] & est$rhs == lr[[2L]], , drop = FALSE]
      .gated_row("lavaan_fiml", path, targets[[path]], e$est.std[[1L]], e$ci.lower[[1L]], e$ci.upper[[1L]],
        e$pvalue[[1L]], lavaan::lavInspect(fit, "nobs"), status)
    }))
  }, error = function(err) do.call(rbind, lapply(generated$paths, function(path)
    .gated_row("lavaan_fiml", path, targets[[path]], status = "error"))))
}

.gated_pairwise_rows <- function(generated, targets) {
  data <- generated$data
  sums <- list(A = rowSums(data[grep("^a[0-9]+$", names(data))]), B = rowSums(data[grep("^b[0-9]+$", names(data))]),
    Use = data$c, D = rowSums(data[grep("^d[0-9]+$", names(data))]))
  if ("D_E" %in% generated$paths) sums$E <- rowSums(data[grep("^e[0-9]+$", names(data))])
  do.call(rbind, lapply(generated$paths, function(path) {
    parts <- .gated_path_parts(path)
    x <- sums[[parts[[1L]]]]; y <- sums[[parts[[2L]]]]
    ok <- is.finite(x) & is.finite(y)
    test <- tryCatch(stats::cor.test(x[ok], y[ok]), error = function(e) NULL)
    if (is.null(test)) return(.gated_row("pairwise_sum", path, targets[[path]], status = "error"))
    .gated_row("pairwise_sum", path, targets[[path]], unname(test$estimate), test$conf.int[[1L]],
      test$conf.int[[2L]], test$p.value, sum(ok))
  }))
}

# Measurement checks for the gated fit: D's reliability against the squared
# correlation of its out-of-fold score with the true D on the eligible rows,
# and whether the sample ledger counts the skipped and nonresponse rows.
.gated_measurement_rows <- function(fit, generated) {
  asked <- generated$asked
  score <- fit$locked_scores$D
  truth_r2 <- stats::cor(score[asked], generated$truth$d[asked], use = "complete.obs")^2
  ledger <- fit$sample_ledger$summary
  d <- ledger[ledger$target == "D", , drop = FALSE]
  skipped_ok <- nrow(d) == 1L && d$n_skipped[[1L]] == sum(!asked)
  prior_ok <- nrow(d) == 1L && d$n_prior_only[[1L]] == sum(generated$nonresponse)
  rbind(
    .gated_row("cssem", "reliability_D", truth_r2, unname(fit$reliability[["D"]])),
    .gated_row("cssem", "scored_outside_gate", 0, sum(is.finite(score[!asked]))),
    .gated_row("cssem", "ledger_skipped", 1, as.numeric(skipped_ok)),
    .gated_row("cssem", "ledger_nonresponse", 1, as.numeric(prior_ok)))
}

.gated_validation_one <- function(job) {
  setting <- as.data.frame(job$setting, stringsAsFactors = FALSE)
  generated <- .gated_validation_data(setting$n, setting$beta, setting$rho_u, setting$gate_rate,
    setting$stress, job$seed)
  targets <- .gated_targets(setting$beta, setting$rho_u, setting$gate_rate, setting$stress)
  elapsed <- system.time({
    validation_fit <- suppressWarnings(.validation_fit(generated$model, generated$data, job$seed, job$folds,
      job$iterations, job$max_iterations, FALSE))
    association <- associate(validation_fit$fit, generated$structure, structural_repeats = 1L, seed = job$seed,
      shadow_scope = "temporal", eiv_bootstrap = job$eiv_bootstrap,
      fixed_shapes = lapply(stats::setNames(nm = names(generated$structure$effects)), function(o)
        stats::setNames(rep("linear", length(generated$structure$effects[[o]])), names(generated$structure$effects[[o]]))))
  })["elapsed"]
  rows <- list(.gated_cssem_rows(association, "cssem", generated, targets),
    .gated_measurement_rows(validation_fit$fit, generated))
  if (isTRUE(job$comparators)) {
    ungated <- tryCatch({
      fit_u <- suppressWarnings(.fit_states_quiet(generated$ungated_model, generated$data, seed = job$seed,
        iterations = job$iterations, diagnostics = FALSE))
      assoc_u <- associate(fit_u, generated$structure, structural_repeats = 1L, seed = job$seed,
        shadow_scope = "temporal", eiv_bootstrap = job$eiv_bootstrap)
      .gated_cssem_rows(assoc_u, "cssem_listwise", generated, targets)
    }, error = function(e) NULL)
    rows <- c(rows, list(ungated, .gated_lavaan_rows(generated, targets), .gated_pairwise_rows(generated, targets)))
  }
  out_rows <- do.call(rbind, Filter(Negate(is.null), rows))
  cbind(data.frame(scenario = setting$scenario, replication = job$replication, n = setting$n,
      beta_true = setting$beta, rho_u = setting$rho_u, gate_rate = setting$gate_rate, stress = setting$stress,
      n_eligible = sum(generated$asked), stringsAsFactors = FALSE),
    out_rows, measurement_converged = validation_fit$converged, fit_attempts = validation_fit$attempts,
    runtime_seconds = unname(elapsed), worker_pid = Sys.getpid(), row.names = NULL)
}

#' Create a gated-constructs validation manifest
#'
#' Scenarios for [validate_gated()]. The `"full"` tier crosses the effect of B
#' on the gated construct D (0, .4), the gate rate (.3, .5, .8), sample size
#' (300, 1000) and the strength of an unmeasured cause shared by the gate and D
#' (0, .5), and adds three stress scenarios at n = 1000 and gate rate .5 (a
#' gated construct used as a predictor, 20% nonresponse at random among the
#' eligible rows, and 5% of ineligible rows answering anyway), each with and
#' without an effect.
#'
#' @param tier `"screening"` for a compact local suite or `"full"` for the
#'   factorial confirmation manifest.
#' @return A scenario data frame.
#' @examples
#' gated_manifest("screening")
#' @export
gated_manifest <- function(tier = c("screening", "full")) {
  tier <- match.arg(tier)
  if (tier == "screening") {
    d <- data.frame(n = c(300, 1000, 1000), beta = c(.4, 0, .4), rho_u = 0, gate_rate = c(.5, .3, .5),
      stress = c("none", "none", "gated_predictor"), stringsAsFactors = FALSE)
  } else {
    grid <- expand.grid(n = c(300, 1000), beta = c(0, .4), rho_u = c(0, .5), gate_rate = c(.3, .5, .8),
      stringsAsFactors = FALSE)
    grid$stress <- "none"
    stress <- expand.grid(n = 1000, beta = c(0, .4), rho_u = 0, gate_rate = .5,
      stress = c("gated_predictor", "mar_nonresponse", "stray_answers"), stringsAsFactors = FALSE)
    d <- rbind(grid, stress)
  }
  d$scenario <- sprintf("gated_n%d_b%s_u%s_g%s_%s", as.integer(d$n), d$beta, d$rho_u, d$gate_rate, d$stress)
  d[, c("scenario", "n", "beta", "rho_u", "gate_rate", "stress")]
}

#' Run gated-constructs validation simulations
#'
#' Simulates the scenarios of [gated_manifest()], fits them with the gated
#' declaration, and scores each structural path against its target in the
#' population it is defined in: A -> B and B -> Use over all rows, B -> D (and
#' D -> E) among the rows whose gate is true. It also checks D's reliability
#' against its eligible-row truth and the sample ledger's counts of skipped
#' and nonresponse rows. With `comparators = TRUE`, the same items fitted
#' without the gate, `lavaan` with full-information maximum likelihood (when
#' installed), and pairwise-deletion sum-score correlations are scored on the
#' same data.
#'
#' @inheritParams validate_higher_order
#' @param manifest A manifest from [gated_manifest()].
#' @param comparators Whether to score the listwise, `lavaan` and pairwise
#'   comparators.
#' @return A long data frame with one row per scenario, replication, engine and
#'   metric. Path metrics are named `"<predictor>_<outcome>"`; `target` is the
#'   standardized slope in the path's population and `n_used` the rows the
#'   engine used.
#' @examples
#' \donttest{
#' results <- validate_gated(gated_manifest("screening")[1, ], reps = 1, comparators = FALSE)
#' results[, c("engine", "metric", "target", "estimate", "n_used")]
#' }
#' @export
validate_gated <- function(manifest, reps = 3L, seed = 1L, folds = 3L, iterations = 8L, max_iterations = 16L,
                           eiv_bootstrap = 200L, comparators = TRUE, workers = 1L) {
  .preserve_seed()
  required <- c("scenario", "n", "beta", "rho_u", "gate_rate", "stress")
  if (!is.data.frame(manifest) || !all(required %in% names(manifest)))
    stop("manifest is missing required gated scenario columns.", call. = FALSE)
  if (!all(manifest$stress %in% c("none", "gated_predictor", "mar_nonresponse", "stray_answers")))
    stop("stress must be 'none', 'gated_predictor', 'mar_nonresponse' or 'stray_answers'.", call. = FALSE)
  jobs <- vector("list", nrow(manifest) * reps); index <- 0L
  for (scenario_index in seq_len(nrow(manifest))) for (replication in seq_len(reps)) {
    index <- index + 1L
    jobs[[index]] <- list(setting = as.list(manifest[scenario_index, , drop = FALSE]), replication = replication,
      seed = seed + index, folds = folds, iterations = iterations, max_iterations = max_iterations,
      eiv_bootstrap = eiv_bootstrap, comparators = comparators)
  }
  do.call(rbind, .validation_map(jobs, .gated_validation_one, workers))
}

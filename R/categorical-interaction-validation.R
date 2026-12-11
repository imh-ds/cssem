# Validation harness for interactions on categorical outcomes (CSEM-34).
#
# Generating process: two latent predictors Form and Info, standard normal with
# correlation .3, each measured by four four-category items (loading .7). The
# outcome is a single observed item from a cumulative-logit model,
#   eta = .6 Form + .4 Info + interaction * Form * Info (+ group effect),
# with category shares set by thresholds at the quantiles of eta + logistic:
#   balanced   four categories, 25% each
#   topheavy   four categories, 5%, 10%, 25%, 60%
#   binary     two categories, 20% and 80%
# gate "info": Info is asked only of rows with use = 1 (about 60%, more often
# when Form is high), so the equation uses those rows. groups > 0 puts the rows
# in that many groups, with a shared intercept in the outcome (latent ICC) and
# in Form (ICC .1). The model-based standard errors ignore the groups.
#
# The coefficient on locked scores is not corrected for measurement error, so it
# has no latent-scale target. What is scored is the test of no interaction
# (type I error, power) and whether the standard error matches the spread of the
# estimates. The ratio to the latent coefficient shows the attenuation.
#
# Engines:
#   cssem      associate() with an ordinal or binary outcome
#   gaussian   the same locked scores with the outcome treated as continuous
#              (HC3 test), the alternative a user would otherwise run

.categorical_interaction_shares <- function(outcome) switch(outcome,
  balanced = c(.25, .25, .25, .25), topheavy = c(.05, .10, .25, .60), binary = c(.20, .80),
  stop("outcome must be 'balanced', 'topheavy' or 'binary'.", call. = FALSE))

# Cut points giving the requested shares of eta + logistic error, from a fixed
# large draw so that every replication of a cell shares them.
.categorical_interaction_cuts <- function(shares, interaction, group_icc, draws = 200000L) {
  .preserve_seed()
  set.seed(20261210L)
  form <- stats::rnorm(draws); info <- .3 * form + sqrt(.91) * stats::rnorm(draws)
  group_var <- group_icc / (1 - group_icc) * pi^2 / 3
  latent <- .6 * form + .4 * info + interaction * form * info +
    sqrt(group_var) * stats::rnorm(draws) + stats::rlogis(draws)
  unname(stats::quantile(latent, cumsum(shares)[-length(shares)]))
}

.categorical_interaction_data <- function(n, outcome, interaction, gate = "none", groups = 0L,
                                          group_icc = 0, seed, items = 4L, loading = .7) {
  cuts <- .categorical_interaction_cuts(.categorical_interaction_shares(outcome), interaction, group_icc)
  set.seed(seed)
  group <- if (groups > 0L) sample(rep_len(seq_len(groups), n)) else NULL
  form <- stats::rnorm(n)
  if (!is.null(group)) form <- sqrt(.9) * form + sqrt(.1) * stats::rnorm(groups)[group]
  info <- .3 * form + sqrt(.91) * stats::rnorm(n)
  eta <- .6 * form + .4 * info + interaction * form * info
  if (!is.null(group) && group_icc > 0)
    eta <- eta + sqrt(group_icc / (1 - group_icc) * pi^2 / 3) * stats::rnorm(groups)[group]
  y <- findInterval(eta + stats::rlogis(n), cuts) + if (outcome == "binary") 0L else 1L
  block <- function(z, prefix) {
    out <- lapply(seq_len(items), function(j)
      findInterval(loading * z + sqrt(1 - loading^2) * stats::rnorm(n), c(-1, 0, 1)) + 1L)
    names(out) <- paste0(prefix, seq_len(items))
    as.data.frame(out)
  }
  data <- cbind(block(form, "f"), block(info, "i"), data.frame(y = y))
  item_list <- function(prefix) do.call(ordinal, as.list(paste0(prefix, seq_len(items))))
  info_spec <- item_list("i")
  asked <- rep(TRUE, n)
  if (identical(gate, "info")) {
    asked <- stats::runif(n) < stats::plogis(.45 + .8 * form)
    data[!asked, paste0("i", seq_len(items))] <- NA
    data$use <- as.integer(asked)
    info_spec <- gated(info_spec, given = ~ use == 1)
  }
  specs <- list(Form = item_list("f"), Info = info_spec, Y = manifest("y", standardize = FALSE))
  if (identical(gate, "info")) specs$Use <- manifest("use")
  model <- do.call(specify_measurement, c(specs, list(folds = 3L)))
  if (!is.null(group)) data$cluster <- group
  list(data = data, model = model, asked = asked, interaction = interaction, outcome = outcome,
    grouped = !is.null(group))
}

.categorical_interaction_row <- function(engine, estimate = NA_real_, se = NA_real_, p_value = NA_real_,
                                         n_used = NA_integer_, status = "success") {
  data.frame(engine = engine, estimate = estimate, se = se, p_value = p_value, n_used = n_used,
    status = status, stringsAsFactors = FALSE)
}

.categorical_interaction_one <- function(job) {
  setting <- job$setting
  generated <- .categorical_interaction_data(setting$n, setting$outcome, setting$interaction, setting$gate,
    setting$groups, setting$group_icc, job$seed)
  elapsed <- system.time({
    fitted <- if (generated$grouped)
      .validation_fit_clustered(generated$model, generated$data, job$seed, job$folds, job$iterations, job$max_iterations) else
      .validation_fit(generated$model, generated$data, job$seed, job$folds, job$iterations, job$max_iterations, FALSE)
    family <- if (setting$outcome == "binary") binary_outcome() else ordinal_outcome()
    structure <- specify_structure(Y ~ linear(Form) + linear(Info) + Form:Info,
      families = list(Y = family), order = c("Form", "Info", if (setting$gate == "info") "Use", "Y"))
    cssem_row <- tryCatch({
      association <- associate(fitted$fit, structure, structural_repeats = 1L, seed = job$seed,
        shadow_scope = "temporal",
        fixed_shapes = list(Y = c(Form = "linear", Info = "linear", `Form:Info` = "product")))
      model <- association$full_models$Y
      estimate <- unname(model$coefficient[["Form:Info"]]); se <- unname(model$coefficient_se[["Form:Info"]])
      .categorical_interaction_row("cssem", estimate, se, 2 * stats::pnorm(-abs(estimate / se)),
        sum(.equation_rows_of(association, "Y")))
    }, error = function(e) .categorical_interaction_row("cssem", status = paste("error:", conditionMessage(e))))
    scores <- fitted$fit$locked_scores
    used <- is.finite(scores$Form) & is.finite(scores$Info) & is.finite(scores$Y)
    design <- cbind(1, scores$Form, scores$Info, scores$Form * scores$Info)[used, , drop = FALSE]
    linear <- .hc3_coefficient(design, scores$Y[used], 4L)
    gaussian_row <- .categorical_interaction_row("gaussian", linear[["estimate"]], linear[["se"]],
      2 * stats::pnorm(-abs(linear[["estimate"]] / linear[["se"]])), sum(used))
  })["elapsed"]
  cbind(data.frame(scenario = setting$scenario, replication = job$replication, n = setting$n,
      outcome = setting$outcome, interaction = setting$interaction, gate = setting$gate,
      groups = setting$groups, group_icc = setting$group_icc, stringsAsFactors = FALSE),
    rbind(cssem_row, gaussian_row), measurement_converged = fitted$converged, fit_attempts = fitted$attempts,
    runtime_seconds = unname(elapsed), row.names = NULL)
}

#' Create a categorical-interaction validation manifest
#'
#' Scenarios for [validate_categorical_interaction()]: an interaction between
#' two latent predictors on an observed ordinal or binary outcome. The `"full"`
#' tier crosses sample size (1000, 7000), outcome shares (balanced and
#' top-heavy four categories), the interaction (0, .15 on the log-odds scale)
#' and whether one predictor is gated, and adds 24-group cells with an
#' intraclass correlation of .1 and binary cells, both at n = 7000.
#'
#' @param tier `"screening"` for a compact local suite or `"full"`.
#' @return A scenario data frame.
#' @examples
#' categorical_interaction_manifest("screening")
#' @export
categorical_interaction_manifest <- function(tier = c("screening", "full")) {
  tier <- match.arg(tier)
  cells <- function(n, outcome, gate = "none", groups = 0L, group_icc = 0) expand.grid(
    n = n, outcome = outcome, interaction = c(0, .15), gate = gate, groups = groups, group_icc = group_icc,
    KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  d <- if (tier == "screening") cells(1000L, "topheavy", gate = c("none", "info")) else rbind(
    cells(c(1000L, 7000L), c("balanced", "topheavy"), gate = c("none", "info")),
    cells(7000L, c("balanced", "topheavy"), groups = 24L, group_icc = .1),
    cells(7000L, "binary"))
  d$scenario <- sprintf("%s_n%d_i%s_gate-%s_groups%d", d$outcome, d$n, d$interaction, d$gate, d$groups)
  d[, c("scenario", "n", "outcome", "interaction", "gate", "groups", "group_icc")]
}

#' Run categorical-interaction validation simulations
#'
#' Simulates the scenarios of [categorical_interaction_manifest()] and records,
#' for each replication, the interaction coefficient, its standard error and its
#' p-value from [associate()] with an ordinal or binary outcome (`"cssem"`), and
#' from a linear regression on the same locked scores that treats the outcome as
#' continuous (`"gaussian"`). The coefficients are not corrected for measurement
#' error, so they are smaller than the generating value.
#'
#' @inheritParams validate_higher_order
#' @param manifest A manifest from [categorical_interaction_manifest()].
#' @return A long data frame with one row per scenario, replication and engine.
#' @examples
#' \donttest{
#' results <- validate_categorical_interaction(
#'   categorical_interaction_manifest("screening")[2, ], reps = 1
#' )
#' results[, c("engine", "estimate", "se", "p_value")]
#' }
#' @export
validate_categorical_interaction <- function(manifest, reps = 3L, seed = 1L, folds = 3L, iterations = 8L,
                                             max_iterations = 16L, workers = 1L) {
  .preserve_seed()
  required <- c("scenario", "n", "outcome", "interaction", "gate", "groups", "group_icc")
  if (!is.data.frame(manifest) || !all(required %in% names(manifest)))
    stop("manifest is missing required categorical-interaction scenario columns.", call. = FALSE)
  jobs <- vector("list", nrow(manifest) * reps); index <- 0L
  for (scenario_index in seq_len(nrow(manifest))) for (replication in seq_len(reps)) {
    index <- index + 1L
    jobs[[index]] <- list(setting = as.list(manifest[scenario_index, , drop = FALSE]), replication = replication,
      seed = seed + index, folds = folds, iterations = iterations, max_iterations = max_iterations)
  }
  do.call(rbind, .validation_map(jobs, .categorical_interaction_one, workers))
}

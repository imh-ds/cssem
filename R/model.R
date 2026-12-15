# Shared validated construction for cssem_model() and specify_measurement().
# Both front doors resolve to this identical internal representation, so every
# downstream consumer of a `cssem_model` object is unaffected by which front
# door built it.
.build_measurement <- function(constructs, folds) {
  if (!is.list(constructs) || is.null(names(constructs)) || any(names(constructs) == ""))
    stop("constructs must be a named list.", call. = FALSE)
  folds <- as.integer(folds)
  if (is.na(folds) || folds < 2L) stop("folds must be at least 2.", call. = FALSE)
  parsed <- lapply(constructs, function(x) {
    if (!is.list(x) || is.null(x$indicators) || is.null(x$scales))
      stop("Each construct needs indicators and scales.", call. = FALSE)
    indicators <- as.character(x$indicators)
    scales <- rep(as.character(x$scales), length.out = length(indicators))
    keys <- rep(if (is.null(x$keys)) 1 else as.integer(x$keys), length.out = length(indicators))
    if (!all(keys %in% c(-1L, 1L))) stop("keys must be -1 or 1.", call. = FALSE)
    if ("manifest" %in% scales) {
      if (length(indicators) != 1L || !identical(scales, "manifest"))
        stop("A manifest() construct declares exactly one indicator and one scale ('manifest').", call. = FALSE)
      reliability <- if (is.null(x$reliability)) 1 else as.numeric(x$reliability)
      if (!is.finite(reliability) || reliability <= 0 || reliability > 1)
        stop("manifest() reliability must be in (0, 1].", call. = FALSE)
      standardize <- if (is.null(x$standardize)) TRUE else isTRUE(x$standardize)
      return(list(indicators = indicators, scales = scales, keys = keys, manifest = TRUE,
        reliability = reliability, standardize = standardize, gate = .validate_gate(x$gate)))
    }
    if (length(indicators) < 2L || anyDuplicated(indicators))
      stop("Each construct needs at least two unique indicators.", call. = FALSE)
    if (!all(scales %in% c("ordinal", "continuous")))
      stop("scales must be 'ordinal', 'continuous', or (single-item) 'manifest'.", call. = FALSE)
    list(indicators = indicators, scales = scales, keys = keys, manifest = FALSE, gate = .validate_gate(x$gate))
  })
  all_items <- unlist(lapply(parsed, `[[`, "indicators"), use.names = FALSE)
  if (anyDuplicated(all_items)) stop("An indicator may belong to only one construct.", call. = FALSE)
  .check_gates(parsed)
  # Stamp the package version that built the model, not a frozen literal: the
  # object reported "(v0.1)" for every release up to 0.5.0.
  structure(list(constructs = parsed, folds = folds,
    version = as.character(utils::packageVersion("cssem"))), class = "cssem_model")
}

#' Declare a CS-SEM measurement model
#'
#' **Deprecated.** Use [specify_measurement()], which declares the same
#' specification with [ordinal()]/[continuous()] helpers instead of nested
#' lists.
#'
#' Version 0.1 supports one-dimensional manifestation constructs only; an item
#' may belong to one construct only.
#'
#' @param constructs A named list of construct specifications. Each specification
#'   contains `indicators`, a character vector of column names; `scales`, either
#'   one scale or one per item (`"ordinal"` or `"continuous"`); and optional
#'   `keys`, item directions (`1` or `-1`).
#' @param folds Number of cross-fitting folds. Must be at least two.
#' @param preset Runtime preset. Use `"exploratory"` for lighter-weight model
#'   defaults while iterating locally.
#' @return An object of class `cssem_model`.
#' @examples
#' model <- cssem_model(list(
#'   Trust = list(indicators = c("trust_1", "trust_2"), scales = "ordinal")
#' ))
#' @family model specification functions
#' @export
cssem_model <- function(constructs, folds = 5L, preset = c("default", "exploratory")) {
  .Deprecated("specify_measurement", package = "cssem",
    msg = "cssem_model() is deprecated; use specify_measurement() with ordinal()/continuous() instead.")
  preset <- match.arg(preset)
  if (preset == "exploratory" && missing(folds)) folds <- 2L
  .build_measurement(constructs, folds)
}

.indicator_spec <- function(scale, ..., keys = NULL) {
  indicators <- c(...)
  if (!length(indicators) || !is.character(indicators))
    stop("Declare at least one character indicator column name.", call. = FALSE)
  structure(list(indicators = indicators, scales = scale, keys = keys),
    class = "cssem_indicator_spec")
}

#' Declare ordinal indicators for a construct
#'
#' Use this for survey items answered on an ordered scale with whole-number
#' codes, such as a 1-5 agreement scale. It bundles the item column names, the
#' `"ordinal"` scale, and optional reverse-key directions for one construct,
#' for use inside [specify_measurement()]. Nothing is inferred from the data:
#' the scale you declare here is the scale that is fitted.
#'
#' @param ... Character indicator column names. Accepts multiple names or a
#'   single character vector (e.g. from `paste0()`).
#' @param keys Optional item directions (`1` or `-1`), recycled to the number
#'   of indicators. Defaults to `1` for every item (no reverse-keying).
#' @return An indicator specification list, consumed by [specify_measurement()].
#' @examples
#' # Four 1-5 survey items; the last one is worded in the opposite direction.
#' ordinal("trust_1", "trust_2", "trust_3", "trust_4", keys = c(1, 1, 1, -1))
#'
#' # A character vector works too.
#' ordinal(paste0("loyalty_", 1:3))
#' @family model specification functions
#' @export
ordinal <- function(..., keys = NULL) .indicator_spec("ordinal", ..., keys = keys)

#' Declare continuous indicators for a construct
#'
#' Use this for numeric measurements such as minutes, scores, or dollar
#' amounts. Continuous items are modelled with a linear-Gaussian measurement
#' model. Combine them with ordinal items in one construct using
#' [mixed_items()].
#'
#' @inheritParams ordinal
#' @return An indicator specification list, consumed by [specify_measurement()].
#' @examples
#' continuous("time_on_task", "response_latency")
#' @family model specification functions
#' @export
continuous <- function(..., keys = NULL) .indicator_spec("continuous", ..., keys = keys)

#' Combine ordinal and continuous indicators in one construct
#'
#' Combines one or more declarations returned by [ordinal()] and
#' [continuous()] while preserving component order, item scales, and key
#' directions. Missing keys default to `1` for each item in that component.
#' This helper does not infer scales or accept [manifest()] declarations.
#'
#' @param ... One or more indicator specifications returned by [ordinal()] or
#'   [continuous()]. Every item name must be unique across the components.
#' @return A mixed indicator specification consumed by
#'   [specify_measurement()].
#' @examples
#' mixed_items(
#'   ordinal("trust_1", "trust_2", keys = c(1, -1)),
#'   continuous("trust_duration")
#' )
#' @family model specification functions
#' @export
mixed_items <- function(...) {
  specs <- list(...)
  if (!length(specs))
    stop("Supply at least one ordinal() or continuous() specification.", call. = FALSE)
  valid <- vapply(specs, function(x) {
    inherits(x, "cssem_indicator_spec") && is.list(x) &&
      is.character(x$indicators) && length(x$indicators) > 0L &&
      !anyNA(x$indicators) && all(nzchar(x$indicators)) &&
      is.character(x$scales) && length(x$scales) == 1L &&
      !is.na(x$scales) && x$scales %in% c("ordinal", "continuous")
  }, logical(1))
  if (!all(valid))
    stop("mixed_items() accepts only ordinal() and continuous() specifications.", call. = FALSE)
  indicators <- unlist(lapply(specs, `[[`, "indicators"), use.names = FALSE)
  if (anyDuplicated(indicators))
    stop("Indicator names in mixed_items() must be unique.", call. = FALSE)
  scales <- unlist(lapply(specs, function(x) rep(x$scales, length(x$indicators))),
    use.names = FALSE)
  keys <- unlist(lapply(specs, function(x) {
    if (is.null(x$keys)) rep(1L, length(x$indicators)) else
      rep(as.integer(x$keys), length.out = length(x$indicators))
  }), use.names = FALSE)
  structure(list(indicators = indicators, scales = scales, keys = keys),
    class = "cssem_indicator_spec")
}

#' Declare a manifest (single-item, non-construct) covariate
#'
#' Declares one observed column as a direct structural covariate, bypassing
#' the measurement encoder entirely: the locked score is the (optionally
#' standardized) column itself, computed out-of-fold exactly like every
#' other construct's cross-fitted score, just with nothing estimated to
#' cross-fit. Use this for controls that are not themselves multi-item
#' constructs (age, a binary group indicator) or for a deliberately
#' single-item measure (e.g. a validated single-item life-satisfaction
#' scale) where an externally known reliability, not an internally
#' estimated one, is the right correction input.
#'
#' @param indicator A single character column name.
#' @param reliability Assumed reliability in `(0, 1]`, used by
#'   [associate()]'s errors-in-variables correction exactly as a measured
#'   construct's estimated reliability would be. Defaults to `1` (treated as
#'   measurement-error-free); supply an externally validated value (e.g.
#'   test-retest reliability) to disattenuate a single-item measure honestly.
#' @param standardize Standardize the column to mean 0, SD 1, like every
#'   other locked construct state, so structural coefficients stay
#'   comparable across the model. Set to `FALSE` to keep the variable's
#'   natural units.
#' @param keys Optional item direction (`1` or `-1`).
#' @return An indicator specification list, consumed by [specify_measurement()].
#' @examples
#' # A control variable kept in its natural units.
#' manifest("age", standardize = FALSE)
#'
#' # A single-item measure with an externally known reliability.
#' manifest("life_satisfaction", reliability = 0.85)
#' @family model specification functions
#' @export
manifest <- function(indicator, reliability = 1, standardize = TRUE, keys = NULL) {
  if (length(indicator) != 1L || !is.character(indicator))
    stop("manifest() takes exactly one character column name.", call. = FALSE)
  list(indicators = indicator, scales = "manifest",
    keys = if (is.null(keys)) 1 else keys, reliability = reliability, standardize = standardize)
}

#' Declare a construct that only some respondents were asked (skip logic)
#'
#' Wraps a construct declaration with the condition under which its questions
#' were asked, for surveys with skip logic: for example, satisfaction with a
#' repair asked only of respondents who used the repair service. The condition
#' is evaluated on the data passed to [fit_states()].
#'
#' Rows where the condition is `FALSE` are *skipped by design*: the construct
#' does not exist for them, so their score is `NA` (not the prior mean), and
#' [sample_accounting()] counts them as `skipped`, apart from ordinary
#' nonresponse. Rows where the condition is `NA` are counted as
#' `gate_unknown`. The construct's centering, scaling, and reliability are
#' computed on the rows that were asked, so its scale is "standard deviations
#' among those asked". Answers present on a skipped row are ignored, with a
#' warning.
#'
#' Gates cannot be nested (a condition may not use the items of a gated
#' construct), and a gated construct cannot be a component of a
#' [higher_order()] construct.
#'
#' @param items A construct declaration from [ordinal()], [continuous()],
#'   [mixed_items()], or [manifest()].
#' @param given A one-sided formula giving the condition under which the items
#'   were asked, such as `~ used_repair == 1`. It may use any column of the
#'   data and must evaluate to a logical value per row.
#' @return The construct declaration with its gate, consumed by
#'   [specify_measurement()].
#' @examples
#' model <- specify_measurement(
#'   Use = manifest("used_repair"),
#'   Repair = gated(ordinal("r1", "r2", "r3"), given = ~ used_repair == 1)
#' )
#' @family model specification functions
#' @export
gated <- function(items, given) {
  if (inherits(items, "cssem_higher_order"))
    stop("gated() cannot wrap higher_order(); gate the components' first-order constructs instead.", call. = FALSE)
  if (!is.list(items) || is.null(items$indicators) || is.null(items$scales))
    stop("gated() wraps an ordinal(), continuous(), mixed_items(), or manifest() declaration.", call. = FALSE)
  if (!is.null(items$gate)) stop("A construct can have only one gate.", call. = FALSE)
  items$gate <- .validate_gate(given)
  items
}

.validate_gate <- function(given) {
  if (is.null(given)) return(NULL)
  if (!inherits(given, "formula") || length(given) != 2L)
    stop("given must be a one-sided formula, such as ~ used_repair == 1.", call. = FALSE)
  if (!length(all.vars(given))) stop("given must refer to at least one data column.", call. = FALSE)
  given
}

# Nested gates are refused in v1: a condition may not use the items of a gated
# construct (its own or another's), because those items are themselves missing
# by design for some rows.
.check_gates <- function(constructs) {
  gated_items <- unlist(lapply(constructs, function(x) if (!is.null(x$gate)) x$indicators), use.names = FALSE)
  for (nm in names(constructs)) {
    gate <- constructs[[nm]]$gate
    if (is.null(gate)) next
    nested <- intersect(all.vars(gate), gated_items)
    if (length(nested))
      stop(sprintf(paste0("The gate of '%s' uses %s, an item of a gated construct. Nested gates are not supported; ",
        "gate on a column that every respondent was asked."), nm, paste(sprintf("'%s'", nested), collapse = ", ")),
        call. = FALSE)
  }
  invisible(NULL)
}

# Evaluate each gated construct's condition on data: a named list of logical
# vectors (TRUE asked, FALSE skipped by design, NA gate unknown).
.gate_eligibility <- function(model, data) {
  gated_names <- names(model$constructs)[vapply(model$constructs, function(x) !is.null(x$gate), logical(1))]
  stats::setNames(lapply(gated_names, function(nm) .evaluate_gate(nm, model$constructs[[nm]]$gate, data)), gated_names)
}

.gated_names <- function(model) {
  names(model$constructs)[vapply(model$constructs, function(x) !is.null(x$gate), logical(1))]
}

# Population label of a structural equation: "all", or the gate conditions of
# its gated constructs joined with " & ".
.equation_population <- function(model, constructs) {
  gated <- intersect(constructs, .gated_names(model))
  if (!length(gated)) return("all")
  paste(unique(vapply(gated, function(nm)
    paste(deparse(model$constructs[[nm]]$gate[[2L]], width.cutoff = 500L), collapse = " "), character(1))), collapse = " & ")
}

# D3: within an equation restricted to a gate's population, a predictor built
# from the gate's own column has no (or restricted) variance.
.stop_gate_predictors <- function(model, structure) {
  gated <- .gated_names(model)
  if (!length(gated)) return(invisible(NULL))
  for (outcome in names(structure$effects)) {
    predictors <- unique(unlist(lapply(names(structure$effects[[outcome]]), .predictor_constructs), use.names = FALSE))
    for (nm in intersect(unique(c(outcome, predictors)), gated)) {
      gate_columns <- all.vars(model$constructs[[nm]]$gate)
      for (predictor in setdiff(predictors, nm)) {
        used <- intersect(model$constructs[[predictor]]$indicators, gate_columns)
        if (length(used))
          stop(sprintf(paste0("'%s' predicts '%s' in an equation restricted to the gate of '%s' (%s), ",
            "but '%s' is built from the gate column %s. Within that population it has no or restricted variance; ",
            "remove it from this equation."), predictor, outcome, nm,
            paste(deparse(model$constructs[[nm]]$gate[[2L]], width.cutoff = 500L), collapse = " "),
            predictor, paste(sprintf("'%s'", used), collapse = ", ")), call. = FALSE)
      }
    }
  }
  invisible(NULL)
}

.evaluate_gate <- function(name, gate, data) {
  absent <- setdiff(all.vars(gate), names(data))
  if (length(absent))
    stop(sprintf("The gate of '%s' uses column(s) not in the data: %s.", name, paste(absent, collapse = ", ")), call. = FALSE)
  value <- eval(gate[[2L]], data, environment(gate))
  if (!is.logical(value) || length(value) != nrow(data))
    stop(sprintf("The gate of '%s' must give one TRUE/FALSE value per row.", name), call. = FALSE)
  as.logical(value)
}

#' Declare a CS-SEM measurement model with construct helpers
#'
#' The first step of every CS-SEM analysis. Name each construct and say which
#' survey columns measure it, using [ordinal()], [continuous()],
#' [mixed_items()], or [manifest()]. Use [manifest()] for a single-item
#' covariate that should enter the structural model directly rather than
#' through a fitted measurement model. The result is passed to [fit_states()].
#'
#' @param ... Named construct declarations, each an [ordinal()],
#'   [continuous()], [mixed_items()], or [manifest()] call, optionally wrapped
#'   in [gated()] for skip logic.
#' @param folds Number of cross-fitting folds. Must be at least two.
#' @param preset Runtime preset. Use `"exploratory"` for lighter-weight model
#'   defaults while iterating locally.
#' @return An object of class `cssem_model`.
#' @examples
#' model <- specify_measurement(
#'   Trust = ordinal("trust_1", "trust_2", keys = c(1, -1)),
#'   Loyalty = ordinal("loyalty_1", "loyalty_2"),
#'   Age = manifest("age"),
#'   folds = 5
#' )
#' model
#' @family model specification functions
#' @export
specify_measurement <- function(..., folds = 5L, preset = c("default", "exploratory")) {
  constructs <- list(...)
  if (!length(constructs) || is.null(names(constructs)) || any(names(constructs) == ""))
    stop("Every construct must be named, e.g. specify_measurement(Trust = ordinal(...)).", call. = FALSE)
  is_higher <- vapply(constructs, inherits, logical(1), "cssem_higher_order")
  bad <- !is_higher & !vapply(constructs, function(x) is.list(x) && !is.null(x$indicators) && !is.null(x$scales), logical(1))
  if (any(bad)) stop("Each construct must be declared with ordinal(), continuous(), mixed_items(), manifest(), or higher_order().", call. = FALSE)
  if (all(is_higher)) stop("Declare the first-order components of every higher_order() construct.", call. = FALSE)
  preset <- match.arg(preset)
  if (preset == "exploratory" && missing(folds)) folds <- 2L
  .attach_higher_order(.build_measurement(constructs[!is_higher], folds), constructs[is_higher])
}

#' Print a CS-SEM measurement model
#'
#' @param x A `cssem_model` object.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.cssem_model <- function(x, ...) {
  cat("CS-SEM measurement model (v", x$version, ")\n", sep = "")
  cat(length(x$constructs), "construct(s),", x$folds, "cross-fitting folds\n")
  for (h in names(x$higher_order))
    cat("Higher-order ", h, " <- ", paste(x$higher_order[[h]]$components, collapse = ", "),
      if (isTRUE(x$higher_order[[h]]$equal_loadings)) " (equal loadings)" else "", "\n", sep = "")
  invisible(x)
}

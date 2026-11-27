# Path keys join a pair of constructs with a right arrow, and that character
# reaches the user in routing tables, evidence reports, and the names of the
# routed-status vector. Written literally it makes the source non-ASCII, which
# is not portable; written as an escape it is the same character everywhere.
.PATH_ARROW <- "\u2192"

# The key identifying a directed edge in reports and routing tables.
.path_key <- function(from, to) paste(from, to, sep = .PATH_ARROW)

# Edge routing: assign every declared structural edge a status
# (associational by default, or predictive / representational / causal) and emit
# a Path Routing Table. A causal status requires an adjustment set and a declared
# temporal order; the table states each edge's allowed interpretation so a path
# is never read causally by default.

#' Declare a causal edge for routing
#'
#' @param from Treatment construct name.
#' @param to Outcome construct name.
#' @param adjust Character vector of adjustment-set construct names.
#' @param estimand Causal estimand: `"adjusted_linear"` (disattenuated, linear
#'   adjustment), `"adjusted_dml"` (flexible spline adjustment for nonlinear
#'   confounding), or `"adjusted_ame"` (doubly-robust average marginal effect).
#'   See [causal_effect()].
#' @param design Optional [causal_design()] for graph and assumption auditing.
#' @return A `causal_edge` specification for [route()].
#' @examples
#' causal_edge("Satisfaction", "Loyalty", adjust = c("Trust", "PriorLoyalty"))
#' @export
causal_edge <- function(from, to, adjust, estimand = c("adjusted_linear", "adjusted_dml", "adjusted_ame"),
                        design = NULL) {
  estimand <- match.arg(estimand)
  if (!is.character(from) || length(from) != 1L || !is.character(to) || length(to) != 1L)
    stop("from and to must be single construct names.", call. = FALSE)
  if (missing(adjust) || !length(adjust)) stop("A causal edge requires a non-empty adjustment set.", call. = FALSE)
  adjust <- as.character(adjust)
  if (!is.null(design)) {
    if (!inherits(design, "cssem_causal_design")) stop("design must be a cssem_causal_design.", call. = FALSE)
    if (!identical(design$treatment, from) || !identical(design$outcome, to) ||
        !setequal(design$adjust, adjust))
      stop("design treatment, outcome, and adjustment set must match causal_edge().", call. = FALSE)
  }
  structure(list(from = from, to = to, adjust = adjust, estimand = estimand,
    design = design), class = "causal_edge")
}

.declared_edges <- function(structure) {
  rows <- lapply(names(structure$effects), function(outcome)
    data.frame(from = names(structure$effects[[outcome]]), to = outcome, stringsAsFactors = FALSE))
  do.call(rbind, rows)
}

.pair_edges <- function(pairs, kind) {
  lapply(pairs, function(pair) {
    if (!is.character(pair) || length(pair) != 2L) stop(sprintf("%s edges must be c(from, to) pairs.", kind), call. = FALSE)
    list(from = pair[[1L]], to = pair[[2L]])
  })
}

.associational_effect <- function(association, from, to) {
  corrected <- association$corrected_effects
  if (is.null(corrected)) return(c(effect = NA_real_))
  row <- corrected[corrected$outcome == to & corrected$predictor == from, , drop = FALSE]
  if (!nrow(row)) return(c(effect = NA_real_))
  c(effect = if (is.finite(row$corrected_estimate[[1L]])) row$corrected_estimate[[1L]] else row$naive_estimate[[1L]])
}

#' Route declared edges and build a Path Routing Table
#'
#' Assigns every declared structural edge a status and reports its allowed
#' interpretation. Edges default to `associational`; edges listed in `causal`
#' (which require an adjustment set and either a declared `temporal_order` or
#' an attached causal design) are estimated
#' with [causal_effect()], while `predictive` and `representational` edges
#' are flagged as not for structural interpretation.
#'
#' The `effect` of a non-causal edge is the corrected estimate when one is
#' available and the naive estimate otherwise. For an association fitted with an
#' active [cssem_constraint()], that is the constrained coefficient, and any
#' causal edge is refused because [causal_effect()] does not apply constraints.
#'
#' @param association A `cssem_association` from [associate()].
#' @param causal A list of [causal_edge()] specifications.
#' @param predictive A list of `c(from, to)` pairs marked predictive.
#' @param representational A list of `c(from, to)` pairs marked representational.
#' @param temporal_order Optional temporal order; required for causal edges
#'   unless every causal edge carries an attached causal design.
#' @param eiv_bootstrap Bootstrap resamples for causal-edge intervals.
#' @param seed Bootstrap seed.
#' @return An object of class `cssem_routing`. A declared causal edge is routed
#'   with status `"causal"` only when [causal_effect()] labels it
#'   `causal_under_assumptions`; when identification fails it is routed
#'   `"causal_weak"`, which keeps the declaration, estimand, and adjustment set
#'   while reporting that the edge is not an established causal pathway.
#'   With a causal design, graph or assumption checks that are not admissible
#'   use status `causal_inadmissible` and retain an associational interpretation.
#' @examples
#' # route(association,
#' #   causal = list(causal_edge("Satisfaction", "Loyalty", adjust = "Trust")),
#' #   temporal_order = c("Trust", "Satisfaction", "Loyalty"))
#' @export
route <- function(association, causal = list(), predictive = list(), representational = list(),
                        temporal_order = NULL, eiv_bootstrap = 0L, seed = 1L) {
  .preserve_seed()
  if (!inherits(association, "cssem_association")) stop("association must be a cssem_association.", call. = FALSE)
  causal <- if (inherits(causal, "causal_edge")) list(causal) else causal
  if (length(causal) && !all(vapply(causal, inherits, logical(1), "causal_edge")))
    stop("causal must be a list of causal_edge() specifications.", call. = FALSE)
  if (length(causal) && is.null(temporal_order) &&
      !all(vapply(causal, function(edge) !is.null(edge$design), logical(1))))
    stop("Causal edges require a declared temporal_order or an attached causal design.", call. = FALSE)

  edges <- .declared_edges(association$structure)
  status <- stats::setNames(rep("associational", nrow(edges)), .path_key(edges$from, edges$to))
  # A pair that is not a declared structural edge would silently append an entry
  # that never reaches the output table, so reject it as the causal branch does.
  set_status <- function(pairs, kind) {
    for (edge in .pair_edges(pairs, kind)) {
      key <- .path_key(edge$from, edge$to)
      if (!key %in% names(status)) stop(sprintf("%s edge %s is not a declared structural edge.", kind, key), call. = FALSE)
      status[[key]] <<- kind
    }
  }
  set_status(predictive, "predictive")
  set_status(representational, "representational")

  causal_effects <- list()
  causal_lookup <- list()
  for (edge in causal) {
    key <- .path_key(edge$from, edge$to)
    if (!key %in% names(status)) stop(sprintf("Causal edge %s is not a declared structural edge.", key), call. = FALSE)
    effect <- causal_effect(association, edge$from, edge$to, adjust = edge$adjust,
      estimand = edge$estimand, temporal_order = temporal_order, eiv_bootstrap = eiv_bootstrap,
      seed = seed, design = edge$design)
    # A declaration is a request for a causal reading, not a grant of one. The
    # estimator decides: when identification fails (little treatment variation
    # survives adjustment) the edge keeps its declaration and its estimand but
    # is not reported as an established causal pathway.
    status[[key]] <- if (identical(effect$label, "causal_under_assumptions")) "causal" else
      if (!is.null(effect$design_audit) && !isTRUE(effect$design_audit$causal_admissible))
        "causal_inadmissible" else "causal_weak"
    causal_effects[[key]] <- effect; causal_lookup[[key]] <- edge
  }

  interpretation <- c(associational = "Adjusted association",
    predictive = "Predictive only (not interpreted)", representational = "Representational (not a structural effect)")
  routed_causal <- c("causal", "causal_weak", "causal_inadmissible")
  rows <- lapply(seq_len(nrow(edges)), function(i) {
    key <- .path_key(edges$from[[i]], edges$to[[i]]); s <- status[[key]]
    if (s %in% routed_causal) {
      effect <- causal_effects[[key]]
      data.frame(path = key, status = s, estimand = causal_lookup[[key]]$estimand,
        adjustment_set = paste(causal_lookup[[key]]$adjust, collapse = ", "),
        effect = effect$adjusted_effect, ci_low = effect$ci_low, ci_high = effect$ci_high,
        robustness_value = effect$robustness_value,
        interpretation = if (identical(s, "causal_inadmissible"))
          "Adjusted association (causal design audit unmet)" else
          sub(" \\(not causal: ", " (", .causal_label_text(effect)),
        stringsAsFactors = FALSE)
    } else {
      data.frame(path = key, status = s, estimand = NA_character_, adjustment_set = NA_character_,
        effect = unname(.associational_effect(association, edges$from[[i]], edges$to[[i]])[["effect"]]),
        ci_low = NA_real_, ci_high = NA_real_, robustness_value = NA_real_, interpretation = interpretation[[s]], stringsAsFactors = FALSE)
    }
  })

  structure(list(table = do.call(rbind, rows), causal_effects = causal_effects,
    temporal_order = temporal_order, status = "routed"), class = "cssem_routing")
}

#' Print a Path Routing Table
#'
#' @param x A `cssem_routing` object.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.cssem_routing <- function(x, ...) {
  cat("CS-SEM Path Routing Table\n")
  cat(sprintf("Temporal order: %s\n\n", if (is.null(x$temporal_order)) "(not declared)" else paste(x$temporal_order, collapse = paste0(" ", .PATH_ARROW, " "))))
  for (i in seq_len(nrow(x$table))) {
    row <- x$table[i, ]
    effect <- if (is.na(row$ci_low)) sprintf("% .3f", row$effect) else sprintf("% .3f [% .3f, % .3f]", row$effect, row$ci_low, row$ci_high)
    detail <- if (row$status %in% c("causal", "causal_weak", "causal_inadmissible") && is.finite(row$robustness_value))
      sprintf("  adjust=%s  RV=%.2f", row$adjustment_set, row$robustness_value) else ""
    cat(sprintf("  %-28s %-16s %s   %s%s\n", row$path, row$status, effect, row$interpretation, detail))
  }
  cat("\nEdges are associational unless routed causal with an adjustment set and temporal order.\n")
  invisible(x)
}

# Unified evidence report: the single causal-aware artifact that composes the
# construct, effect, and causal layers into one profile. It replaces the
# "coefficient table + fit indices" ritual with a structured evidentiary ledger:
# per-construct recovery/distinctiveness, per-edge effect surface with its causal
# status routed in (not hardcoded associational), and a causal-claims section for
# declared direct and interventional-mediation effects. Every row carries a
# plain-language verdict derived from transparent rules over the raw signals; no
# single composite score stands in for a p-value.

# Shadow-gap thresholds follow ideation.md: a theory-minus-shadow gap no lower
# than -0.08 is treated as mild underspecification or better. Missing gaps stay
# neutral because the edge's stability and contribution rules still apply.
.EVIDENCE_GAP_OK <- 0.08

# A smooth edge has no scalar estimate, so its magnitude is read from its
# predictive contribution (CV MSE increase when the edge is dropped) instead.
.edge_verdict <- function(stability, estimate, contribution, gap, status) {
  if (identical(status, "representational")) return("Representational (not an effect)")
  if (!is.finite(stability) || stability < 0.6) return("Weak / unstable")
  negligible <- (is.finite(estimate) && abs(estimate) < 0.05) || (is.finite(contribution) && contribution < 0.01)
  if (negligible) return("Weak / unstable")
  strong <- stability >= 0.85 && (!is.finite(gap) || gap >= -.EVIDENCE_GAP_OK)
  strength <- if (strong) "Robust" else "Moderate"
  # A causal edge whose identification failed is reported as the descriptive
  # effect it is, with the failure named, rather than as a causal pathway.
  if (identical(status, "causal_weak")) return(paste(strength, "descriptive effect (declared causal, weakly identified)"))
  if (identical(status, "causal_inadmissible")) return(paste(strength, "descriptive effect (causal design audit unmet)"))
  kind <- switch(status, causal = "causal pathway", predictive = "predictive effect", "descriptive effect")
  paste(strength, kind)
}

.construct_verdict <- function(stability, redundancy_max, warnings) {
  if (is.finite(stability) && stability < 0.7) return("Unstable")
  if (is.finite(redundancy_max) && redundancy_max >= 0.85) return("Redundancy flag")
  if (is.finite(warnings) && warnings > 0) return("Review warnings")
  "Sound"
}

.causal_verdict <- function(label, identification, robustness, design_audit = NULL) {
  if (!identical(label, "causal_under_assumptions")) {
    if (!is.null(design_audit) && !isTRUE(design_audit$causal_admissible))
      return("Adjusted association (causal design audit unmet)")
    return("Adjusted association (not causal)")
  }
  if (is.finite(identification) && identification < 0.10) return("Weakly identified")
  if (is.finite(robustness) && robustness < 0.10) return("Fragile (low robustness)")
  "Supported under assumptions"
}

# Per-edge effect rows, with causal status merged in from a routing table. A
# routed causal edge reports the routed causal effect (its claimed estimand,
# for example a total-effect contrast) as its estimate, not the structural
# coefficient of the full outcome model, which is a different quantity when the
# adjustment set excludes mediators. The structural coefficient is kept in its
# own column, and `estimate_target` names what `estimate` is on every row.
.evidence_effects <- function(association, routing) {
  ledger <- effect_ledger(association)
  parameters <- parameter_table(association)
  structural <- ifelse(is.finite(ledger$corrected_estimate), ledger$corrected_estimate, ledger$naive_estimate)
  estimate <- structural
  target <- rep("structural coefficient", nrow(ledger))
  key <- .path_key(ledger$predictor, ledger$outcome)
  parameter_key <- if (nrow(parameters)) .path_key(parameters$predictor, parameters$outcome) else character()
  parameter_row <- match(key, parameter_key)
  basis <- if (length(parameter_row) && "estimate_basis" %in% names(parameters))
    as.character(parameters$estimate_basis[parameter_row]) else rep("unavailable", length(key))
  units <- if (length(parameter_row) && "units" %in% names(parameters))
    as.character(parameters$units[parameter_row]) else rep("", length(key))
  basis[is.na(basis)] <- "unavailable"
  units[is.na(units)] <- ""
  status <- rep("associational", nrow(ledger)); robustness <- rep(NA_real_, nrow(ledger)); estimand <- rep(NA_character_, nrow(ledger))
  if (!is.null(routing)) {
    match_row <- match(key, routing$table$path)
    routed <- !is.na(match_row)
    status[routed] <- routing$table$status[match_row[routed]]
    robustness[routed] <- routing$table$robustness_value[match_row[routed]]
    estimand[routed] <- routing$table$estimand[match_row[routed]]
    for (i in which(routed & key %in% names(routing$causal_effects))) {
      effect <- routing$causal_effects[[key[[i]]]]
      estimate[[i]] <- effect$adjusted_effect
      claim <- if (is.null(effect$claim_type)) "causal" else effect$claim_type
      target[[i]] <- sprintf("causal effect: %s / %s", claim, effect$estimand)
    }
  }
  verdict <- vapply(seq_len(nrow(ledger)), function(i)
    .edge_verdict(ledger$selection_frequency[i], estimate[i], ledger$edge_drop_mse_increase[i], ledger$temporal_gap[i], status[i]), character(1))
  data.frame(path = key, shape = ledger$shape, estimate = estimate, estimate_target = target,
    structural_estimate = structural, basis = basis, units = units,
    contribution = ledger$edge_drop_mse_increase, stability = ledger$selection_frequency,
    shadow_gap = ledger$temporal_gap, causal_status = status, estimand = estimand,
    robustness_value = robustness, verdict = verdict, stringsAsFactors = FALSE)
}

.evidence_constructs <- function(fit) {
  ledger <- evidence_ledger(fit)
  ledger$distinctiveness <- 1 - ledger$redundancy_max
  ledger$verdict <- vapply(seq_len(nrow(ledger)), function(i)
    .construct_verdict(ledger$stability[i], ledger$redundancy_max[i], ledger$warnings[i]), character(1))
  ledger[, c("construct", "stability", "held_out_loss", "distinctiveness", "warnings", "verdict")]
}

# One causal-claims row from a causal_effect or causal_indirect_effect.
.causal_claim_row <- function(effect) {
  if (inherits(effect, "causal_indirect_effect")) {
    indirect <- .mediation_reported(effect$summary, isTRUE(effect$disattenuated))
    row <- indirect[indirect$component == "indirect_total", ]
    data.frame(claim = sprintf("%s %s %s", effect$x, .PATH_ARROW, effect$y), type = "indirect (interventional)",
      estimand = effect$estimand, effect = row$reported_effect, ci_low = row$reported_ci_low, ci_high = row$reported_ci_high,
      identification = effect$identification_strength, robustness_value = effect$robustness_value,
      label = effect$label, verdict = .causal_verdict(effect$label, effect$identification_strength, effect$robustness_value,
        effect$design_audit),
      stringsAsFactors = FALSE)
  } else if (inherits(effect, "causal_effect")) {
    data.frame(claim = sprintf("%s %s %s", effect$treatment, .PATH_ARROW, effect$outcome),
      type = if (is.null(effect$claim_type)) "direct" else effect$claim_type,
      estimand = effect$estimand, effect = effect$adjusted_effect, ci_low = effect$ci_low, ci_high = effect$ci_high,
      identification = effect$identification_strength, robustness_value = effect$robustness_value,
      label = effect$label, verdict = .causal_verdict(effect$label, effect$identification_strength, effect$robustness_value,
        effect$design_audit),
      stringsAsFactors = FALSE)
  } else stop("causal claims must be causal_effect or causal_indirect_effect objects.", call. = FALSE)
}

# One row per distinct claim. The same effect often arrives twice -- routed in
# through `routing` and passed explicitly through `causal` -- and listing it
# twice reads as two pieces of evidence. The explicitly passed object wins,
# since it is the one the caller configured (it may carry an interval the
# routed one lacks).
.evidence_causal_claims <- function(routing, causal) {
  claims <- list()
  if (!is.null(routing)) for (effect in routing$causal_effects) claims[[length(claims) + 1L]] <- effect
  for (effect in causal) claims[[length(claims) + 1L]] <- effect
  if (!length(claims)) return(NULL)
  rows <- do.call(rbind, lapply(claims, .causal_claim_row))
  key <- paste(rows$claim, rows$type, rows$estimand, sep = "|")
  rows[!duplicated(key, fromLast = TRUE), , drop = FALSE]
}

#' Assemble the unified CS-SEM evidence report
#'
#' Composes the construct, effect, and causal layers into a single causal-aware
#' evidence profile: a construct section (recovery, distinctiveness, warnings), an
#' effect section (each declared edge's shape, estimate (disattenuated where
#' available), predictive contribution, stability, shadow gap, and routed causal
#' status), and a
#' causal-claims section (declared direct and interventional-mediation effects
#' with identification and robustness). Every row carries a plain-language verdict
#' derived from transparent rules over the raw signals. Unlike the standalone
#' `effect_ledger()`, edge status is routed in from `routing` rather than
#' fixed at associational, so a declared causal edge is reported as such. For a
#' routed causal edge, the surface `estimate` is the routed causal effect (its
#' claimed estimand, such as a total-effect contrast when the adjustment set
#' excludes mediators); `estimate_target` names the quantity on every row, and
#' `structural_estimate` keeps the full outcome model's coefficient.
#'
#' For an association fitted with an active [cssem_constraint()], estimates are
#' the constrained coefficients, predictive contributions and shadow gaps are
#' `NA`, and supplying any causal effect, through `routing` or `causal`, is an
#' error. A causal effect that was itself estimated on a constrained association
#' by an earlier version is also rejected when it carries that association.
#'
#' @param association A `cssem_association` from [associate()].
#' @param fit Optional `fit_states`; adds the construct evidence section.
#' @param routing Optional `cssem_routing` from [route()]; supplies per-edge
#'   causal status and contributes its causal edges to the causal-claims section.
#' @param causal Optional list of [causal_effect()] and/or
#'   [causal_indirect_effect()] objects to add to the causal-claims section.
#' @param unique Optional `cssem_unique_effects` object from [unique_effects()];
#'   adds a unique-effects section with each block's omnibus test and the units
#'   that are Holm-significant at .05.
#' @return An object of class `evidence_report`.
#' @examples
#' # evidence_report(association, fit = fit, routing = routing,
#' #   causal = list(causal_indirect_effect(association, "Trust", "Loyalty", adjust = "Quality")))
#' @export
evidence_report <- function(association, fit = NULL, routing = NULL, causal = list(), unique = NULL) {
  report_call <- match.call()
  if (!inherits(association, "cssem_association")) stop("association must be a cssem_association.", call. = FALSE)
  if (!is.null(unique) && !inherits(unique, "cssem_unique_effects")) stop("unique must be a cssem_unique_effects object.", call. = FALSE)
  if (!is.null(fit) && !inherits(fit, "fit_states")) stop("fit must be a fit_states.", call. = FALSE)
  if (!is.null(routing) && !inherits(routing, "cssem_routing")) stop("routing must be a cssem_routing.", call. = FALSE)
  if (inherits(causal, c("causal_effect", "causal_indirect_effect"))) causal <- list(causal)
  if (length(causal) && !all(vapply(causal, inherits, logical(1), "causal_effect") | vapply(causal, inherits, logical(1), "causal_indirect_effect")))
    stop("causal must be a list of causal_effect or causal_indirect_effect objects.", call. = FALSE)
  # Causal estimates never apply constraints, so none may sit beside a
  # constrained fit, whether computed on another association or saved from a
  # version that still estimated them on a constrained one.
  claims <- c(routing$causal_effects, causal)
  if (length(claims) && (isTRUE(association$constraints$active) ||
      any(vapply(claims, function(effect) isTRUE(effect$association$constraints$active), logical(1)))))
    stop("evidence_report() cannot report causal effects with a constrained association: causal estimates do not apply the constraints. Omit the causal effects and causal routed edges, or use unconstrained associations.", call. = FALSE)

  result <- structure(list(
    constructs = if (!is.null(fit)) .evidence_constructs(fit) else NULL,
    effects = .evidence_effects(association, routing),
    causal_claims = .evidence_causal_claims(routing, causal),
    unique_effects = if (is.null(unique)) NULL else .evidence_unique_effects(unique),
    populations = .evidence_populations(association),
    status = "reported"), class = "evidence_report")
  parents <- list()
  association_provenance <- association$provenance_record
  fit_provenance <- if (is.null(fit)) NULL else fit$provenance_record
  if (inherits(association_provenance, "cssem_provenance"))
    parents$association <- association_provenance
  if (inherits(fit_provenance, "cssem_provenance"))
    parents$fit <- fit_provenance
  for (i in seq_along(causal)) {
    record <- causal[[i]]$provenance_record
    if (inherits(record, "cssem_provenance")) parents[[paste0("causal_", i)]] <- record
  }
  input <- if (!is.null(association_provenance$input)) association_provenance$input else
    if (!is.null(fit_provenance$input)) fit_provenance$input else .cssem_provenance_input_summary()
  result$provenance_record <- .cssem_provenance_record("evidence_report",
    .cssem_provenance_call(report_call, c("association", "fit", "routing", "causal")),
    settings = list(fit_included = !is.null(fit), routing_included = !is.null(routing),
      explicit_causal_claim_n = as.integer(length(causal)),
      explicit_causal_types = unique(vapply(causal, function(effect) class(effect)[[1L]], character(1))),
      routed_causal_claim_n = if (is.null(routing)) 0L else
        as.integer(length(routing$causal_effects))),
    input = input, parent = parents, packages = "stats")
  result
}

#' Print the unified CS-SEM evidence report
#'
#' @param x A `evidence_report` object.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.evidence_report <- function(x, ...) {
  cat("CS-SEM Evidence Report\n")
  cat("======================\n")
  num <- function(v, digits = 3) ifelse(is.finite(v), formatC(v, format = "f", digits = digits), "-")

  if (!is.null(x$constructs)) {
    cat("\nConstructs\n")
    cat(sprintf("  %-14s %-9s %-9s %-14s %-9s %s\n", "construct", "stability", "loss", "distinct.", "warnings", "verdict"))
    for (i in seq_len(nrow(x$constructs))) {
      row <- x$constructs[i, ]
      cat(sprintf("  %-14s %-9s %-9s %-14s %-9d %s\n", row$construct, num(row$stability, 2),
        num(row$held_out_loss, 2), num(row$distinctiveness, 2), as.integer(row$warnings), row$verdict))
    }
    cat("  (loss: held-out item loss, lower is better; distinct.: 1 - max cross-construct correlation)\n")
  }

  cat("\nEffects (surface)\n")
  cat(sprintf("  %-20s %-10s %-9s %-9s %-9s %-15s %s\n", "path", "shape", "estimate", "stability", "shadowgap", "causal status", "verdict"))
  causal_rows <- if ("estimate_target" %in% names(x$effects)) which(x$effects$estimate_target != "structural coefficient") else integer()
  for (i in seq_len(nrow(x$effects))) {
    row <- x$effects[i, ]
    mark <- if (i %in% causal_rows) "*" else ""
    cat(sprintf("  %-20s %-10s %-9s %-9s %-9s %-15s %s\n", row$path, row$shape, paste0(num(row$estimate, 2), mark),
      num(row$stability, 2), num(row$shadow_gap, 2), row$causal_status, row$verdict))
  }
  for (i in causal_rows) {
    row <- x$effects[i, ]
    cat(sprintf("  * %s: %s (structural coefficient %s)\n", row$path, row$estimate_target, num(row$structural_estimate, 2)))
  }
  if (!is.null(x$populations) && nrow(x$populations)) for (i in seq_len(nrow(x$populations)))
    cat(sprintf("  Effects on %s are fitted on respondents with %s (n = %d); conditional on being asked.\n",
      x$populations$outcome[[i]], x$populations$population[[i]], x$populations$n_used[[i]]))

  if (!is.null(x$causal_claims)) {
    cat("\nCausal claims\n")
    cat(sprintf("  %-14s %-36s %-18s %-9s %-6s %s\n", "claim", "type / estimand", "effect", "identif.", "RV", "verdict"))
    for (i in seq_len(nrow(x$causal_claims))) {
      row <- x$causal_claims[i, ]
      effect <- if (is.finite(row$ci_low)) sprintf("%s [%s, %s]", num(row$effect, 2), num(row$ci_low, 2), num(row$ci_high, 2)) else num(row$effect, 2)
      cat(sprintf("  %-14s %-36s %-18s %-9s %-6s %s\n", row$claim, paste(row$type, row$estimand, sep = " / "),
        effect, num(row$identification, 2), num(row$robustness_value, 2), row$verdict))
    }
  }

  if (!is.null(x$unique_effects)) {
    cat("\nUnique effects beyond the construct\n")
    cat(sprintf("  %-26s %-10s %-9s %-9s %s\n", "outcome ~ construct", "omnibus p", "dR2 held", "units p<.05", "verdict"))
    for (i in seq_len(nrow(x$unique_effects))) {
      row <- x$unique_effects[i, ]
      cat(sprintf("  %-26s %-10s %-9s %-9s %s\n", paste(row$outcome, "~", row$construct), num(row$omnibus_p, 3),
        num(row$omnibus_delta_r2, 3), if (nzchar(row$significant_units)) row$significant_units else "-", row$verdict))
    }
    cat("  (per-unit results are estimated one at a time; see unique_effects() for details)\n")
  }

  cat("\nVerdicts summarize the raw signals; they are an evidentiary profile, not a significance test.\n")
  invisible(x)
}

# One row per (outcome, construct) block of a unique_effects() result: the
# omnibus test, the Holm-significant units, and a verdict.
.evidence_unique_effects <- function(unique) {
  df <- as.data.frame(unclass(unique), stringsAsFactors = FALSE)
  if (!nrow(df)) return(NULL)
  blocks <- split(df, list(df$outcome, df$construct), drop = TRUE)
  rows <- lapply(blocks, function(d) {
    omnibus <- d[d$unit == "(omnibus)", , drop = FALSE]
    units <- d[d$unit != "(omnibus)" & d$status == "available", , drop = FALSE]
    significant <- units$unit[is.finite(units$p_holm) & units$p_holm < .05]
    omnibus_p <- if (nrow(omnibus)) omnibus$p_value[[1L]] else NA_real_
    verdict <- if (!nrow(units)) paste0("unavailable: ", d$reason[d$status == "unavailable"][1L]) else
      if (is.finite(omnibus_p) && omnibus_p < .05) "block adds beyond the construct" else
      if (is.finite(omnibus_p)) "no evidence beyond the construct" else "omnibus unavailable"
    data.frame(outcome = d$outcome[[1L]], construct = d$construct[[1L]], level = d$level[[1L]],
      omnibus_p = omnibus_p, omnibus_delta_r2 = if (nrow(omnibus)) omnibus$delta_r2_heldout[[1L]] else NA_real_,
      significant_units = paste(significant, collapse = ", "),
      flagged_units = paste(units$unit[units$multidimensionality_flag %in% TRUE], collapse = ", "),
      verdict = verdict, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL
  out
}

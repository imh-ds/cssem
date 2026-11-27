# Calibration of associate()'s corrected_p through the item-level workflow:
# simulate item responses, fit_states(), then associate() with eiv_bootstrap.
#
# The tested path X2 -> Y has a true latent coefficient of 0 (type I error) or
# .10 / .20 (power). X1 has a true coefficient of .5 and correlates rho with X2.
#
# Main grid: n (150, 400, 800) x item loading (.55, .80) x item type (ordinal,
# continuous) x rho (0, .3, .6) x b2 (0, .10, .20); 2,000 replications per null
# cell, 1,000 per power cell. Null cells are also analysed with the default
# shape search ("auto"). Stress arm: rho = .6, X1 loading .55, X2 and Y .80.
#
# Acceptance rule, fixed before any study result existed (2026-11-27): for each
# null cell of X2, the share of replications with corrected_p < .05 among those
# with a finite p-value passes if it lies in [.025, .075] (Bradley's liberal
# criterion) and is additionally flagged outside [.04, .06]. The point estimate
# decides. The verdict covers the 42 linear-declared null cells; the 36
# shape-search cells are reported separately. Errors and NA p-values are counted;
# stabilized and non-converged replications are never dropped.
#
# Smoke gate, fixed before the smoke run: replications 1-4 of every design must
# all be present, record no error, and project at most 1.5 times the estimated
# measurement-fit time of the full run.
#
# Run from the repository root with cssem installed from the same commit:
#   Rscript tools/validation/path-p-item-calibration.R --mode=check
#   Rscript tools/validation/path-p-item-calibration.R --mode=run --tier=full \
#     --shard=1 --shards=120 --workers=4 --outdir=eiv-p-out
#   Rscript tools/validation/path-p-item-calibration.R --mode=summarise \
#     --tier=full --indir=eiv-p-artifacts --outdir=eiv-p-combined
# The full run is about 480 core-hours; .github/workflows/path-p-calibration.yaml
# shards it. Each replication is written to its own file as soon as it finishes
# and existing files are skipped, so an interrupted run resumes.

suppressMessages(library(cssem))

arguments <- commandArgs(trailingOnly = TRUE)
option <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), arguments, value = TRUE)
  if (length(hit)) sub("^[^=]*=", "", hit[[1L]]) else default
}

ITEMS <- 4L
CUTS <- c(-1.2, -.4, .4, 1.2)
B1 <- .5
RHO <- c(0, .3, .6)
B2 <- c(0, .1, .2)
DRAWS <- 999L
NULL_REPS <- 2000L
POWER_REPS <- 1000L
SMOKE_REPS <- 4L
BAND <- c(.025, .075)
FLAG <- c(.04, .06)
GATE_RATIO <- 1.5
# Distinct streams for data, fold assignment and bootstrap resampling.
SEED <- c(data = 100000000L, fit = 200000000L, assoc = 300000000L)
# Planning estimates in seconds on one desktop core.
FIT_SECONDS <- list(ordinal = c("150" = 5.3, "400" = 10.5, "800" = 21),
  continuous = c("150" = .3, "400" = .65, "800" = 1.15))
ASSOC_SECONDS <- c(linear = .65, auto = 1.6)

unit_seed <- function(stream, design, rep) SEED[[stream]] + design * 100000L + rep

designs <- function() {
  main <- expand.grid(n = c(150L, 400L, 800L), loading_other = c(.55, .80),
    type = c("ordinal", "continuous"), stringsAsFactors = FALSE)
  main$arm <- "main"; main$loading_x1 <- main$loading_other
  stress <- expand.grid(n = c(150L, 400L, 800L), loading_other = .80,
    type = c("ordinal", "continuous"), stringsAsFactors = FALSE)
  stress$arm <- "stress"; stress$loading_x1 <- .55
  columns <- c("arm", "n", "type", "loading_x1", "loading_other")
  out <- rbind(main[columns], stress[columns])
  cbind(design = seq_len(nrow(out)), out)
}

x2_name <- function(rho) sprintf("X2r%d", as.integer(round(rho * 10)))
y_name <- function(b2, rho) ifelse(b2 == 0, "Y0",
  sprintf("Yb%dr%d", as.integer(round(b2 * 10)), as.integer(round(rho * 10))))

# Structural cells analysed for one replication of one design.
unit_cells <- function(design, rep) {
  cells <- if (design$arm == "stress") data.frame(rho = .6, b2 = 0) else
    expand.grid(rho = RHO, b2 = if (rep <= POWER_REPS) B2 else 0)
  cells$x2 <- x2_name(cells$rho)
  cells$y <- y_name(cells$b2, cells$rho)
  cells
}

unit_constructs <- function(cells) unique(c("X1", cells$x2, cells$y))

# All constructs are generated for every replication, so the data do not depend
# on which of them are fitted. Y0 does not depend on rho and is shared.
simulate_unit <- function(design, rep) {
  set.seed(unit_seed("data", design$design, rep))
  n <- design$n
  block <- function(z, name, loading) {
    out <- lapply(seq_len(ITEMS), function(j) {
      eta <- loading * z + sqrt(1 - loading^2) * stats::rnorm(n)
      if (design$type == "ordinal") findInterval(eta, CUTS) + 1L else eta
    })
    names(out) <- paste0(name, "_", seq_len(ITEMS))
    as.data.frame(out)
  }
  x1 <- stats::rnorm(n); u <- stats::rnorm(n)
  latent <- list(X1 = x1); items <- list(X1 = block(x1, "X1", design$loading_x1))
  add <- function(name, z) {
    latent[[name]] <<- z
    items[[name]] <<- block(z, name, design$loading_other)
  }
  for (rho in RHO) add(x2_name(rho), rho * x1 + sqrt(1 - rho^2) * u)
  add("Y0", B1 * x1 + sqrt(1 - B1^2) * stats::rnorm(n))
  for (b2 in B2[B2 != 0]) for (rho in RHO) {
    residual <- 1 - (B1^2 + b2^2 + 2 * B1 * b2 * rho)
    add(y_name(b2, rho), B1 * x1 + b2 * latent[[x2_name(rho)]] + sqrt(residual) * stats::rnorm(n))
  }
  list(latent = latent, items = items)
}

fit_unit <- function(design, rep, sim, constructs) {
  declare <- if (design$type == "ordinal") cssem::ordinal else cssem::continuous
  specs <- lapply(constructs, function(name) declare(paste0(name, "_", seq_len(ITEMS))))
  names(specs) <- constructs
  model <- do.call(specify_measurement, specs)
  data <- do.call(cbind, unname(sim$items[constructs]))
  other <- character()
  seconds <- system.time(fit <- withCallingHandlers(
    fit_states(model, data, seed = unit_seed("fit", design$design, rep), diagnostics = FALSE),
    cssem_nonconvergence = function(w) invokeRestart("muffleWarning"),
    warning = function(w) {
      other <<- c(other, conditionMessage(w)); invokeRestart("muffleWarning")
    }))[["elapsed"]]
  list(fit = fit, seconds = seconds, warnings = other)
}

associate_cell <- function(design, rep, fit, cell, selection) {
  right <- if (selection == "linear") "%s ~ linear(X1) + linear(%s)" else "%s ~ X1 + %s"
  declaration <- specify_structure(stats::as.formula(sprintf(right, cell$y, cell$x2)))
  associate(fit, declaration, eiv_bootstrap = DRAWS,
    seed = unit_seed("assoc", design$design, rep), shadow_scope = "unrestricted")
}

empty_row <- function(design, rep, cell, selection, role) {
  data.frame(design = design$design, arm = design$arm, n = design$n, type = design$type,
    loading_x1 = design$loading_x1, loading_other = design$loading_other, rep = rep,
    selection = selection, rho = cell$rho, b2 = cell$b2, predictor = role,
    true_beta = if (role == "X1") B1 else cell$b2, shape = NA_character_,
    naive_estimate = NA_real_, corrected_estimate = NA_real_,
    latent_standardized_estimate = NA_real_, corrected_ci_low = NA_real_,
    corrected_ci_high = NA_real_, corrected_se = NA_real_, corrected_p = NA_real_,
    predictor_reliability = NA_real_, outcome_reliability = NA_real_,
    empirical_reliability_predictor = NA_real_, empirical_reliability_outcome = NA_real_,
    eiv_applicable = NA, eiv_stable = NA, correction_shrink = NA_real_,
    reliability_floor_applied = NA, ols_p = NA_real_, latent_p = NA_real_,
    converged = NA, error = NA_character_, warnings = NA_character_,
    fit_seconds = NA_real_, fit_constructs = NA_integer_, assoc_seconds = NA_real_,
    stringsAsFactors = FALSE)
}

cell_rows <- function(design, rep, sim, fitted, cell, selection) {
  rows <- lapply(c("X1", "X2"), function(role) empty_row(design, rep, cell, selection, role))
  other <- character()
  result <- tryCatch({
    seconds <- system.time(association <- withCallingHandlers(
      associate_cell(design, rep, fitted$fit, cell, selection),
      warning = function(w) {
        other <<- c(other, conditionMessage(w)); invokeRestart("muffleWarning")
      }))[["elapsed"]]
    scores <- association$scores
    names_used <- c(X1 = "X1", X2 = cell$x2)
    ols <- summary(stats::lm(stats::reformulate(names_used, cell$y), scores))$coefficients
    truth <- as.data.frame(sim$latent[c(names_used, cell$y)])
    oracle <- summary(stats::lm(stats::reformulate(names_used, cell$y), truth))$coefficients
    empirical <- function(name) stats::cor(scores[[name]], sim$latent[[name]][association$row_ids])^2
    converged <- all(vapply(c(names_used, cell$y), function(name) {
      engine <- fitted$fit$measurement_engine[[name]]
      isTRUE(engine$converged) && engine$folds_converged == engine$folds
    }, logical(1)))
    lapply(seq_along(rows), function(i) {
      row <- rows[[i]]; name <- names_used[[i]]
      effect <- association$corrected_effects
      effect <- effect[effect$outcome == cell$y & effect$predictor == name, ]
      metrics <- association$candidate_metrics
      chosen <- metrics$shape[metrics$outcome == cell$y & metrics$predictor == name & metrics$selected]
      row$shape <- if (length(chosen)) chosen[[1L]] else NA_character_
      for (column in c("naive_estimate", "corrected_estimate", "latent_standardized_estimate",
          "corrected_ci_low", "corrected_ci_high", "corrected_se", "corrected_p",
          "predictor_reliability", "outcome_reliability", "correction_shrink"))
        row[[column]] <- as.numeric(effect[[column]])
      row$eiv_applicable <- effect$eiv_applicable
      row$eiv_stable <- effect$eiv_stable
      row$reliability_floor_applied <- effect$reliability_floor_applied
      row$empirical_reliability_predictor <- empirical(name)
      row$empirical_reliability_outcome <- empirical(cell$y)
      row$ols_p <- ols[name, 4L]
      row$latent_p <- oracle[name, 4L]
      row$converged <- converged
      row$assoc_seconds <- seconds
      row
    })
  }, error = function(e) lapply(rows, function(row) { row$error <- conditionMessage(e); row }))
  out <- do.call(rbind, result)
  messages <- unique(c(fitted$warnings, other))
  if (length(messages)) out$warnings <- paste(messages, collapse = " | ")
  out
}

# One replication of one design: one joint measurement fit, then every cell.
run_unit <- function(design, rep) {
  cells <- unit_cells(design, rep)
  constructs <- unit_constructs(cells)
  sim <- simulate_unit(design, rep)
  fitted <- tryCatch(fit_unit(design, rep, sim, constructs), error = function(e) e)
  rows <- list()
  for (i in seq_len(nrow(cells))) {
    cell <- cells[i, ]
    selections <- if (design$arm == "main" && cell$b2 == 0) c("linear", "auto") else "linear"
    for (selection in selections) {
      rows[[length(rows) + 1L]] <- if (inherits(fitted, "error")) {
        failed <- rbind(empty_row(design, rep, cell, selection, "X1"),
          empty_row(design, rep, cell, selection, "X2"))
        failed$error <- paste("fit_states:", conditionMessage(fitted))
        failed
      } else cell_rows(design, rep, sim, fitted, cell, selection)
    }
  }
  rows <- do.call(rbind, rows)
  rows$fit_constructs <- length(constructs)
  if (inherits(fitted, "error")) return(list(rows = rows))
  rows$fit_seconds <- fitted$seconds
  # Raw evidence: enough to rescore a revised p-value rule without refitting.
  list(rows = rows, row_ids = fitted$fit$row_ids,
    scores = as.matrix(fitted$fit$locked_scores),
    posterior_sd = as.matrix(fitted$fit$score_posterior_sd),
    reliability = fitted$fit$reliability, measurement = fitted$fit$measurement_engine)
}

tier_units <- function(tier) {
  reps <- if (tier == "smoke") SMOKE_REPS else NULL_REPS
  table <- designs()
  units <- expand.grid(rep = seq_len(reps), design = table$design)[c("design", "rep")]
  d <- table[units$design, ]
  stress <- d$arm == "stress"
  extended <- !stress & units$rep <= POWER_REPS
  units$constructs <- ifelse(stress, 3L, ifelse(extended, 11L, 5L))
  per_construct <- mapply(function(type, n) FIT_SECONDS[[type]][[as.character(n)]], d$type, d$n)
  units$fit_estimate <- units$constructs * per_construct
  linear <- ifelse(stress, 1L, ifelse(extended, 9L, 3L))
  units$cost <- units$fit_estimate + linear * ASSOC_SECONDS[["linear"]] +
    ifelse(stress, 0L, 3L) * ASSOC_SECONDS[["auto"]]
  units$file <- sprintf("unit_d%02d_r%04d.rds", units$design, units$rep)
  units
}

# Deterministic longest-first assignment to the least loaded shard.
shard_units <- function(units, shard, shards) {
  order_by_cost <- order(-units$cost, units$design, units$rep)
  load <- numeric(shards); assigned <- integer(nrow(units))
  for (i in order_by_cost) {
    target <- which.min(load); assigned[i] <- target; load[target] <- load[target] + units$cost[i]
  }
  mine <- units[assigned == shard, ]
  mine[order(mine$rep, mine$design), ]
}

run_mode <- function() {
  tier <- match.arg(option("tier", "smoke"), c("smoke", "full"))
  shard <- as.integer(option("shard", "1")); shards <- as.integer(option("shards", "1"))
  workers <- as.integer(option("workers", "1")); budget <- as.numeric(option("budget-min", "Inf"))
  limit <- as.integer(option("max-units", "0"))
  outdir <- option("outdir", "eiv-p-out")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  units <- shard_units(tier_units(tier), shard, shards)
  if (limit > 0L) units <- utils::head(units, limit)
  table <- designs()
  writeLines(c(paste("cssem", utils::packageVersion("cssem")), utils::capture.output(utils::sessionInfo())),
    file.path(outdir, sprintf("session_%03d.txt", shard)))
  todo <- which(!file.exists(file.path(outdir, units$file)))
  cat(sprintf("tier=%s shard=%d/%d units=%d to-run=%d workers=%d\n",
    tier, shard, shards, nrow(units), length(todo), workers))
  started <- Sys.time()
  one <- function(i) {
    if (as.numeric(difftime(Sys.time(), started, units = "mins")) > budget) return("skipped")
    unit <- units[i, ]
    result <- run_unit(table[unit$design, ], unit$rep)
    final <- file.path(outdir, unit$file); partial <- paste0(final, ".tmp")
    saveRDS(result, partial); file.rename(partial, final)
    cat(sprintf("done %s fit=%.1fs errors=%d elapsed=%.1fmin\n", unit$file,
      result$rows$fit_seconds[[1L]], sum(!is.na(result$rows$error)),
      as.numeric(difftime(Sys.time(), started, units = "mins"))))
    "done"
  }
  if (workers > 1L && .Platform$OS.type != "windows") {
    invisible(parallel::mclapply(todo, one, mc.cores = workers, mc.preschedule = FALSE))
  } else invisible(lapply(todo, one))
  missing <- sum(!file.exists(file.path(outdir, units$file)))
  cat(sprintf("shard %d finished: %d of %d units missing\n", shard, missing, nrow(units)))
  if (missing) quit(status = 1L)
}

wilson <- function(successes, total, z = stats::qnorm(.975)) {
  if (!total) return(c(NA_real_, NA_real_))
  p <- successes / total; denominator <- 1 + z^2 / total
  centre <- (p + z^2 / (2 * total)) / denominator
  half <- z * sqrt(p * (1 - p) / total + z^2 / (4 * total^2)) / denominator
  c(centre - half, centre + half)
}

mean_or_na <- function(x) { x <- x[!is.na(x)]; if (length(x)) mean(x) else NA_real_ }

summarise_cell <- function(g) {
  ok <- g[is.na(g$error), ]
  tested <- ok[is.finite(ok$corrected_p), ]
  rejected <- tested$corrected_p < .05
  interval <- wilson(sum(rejected), nrow(tested))
  rate <- mean_or_na(rejected)
  is_null <- g$predictor[[1L]] == "X2" && g$b2[[1L]] == 0
  applicable <- ok[ok$eiv_applicable %in% TRUE, ]
  expected <- if (g$arm[[1L]] == "stress" || g$b2[[1L]] == 0) NULL_REPS else POWER_REPS
  data.frame(g[1L, c("arm", "selection", "n", "type", "loading_x1", "loading_other", "rho", "b2", "predictor")],
    reps = nrow(g), reps_expected_full = expected, errors = nrow(g) - nrow(ok),
    na_p = nrow(ok) - nrow(tested), n_p = nrow(tested),
    reject_01 = mean_or_na(tested$corrected_p < .01), reject_05 = rate,
    reject_05_low = interval[[1L]], reject_05_high = interval[[2L]],
    reject_10 = mean_or_na(tested$corrected_p < .10),
    pass = if (is_null) rate >= BAND[[1L]] & rate <= BAND[[2L]] else NA,
    flag = if (is_null) rate < FLAG[[1L]] | rate > FLAG[[2L]] else NA,
    ols_reject_05 = mean_or_na(ok$ols_p < .05), latent_reject_05 = mean_or_na(ok$latent_p < .05),
    share_stabilized = mean_or_na(!applicable$eiv_stable),
    share_reliability_floor = mean_or_na(applicable$reliability_floor_applied),
    share_shrunk = mean_or_na(applicable$correction_shrink < 1 - 1e-6),
    share_not_applicable = mean_or_na(!ok$eiv_applicable),
    share_nonconverged = mean_or_na(!ok$converged),
    n_converged = sum(tested$converged), reject_05_converged = mean_or_na(rejected[tested$converged]),
    n_nonconverged = sum(!tested$converged), reject_05_nonconverged = mean_or_na(rejected[!tested$converged]),
    true_beta = g$true_beta[[1L]],
    latent_standardized_mean = mean_or_na(applicable$latent_standardized_estimate),
    latent_standardized_bias = mean_or_na(applicable$latent_standardized_estimate) - g$true_beta[[1L]],
    corrected_mean = mean_or_na(applicable$corrected_estimate),
    corrected_sd = stats::sd(applicable$corrected_estimate),
    corrected_se_mean = mean_or_na(applicable$corrected_se),
    ci_excludes_zero = mean_or_na(applicable$corrected_ci_low > 0 | applicable$corrected_ci_high < 0),
    reliability_estimated = mean_or_na(ok$predictor_reliability),
    reliability_empirical = mean_or_na(ok$empirical_reliability_predictor),
    outcome_reliability_estimated = mean_or_na(ok$outcome_reliability),
    outcome_reliability_empirical = mean_or_na(ok$empirical_reliability_outcome),
    row.names = NULL, stringsAsFactors = FALSE)
}

markdown_table <- function(x) {
  cell <- function(v) if (is.double(v)) ifelse(is.na(v), "NA", formatC(v, digits = 3, format = "g")) else as.character(v)
  body <- do.call(cbind, lapply(x, cell))
  c(paste0("| ", paste(names(x), collapse = " | "), " |"),
    paste0("|", paste(rep(" --- |", ncol(x)), collapse = "")),
    apply(body, 1L, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}

summarise_mode <- function() {
  tier <- match.arg(option("tier", "smoke"), c("smoke", "full"))
  indir <- option("indir", "eiv-p-artifacts"); outdir <- option("outdir", "eiv-p-combined")
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  units <- tier_units(tier)
  files <- list.files(indir, "^unit_d[0-9]+_r[0-9]+\\.rds$", recursive = TRUE, full.names = TRUE)
  files <- files[!duplicated(basename(files)) & basename(files) %in% units$file]
  if (!length(files)) stop("No unit files found in ", indir, call. = FALSE)
  parts <- lapply(files, function(f) readRDS(f)$rows)
  columns <- names(parts[[1L]])
  rows <- as.data.frame(stats::setNames(lapply(columns, function(column)
    unlist(lapply(parts, `[[`, column), use.names = FALSE)), columns), stringsAsFactors = FALSE)
  rm(parts)
  missing <- setdiff(units$file, basename(files))
  keys <- c("arm", "selection", "n", "type", "loading_x1", "loading_other", "rho", "b2", "predictor")
  groups <- split(rows, interaction(rows[keys], drop = TRUE, lex.order = TRUE))
  cells <- do.call(rbind, lapply(groups, summarise_cell))
  cells <- cells[do.call(order, cells[keys]), ]
  utils::write.csv(cells, file.path(outdir, "cells.csv"), row.names = FALSE)
  nulls <- cells[cells$predictor == "X2" & cells$b2 == 0, ]
  utils::write.csv(nulls, file.path(outdir, "null_cells.csv"), row.names = FALSE)
  saveRDS(rows, file.path(outdir, "rows.rds"))
  writeLines(missing, file.path(outdir, "missing_units.txt"))
  failed <- rows[!is.na(rows$error), c("design", "rep", "selection", "rho", "b2", "predictor", "error")]
  utils::write.csv(failed, file.path(outdir, "errors.csv"), row.names = FALSE)
  warned <- table(rows$warnings[!is.na(rows$warnings) & rows$predictor == "X2"])
  utils::write.csv(as.data.frame(warned), file.path(outdir, "warnings.csv"), row.names = FALSE)

  shown <- c("arm", "n", "type", "loading_x1", "loading_other", "rho", "n_p", "reject_05",
    "reject_05_low", "reject_05_high", "pass", "flag", "ols_reject_05", "share_stabilized",
    "share_nonconverged", "share_not_applicable", "errors")
  report <- c(sprintf("# corrected_p calibration: %s tier", tier), "",
    sprintf("Units present: %d of %d%s. Cells with errors: %d rows.", length(files), nrow(units),
      if (length(missing)) " (**INCOMPLETE**)" else "", nrow(failed)), "",
    if (tier == "smoke") "Smoke results are a pipeline and timing check only; four replications say nothing about calibration." else
      sprintf("Pass band [%g, %g], flag outside [%g, %g], applied to the point estimate.",
        BAND[1L], BAND[2L], FLAG[1L], FLAG[2L]))
  if (tier == "full") for (selection in c("linear", "auto")) {
    part <- nulls[nulls$selection == selection, ]
    report <- c(report, "", sprintf("## Null cells, %s%s: %d of %d pass, %d flagged",
      if (selection == "linear") "linear declared (verdict)" else "shape search (secondary)",
      if (length(missing)) " [INCOMPLETE, not a verdict]" else "",
      sum(part$pass %in% TRUE), nrow(part), sum(part$flag %in% TRUE)), "", markdown_table(part[shown]))
  }
  gate_passed <- TRUE
  if (tier == "smoke") {
    first <- rows[!duplicated(rows[c("design", "rep")]), ]
    per_construct <- merge(first[c("design", "rep", "fit_seconds")], units[c("design", "rep", "fit_estimate")])
    ratio <- tapply(per_construct$fit_seconds / per_construct$fit_estimate, per_construct$design, mean)
    full <- tier_units("full")
    full_ratio <- ratio[as.character(full$design)]
    projected <- sum(full$fit_estimate * full_ratio) / 3600
    estimated <- sum(full$fit_estimate) / 3600
    assoc <- tapply(rows$assoc_seconds[rows$predictor == "X2"], rows$selection[rows$predictor == "X2"], mean, na.rm = TRUE)
    assoc_ratio <- mean(assoc[names(ASSOC_SECONDS)] / ASSOC_SECONDS)
    gate_passed <- !length(missing) && !nrow(failed) && is.finite(projected) && projected / estimated <= GATE_RATIO
    by_design <- cbind(designs()[as.integer(names(ratio)), ], fit_time_ratio = as.numeric(ratio))
    report <- c(report, "", sprintf("## Smoke gate: %s", if (gate_passed) "PASS" else "FAIL"), "",
      sprintf("- Missing units: %d. Error rows: %d.", length(missing), nrow(failed)),
      sprintf("- Projected full-run fit time: %.0f core-hours against %.0f estimated (ratio %.2f, limit %.1f).",
        projected, estimated, projected / estimated, GATE_RATIO),
      sprintf("- associate() mean seconds: linear %.2f, auto %.2f (ratio to estimate %.2f).",
        assoc[["linear"]], assoc[["auto"]], assoc_ratio), "", markdown_table(by_design))
    writeLines(if (gate_passed) "PASS" else "FAIL", file.path(outdir, "gate.txt"))
  }
  writeLines(report, file.path(outdir, "summary.md"))
  cat(report, sep = "\n")
  if (length(missing) || !gate_passed) quit(status = 1L)
}

# Two assumptions of the design, checked on one replication per item type:
# the joint measurement fit leaves a cell's results unchanged, and the cached
# scores reproduce the bootstrap p-values exactly.
check_mode <- function() {
  table <- designs()
  for (type in c("ordinal", "continuous")) {
    design <- table[table$arm == "main" & table$n == 150L & table$type == type &
      table$loading_other == .80, ]
    cells <- unit_cells(design, 1L)
    sim <- simulate_unit(design, 1L)
    joint <- fit_unit(design, 1L, sim, unit_constructs(cells))
    for (selection in c("linear", "auto")) {
      cell <- cells[cells$rho == .3 & cells$b2 == if (selection == "linear") .1 else 0, ]
      separate <- fit_unit(design, 1L, sim, unit_constructs(cell))
      a <- associate_cell(design, 1L, joint$fit, cell, selection)$corrected_effects
      b <- associate_cell(design, 1L, separate$fit, cell, selection)$corrected_effects
      same <- identical(a, b)
      cat(sprintf("%s %s: joint and separate fits identical: %s\n", type, selection, same))
      if (!same) stop("Joint measurement fit changed a cell's corrected effects.", call. = FALSE)
    }
    cell <- cells[cells$rho == .3 & cells$b2 == .1, ]
    original <- associate_cell(design, 1L, joint$fit, cell, "linear")
    rescored <- cssem:::.corrected_effects(joint$fit$locked_scores, cell$y,
      stats::setNames(c("linear", "linear"), c("X1", cell$x2)), original$reliability, DRAWS,
      seed = unit_seed("assoc", design$design, 1L),
      posterior_var = as.data.frame(joint$fit$score_posterior_sd)^2)
    same <- identical(rescored$corrected_p, original$corrected_effects$corrected_p) &&
      identical(rescored$corrected_se, original$corrected_effects$corrected_se)
    cat(sprintf("%s: cached scores reproduce corrected_p and corrected_se: %s\n", type, same))
    if (!same) stop("Cached scores did not reproduce the bootstrap results.", call. = FALSE)
  }
}

switch(match.arg(option("mode", "check"), c("check", "run", "summarise")),
  check = check_mode(), run = run_mode(), summarise = summarise_mode())

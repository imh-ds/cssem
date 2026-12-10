# Combine gated-constructs validation shards (from run-gated-shard.R) into the
# raw CSV, per-cell summaries, comparator tables and the release gate.
#
# Release gate (spec "Validation plan"; decisions 010 and 011 for the Monte
# Carlo bands). For the cssem engine in cells without an unmeasured shared
# cause (rho_u = 0):
#   every path (A_B, B_Use, B_D, and D_E under the gated-predictor scenario):
#     |bias| below GATE_BIAS (.03) against the path's population target, and
#     interval coverage within GATE_COVER_K (2) Monte Carlo standard errors of
#     GATE_COVER_NOMINAL (.95) for the number of replications
#   beta = 0 cells: the rejection rate of B_D within GATE_TYPE1_K (2) Monte
#     Carlo standard errors of GATE_TYPE1_NOMINAL (.05)
#   the sample ledger counts every skipped and nonresponse row, and no row
#     outside the gate gets a score
# Cells with rho_u > 0 are summarized and reported as "not gated": selection
# on the unmeasured cause makes the conditional target differ from beta.
# D's reliability against its eligible-row truth is reported, not gated.
#
# Env:  SIM_INDIR  directory of downloaded artifacts (default "sim-artifacts")
#       SIM_OUTDIR output directory (default "sim-combined")
#       SIM_NSHARDS shard count the workflow ran (for the missing-shard check)

indir  <- Sys.getenv("SIM_INDIR", "sim-artifacts")
outdir <- Sys.getenv("SIM_OUTDIR", "sim-combined")
num_env <- function(key, default) as.numeric(Sys.getenv(key, default))
gate <- list(bias = num_env("GATE_BIAS", ".03"),
  type1_nominal = num_env("GATE_TYPE1_NOMINAL", ".05"), type1_k = num_env("GATE_TYPE1_K", "2"),
  cover_nominal = num_env("GATE_COVER_NOMINAL", ".95"), cover_k = num_env("GATE_COVER_K", "2"))
band <- function(nominal, k, m) nominal + c(-1, 1) * k * sqrt(nominal * (1 - nominal) / m)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
write_tab <- function(x, name) utils::write.csv(x, file.path(outdir, name), row.names = FALSE)
mcse <- function(x) if (length(x) > 1L) stats::sd(x) / sqrt(length(x)) else NA_real_
in_band <- function(x, b) length(x) == 1L && is.finite(x) && x >= b[[1L]] && x <= b[[2L]]

files <- list.files(indir, pattern = "^gated_shard_.*\\.csv$", recursive = TRUE, full.names = TRUE)
if (!length(files)) stop("No gated shard files found in ", indir, call. = FALSE)
raw <- do.call(rbind, lapply(files, utils::read.csv, stringsAsFactors = FALSE))
failures <- unlist(lapply(list.files(indir, pattern = "^failed_.*\\.txt$", recursive = TRUE, full.names = TRUE), readLines))

# A shard whose runner died uploads nothing and writes no failure file, so
# compare the shard files present with the shard count the workflow ran.
expected_shards <- as.integer(Sys.getenv("SIM_NSHARDS", NA))
present_shards <- as.integer(sub("^gated_shard_([0-9]+)\\.csv$", "\\1", basename(files)))
missing_shards <- if (is.na(expected_shards)) integer() else setdiff(seq_len(expected_shards), present_shards)
if (length(missing_shards)) warning(sprintf("Missing shard file(s): %s. Their replications are absent from every cell.",
  paste(missing_shards, collapse = ", ")), call. = FALSE)

key <- c("scenario", "replication", "engine", "metric")
duplicates <- sum(duplicated(raw[key]))
first <- raw$engine == "cssem" & raw$metric == "A_B"
reps_per_cell <- table(unique(raw[c("scenario", "replication")])$scenario)
integrity <- data.frame(rows = nrow(raw), duplicate_keys = duplicates, failed_jobs = length(failures),
  expected_shards = expected_shards, missing_shards = length(missing_shards),
  missing_shard_ids = paste(missing_shards, collapse = ";"),
  min_reps_per_cell = min(reps_per_cell), max_reps_per_cell = max(reps_per_cell),
  commits = paste(unique(stats::na.omit(raw$source_commit)), collapse = ";"),
  cssem_versions = paste(unique(stats::na.omit(raw$package_version)), collapse = ";"),
  cssem_converged = mean(raw$measurement_converged[first] %in% TRUE),
  cssem_unavailable = mean(raw$status[raw$engine == "cssem"] != "success"))
write_tab(integrity, "integrity.csv")
if (duplicates) stop("Duplicate simulation keys found; refusing to summarise.", call. = FALSE)
write_tab(raw, "gated-raw.csv")

cells <- split(raw, list(raw$scenario, raw$engine, raw$metric), drop = TRUE)
summary <- do.call(rbind, lapply(cells, function(d) {
  ok <- d$status == "success" & is.finite(d$estimate)
  est <- d$estimate[ok]; e <- d$error[ok & is.finite(d$error)]
  iv <- ok & is.finite(d$ci_low) & is.finite(d$ci_high) & !is.na(d$covers_target)
  k <- sum(d$covers_target[iv]); m <- sum(iv)
  p <- d$p_value[ok & is.finite(d$p_value)]
  data.frame(scenario = d$scenario[[1L]], engine = d$engine[[1L]], metric = d$metric[[1L]],
    n = d$n[[1L]], beta_true = d$beta_true[[1L]], rho_u = d$rho_u[[1L]], gate_rate = d$gate_rate[[1L]],
    stress = d$stress[[1L]], mean_eligible = mean(d$n_eligible),
    rows = nrow(d), estimates = sum(ok), replications = length(unique(d$replication[ok])),
    mean_n_used = if (any(is.finite(d$n_used[ok]))) mean(d$n_used[ok], na.rm = TRUE) else NA_real_,
    mean_target = if (any(is.finite(d$target))) mean(d$target, na.rm = TRUE) else NA_real_,
    mean_estimate = if (length(est)) mean(est) else NA_real_,
    empirical_sd = if (length(est) > 1L) stats::sd(est) else NA_real_,
    bias = if (length(e)) mean(e) else NA_real_, bias_mcse = mcse(e),
    rmse = if (length(e)) sqrt(mean(e^2)) else NA_real_,
    intervals = m, coverage = if (m) k / m else NA_real_,
    coverage_mcse = if (m) sqrt((k / m) * (1 - k / m) / m) else NA_real_,
    rejection_05 = if (length(p)) mean(p < .05) else NA_real_,
    stringsAsFactors = FALSE)
}))
summary <- summary[order(summary$scenario, summary$engine, summary$metric), ]
write_tab(summary, "gated-summary-by-cell.csv")

paths <- c("A_B", "B_Use", "B_D", "D_E")
cssem <- summary[summary$engine == "cssem", , drop = FALSE]
gate_rows <- do.call(rbind, lapply(split(cssem, cssem$scenario), function(d) {
  path_rows <- d[d$metric %in% paths, , drop = FALSE]
  value <- function(metric, column) { v <- d[[column]][d$metric == metric]; if (length(v)) v[[1L]] else NA_real_ }
  null_cell <- d$beta_true[[1L]] == 0
  gated <- d$rho_u[[1L]] == 0
  checks <- c(
    stats::setNames(abs(path_rows$bias) < gate$bias & is.finite(path_rows$bias), paste0("bias_", path_rows$metric)),
    stats::setNames(vapply(seq_len(nrow(path_rows)), function(i) in_band(path_rows$coverage[[i]],
      band(gate$cover_nominal, gate$cover_k, path_rows$intervals[[i]])), logical(1)), paste0("coverage_", path_rows$metric)),
    if (null_cell) c(type1_B_D = in_band(value("B_D", "rejection_05"),
      band(gate$type1_nominal, gate$type1_k, value("B_D", "replications")))),
    ledger_skipped = isTRUE(value("ledger_skipped", "mean_estimate") == 1),
    ledger_nonresponse = isTRUE(value("ledger_nonresponse", "mean_estimate") == 1),
    scored_outside_gate = isTRUE(value("scored_outside_gate", "mean_estimate") == 0))
  failed <- names(checks)[!checks]
  data.frame(scenario = d$scenario[[1L]], n = d$n[[1L]], beta_true = d$beta_true[[1L]], rho_u = d$rho_u[[1L]],
    gate_rate = d$gate_rate[[1L]], stress = d$stress[[1L]], replications = value("B_D", "replications"),
    bias_B_D = value("B_D", "bias"), coverage_B_D = value("B_D", "coverage"),
    type_i_B_D = if (null_cell) value("B_D", "rejection_05") else NA_real_,
    max_abs_bias = max(abs(path_rows$bias), na.rm = TRUE),
    min_coverage = min(path_rows$coverage, na.rm = TRUE), max_coverage = max(path_rows$coverage, na.rm = TRUE),
    reliability_D_bias = value("reliability_D", "bias"),
    release_gate = if (!gated) "not gated" else if (!length(failed)) "pass" else "fail",
    failed_checks = paste(failed, collapse = ";"), stringsAsFactors = FALSE)
}))
write_tab(gate_rows, "gated-release-gate.csv")

comparators <- summary[summary$metric %in% paths, c("scenario", "engine", "metric", "mean_n_used", "mean_target",
  "mean_estimate", "bias", "coverage", "rejection_05"), drop = FALSE]
write_tab(comparators, "gated-comparators.csv")

cat("\n-- integrity --\n"); print(integrity, row.names = FALSE)
cat("\n-- release gate --\n"); print(gate_rows, row.names = FALSE, digits = 3)
cat("\n-- B_D by engine --\n"); print(comparators[comparators$metric == "B_D", ], row.names = FALSE, digits = 3)
if (length(failures)) writeLines(failures, file.path(outdir, "failed-jobs.txt"))
cat("\nCombined outputs written to", outdir, "\n")

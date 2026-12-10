# Combine multilevel calibration shards (from run-multilevel-shard.R) into the
# raw CSV, per-cell summaries, the total-effect comparison and the release gate.
#
# Release gate, for the cssem engine on each level (within, between):
#   |bias| below GATE_BIAS (.03) against the latent target at that level;
#   interval coverage within GATE_COVER_K (2) Monte Carlo standard errors of
#   GATE_COVER_NOMINAL (.95) for the number of replications (decision 010);
#   in null cells (target 0), a rejection rate within GATE_TYPE1_K (2) Monte
#   Carlo standard errors of GATE_TYPE1_NOMINAL (.05) (decision 011).
# The between level is gated only with at least GATE_MIN_CLUSTERS (60)
# clusters: a regression on fewer cluster means is reported, not gated.
# The "cssem_total" comparator (no centering) is reported against both targets.
#
# Env:  SIM_INDIR  (default "sim-artifacts"), SIM_OUTDIR (default
#       "sim-combined"), SIM_NSHARDS (for the missing-shard check)

indir  <- Sys.getenv("SIM_INDIR", "sim-artifacts")
outdir <- Sys.getenv("SIM_OUTDIR", "sim-combined")
num_env <- function(key, default) as.numeric(Sys.getenv(key, default))
gate <- list(bias = num_env("GATE_BIAS", ".03"), min_clusters = num_env("GATE_MIN_CLUSTERS", "60"),
  type1_nominal = num_env("GATE_TYPE1_NOMINAL", ".05"), type1_k = num_env("GATE_TYPE1_K", "2"),
  cover_nominal = num_env("GATE_COVER_NOMINAL", ".95"), cover_k = num_env("GATE_COVER_K", "2"))
band <- function(nominal, k, m) nominal + c(-1, 1) * k * sqrt(nominal * (1 - nominal) / m)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
write_tab <- function(x, name) utils::write.csv(x, file.path(outdir, name), row.names = FALSE)
mcse <- function(x) if (length(x) > 1L) stats::sd(x) / sqrt(length(x)) else NA_real_
in_band <- function(x, b) length(x) == 1L && is.finite(x) && x >= b[[1L]] && x <= b[[2L]]

files <- list.files(indir, pattern = "^multilevel_shard_.*[.]csv$", recursive = TRUE, full.names = TRUE)
if (!length(files)) stop("No multilevel shard files found in ", indir, call. = FALSE)
raw <- do.call(rbind, lapply(files, utils::read.csv, stringsAsFactors = FALSE))
failures <- unlist(lapply(list.files(indir, pattern = "^failed_.*[.]txt$", recursive = TRUE, full.names = TRUE), readLines))

expected_shards <- as.integer(Sys.getenv("SIM_NSHARDS", NA))
present_shards <- as.integer(gsub("[^0-9]", "", basename(files)))
missing_shards <- if (is.na(expected_shards)) integer() else setdiff(seq_len(expected_shards), present_shards)
if (length(missing_shards)) warning(sprintf("Missing shard file(s): %s. Their replications are absent from every cell.",
  paste(missing_shards, collapse = ", ")), call. = FALSE)

key <- c("scenario", "replication", "engine", "metric")
duplicates <- sum(duplicated(raw[key]))
first <- raw$engine == "cssem" & raw$metric == "within"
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
write_tab(raw, "multilevel-raw.csv")

cells <- split(raw, list(raw$scenario, raw$engine, raw$metric), drop = TRUE)
summary <- do.call(rbind, lapply(cells, function(d) {
  ok <- d$status == "success" & is.finite(d$estimate)
  est <- d$estimate[ok]; e <- d$error[ok & is.finite(d$error)]
  iv <- ok & is.finite(d$ci_low) & is.finite(d$ci_high) & !is.na(d$covers_target)
  k <- sum(d$covers_target[iv]); m <- sum(iv)
  p <- d$p_value[ok & is.finite(d$p_value)]
  data.frame(scenario = d$scenario[[1L]], engine = d$engine[[1L]], metric = d$metric[[1L]],
    clusters = d$clusters[[1L]], size = d$size[[1L]], icc = d$icc[[1L]], cw = d$cw[[1L]], cb = d$cb[[1L]],
    rows = nrow(d), estimates = sum(ok), replications = length(unique(d$replication[ok])),
    mean_target = mean(d$target, na.rm = TRUE), mean_estimate = if (length(est)) mean(est) else NA_real_,
    empirical_sd = if (length(est) > 1L) stats::sd(est) else NA_real_,
    mean_ci_width = if (any(iv)) mean(d$ci_high[iv] - d$ci_low[iv]) else NA_real_,
    bias = if (length(e)) mean(e) else NA_real_, bias_mcse = mcse(e),
    rmse = if (length(e)) sqrt(mean(e^2)) else NA_real_,
    intervals = m, coverage = if (m) k / m else NA_real_,
    coverage_mcse = if (m) sqrt((k / m) * (1 - k / m) / m) else NA_real_,
    rejection_05 = if (length(p)) mean(p < .05) else NA_real_, stringsAsFactors = FALSE)
}))
summary <- summary[order(summary$scenario, summary$engine, summary$metric), ]
write_tab(summary, "multilevel-summary-by-cell.csv")

cssem <- summary[summary$engine == "cssem", , drop = FALSE]
gate_rows <- do.call(rbind, lapply(seq_len(nrow(cssem)), function(i) {
  d <- cssem[i, ]
  null_cell <- d$mean_target == 0
  gated <- d$metric == "within" || d$clusters >= gate$min_clusters
  checks <- c(bias = is.finite(d$bias) && abs(d$bias) < gate$bias,
    coverage = in_band(d$coverage, band(gate$cover_nominal, gate$cover_k, d$intervals)),
    if (null_cell) c(type1 = in_band(d$rejection_05, band(gate$type1_nominal, gate$type1_k, d$estimates))))
  failed <- names(checks)[!checks]
  data.frame(scenario = d$scenario, level = d$metric, clusters = d$clusters, size = d$size, icc = d$icc,
    cw = d$cw, cb = d$cb, replications = d$replications, bias = d$bias, coverage = d$coverage,
    mean_ci_width = d$mean_ci_width, empirical_95_width = 3.92 * d$empirical_sd,
    type_i = if (null_cell) d$rejection_05 else NA_real_,
    release_gate = if (!gated) "not gated" else if (!length(failed)) "pass" else "fail",
    failed_checks = paste(failed, collapse = ";"), stringsAsFactors = FALSE)
}))
write_tab(gate_rows, "multilevel-release-gate.csv")

comparators <- summary[, c("scenario", "engine", "metric", "mean_target", "mean_estimate", "bias", "coverage",
  "rejection_05"), drop = FALSE]
write_tab(comparators, "multilevel-comparators.csv")

cat("\n-- integrity --\n"); print(integrity, row.names = FALSE)
cat("\n-- release gate --\n"); print(gate_rows, row.names = FALSE, digits = 3)
cat("\n-- gate summary --\n"); print(table(gate_rows$level, gate_rows$release_gate))
if (length(failures)) writeLines(failures, file.path(outdir, "failed-jobs.txt"))
cat("\nCombined outputs written to", outdir, "\n")

# Combine higher-order validation shards (from run-higher-order-shard.R) into
# the raw CSV, per-cell metric summaries, and the provisional release gate.
#
# Release gate (spec "Validation plan"; thresholds are PROVISIONAL until the
# owner confirms them): a correctly specified scenario passes when, for the
# joint estimator,
#   max |mean gamma bias| over components  < GATE_GAMMA_BIAS     (default .05)
#   |mean reliability error| for H         < GATE_RELIABILITY    (default .03)
#   beta interval coverage within GATE_COVER_K (2) Monte Carlo standard errors
#     of the nominal GATE_COVER_NOMINAL (.95): .95 +- 2 * sqrt(.95 * .05 / m)
#     for m intervals (owner decision 2026-12-07: a fixed band failed correct
#     cells by chance at 200 replications)
#
# Env:  SIM_INDIR  directory of downloaded artifacts (default "sim-artifacts")
#       SIM_OUTDIR output directory (default "sim-combined")

indir  <- Sys.getenv("SIM_INDIR", "sim-artifacts")
outdir <- Sys.getenv("SIM_OUTDIR", "sim-combined")
num_env <- function(key, default) as.numeric(Sys.getenv(key, default))
gate <- list(gamma_bias = num_env("GATE_GAMMA_BIAS", ".05"), reliability = num_env("GATE_RELIABILITY", ".03"),
  cover_nominal = num_env("GATE_COVER_NOMINAL", ".95"), cover_k = num_env("GATE_COVER_K", "2"))
# Coverage band for m intervals: nominal +- k Monte Carlo standard errors.
cover_band <- function(m) gate$cover_nominal + c(-1, 1) * gate$cover_k *
  sqrt(gate$cover_nominal * (1 - gate$cover_nominal) / m)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
write_tab <- function(x, name) utils::write.csv(x, file.path(outdir, name), row.names = FALSE)
mcse <- function(x) if (length(x) > 1L) stats::sd(x) / sqrt(length(x)) else NA_real_

files <- list.files(indir, pattern = "^higher_order_shard_.*\\.csv$", recursive = TRUE, full.names = TRUE)
if (!length(files)) stop("No higher-order shard files found in ", indir, call. = FALSE)
raw <- do.call(rbind, lapply(files, utils::read.csv, stringsAsFactors = FALSE))
failures <- unlist(lapply(list.files(indir, pattern = "^failed_.*\\.txt$", recursive = TRUE, full.names = TRUE), readLines))

# A shard whose runner died uploads nothing and writes no failure file, so
# compare the shard files present with the shard count the workflow ran.
expected_shards <- as.integer(Sys.getenv("SIM_NSHARDS", NA))
present_shards <- as.integer(sub("^higher_order_shard_([0-9]+)\\.csv$", "\\1", basename(files)))
missing_shards <- if (is.na(expected_shards)) integer() else setdiff(seq_len(expected_shards), present_shards)
if (length(missing_shards)) warning(sprintf("Missing shard file(s): %s. Their replications are absent from every cell.",
  paste(missing_shards, collapse = ", ")), call. = FALSE)

key <- c("scenario", "replication", "engine", "metric")
duplicates <- sum(duplicated(raw[key]))
integrity <- data.frame(rows = nrow(raw), duplicate_keys = duplicates, failed_jobs = length(failures),
  expected_shards = expected_shards, missing_shards = length(missing_shards),
  missing_shard_ids = paste(missing_shards, collapse = ";"),
  min_reps_per_cell = min(table(unique(raw[c("scenario", "replication")])$scenario)),
  max_reps_per_cell = max(table(unique(raw[c("scenario", "replication")])$scenario)),
  commits = paste(unique(stats::na.omit(raw$source_commit)), collapse = ";"),
  cssem_versions = paste(unique(stats::na.omit(raw$package_version)), collapse = ";"),
  cssem_converged = mean(raw$measurement_converged[raw$engine == "cssem_joint" & raw$metric == "beta"] %in% TRUE),
  cssem_boundary = mean(raw$boundary_loading[raw$engine == "cssem_joint" & raw$metric == "beta"] %in% TRUE))
write_tab(integrity, "integrity.csv")
if (duplicates) stop("Duplicate simulation keys found; refusing to summarise.", call. = FALSE)
write_tab(raw, "higher-order-raw.csv")

cells <- split(raw, list(raw$scenario, raw$engine, raw$metric), drop = TRUE)
summary <- do.call(rbind, lapply(cells, function(d) {
  ok <- d$status == "success" & is.finite(d$estimate)
  e <- d$error[ok & is.finite(d$error)]
  iv <- ok & is.finite(d$ci_low) & is.finite(d$ci_high) & !is.na(d$covers_target)
  k <- sum(d$covers_target[iv]); m <- sum(iv)
  pv <- d$p_value[ok & is.finite(d$p_value)]
  data.frame(scenario = d$scenario[[1L]], engine = d$engine[[1L]], metric = d$metric[[1L]],
    n = d$n[[1L]], components = d$components[[1L]], gamma_pattern = d$gamma_pattern[[1L]],
    beta_true = d$beta_true[[1L]], misspecification = d$misspecification[[1L]],
    rows = nrow(d), estimates = sum(ok), mean_target = mean(d$target),
    mean_estimate = if (any(ok)) mean(d$estimate[ok]) else NA_real_,
    bias = if (length(e)) mean(e) else NA_real_, bias_mcse = mcse(e),
    rmse = if (length(e)) sqrt(mean(e^2)) else NA_real_,
    intervals = m, coverage = if (m) k / m else NA_real_,
    coverage_mcse = if (m) sqrt((k / m) * (1 - k / m) / m) else NA_real_,
    rejection_rate_05 = if (length(pv)) mean(pv < .05) else NA_real_,
    stringsAsFactors = FALSE)
}))
summary <- summary[order(summary$scenario, summary$metric, summary$engine), ]
write_tab(summary, "higher-order-summary-by-cell.csv")

joint <- summary[summary$engine == "cssem_joint" & summary$misspecification == "none", , drop = FALSE]
gate_rows <- do.call(rbind, lapply(split(joint, joint$scenario), function(d) {
  gamma_bias <- max(abs(d$bias[grepl("^gamma_", d$metric)]))
  reliability_error <- abs(d$bias[d$metric == "reliability_H"])
  coverage <- d$coverage[d$metric == "beta"]
  band <- cover_band(d$intervals[d$metric == "beta"][1L])
  type_i <- if (d$beta_true[[1L]] == 0) d$rejection_rate_05[d$metric == "beta"] else NA_real_
  pass <- is.finite(gamma_bias) && gamma_bias < gate$gamma_bias &&
    length(reliability_error) && is.finite(reliability_error) && reliability_error < gate$reliability &&
    length(coverage) && is.finite(coverage) && coverage >= band[[1L]] && coverage <= band[[2L]]
  data.frame(scenario = d$scenario[[1L]], n = d$n[[1L]], components = d$components[[1L]],
    gamma_pattern = d$gamma_pattern[[1L]], beta_true = d$beta_true[[1L]],
    max_abs_gamma_bias = gamma_bias, reliability_error = if (length(reliability_error)) reliability_error else NA_real_,
    beta_coverage = if (length(coverage)) coverage else NA_real_,
    coverage_low = band[[1L]], coverage_high = band[[2L]], type_i_error = type_i,
    release_gate = if (pass) "pass" else "fail", gate_thresholds = "provisional", stringsAsFactors = FALSE)
}))
write_tab(gate_rows, "higher-order-release-gate.csv")

flags <- summary[summary$engine == "cssem_joint" & summary$metric == "local_fit_flagged", , drop = FALSE]
write_tab(data.frame(scenario = flags$scenario, misspecification = flags$misspecification,
  flag_rate = flags$mean_estimate), "higher-order-local-fit-flags.csv")

cat("\n-- integrity --\n"); print(integrity, row.names = FALSE)
cat("\n-- release gate (provisional thresholds) --\n"); print(gate_rows, row.names = FALSE, digits = 3)
cat("\n-- local fit flag rate --\n"); print(flags[, c("scenario", "mean_estimate")], row.names = FALSE, digits = 3)
if (length(failures)) writeLines(failures, file.path(outdir, "failed-jobs.txt"))
cat("\nCombined outputs written to", outdir, "\n")

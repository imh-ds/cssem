# Combine unique-effects validation shards (from run-unique-effects-shard.R)
# into the raw CSV, per-cell summaries, familywise and sibling-artifact rates,
# and the provisional release gate.
#
# Release gate (spec "Validation plan"; thresholds are PROVISIONAL until the
# owner confirms them). For the cssem engine:
#   null cells (no unit carries an effect): per-unit type I error at .05 and
#     the omnibus rejection rate within GATE_TYPE1_K (2) Monte Carlo standard
#     errors of GATE_TYPE1_NOMINAL (.05) for the number of replications, about
#     .019-.081 at 200 (owner decision 2026-12-08, as for coverage)
#   component cells: latent interval coverage of the carrier (delta > 0) or of
#     every unit (delta = 0) within GATE_COVER_K (2) Monte Carlo standard
#     errors of GATE_COVER_NOMINAL (.95), for the number of replications
#     (owner decision 2026-12-07)
# Stress scenarios are gated the same way and reported with `stress`, so a
# failing one can be listed as outside the envelope.
#
# Env:  SIM_INDIR  directory of downloaded artifacts (default "sim-artifacts")
#       SIM_OUTDIR output directory (default "sim-combined")

indir  <- Sys.getenv("SIM_INDIR", "sim-artifacts")
outdir <- Sys.getenv("SIM_OUTDIR", "sim-combined")
num_env <- function(key, default) as.numeric(Sys.getenv(key, default))
gate <- list(type1_nominal = num_env("GATE_TYPE1_NOMINAL", ".05"), type1_k = num_env("GATE_TYPE1_K", "2"),
  cover_nominal = num_env("GATE_COVER_NOMINAL", ".95"), cover_k = num_env("GATE_COVER_K", "2"))
type1_band <- function(m) gate$type1_nominal + c(-1, 1) * gate$type1_k *
  sqrt(gate$type1_nominal * (1 - gate$type1_nominal) / m)
cover_band <- function(m) gate$cover_nominal + c(-1, 1) * gate$cover_k *
  sqrt(gate$cover_nominal * (1 - gate$cover_nominal) / m)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
write_tab <- function(x, name) utils::write.csv(x, file.path(outdir, name), row.names = FALSE)
mcse <- function(x) if (length(x) > 1L) stats::sd(x) / sqrt(length(x)) else NA_real_
rate <- function(x) if (length(x)) mean(x) else NA_real_
in_band <- function(x, lo, hi) length(x) == 1L && is.finite(x) && x >= lo && x <= hi

files <- list.files(indir, pattern = "^unique_effects_shard_.*\\.csv$", recursive = TRUE, full.names = TRUE)
if (!length(files)) stop("No unique-effects shard files found in ", indir, call. = FALSE)
raw <- do.call(rbind, lapply(files, utils::read.csv, stringsAsFactors = FALSE))
failures <- unlist(lapply(list.files(indir, pattern = "^failed_.*\\.txt$", recursive = TRUE, full.names = TRUE), readLines))

# A shard whose runner died uploads nothing and writes no failure file, so
# compare the shard files present with the shard count the workflow ran.
expected_shards <- as.integer(Sys.getenv("SIM_NSHARDS", NA))
present_shards <- as.integer(sub("^unique_effects_shard_([0-9]+)\\.csv$", "\\1", basename(files)))
missing_shards <- if (is.na(expected_shards)) integer() else setdiff(seq_len(expected_shards), present_shards)
if (length(missing_shards)) warning(sprintf("Missing shard file(s): %s. Their replications are absent from every cell.",
  paste(missing_shards, collapse = ", ")), call. = FALSE)

key <- c("scenario", "replication", "engine", "unit")
duplicates <- sum(duplicated(raw[key]))
first <- raw$engine == "cssem" & raw$unit == "(omnibus)"
integrity <- data.frame(rows = nrow(raw), duplicate_keys = duplicates, failed_jobs = length(failures),
  expected_shards = expected_shards, missing_shards = length(missing_shards),
  missing_shard_ids = paste(missing_shards, collapse = ";"),
  min_reps_per_cell = min(table(unique(raw[c("scenario", "replication")])$scenario)),
  max_reps_per_cell = max(table(unique(raw[c("scenario", "replication")])$scenario)),
  commits = paste(unique(stats::na.omit(raw$source_commit)), collapse = ";"),
  cssem_versions = paste(unique(stats::na.omit(raw$package_version)), collapse = ";"),
  cssem_converged = mean(raw$measurement_converged[first] %in% TRUE),
  cssem_unavailable = mean(raw$status[raw$engine == "cssem"] != "success"))
write_tab(integrity, "integrity.csv")
if (duplicates) stop("Duplicate simulation keys found; refusing to summarise.", call. = FALSE)
write_tab(raw, "unique-effects-raw.csv")

cells <- split(raw, list(raw$scenario, raw$engine, raw$role), drop = TRUE)
summary <- do.call(rbind, lapply(cells, function(d) {
  ok <- d$status == "success" & (is.finite(d$estimate) | d$role == "omnibus")
  est <- d$estimate[ok & is.finite(d$estimate)]
  e <- d$error[ok & is.finite(d$error)]
  iv <- ok & is.finite(d$ci_low) & is.finite(d$ci_high) & !is.na(d$covers_target)
  k <- sum(d$covers_target[iv]); m <- sum(iv)
  p <- d$p_value[ok & is.finite(d$p_value)]; ph <- d$p_holm[ok & is.finite(d$p_holm)]
  se <- d$se[ok & is.finite(d$se)]
  data.frame(scenario = d$scenario[[1L]], family = d$family[[1L]], engine = d$engine[[1L]], role = d$role[[1L]],
    n = d$n[[1L]], delta = d$delta[[1L]], beta_true = d$beta_true[[1L]], psi = d$psi[[1L]],
    loading_pattern = d$loading_pattern[[1L]], stress = d$stress[[1L]],
    rows = nrow(d), estimates = sum(ok), tests = length(p),
    replications = length(unique(d$replication[ok])),
    mean_target = if (any(is.finite(d$target))) mean(d$target, na.rm = TRUE) else NA_real_,
    mean_estimate = if (length(est)) mean(est) else NA_real_, empirical_sd = if (length(est) > 1L) stats::sd(est) else NA_real_,
    mean_se = if (length(se)) mean(se) else NA_real_,
    bias = if (length(e)) mean(e) else NA_real_, bias_mcse = mcse(e),
    rmse = if (length(e)) sqrt(mean(e^2)) else NA_real_,
    intervals = m, coverage = if (m) k / m else NA_real_,
    coverage_mcse = if (m) sqrt((k / m) * (1 - k / m) / m) else NA_real_,
    rejection_05 = rate(p < .05), rejection_holm_05 = rate(ph < .05),
    negative_rejection_holm_05 = rate(ph < .05 & d$estimate[ok & is.finite(d$p_holm)] < 0),
    mean_delta_r2 = if (any(is.finite(d$delta_r2_heldout[ok]))) mean(d$delta_r2_heldout[ok], na.rm = TRUE) else NA_real_,
    flag_rate = if (any(!is.na(d$multidimensionality_flag[ok]))) mean(as.logical(d$multidimensionality_flag[ok]), na.rm = TRUE) else NA_real_,
    stringsAsFactors = FALSE)
}))
summary <- summary[order(summary$family, summary$scenario, summary$engine, summary$role), ]
write_tab(summary, "unique-effects-summary-by-cell.csv")

# Familywise error: any Holm rejection among the units of a block with no
# specific effect, per replication.
units <- raw[raw$unit != "(omnibus)" & raw$role == "null" & raw$status == "success", , drop = FALSE]
familywise <- if (nrow(units)) do.call(rbind, lapply(split(units, list(units$scenario, units$engine), drop = TRUE), function(d) {
  any_reject <- tapply(d$p_holm < .05, d$replication, any, na.rm = TRUE)
  data.frame(scenario = d$scenario[[1L]], engine = d$engine[[1L]], stress = d$stress[[1L]],
    replications = length(any_reject), familywise_holm_05 = mean(any_reject), stringsAsFactors = FALSE)
})) else data.frame()
write_tab(familywise, "unique-effects-familywise.csv")

# Sibling artifacts: units without an effect of their own in a block that has
# one, rejected with a negative estimate.
siblings <- summary[summary$role == "sibling", c("scenario", "family", "engine", "n", "delta", "mean_estimate",
  "rejection_holm_05", "negative_rejection_holm_05"), drop = FALSE]
write_tab(siblings, "unique-effects-sibling-artifacts.csv")

cssem <- summary[summary$engine == "cssem", , drop = FALSE]
gate_rows <- do.call(rbind, lapply(split(cssem, cssem$scenario), function(d) {
  null_cell <- all(d$role %in% c("null", "omnibus"))
  type1 <- if (null_cell) d$rejection_05[d$role == "null"] else NA_real_
  omnibus <- d$rejection_05[d$role == "omnibus"]
  coverage_role <- if (null_cell) "null" else "carrier"
  coverage <- if (d$family[[1L]] == "component") d$coverage[d$role == coverage_role] else NA_real_
  band <- if (d$family[[1L]] == "component") cover_band(d$replications[d$role == coverage_role][1L]) else c(NA_real_, NA_real_)
  checks <- c(
    if (null_cell) {
      # Units of one replication are correlated, so the Monte Carlo error
      # of a pooled rate is set by the replications, not the pooled tests.
      unit_band <- type1_band(d$replications[d$role == "null"][1L])
      omnibus_band <- type1_band(d$replications[d$role == "omnibus"][1L])
      c(type1 = in_band(type1, unit_band[[1L]], unit_band[[2L]]),
        omnibus = in_band(omnibus, omnibus_band[[1L]], omnibus_band[[2L]]))
    },
    if (d$family[[1L]] == "component") c(coverage = in_band(coverage, band[[1L]], band[[2L]])))
  data.frame(scenario = d$scenario[[1L]], family = d$family[[1L]], stress = d$stress[[1L]], n = d$n[[1L]],
    delta = d$delta[[1L]], beta_true = d$beta_true[[1L]], null_cell = null_cell,
    unit_type_i = if (length(type1)) type1[[1L]] else NA_real_,
    omnibus_rejection = if (length(omnibus)) omnibus[[1L]] else NA_real_,
    carrier_power_holm = if (any(d$role == "carrier")) d$rejection_holm_05[d$role == "carrier"][[1L]] else NA_real_,
    latent_coverage = if (length(coverage)) coverage[[1L]] else NA_real_,
    coverage_low = band[[1L]], coverage_high = band[[2L]],
    release_gate = if (!length(checks)) "not gated" else if (all(checks)) "pass" else "fail",
    gate_thresholds = "provisional", stringsAsFactors = FALSE)
}))
write_tab(gate_rows, "unique-effects-release-gate.csv")

comparators <- summary[summary$role %in% c("null", "carrier"), c("scenario", "engine", "role", "rejection_05",
  "rejection_holm_05", "mean_estimate"), drop = FALSE]
write_tab(comparators, "unique-effects-comparators.csv")

cat("\n-- integrity --\n"); print(integrity, row.names = FALSE)
cat("\n-- release gate (provisional thresholds) --\n"); print(gate_rows, row.names = FALSE, digits = 3)
cat("\n-- familywise (Holm) --\n"); print(familywise, row.names = FALSE, digits = 3)
cat("\n-- sibling artifacts --\n"); print(siblings, row.names = FALSE, digits = 3)
if (length(failures)) writeLines(failures, file.path(outdir, "failed-jobs.txt"))
cat("\nCombined outputs written to", outdir, "\n")

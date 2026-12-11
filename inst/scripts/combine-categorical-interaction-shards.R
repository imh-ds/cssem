# Combine categorical-interaction validation shards into the raw CSV, per-cell
# summaries and the release gate.
#
# Gate for the cssem engine (PROVISIONAL until the owner confirms):
#   no interaction: rejection rate at .05 within two Monte Carlo standard errors
#     of .05 for the number of replications
#   interaction: mean standard error over the standard deviation of the
#     estimates between .9 and 1.1
# The gaussian engine is reported for comparison and not gated.
#
# Env: SIM_INDIR (default "sim-artifacts"), SIM_OUTDIR (default "sim-combined"),
#      SIM_NSHARDS

indir  <- Sys.getenv("SIM_INDIR", "sim-artifacts")
outdir <- Sys.getenv("SIM_OUTDIR", "sim-combined")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
write_tab <- function(x, name) utils::write.csv(x, file.path(outdir, name), row.names = FALSE)

files <- list.files(indir, pattern = "^categorical_interaction_shard_.*\\.csv$", recursive = TRUE,
  full.names = TRUE)
if (!length(files)) stop("No shard files found in ", indir, call. = FALSE)
raw <- do.call(rbind, lapply(files, utils::read.csv, stringsAsFactors = FALSE))
failures <- unlist(lapply(list.files(indir, pattern = "^failed_.*\\.txt$", recursive = TRUE, full.names = TRUE),
  readLines))
if (any(duplicated(raw[c("scenario", "replication", "engine")])))
  stop("Duplicate simulation keys found; refusing to summarise.", call. = FALSE)
write_tab(raw, "categorical-interaction-raw.csv")

expected <- as.integer(Sys.getenv("SIM_NSHARDS", NA))
integrity <- data.frame(rows = nrow(raw), failed_jobs = length(failures), expected_shards = expected,
  shard_files = length(files), commits = paste(unique(stats::na.omit(raw$source_commit)), collapse = ";"),
  converged = mean(raw$measurement_converged %in% TRUE), unavailable = mean(raw$status != "success"))
write_tab(integrity, "integrity.csv")

summary <- do.call(rbind, lapply(split(raw, list(raw$scenario, raw$engine), drop = TRUE), function(d) {
  ok <- d$status == "success" & is.finite(d$estimate) & is.finite(d$se)
  m <- sum(ok); e <- d$estimate[ok]
  rejection <- mean(d$p_value[ok] < .05)
  data.frame(scenario = d$scenario[[1L]], engine = d$engine[[1L]], n = d$n[[1L]], outcome = d$outcome[[1L]],
    interaction = d$interaction[[1L]], gate = d$gate[[1L]], groups = d$groups[[1L]], replications = m,
    mean_n_used = mean(d$n_used[ok]), mean_estimate = mean(e), empirical_sd = stats::sd(e),
    mean_se = mean(d$se[ok]), se_ratio = mean(d$se[ok]) / stats::sd(e),
    ratio_to_latent = if (d$interaction[[1L]] != 0 && d$engine[[1L]] == "cssem") mean(e) / d$interaction[[1L]] else NA_real_,
    rejection_05 = rejection, rejection_mcse = sqrt(rejection * (1 - rejection) / m), stringsAsFactors = FALSE)
}))
summary <- summary[order(summary$engine, summary$scenario), ]
write_tab(summary, "categorical-interaction-summary-by-cell.csv")

gate <- summary[summary$engine == "cssem", c("scenario", "interaction", "replications", "rejection_05",
  "se_ratio", "ratio_to_latent")]
band <- 2 * sqrt(.05 * .95 / gate$replications)
gate$release_gate <- ifelse(ifelse(gate$interaction == 0, abs(gate$rejection_05 - .05) <= band,
  gate$se_ratio >= .9 & gate$se_ratio <= 1.1), "pass", "fail")
write_tab(gate, "categorical-interaction-release-gate.csv")

cat("\n-- integrity --\n"); print(integrity, row.names = FALSE)
cat("\n-- release gate (provisional) --\n"); print(gate, row.names = FALSE, digits = 3)
cat("\n-- all engines --\n"); print(summary, row.names = FALSE, digits = 3)
if (length(failures)) writeLines(failures, file.path(outdir, "failed-jobs.txt"))

# CI shard runner for the multilevel calibration (CSEM-30).
# One matrix job per shard; each writes a CSV that
# combine-multilevel-shards.R concatenates.
#
# Work is sharded by replication. Replication r of manifest cell i uses seed
# base + (i - 1) * 1000 + r, so results do not depend on the shard count.
#
# Configured via environment variables (set by the workflow):
#   SIM_SHARD, SIM_NSHARDS   1-based shard index and total shards
#   SIM_REPS                 replications per cell (default 200)
#   SIM_SEED                 base seed (default 20261209)
#   SIM_TIER                 manifest tier (default "full")
#   SIM_OUTDIR               output directory (default "sim-out")
#   SIM_ITERATIONS, SIM_MAX_ITERATIONS  encoder budget and retry (10, 20)
#   SIM_EIV_BOOTSTRAP        corrected-interval bootstrap resamples (default 200)
#   GITHUB_SHA               source commit, recorded on every row

env <- function(key, default) {
  v <- Sys.getenv(key, unset = NA_character_)
  if (is.na(v) || !nzchar(v)) default else v
}
shard   <- as.integer(env("SIM_SHARD", "1"))
nshards <- as.integer(env("SIM_NSHARDS", "1"))
reps    <- as.integer(env("SIM_REPS", "200"))
seed    <- as.integer(env("SIM_SEED", "20261209"))
tier    <- env("SIM_TIER", "full")
outdir  <- env("SIM_OUTDIR", "sim-out")
iterations     <- as.integer(env("SIM_ITERATIONS", "10"))
max_iterations <- as.integer(env("SIM_MAX_ITERATIONS", "20"))
eiv_bootstrap  <- as.integer(env("SIM_EIV_BOOTSTRAP", "200"))
commit  <- env("GITHUB_SHA", NA_character_)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
if (reps >= 1000L) stop("reps must stay below the 1000-seed spacing between cells.")

suppressPackageStartupMessages(library(cssem))
workers <- if (.Platform$OS.type == "windows") 1L else max(1L, parallel::detectCores())
manifest <- multilevel_manifest(tier)

jobs <- expand.grid(replication = seq_len(reps), cell = seq_len(nrow(manifest)))[, c("cell", "replication")]
jobs <- jobs[(((seq_len(nrow(jobs)) - 1L) %% nshards) + 1L) == shard, , drop = FALSE]
cat("cssem", as.character(utils::packageVersion("cssem")), "| shard", shard, "of", nshards,
  "| jobs =", nrow(jobs), "| reps =", reps, "| workers =", workers, "\n")

run_job <- function(k) {
  job <- jobs[k, ]
  cell_seed <- seed + (job$cell - 1L) * 1000L
  # A one-row manifest with reps = 1 runs at seed s + 1, so s = cell_seed + r - 1.
  out <- tryCatch(suppressWarnings(validate_multilevel(manifest[job$cell, , drop = FALSE], reps = 1L,
      seed = cell_seed + job$replication - 1L, folds = 3L, iterations = iterations,
      max_iterations = max_iterations, eiv_bootstrap = eiv_bootstrap, comparators = TRUE)),
    error = function(e) conditionMessage(e))
  if (is.character(out)) return(list(failure = sprintf("cell=%d:rep=%d:%s",
    job$cell, job$replication, gsub("[\r\n]+", " ", out))))
  out$replication <- job$replication
  out$cell_index <- job$cell
  out$cell_seed <- cell_seed
  list(result = out)
}

results <- if (nrow(jobs)) parallel::mclapply(seq_len(nrow(jobs)), run_job,
  mc.cores = workers, mc.preschedule = FALSE) else list()
crashed <- vapply(results, function(x) !is.list(x), logical(1))
failures <- c(vapply(results[!crashed], function(x) if (is.null(x$failure)) NA_character_ else x$failure, character(1)),
  sprintf("worker crash:%s", vapply(results[crashed], as.character, character(1))))
failures <- failures[!is.na(failures)]

parts <- lapply(Filter(function(x) is.list(x) && !is.null(x$result), results), `[[`, "result")
if (length(parts)) {
  res <- do.call(rbind, parts)
  res$package_version <- as.character(utils::packageVersion("cssem"))
  res$source_commit <- commit
  res$r_version <- paste(R.version$major, R.version$minor, sep = ".")
  utils::write.csv(res, file.path(outdir, sprintf("multilevel_shard_%02d.csv", shard)), row.names = FALSE)
  cat("rows:", nrow(res), "\n")
}
if (length(failures)) {
  writeLines(failures, file.path(outdir, sprintf("failed_%02d.txt", shard)))
  cat("failed jobs:", length(failures), "\n")
}
writeLines(sprintf("shard %d: %d jobs, %d failed", shard, nrow(jobs), length(failures)),
  file.path(outdir, sprintf("shard_%02d.log", shard)))

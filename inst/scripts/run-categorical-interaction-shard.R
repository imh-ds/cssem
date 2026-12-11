# CI shard runner for the categorical-interaction validation (CSEM-34).
# One matrix job per shard. Work is sharded by replication; replication r of
# manifest cell i uses seed base + (i - 1) * 10000 + r, so results do not depend
# on the shard count. The CSV is rewritten after every batch, so a shard that
# runs out of time keeps what it finished.
#
# Env: SIM_SHARD, SIM_NSHARDS, SIM_REPS (default 500), SIM_SEED, SIM_OUTDIR,
#      GITHUB_SHA

env <- function(key, default) {
  v <- Sys.getenv(key, unset = NA_character_)
  if (is.na(v) || !nzchar(v)) default else v
}
shard   <- as.integer(env("SIM_SHARD", "1"))
nshards <- as.integer(env("SIM_NSHARDS", "1"))
reps    <- as.integer(env("SIM_REPS", "500"))
seed    <- as.integer(env("SIM_SEED", "20261210"))
outdir  <- env("SIM_OUTDIR", "sim-out")
commit  <- env("GITHUB_SHA", NA_character_)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
if (reps >= 10000L) stop("reps must stay below the 10000-seed spacing between cells.")

suppressPackageStartupMessages(library(cssem))
workers <- if (.Platform$OS.type == "windows") 1L else max(1L, parallel::detectCores())
manifest <- categorical_interaction_manifest("full")

jobs <- expand.grid(replication = seq_len(reps), cell = seq_len(nrow(manifest)))[, c("cell", "replication")]
jobs <- jobs[(((seq_len(nrow(jobs)) - 1L) %% nshards) + 1L) == shard, , drop = FALSE]
cat("cssem", as.character(utils::packageVersion("cssem")), "| shard", shard, "of", nshards,
  "| jobs =", nrow(jobs), "| reps =", reps, "| workers =", workers, "\n")

run_job <- function(k) {
  job <- jobs[k, ]
  # A one-row manifest with reps = 1 runs at seed s + 1.
  out <- tryCatch(suppressWarnings(validate_categorical_interaction(manifest[job$cell, , drop = FALSE], reps = 1L,
      seed = seed + (job$cell - 1L) * 10000L + job$replication - 1L, iterations = 10L, max_iterations = 20L)),
    error = function(e) conditionMessage(e))
  if (is.character(out)) return(list(failure = sprintf("cell=%d:rep=%d:%s",
    job$cell, job$replication, gsub("[\r\n]+", " ", out))))
  out$replication <- job$replication
  list(result = out)
}

parts <- list(); failures <- character()
batches <- split(seq_len(nrow(jobs)), ceiling(seq_len(nrow(jobs)) / (workers * 5L)))
for (batch in batches) {
  results <- parallel::mclapply(batch, run_job, mc.cores = workers, mc.preschedule = FALSE)
  for (x in results) {
    if (!is.list(x)) failures <- c(failures, paste("worker crash:", as.character(x)))
    else if (!is.null(x$failure)) failures <- c(failures, x$failure)
    else parts[[length(parts) + 1L]] <- x$result
  }
  if (length(parts)) {
    res <- do.call(rbind, parts)
    res$package_version <- as.character(utils::packageVersion("cssem"))
    res$source_commit <- commit
    utils::write.csv(res, file.path(outdir, sprintf("categorical_interaction_shard_%02d.csv", shard)),
      row.names = FALSE)
  }
  cat(sprintf("done %d of %d, failed %d\n", max(batch), nrow(jobs), length(failures)))
}
if (length(failures)) writeLines(failures, file.path(outdir, sprintf("failed_%02d.txt", shard)))

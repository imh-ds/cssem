# CI shard runner for the survey-weight coverage study (CSEM-31, stage 5).
# Work is sharded by replication; replication r of cell i uses seed
# base + (i - 1) * 10000 + r, so results do not depend on the shard count. The
# CSV is rewritten after every batch, so a shard that runs out of time keeps
# what it finished. SIM_MODE = "target" computes population targets instead.
#
# Env: SIM_MODE, SIM_SHARD, SIM_NSHARDS, SIM_REPS (default 1000), SIM_SEED,
#      SIM_TARGET_N, SIM_OUTDIR, GITHUB_SHA

env <- function(key, default) {
  v <- Sys.getenv(key, unset = NA_character_)
  if (is.na(v) || !nzchar(v)) default else v
}
mode    <- env("SIM_MODE", "replications")
shard   <- as.integer(env("SIM_SHARD", "1"))
nshards <- as.integer(env("SIM_NSHARDS", "1"))
reps    <- as.integer(env("SIM_REPS", "1000"))
seed    <- as.integer(env("SIM_SEED", "20261216"))
outdir  <- env("SIM_OUTDIR", "sim-out")
commit  <- env("GITHUB_SHA", NA_character_)
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
if (reps >= 10000L) stop("reps must stay below the 10000-seed spacing between cells.")

suppressPackageStartupMessages(library(cssem))
workers <- if (.Platform$OS.type == "windows") 1L else max(1L, parallel::detectCores())

stamp <- function(x) {
  x$package_version <- as.character(utils::packageVersion("cssem"))
  x$source_commit <- commit
  x
}

if (identical(mode, "target")) {
  target <- cssem:::.swc_target(as.integer(env("SIM_TARGET_N", "25000")), seed - shard)
  utils::write.csv(stamp(target), file.path(outdir, sprintf("survey_weight_target_%02d.csv", shard)),
    row.names = FALSE)
  print(target, row.names = FALSE)
  quit(save = "no")
}

manifest <- cssem:::.swc_manifest()
scales <- cssem:::.swc_scales()
jobs <- expand.grid(replication = seq_len(reps), cell = seq_len(nrow(manifest)))[, c("cell", "replication")]
jobs <- jobs[(((seq_len(nrow(jobs)) - 1L) %% nshards) + 1L) == shard, , drop = FALSE]
cat("cssem", as.character(utils::packageVersion("cssem")), "| shard", shard, "of", nshards,
  "| jobs =", nrow(jobs), "| reps =", reps, "| workers =", workers, "\n")

run_job <- function(k) {
  job <- jobs[k, ]; setting <- manifest[job$cell, ]
  out <- tryCatch(cssem:::.swc_one(list(scenario = setting$scenario, n = setting$n, ratio = setting$ratio,
      replication = job$replication, seed = seed + (job$cell - 1L) * 10000L + job$replication,
      scales = scales, replicates = 499L, permutations = 499L, iterations = 10L, max_iterations = 20L)),
    error = function(e) conditionMessage(e))
  if (is.character(out)) return(list(failure = sprintf("cell=%d:rep=%d:%s",
    job$cell, job$replication, gsub("[\r\n]+", " ", out))))
  list(result = out)
}

parts <- list(); failures <- character()
batches <- split(seq_len(nrow(jobs)), ceiling(seq_len(nrow(jobs)) / workers))
for (batch in batches) {
  results <- parallel::mclapply(batch, run_job, mc.cores = workers, mc.preschedule = FALSE)
  for (x in results) {
    if (!is.list(x)) failures <- c(failures, paste("worker crash:", as.character(x)))
    else if (!is.null(x$failure)) failures <- c(failures, x$failure)
    else parts[[length(parts) + 1L]] <- x$result
  }
  if (length(parts)) utils::write.csv(stamp(do.call(rbind, parts)),
    file.path(outdir, sprintf("survey_weight_shard_%03d.csv", shard)), row.names = FALSE)
  cat(sprintf("done %d of %d, failed %d, %s\n", max(batch), nrow(jobs), length(failures), format(Sys.time())))
}
if (length(failures)) writeLines(failures, file.path(outdir, sprintf("failed_%03d.txt", shard)))

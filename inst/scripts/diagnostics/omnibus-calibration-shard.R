# Diagnostic (CSEM-29): calibration of the unique-effects omnibus row at n = 300.
# Records, for every cssem omnibus test, the wild-bootstrap p-value (the
# shipped reference), the asymptotic chi-square p-value, and an F p-value.
# Null item cells only. Sharded by job; seed-deterministic.
# Env: SIM_SHARD, SIM_NSHARDS, SIM_REPS (default 200), SIM_OUTDIR.
env <- function(k, d) { v <- Sys.getenv(k, ""); if (nzchar(v)) v else d }
shard <- as.integer(env("SIM_SHARD", "1")); nshards <- as.integer(env("SIM_NSHARDS", "1"))
reps <- as.integer(env("SIM_REPS", "200")); outdir <- env("SIM_OUTDIR", "sim-out")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
suppressPackageStartupMessages(library(cssem))
ns <- asNamespace("cssem")
orig <- get(".unique_omnibus", ns)
.rec <- new.env(); .rec$rows <- list()
wrapper <- function(...) {
  o <- orig(...)
  if (!is.null(o)) .rec$rows[[length(.rec$rows) + 1L]] <- data.frame(p_boot = o$p, p_chisq = o$p_asymptotic,
    p_F = stats::pf(o$statistic / o$df, o$df, o$n - o$df - 2L, lower.tail = FALSE), df = o$df, n_used = o$n)
  o
}
utils::assignInNamespace(".unique_omnibus", wrapper, "cssem")
manifest <- unique_effects_manifest("full")
cells <- which(manifest$family == "item" & manifest$n == 300 & manifest$stress == "none" &
  (manifest$psi == 0 | manifest$delta == 0))
jobs <- expand.grid(rep = seq_len(reps), cell = cells)
jobs <- jobs[((seq_len(nrow(jobs)) - 1L) %% nshards) + 1L == shard, , drop = FALSE]
cat("shard", shard, "of", nshards, "| jobs", nrow(jobs), "| cells", length(cells), "\n")
run <- function(k) {
  j <- jobs[k, ]
  .rec$rows <- list()
  ok <- tryCatch({ suppressWarnings(validate_unique_effects(manifest[j$cell, , drop = FALSE], reps = 1L,
    seed = 30261207L + (j$cell - 1L) * 1000L + j$rep, folds = 3L, iterations = 10L, max_iterations = 20L,
    comparators = FALSE)); TRUE }, error = function(e) FALSE)
  if (!ok || !length(.rec$rows)) return(NULL)
  d <- do.call(rbind, .rec$rows)
  cbind(scenario = manifest$scenario[[j$cell]], replication = j$rep, d)
}
out <- parallel::mclapply(seq_len(nrow(jobs)), run, mc.cores = if (.Platform$OS.type == "windows") 1L else max(1L, parallel::detectCores()), mc.preschedule = FALSE)
res <- do.call(rbind, Filter(is.data.frame, out))
utils::write.csv(res, file.path(outdir, sprintf("omnibus_calibration_shard_%02d.csv", shard)), row.names = FALSE)
cat("rows written:", NROW(res), "\n")

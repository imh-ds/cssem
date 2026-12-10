# Diagnostic (CSEM-28): coverage of associate()'s corrected interval (BCa
# shape with at least t * SE width) against the plain percentile interval,
# on simulated scores with known reliability. Seed-deterministic.
# Env: SIM_SHARD, SIM_NSHARDS, SIM_REPS (default 1000), SIM_OUTDIR.
env <- function(k, d) { v <- Sys.getenv(k, ""); if (nzchar(v)) v else d }
shard <- as.integer(env("SIM_SHARD", "1")); nshards <- as.integer(env("SIM_NSHARDS", "1"))
reps <- as.integer(env("SIM_REPS", "1000")); outdir <- env("SIM_OUTDIR", "sim-out")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
suppressPackageStartupMessages(library(cssem))
settings <- expand.grid(n = c(200L, 500L, 1000L), beta = c(0, .3), rel = c(.4, .6, .8))
jobs <- expand.grid(rep = seq_len(reps), s = seq_len(nrow(settings)))
jobs <- jobs[((seq_len(nrow(jobs)) - 1L) %% nshards) + 1L == shard, , drop = FALSE]
cat("shard", shard, "of", nshards, "| jobs", nrow(jobs), "\n")
run <- function(k) {
  j <- jobs[k, ]; st <- settings[j$s, ]; seed <- 50261207L + 10000L * j$s + j$rep
  set.seed(seed)
  n <- st$n; rel <- st$rel; beta <- st$beta
  theta <- stats::rnorm(n); x <- sqrt(rel) * theta + sqrt(1 - rel) * stats::rnorm(n)
  eta <- beta * theta + sqrt(1 - beta^2) * stats::rnorm(n); y <- sqrt(.8) * eta + sqrt(.2) * stats::rnorm(n)
  scores <- data.frame(X = x, Y = y); r <- c(X = rel, Y = .8)
  e <- cssem:::.corrected_effects(scores, "Y", c(X = "linear"), r, 200L, seed)
  boot <- cssem:::.eiv_bootstrap(scores, "Y", "X", r, 200L, seed)
  pct <- stats::quantile(boot[, "X"], c(.025, .975), names = FALSE) * sqrt(rel / .8)
  data.frame(n = n, beta = beta, rel = rel, replication = j$rep,
    est = e$latent_standardized_estimate, low = e$latent_standardized_ci_low, high = e$latent_standardized_ci_high,
    p = e$corrected_p, pct_low = pct[[1L]], pct_high = pct[[2L]])
}
out <- parallel::mclapply(seq_len(nrow(jobs)), run,
  mc.cores = if (.Platform$OS.type == "windows") 1L else max(1L, parallel::detectCores()), mc.preschedule = TRUE)
res <- do.call(rbind, Filter(is.data.frame, out))
utils::write.csv(res, file.path(outdir, sprintf("interval_coverage_shard_%02d.csv", shard)), row.names = FALSE)
cat("rows written:", NROW(res), "\n")

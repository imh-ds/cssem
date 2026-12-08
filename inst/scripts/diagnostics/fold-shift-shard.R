# Diagnostic (CSEM-28): does fold-level encoder error make the higher-order
# beta interval too narrow? For each replication, the cssem corrected interval
# for beta is computed from the fit as is and from scores centered within each
# cross-fitting fold, along with naive OLS p-values with and without fold
# fixed effects and on the true states.
# Env: SIM_SHARD, SIM_NSHARDS, SIM_REPS (default 300), SIM_OUTDIR.
env <- function(k, d) { v <- Sys.getenv(k, ""); if (nzchar(v)) v else d }
shard <- as.integer(env("SIM_SHARD", "1")); nshards <- as.integer(env("SIM_NSHARDS", "1"))
reps <- as.integer(env("SIM_REPS", "300")); outdir <- env("SIM_OUTDIR", "sim-out")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
suppressPackageStartupMessages(library(cssem))
settings <- data.frame(n = c(200L, 200L, 200L, 500L), k = c(4L, 3L, 3L, 4L),
  pattern = c("mixed", "low", "low", "high"), beta = c(0, 0, .3, 0), stringsAsFactors = FALSE)
settings$setting <- sprintf("k%d_%s_n%d_b%.1f", settings$k, settings$pattern, settings$n, settings$beta)
jobs <- expand.grid(rep = seq_len(reps), s = seq_len(nrow(settings)))
jobs <- jobs[((seq_len(nrow(jobs)) - 1L) %% nshards) + 1L == shard, , drop = FALSE]
cat("shard", shard, "of", nshards, "| jobs", nrow(jobs), "\n")
corrected_beta <- function(fit, structure, seed) {
  a <- associate(fit, structure, structural_repeats = 1L, seed = seed, shadow_scope = "temporal",
    eiv_bootstrap = 200L, fixed_shapes = list(Y = c(H = "linear")))
  e <- a$corrected_effects
  c(est = e$latent_standardized_estimate[[1L]], low = e$latent_standardized_ci_low[[1L]],
    high = e$latent_standardized_ci_high[[1L]], rel = e$predictor_reliability[[1L]])
}
run <- function(k) {
  j <- jobs[k, ]; st <- settings[j$s, ]; seed <- 40261207L + 1000L * j$s + j$rep
  tryCatch({
    g <- cssem:::.higher_order_validation_data(st$n, st$k, st$pattern, st$beta, "none", seed, loading = .7, items = 4L)
    fit <- suppressWarnings(cssem:::.validation_fit(g$model, g$data, seed, 3L, 10L, 20L, FALSE))$fit
    s <- fit$locked_scores; f <- factor(fit$folds)
    within <- fit
    within$locked_scores[] <- lapply(s, function(x) x - stats::ave(x, f, FUN = function(v) mean(v, na.rm = TRUE)))
    as_is <- corrected_beta(fit, g$structure, seed)
    centered <- corrected_beta(within, g$structure, seed)
    mh <- tapply(s$H, f, mean); my <- tapply(s$Y, f, mean)
    data.frame(setting = st$setting, replication = j$rep, beta = st$beta,
      p_pool = summary(stats::lm(s$Y ~ s$H))$coefficients[2, 4],
      p_fold = summary(stats::lm(s$Y ~ s$H + f))$coefficients[2, 4],
      p_true = summary(stats::lm(g$truth$y ~ g$truth$eta))$coefficients[2, 4],
      sd_fold_mean_H = stats::sd(mh), sd_fold_mean_Y = stats::sd(my), cor_fold_means = stats::cor(mh, my),
      est = as_is[["est"]], low = as_is[["low"]], high = as_is[["high"]], rel = as_is[["rel"]],
      est_c = centered[["est"]], low_c = centered[["low"]], high_c = centered[["high"]],
      true_rel = stats::cor(s$H, g$truth$eta)^2)
  }, error = function(e) NULL)
}
out <- parallel::mclapply(seq_len(nrow(jobs)), run, mc.cores = if (.Platform$OS.type == "windows") 1L else max(1L, parallel::detectCores()), mc.preschedule = FALSE)
res <- do.call(rbind, Filter(is.data.frame, out))
utils::write.csv(res, file.path(outdir, sprintf("fold_shift_shard_%02d.csv", shard)), row.names = FALSE)
cat("rows written:", NROW(res), "\n")

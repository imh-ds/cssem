# Combine the diagnostic shards (omnibus calibration, fold shift) and print
# summaries. Env: SIM_INDIR, SIM_OUTDIR, SIM_NSHARDS.
indir <- Sys.getenv("SIM_INDIR", "sim-artifacts"); outdir <- Sys.getenv("SIM_OUTDIR", "sim-combined")
expected <- as.integer(Sys.getenv("SIM_NSHARDS", NA))
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
read_all <- function(prefix) {
  files <- list.files(indir, pattern = sprintf("^%s_shard_[0-9]+\\.csv$", prefix), recursive = TRUE, full.names = TRUE)
  if (!length(files)) return(NULL)
  present <- as.integer(sub(sprintf("^%s_shard_([0-9]+)\\.csv$", prefix), "\\1", basename(files)))
  missing <- if (is.na(expected)) integer() else setdiff(seq_len(expected), present)
  cat(sprintf("\n== %s: %d shard files, missing: %s\n", prefix, length(files),
    if (length(missing)) paste(missing, collapse = ",") else "none"))
  if (!length(files)) return(NULL)
  d <- do.call(rbind, lapply(files, utils::read.csv, stringsAsFactors = FALSE))
  utils::write.csv(d, file.path(outdir, sprintf("%s-raw.csv", prefix)), row.names = FALSE)
  d
}
o <- read_all("omnibus_calibration")
if (!is.null(o)) {
  o$group <- ifelse(grepl("_d0\\.00_", o$scenario), "delta=0", "delta>0_psi0")
  s <- aggregate(cbind(boot = p_boot < .05, chisq = p_chisq < .05, F = p_F < .05) ~ group, o, mean)
  s$n <- as.vector(table(o$group)[s$group]); print(s)
  cell <- aggregate(cbind(boot = p_boot < .05, chisq = p_chisq < .05) ~ scenario, o, mean)
  print(cell[order(-cell$boot), ], row.names = FALSE)
  utils::write.csv(cell, file.path(outdir, "omnibus-calibration-by-cell.csv"), row.names = FALSE)
}
ic <- read_all("interval_coverage")
if (!is.null(ic)) {
  ic$cover <- ic$low <= ic$beta & ic$beta <= ic$high
  ic$cover_pct <- ic$pct_low <= ic$beta & ic$beta <= ic$pct_high
  s <- aggregate(cbind(cover, cover_pct, reject = p < .05, width = high - low, width_pct = pct_high - pct_low) ~ n + beta + rel,
    ic, function(x) round(mean(x, na.rm = TRUE), 4))
  s$reps <- as.vector(table(interaction(ic$n, ic$beta, ic$rel, drop = TRUE))[interaction(s$n, s$beta, s$rel, drop = TRUE)])
  print(s, row.names = FALSE)
  utils::write.csv(s, file.path(outdir, "interval-coverage-summary.csv"), row.names = FALSE)
}
f <- read_all("fold_shift")
if (!is.null(f)) {
  f$cover <- f$low <= f$beta & f$beta <= f$high
  f$cover_c <- f$low_c <= f$beta & f$beta <= f$high_c
  s <- aggregate(cbind(cover, cover_c, pool = p_pool < .05, fold = p_fold < .05, true = p_true < .05,
    bias = est - beta, bias_c = est_c - beta, rel_err = rel - true_rel, width = high - low, width_c = high_c - low_c,
    cor_fold_means) ~ setting, f, function(x) round(mean(x, na.rm = TRUE), 4))
  s$n <- as.vector(table(f$setting)[s$setting]); print(s, row.names = FALSE)
  utils::write.csv(s, file.path(outdir, "fold-shift-summary.csv"), row.names = FALSE)
}

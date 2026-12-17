# Combine survey-weight coverage shards into the raw CSV, per-cell summaries and
# the gate. Gates (owner-approved design): coverage .935-.965 pass, .92-.98
# marginal, otherwise fail; rejection under a null .036-.064 pass, .02-.08
# marginal, otherwise fail. The bands assume 1,000 replications, so a partial
# run (a pilot) is reported but not gated.
#
# Env: SIM_INDIR (default "sim-artifacts"), SIM_OUTDIR (default "sim-combined")

indir  <- Sys.getenv("SIM_INDIR", "sim-artifacts")
outdir <- Sys.getenv("SIM_OUTDIR", "sim-combined")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
write_tab <- function(x, name) utils::write.csv(x, file.path(outdir, name), row.names = FALSE)
read_all <- function(pattern) {
  files <- list.files(indir, pattern = pattern, recursive = TRUE, full.names = TRUE)
  if (!length(files)) stop("No files matching ", pattern, " in ", indir, call. = FALSE)
  do.call(rbind, lapply(files, utils::read.csv, stringsAsFactors = FALSE))
}

raw <- read_all("^survey_weight_shard_.*\\.csv$")
targets <- read_all("^survey_weight_target_.*\\.csv$")
failures <- unlist(lapply(list.files(indir, pattern = "^failed_.*\\.txt$", recursive = TRUE, full.names = TRUE),
  readLines))
if (any(duplicated(raw[c("scenario", "replication", "quantity")])))
  stop("Duplicate simulation keys found; refusing to summarise.", call. = FALSE)
write_tab(raw, "survey-weight-raw.csv")

ok_target <- targets[targets$status == "success" & is.finite(targets$estimate), ]
target <- stats::aggregate(estimate ~ quantity, ok_target, mean)
target$target_sd <- stats::aggregate(estimate ~ quantity, ok_target, stats::sd)$estimate
names(target)[2L] <- "target"
# Zero by construction: the null paths, the group split that changes no slope,
# and the split on g for Y ~ M, whose slope does not depend on g. The value the
# large samples gave is kept beside them as a check.
target$sample_mean <- target$target
zero <- target$quantity %in% c("path Y~X", "path Y~W", "path Z~W", "group_g Y~M") |
  grepl("^group_h ", target$quantity)
target$target[zero] <- 0
write_tab(target, "survey-weight-targets.csv")

integrity <- data.frame(rows = nrow(raw), failed_jobs = length(failures),
  unavailable = mean(raw$status != "success"), converged = mean(raw$measurement_converged %in% TRUE),
  mean_seconds = mean(raw$runtime_seconds), commits = paste(unique(stats::na.omit(raw$source_commit)), collapse = ";"))
write_tab(integrity, "integrity.csv")

raw <- merge(raw[raw$status == "success", ], target[c("quantity", "target")], by = "quantity")
summary <- do.call(rbind, lapply(split(raw, list(raw$scenario, raw$quantity), drop = TRUE), function(d) {
  d <- d[is.finite(d$estimate), ]
  interval <- is.finite(d$ci_low) & is.finite(d$ci_high)
  null <- d$target[[1L]] == 0
  reject <- ifelse(is.finite(d$p_value), d$p_value < .05, ifelse(interval, d$ci_low > 0 | d$ci_high < 0, NA))
  data.frame(scenario = d$scenario[[1L]], quantity = d$quantity[[1L]], n = d$n[[1L]], ratio = d$ratio[[1L]],
    replications = nrow(d), target = d$target[[1L]], mean_estimate = mean(d$estimate),
    bias = mean(d$estimate) - d$target[[1L]], empirical_sd = stats::sd(d$estimate),
    se_ratio = mean(d$se) / stats::sd(d$estimate),
    coverage = if (any(interval))
      mean(d$ci_low[interval] <= d$target[interval] & d$ci_high[interval] >= d$target[interval]) else NA_real_,
    rejection = if (any(is.finite(reject))) mean(reject, na.rm = TRUE) else NA_real_,
    null = null, stringsAsFactors = FALSE)
}))
summary <- summary[order(summary$quantity, summary$ratio, summary$n), ]
write_tab(summary, "survey-weight-summary-by-cell.csv")

band <- function(value, pass, marginal) ifelse(!is.finite(value), NA_character_,
  ifelse(value >= pass[1L] & value <= pass[2L], "pass",
    ifelse(value >= marginal[1L] & value <= marginal[2L], "marginal", "fail")))
full <- summary$replications >= 900
summary$coverage_gate <- ifelse(full, band(summary$coverage, c(.935, .965), c(.92, .98)), "not gated")
summary$rejection_gate <- ifelse(!summary$null, NA_character_,
  ifelse(full, band(summary$rejection, c(.036, .064), c(.02, .08)), "not gated"))
gate <- summary[c("scenario", "quantity", "replications", "coverage", "coverage_gate", "rejection",
  "rejection_gate", "bias", "se_ratio")]
gate <- gate[!grepl("^benchmark", gate$quantity), ]
write_tab(gate, "survey-weight-release-gate.csv")

cat("\n-- integrity --\n"); print(integrity, row.names = FALSE)
cat("\n-- targets --\n"); print(target, row.names = FALSE, digits = 3)
cat("\n-- gate --\n"); print(gate, row.names = FALSE, digits = 3)
if (length(failures)) writeLines(failures, file.path(outdir, "failed-jobs.txt"))

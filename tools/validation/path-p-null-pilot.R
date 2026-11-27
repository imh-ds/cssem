# Pilot: type I error of the corrected-path percentile-bootstrap p-value when
# the tested latent coefficient is zero and a correlated predictor has a real
# effect. Scores are simulated directly (classical error, no item model), so this
# does not validate the item-level measurement workflow.
#
# Run from the repository root:
#   Rscript tools/validation/path-p-null-pilot.R
# Takes about four minutes on a multi-core desktop.

library(parallel)

one <- function(r, n, rho, B) {
  set.seed(10000 + r)
  z1 <- rnorm(n); z2 <- .5 * z1 + sqrt(.75) * rnorm(n)
  y <- .5 * z1 + sqrt(.75) * rnorm(n)
  observed <- function(z) sqrt(rho) * z + sqrt(1 - rho) * rnorm(n)
  scores <- data.frame(X1 = observed(z1), X2 = observed(z2), Y = observed(y))
  reliability <- c(X1 = rho, X2 = rho, Y = rho)
  # Posterior variance on the standardized-score scale (see R/fit.R).
  variance <- rep((1 - rho) / rho, n)
  reported <- cssem:::.corrected_effects(scores, "Y", c(X1 = "linear", X2 = "linear"),
    reliability, B, seed = r, posterior_var = data.frame(X1 = variance, X2 = variance))
  tested <- reported[reported$predictor == "X2", ]
  c(corrected = tested$corrected_p,
    uncorrected = summary(lm(Y ~ X1 + X2, scores))$coefficients["X2", 4L],
    stabilized = !tested$eiv_stable)
}

cluster <- makeCluster(max(1L, detectCores() - 2L))
invisible(clusterEvalQ(cluster, library(cssem)))
grid <- expand.grid(n = c(150, 400), rho = c(.6, .8))
replications <- 1000L; draws <- 499L
cat("cssem", format(utils::packageVersion("cssem")), "|", R.version.string, "\n")
for (i in seq_len(nrow(grid))) {
  result <- do.call(rbind, parLapply(cluster, seq_len(replications), one,
    n = grid$n[i], rho = grid$rho[i], B = draws))
  cat(sprintf("n=%d rho=%.1f  reject at .05: corrected_p=%.3f uncorrected=%.3f  stabilized=%.3f\n",
    grid$n[i], grid$rho[i], mean(result[, "corrected"] < .05),
    mean(result[, "uncorrected"] < .05), mean(result[, "stabilized"])))
}
stopCluster(cluster)

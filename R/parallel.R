# Parallel execution of independent jobs.
#
# fit_states() fits every construct once per fold plus once on the full sample.
# Those fits do not depend on each other and the measurement engine draws no
# random numbers, so running them on several processes cannot change a result:
# every job returns its own piece and the caller assembles them in a fixed
# order. workers = 1 runs the same jobs one after another in this process.

.resolve_workers <- function(workers = NULL) {
  if (is.null(workers)) workers <- getOption("cssem.workers", 1L)
  .bootstrap_scalar_integer(workers, "workers")
}

# Runs `fun(job, ...)` for every element of `jobs` and returns the results in
# the order of `jobs`. Each job may carry `cost` (larger starts first, so the
# long jobs do not end up last) and `label` (used for progress messages).
.run_jobs <- function(jobs, fun, ..., workers = 1L, progress = FALSE, what = "jobs") {
  total <- length(jobs)
  if (!total) return(list())
  workers <- min(workers, total)
  start <- order(-vapply(jobs, function(j) if (is.null(j$cost)) 0 else j$cost, numeric(1)),
    seq_len(total))
  results <- vector("list", total)
  if (workers == 1L) {
    for (i in seq_along(start)) {
      results[[start[[i]]]] <- fun(jobs[[start[[i]]]], ...)
      if (isTRUE(progress)) message(sprintf("%s: %d/%d done (%s)", what, i, total, jobs[[start[[i]]]]$label))
    }
    return(results)
  }
  if (!requireNamespace("cssem", quietly = TRUE))
    stop("workers > 1 requires the installed cssem package.", call. = FALSE)
  if (isTRUE(progress)) message(sprintf("%s: %d jobs on %d workers", what, total, workers))
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterEvalQ(cl, {
    if (!requireNamespace("cssem", quietly = TRUE))
      stop("workers > 1 requires the installed cssem package.")
    NULL
  })
  # Chunks keep the workers busy while giving a progress message between them.
  chunk <- max(workers * 2L, 1L)
  done <- 0L
  for (from in seq(1L, total, by = chunk)) {
    ids <- start[from:min(total, from + chunk - 1L)]
    out <- parallel::parLapplyLB(cl, jobs[ids], function(job, task, dots)
      cssem:::.capture_job(task, job, dots), task = fun, dots = list(...))
    for (j in seq_along(ids)) {
      got <- out[[j]]
      for (w in got$warnings) warning(w, call. = FALSE)
      if (!is.null(got$error)) stop(got$error, call. = FALSE)
      results[[ids[[j]]]] <- got$value
    }
    done <- done + length(ids)
    if (isTRUE(progress)) message(sprintf("%s: %d/%d done", what, done, total))
  }
  results
}

# Runs on a worker. Errors and warnings come back as their own messages, so the
# caller reports what the sequential path would have reported rather than a
# cluster error.
.capture_job <- function(fun, job, dots) {
  caught <- character()
  value <- tryCatch(
    withCallingHandlers(do.call(fun, c(list(job), dots)),
      warning = function(w) {
        caught <<- c(caught, conditionMessage(w)); invokeRestart("muffleWarning")
      }),
    error = function(e) structure(list(message = conditionMessage(e)), class = "cssem_job_error"))
  if (inherits(value, "cssem_job_error")) return(list(error = value$message, warnings = caught))
  list(value = value, warnings = caught)
}

# One measurement job: the encoder for one construct on one training fold
# (`k` > 0), or on the full sample (`k` == 0). Returns only what fit_states()
# assembles, so a worker sends back scores and posteriors rather than data.
.measurement_job <- function(job, iterations, tolerance, quadrature) {
  spec <- job$spec; x <- job$x; k <- job$k; fold <- job$fold; weights <- job$weights
  if (k == 0L) {
    enc <- .fit_encoder(x, spec, iterations, tolerance = tolerance, nodes = quadrature,
      weights = weights)
    return(list(construct = job$construct, k = 0L, encoder = enc,
      full_score = .predict_encoder(enc, x)))
  }
  category_levels <- Map(function(x, scale, key) .prepare_item(x, scale, key)$levels,
    x, spec$scales, spec$keys)
  train <- x[fold != k, , drop = FALSE]; test <- x[fold == k, , drop = FALSE]
  enc <- .fit_encoder(train, spec, iterations, category_levels, tolerance, quadrature,
    weights = if (is.null(weights)) NULL else weights[fold != k])
  posterior <- .encoder_posterior(enc, test)
  out <- list(construct = job$construct, k = k, converged = isTRUE(enc$converged),
    nodes = enc$nodes, posterior = posterior, item_metrics = .item_metrics(enc, test))
  if (is.null(posterior)) {
    out$score <- .predict_encoder(enc, test)
  } else {
    moments <- .posterior_moments(posterior, enc$nodes)
    out$score <- moments$mean; out$variance <- moments$variance
  }
  out
}

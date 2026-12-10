.bridge.sampler.normal <- function(
  samples_4_fit, # matrix with already transformed samples for fitting the
  # proposal (rows are samples), colnames are "trans_x" where
  # x is the parameter name
  samples_4_iter, # matrix with already transformed samples for the
  # iterative scheme (rows are samples), colnames are "trans_x"
  # where x is the parameter name
  neff, # effective sample size of samples_4_iter (i.e., already transformed samples), scalar
  log_posterior,
  ...,
  data,
  lb,
  ub,
  transTypes, # types of transformations (unbounded/lower/upperbounded) for the different parameters (named character vector)
  param_types, # Sample space for transformations (real, circular, simplex)
  cores,
  repetitions,
  packages,
  varlist,
  envir,
  rcppFile,
  maxiter,
  silent,
  verbose,
  use_ess,
  r0,
  tol1,
  tol2
) {
  if (is.null(neff)) {
    neff <- nrow(samples_4_iter)
  }

  n_post <- nrow(samples_4_iter)

  # get mean & covariance matrix and generate samples from proposal
  m <- apply(samples_4_fit, 2, mean)
  V <- .bridge_proposal_cov(samples_4_fit, log_posterior)

  # sample from multivariate normal distribution and evaluate for posterior samples and generated samples
  q12 <- dmvnorm(samples_4_iter, mean = m, sigma = V, log = TRUE)
  gen_samples <- vector(mode = "list", length = repetitions)
  q22 <- vector(mode = "list", length = repetitions)
  for (i in seq_len(repetitions)) {
    gen_samples[[i]] <- rmvnorm(n_post, mean = m, sigma = V)
    colnames(gen_samples[[i]]) <- colnames(samples_4_iter)
    q22[[i]] <- dmvnorm(gen_samples[[i]], mean = m, sigma = V, log = TRUE)
  }

  evaluator <- .bridge_evaluator(
    log_posterior = log_posterior, ..., data = data, lb = lb, ub = ub, transTypes = transTypes,
    param_types = param_types, cores = cores, packages = packages,
    varlist = varlist, envir = envir, rcppFile = rcppFile
  )
  on.exit(evaluator$close(), add = TRUE)
  q11 <- evaluator$evaluate(samples_4_iter, fit = samples_4_fit)
  q21 <- lapply(gen_samples, evaluator$evaluate)

  if (verbose) {
    print(
      "summary(q12): (log_dens of proposal (i.e., with dmvnorm) for posterior samples)"
    )
    print(summary(q12))
    print(
      "summary(q22): (log_dens of proposal (i.e., with dmvnorm) for generated samples)"
    )
    print(lapply(q22, summary))
    print(
      "summary(q11): (log_dens of posterior (i.e., with log_posterior) for posterior samples)"
    )
    print(summary(q11))
    print(
      "summary(q21): (log_dens of posterior (i.e., with log_posterior) for generated samples)"
    )
    print(lapply(q21, summary))
    .PROPOSALS <- vector("list", repetitions)
    # for (i in seq_len(repetitions)) {
    #   .PROPOSALS[[i]] <- .invTransform2Real(gen_samples[[i]], lb, ub, param_types)
    # }
    # assign(".PROPOSALS", .PROPOSALS, pos = .GlobalEnv)
    # message("All proposal samples written to .GlobalEnv as .PROPOSALS")
  }
  if (any(is.infinite(q11))) {
    warning(
      sum(is.infinite(q11)),
      " of the ",
      length(q11),
      " log_prob() evaluations on the posterior draws produced -Inf/Inf.",
      call. = FALSE
    )
  }
  for (i in seq_len(repetitions)) {
    if (any(is.infinite(q21[[i]]))) {
      warning(
        sum(is.infinite(q21[[i]])),
        " of the ",
        length(q21[[i]]),
        " log_prob() evaluations on the proposal draws produced -Inf/Inf.",
        call. = FALSE
      )
    }
  }
  if (any(is.na(q11))) {
    warning(
      sum(is.na(q11)),
      " evaluation(s) of log_prob() on the posterior draws produced NA and have been replaced by -Inf.",
      call. = FALSE
    )
    q11[is.na(q11)] <- -Inf
  }
  for (i in seq_len(repetitions)) {
    if (all(is.na(q21[[i]]))) {
      stop(
        "Evaluations of log_prob() on all proposal draws produced NA.\n",
        "E.g., rounded to 3 digits (use verbose = TRUE for all proposal samples):\n",
        deparse(
          round(
            .invTransform2Real(gen_samples[[i]], lb, ub, param_types)[1, ],
            3
          ),
          width.cutoff = 500L
        ),
        call. = FALSE
      )
    }
    if (any(is.na(q21[[i]]))) {
      warning(
        sum(is.na(q21[[i]])),
        " evaluation(s) of log_prob() on the proposal draws produced NA and have been replaced by -Inf.",
        call. = FALSE
      )
      q21[[i]][is.na(q21[[i]])] <- -Inf
    }
  }
  logml <- numeric(repetitions)
  niter <- numeric(repetitions)
  mcse_logmls <- numeric(repetitions)
  # run iterative updating scheme to compute log of marginal likelihood
  for (i in seq_len(repetitions)) {
    tmp <- .run.iterative.scheme(
      q11 = q11,
      q12 = q12,
      q21 = q21[[i]],
      q22 = q22[[i]],
      r0 = r0,
      tol = tol1,
      L = NULL,
      method = "normal",
      maxiter = maxiter,
      silent = silent,
      use_ess = use_ess,
      criterion = "r",
      neff = neff
    )
    if (is.na(tmp$logml) & !is.null(tmp$r_vals)) {
      warning(
        "logml could not be estimated within maxiter, rerunning with adjusted starting value. \nEstimate might be more variable than usual.",
        call. = FALSE
      )
      lr <- length(tmp$r_vals)
      # use geometric mean as starting value
      r0_2 <- sqrt(tmp$r_vals[[lr - 1]] * tmp$r_vals[[lr]])
      tmp <- .run.iterative.scheme(
        q11 = q11,
        q12 = q12,
        q21 = q21[[i]],
        q22 = q22[[i]],
        r0 = r0_2,
        tol = tol2,
        L = NULL,
        method = "normal",
        maxiter = maxiter,
        silent = silent,
        use_ess = use_ess,
        criterion = "logml",
        neff = neff
      )
      tmp$niter <- maxiter + tmp$niter
    }

    logml[i] <- tmp$logml
    mcse_logmls[i] <- tmp$mcse_logml
    niter[i] <- tmp$niter
    if (niter[i] == maxiter) {
      warning(
        "logml could not be estimated within maxiter, returning NA.",
        call. = FALSE
      )
    }
  }

  if (repetitions == 1) {
    out <- list(
      logml = logml,
      niter = niter,
      method = "normal",
      q11 = q11,
      q12 = q12,
      q21 = q21[[1]],
      q22 = q22[[1]],
      mcse_logml = mcse_logmls
    )
    class(out) <- "bridge"
  } else if (repetitions > 1) {
    out <- list(
      logml = logml,
      niter = niter,
      method = "normal",
      repetitions = repetitions,
      mcse_logml = mcse_logmls
    )
    class(out) <- "bridge_list"
  }

  return(out)
}

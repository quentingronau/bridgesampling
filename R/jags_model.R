.jags_stop <- function(...) {
  stop(structure(list(message = paste0(...), call = NULL),
                 class = c("bridge_jags_error", "error", "condition")))
}

.jags_session <- new.env(parent = emptyenv())

# The closure carries the graph recipe across fork, serialization and PSOCK.
# Only the process that built a pointer may use it. A deserialized copy of
# the session environment is distinguishable even within the same process.
.jags_scorer <- function(spec, path, plan, dll, covers = NULL) {
  force(spec)
  force(path)
  force(covers)
  nodes <- plan$nodes
  ptr <- plan$ptr
  routine <- dll$score
  session <- .jags_session
  pid <- Sys.getpid()
  key <- tempfile("bridgesampling-jags-plan-")
  rm(plan, dll)
  function(x) {
    if (!identical(pid, Sys.getpid()) || !identical(session, .jags_session)) {
      local_dll <- .jags_dll(path)
      # parRapply can deserialize the same closure repeatedly on one worker.
      # Keep its most recent graph for the next chunk or repetition.
      cache <- .jags_runtime$worker_plan
      if (!identical(cache$key, key) || !identical(cache$pid, Sys.getpid())) {
        copy <- .jags_private_model(spec)
        local_plan <- .Call(local_dll$plan, copy$ptr())
        layout <- function(nodes) lapply(nodes, function(s) {
          s[c("dist", "dim", "labels", "observed", "discrete", "full_rank")]
        })
        if (!identical(layout(nodes), layout(local_plan$nodes))) {
          .jags_stop("The rebuilt JAGS model has different stochastic coordinates.")
        }
        cache <- list(key = key, pid = Sys.getpid(), ptr = local_plan$ptr)
        .jags_runtime$worker_plan <- cache
      }
      ptr <<- cache$ptr
      routine <<- local_dll$score
      pid <<- Sys.getpid()
      session <<- .jags_session
    }
    .Call(routine, ptr, as.double(x), covers)
  }
}

.jags_prepare <- function(model) {
  spec <- .jags_model_spec(model)
  dll <- .jags_dll()
  private <- .jags_private_model(spec)
  plan <- .Call(dll$plan, private$ptr())
  # Include providers for live stochastic nodes and for names in the model
  # text. The latter covers functions folded to constants by the compiler.
  # Preserve module load order for overlapping registrations.
  if (isTRUE(plan$modules_complete)) {
    code <- gsub("(?s:/\\*.*?\\*/)|#[^\n]*", " ", paste(spec$code, collapse = "\n"), perl = TRUE)
    mentioned <- vapply(plan$module_symbols, function(symbols) {
      any(vapply(symbols, grepl, logical(1), x = code, fixed = TRUE))
    }, logical(1))
    rng <- sub("::.*", "", spec$state[[".RNG.name"]])
    required <- c(plan$modules, names(mentioned)[mentioned], rng)
    spec$modules <- spec$modules[spec$modules %in% required]
  }
  list(spec = spec, dll = dll, plan = plan)
}

#' Evaluate a compiled JAGS model at specified parameter values
#'
#' Prepare a private copy of a fitted model and return a function that computes
#' the joint log density of the observed stochastic nodes and their stochastic
#' ancestors. Each stochastic factor contributes its full JAGS log density.
#' Descendants used only for posterior prediction integrate to one under their
#' proper conditional distributions. The original chains can continue sampling.
#'
#' @param model A model of class \code{jags} from \code{rjags::jags.model()}.
#' @return A function of one named numeric vector, on the natural JAGS scale.
#' Its \code{"parameters"} attribute lists the required cell names, including
#' both triangles of a stochastic symmetric matrix. Its \code{"nodes"} attribute
#' describes their grouping, aliases, dimensions, and observed cells. Call the
#' function with \code{numeric()} when there are no free cells.
#' The \code{"observations"} and \code{"excluded"} attributes identify the
#' observed factors and stochastic nodes pruned from the graph. The
#' \code{"modules"} attribute lists the modules requested on reconstruction.
#' @details The optional backend uses JAGS 5 and rjags 5-5 or later. Unless
#' the package distributor includes a matching prebuilt adapter, the first
#' call in each R session compiles it with the local R C++ toolchain. The density
#' is with respect to the model's native measure. User-specified adjustments for
#' likelihood tricks, weights or changes of coordinates are the caller's
#' responsibility. Marginal likelihoods require proper, fully normalized factors.
#' @seealso \link{bridge_sampler.jags}
#' @export
jags_log_posterior <- function(model) {
  backend <- .jags_prepare(model)
  nodes <- backend$plan$nodes
  cells <- as.character(unlist(lapply(nodes, function(n) n$labels[!n$observed]),
                               use.names = FALSE))
  eval_raw <- .jags_scorer(backend$spec, backend$dll$path, backend$plan, backend$dll)
  score <- .jags_named_scorer(cells, eval_raw)
  attr(score, "parameters") <- cells
  attr(score, "nodes") <- nodes
  attr(score, "observations") <- backend$plan$observations
  attr(score, "excluded") <- backend$plan$excluded
  attr(score, "modules") <- backend$spec$modules
  score
}

.jags_named_scorer <- function(cells, eval_raw) {
  force(cells)
  force(eval_raw)
  function(x, data = NULL) {
    if (!is.numeric(x) || !is.null(dim(x)) || length(x) != length(cells) ||
        anyDuplicated(names(x)) || !setequal(names(x), cells) || any(!is.finite(x))) {
      .jags_stop("Supply one finite value for each named JAGS cell: ",
                 paste(cells, collapse = ", "), ".")
    }
    eval_raw(x[cells])
  }
}

#' Bridge sampling with a fitted JAGS model
#'
#' Evaluate the fitted JAGS graph at posterior and proposal draws. The model
#' supplies its priors, deterministic calculations, and likelihood, including
#' distributions implemented by loaded JAGS modules.
#'
#' @param samples A fitted \code{rjags::jags.model()} object.
#' @param draws A named-column matrix, \code{mcmc}, or \code{mcmc.list} of
#' posterior draws. Supply the monitored primitive coordinates needed by
#' \code{bridge_model}, or a direct alias for each. Additional monitors may be
#' present. A finite discrete state summed out exactly needs no draws.
#' @param bridge_model The compiled model to evaluate. An explicitly supplied
#' alternative asserts that these draws have its posterior distribution and the
#' same evidence. For example, an equivalent model can integrate out Gaussian
#' random effects exactly and use only draws of the remaining parameters.
#' @param discrete Optional named list of contiguous integer vectors covering
#' the complete support of individual discrete cells. Fixed finite scalar
#' supports are inferred. Fixed-size multinomial counts are summed over the
#' allocations with their declared total. Parent-dependent supports require an explicit cover,
#' checked at the proposed parent values. Infinite supports require an
#' analytically marginalized model or a different evaluator.
#' @param max_states Maximum number of joint discrete configurations to sum
#' over per evaluation. Increasing this limit increases the cost per draw.
#' @param transform Optional list of three functions defining a custom joint
#' parameterization of the continuous nodes. \code{forward(draws)} returns a
#' finite, named-column matrix on the unconstrained scale. \code{inverse(z)}
#' returns the complete named vector of unobserved continuous JAGS cells.
#' \code{log_jacobian(z)} returns the log absolute Jacobian of the inverse
#' with respect to the independent coordinates of the natural measure.
#' @inheritParams bridge_sampler
#' @param ... Additional arguments are reserved.
#' @details By default, scalar bounds, full-rank real arrays, individual
#' Dirichlet simplexes and Wishart matrices have automatic coordinate mappings.
#' A Dirichlet concentration can be stochastic when its zero components are
#' structurally fixed, including in an ordinary mean-times-concentration model.
#' More general expressions with a known fixed face can use a custom transform.
#' For full-rank variables with parent-dependent bounds, proposals on the
#' original scale are checked at the proposed parents. Unsupported geometry
#' requires an explicit mapping or an equivalent evaluator model. The adapter
#' cannot infer corrections for arbitrary constants in a likelihood trick or
#' certify the normalization of a user-defined JAGS distribution. A valid
#' transformed proposal that cannot be represented on the natural scale
#' raises an error. Reparameterize the model or supply a suitable transform.
#'
#' Fits from R2jags and runjags can supply both the model and draws. For a
#' runjags fit produced in another process, its saved model and data can be
#' recompiled. A fit with a BUGS data-generation block needs a retained model
#' or an explicit \code{bridge_model} with the original realized data.
#'
#' The optional native adapter requires JAGS 5 and rjags 5-5 or later. Unless
#' the distributor includes a matching adapter, its first use requires the
#' compiler and JAGS development headers for that R installation. Distributors
#' can run \code{Rscript tools/prebuild-jags.R} before building an R binary.
#' Worker processes must have access to the
#' same model modules. Use \code{packages} to load package-provided modules.
#' @return A \code{bridge} or \code{bridge_list} result. When no continuous
#' coordinates remain, the single \code{bridge} result has method
#' \code{"exact"} and contains the evaluated (or exactly summed) log evidence.
#' @examples
#' \dontrun{
#' con <- textConnection("model { mu ~ dnorm(0, 1); y ~ dnorm(mu, 1) }")
#' fit <- rjags::jags.model(con, data = list(y = 0.5), n.chains = 2)
#' close(con)
#' draws <- rjags::coda.samples(fit, "mu", n.iter = 2000)
#' logml(bridge_sampler(fit, draws))
#' jags_log_posterior(fit)(c(mu = 0.1))
#' }
#' @name bridge_sampler.jags
#' @export
bridge_sampler.jags <- function(samples, draws = NULL, ..., bridge_model = samples,
                                discrete = NULL, max_states = 4096L, transform = NULL,
                                repetitions = 1, method = "normal", cores = 1,
                                use_neff = TRUE, packages = NULL, varlist = NULL,
                                envir = .GlobalEnv, maxiter = 1000, silent = FALSE,
                                verbose = FALSE) {
  if (length(substitute(list(...))) > 1L) .jags_stop("Unexpected argument to the JAGS bridge method.")
  method <- match.arg(method, c("normal", "warp3"))
  backend <- .jags_prepare(bridge_model)
  if (!identical(bridge_model, samples)) {
    # A different factorization or different variable names can be equivalent.
    # Check observations that can be compared directly across the two graphs.
    original <- samples$data()
    replacement <- backend$spec$observed
    outcomes <- unique(sub("\\[.*$", "", names(backend$plan$observations)))
    for (name in intersect(outcomes, intersect(names(original), names(replacement)))) {
      a <- original[[name]]
      b <- replacement[[name]]
      if (identical(dim(a), dim(b)) && length(a) == length(b) &&
          !identical(as.double(a), as.double(b))) {
        .jags_stop("The evaluator and the fitted model disagree on observed data for ", name, ".")
      }
    }
  }
  coordinates <- .jags_coordinates(backend$plan$nodes, discrete, max_states, transform)
  raw_score <- .jags_scorer(backend$spec, backend$dll$path, backend$plan,
                            backend$dll, covers = coordinates$covers)
  score <- .jags_bridge_callback(coordinates$score, raw_score)
  empty <- matrix(numeric(), 1L, 0L)
  if (is.null(draws) && length(coordinates$draw_names) && is.null(transform)) {
    .jags_stop("Supply posterior draws for the JAGS model.")
  }
  if (!is.null(draws) && !is.matrix(draws) && !inherits(draws, c("mcmc", "mcmc.list"))) {
    .jags_stop("draws must be a matrix, mcmc, or mcmc.list.")
  }
  chains <- if (is.null(draws)) list(empty) else if (inherits(draws, "mcmc.list")) draws else list(draws)
  chains <- lapply(chains, function(chain) {
    x <- as.matrix(chain)
    if (!is.numeric(x) || !nrow(x) || (ncol(x) > 0L &&
        (is.null(colnames(x)) || anyNA(colnames(x)) || any(!nzchar(colnames(x))) ||
         anyDuplicated(colnames(x))))) {
      .jags_stop("Supply numeric posterior draws with unique, nonempty column names.")
    }
    coordinates$forward(x)
  })
  if (!length(chains)) .jags_stop("No posterior chains were supplied.")
  p <- ncol(chains[[1L]])
  if (p == 0L) {
    value <- score(numeric(), NULL)
    return(structure(list(logml = value, method = "exact", niter = 0L),
                     class = c("bridge_exact", "bridge")))
  }
  if (is.null(draws)) .jags_stop("Supply posterior draws for the continuous bridge coordinates.")
  nr <- vapply(chains, nrow, integer(1))
  if (any(nr < 4L) || any(nr != nr[1L])) {
    .jags_stop("Each chain must contain the same number of draws, at least four.")
  }
  first <- seq_len(round(nr[1L] / 2))
  fit <- do.call(rbind, lapply(chains, function(x) x[first, , drop = FALSE]))
  standardized <- scale(fit)
  if (nrow(fit) <= p || any(!is.finite(standardized)) ||
      qr(standardized, tol = .Machine$double.eps * max(dim(fit)))$rank < p) {
    .jags_stop("The posterior draws used to fit the bridge proposal do not span ",
               p, " independent coordinates.")
  }
  # The bridge engines score the held-out draws. Only the draws used to fit
  # the proposal need a separate support check.
  .check_posterior_scores(apply(fit, 1L, score, data = NULL), score)
  bounds <- stats::setNames(rep(Inf, p), colnames(fit))
  bridge_sampler(coda::mcmc.list(lapply(chains, coda::mcmc)), log_posterior = score,
                 data = NULL, lb = -bounds, ub = bounds, method = method, cores = cores,
                 repetitions = repetitions, use_neff = use_neff, packages = packages,
                 varlist = varlist, envir = envir, maxiter = maxiter,
                 silent = silent, verbose = verbose)
}

.jags_bridge_callback <- function(chart_score, raw_score) {
  force(chart_score)
  force(raw_score)
  structure(function(x, data) chart_score(x, raw_score),
            class = c("jags_bridge_callback", "function"))
}

.check_posterior_scores <- function(x, log_posterior) {
  if (inherits(log_posterior, "jags_bridge_callback") && any(!is.finite(x))) {
    .jags_stop("A retained posterior draw has non-finite JAGS density. ",
               "Check the model, parameterization and monitored values.")
  }
}

.jags_wrapper_bridge <- function(fitted_model, draws, ..., bridge_model = fitted_model) {
  if (!inherits(bridge_model, "jags")) {
    .jags_stop("The fit has no compiled JAGS model. Supply bridge_model or a log_posterior callback.")
  }
  bridge_sampler(bridge_model, draws = draws, ...)
}

.jags_runjags_model <- function(fit, packages) {
  live <- fit[["method.options"]][["rjags"]]
  if (inherits(live, "jags")) return(live)
  code <- paste(as.character(fit[["model"]]), collapse = "\n")
  code <- gsub("(?s:/\\*.*?\\*/)|#[^\n]*", " ", code, perl = TRUE)
  if (grepl("\\bdata\\s*\\{", code, perl = TRUE)) {
    .jags_stop("This runjags fit did not retain its compiled data-generation block. ",
               "Supply bridge_model with the original realized data.")
  }
  # runjags' conversion can unload modules and change global factory settings.
  # Apply such instructions in an isolated R session.
  settings <- unlist(c(fit[["modules"]], fit[["factories"]]), use.names = FALSE)
  if (!any(nzchar(as.character(settings)))) {
    return(runjags::as.jags(fit, adapt = 0, quiet = TRUE))
  }
  worker <- parallel::makePSOCKcluster(1L)
  on.exit(parallel::stopCluster(worker))
  parallel::clusterCall(worker, .libPaths, .libPaths())
  spec <- parallel::clusterCall(worker, .jags_runjags_spec, fit, packages)[[1L]]
  .jags_private_model(spec)
}

.jags_runjags_spec <- function(fit, packages) {
  for (p in packages) loadNamespace(p)
  .jags_model_spec(runjags::as.jags(fit, adapt = 0, quiet = TRUE))
}

.jags_r2jags_draws <- function(fit) {
  # R2jags' as.mcmc method drops the parameter dimension (and its name)
  # when just one parameter was monitored. Its stored array retains both.
  out <- fit[["BUGSoutput"]]
  array <- out[["sims.array"]]
  chains <- lapply(seq_len(dim(array)[2L]), function(i) {
    x <- matrix(array[, i, , drop = FALSE], nrow = dim(array)[1L],
                dimnames = dimnames(array)[c(1L, 3L)])
    coda::mcmc(x, start = out$n.burnin + out$n.thin, thin = out$n.thin)
  })
  coda::mcmc.list(chains)
}

#' @export
print.bridge_exact <- function(x, ...) {
  cat("Log marginal likelihood (exact): ", format(x$logml), "\n", sep = "")
  invisible(x)
}

#' @export
summary.bridge_exact <- function(object, ...) {
  data.frame(Logml_Estimate = object$logml, Method = "exact", Repetitions = 0L)
}

#' @export
error_measures.bridge_exact <- function(bridge_object, ...) {
  list(re2 = 0, cv = 0, percentage = "0%")
}

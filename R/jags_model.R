.jags_stop <- function(...) {
  stop(structure(list(message = paste0(...), call = NULL),
                 class = c("bridge_jags_error", "error", "condition")))
}

.jags_session <- new.env(parent = emptyenv())

.jags_valid_names <- function(x) {
  !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
}

.jags_node_layout <- function(nodes) {
  lapply(nodes, "[", c("dist", "dim", "labels", "observed", "discrete", "full_rank"))
}

# The closure carries the graph recipe across fork, serialization and PSOCK.
# Only the process that built a pointer may use it. A deserialized copy of
# the session environment is distinguishable even within the same process.
.jags_scorer <- function(spec, path, plan, dll, covers = NULL) {
  force(spec)
  force(path)
  force(covers)
  layout <- .jags_node_layout(plan$nodes)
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
        plan_routine <- local_dll$plan
        local_plan <- .Call(plan_routine, copy$ptr())
        if (!identical(layout, .jags_node_layout(local_plan$nodes))) {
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
  plan_routine <- dll$plan
  plan <- .Call(plan_routine, private$ptr())
  # Include providers for live stochastic nodes and for names in the model
  # text. The latter covers functions folded to constants by the compiler.
  # Preserve module load order for overlapping registrations.
  if (isTRUE(plan$modules_complete)) {
    code <- .jags_strip_comments(spec$code)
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
#' call in each R session compiles it with the local R C++ toolchain. The
#' returned density uses the model's native measure and includes its likelihood
#' weights. Include the appropriate Jacobian if you change coordinates when
#' using this function directly. Absolute marginal likelihoods require proper priors and all
#' likelihood normalizing constants. For models using the zeros or ones trick,
#' see the section on compiled JAGS models in \code{\link{bridge_sampler}}.
#' @seealso \link{bridge_sampler}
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

#' @rdname bridge_sampler
#' @param jags_model Optional evaluator for JAGS, analogous to
#' \code{stanfit_model} for RStan. Supply a compiled \code{rjags::jags.model()}
#' object or an R2jags or runjags fit that supplies one. A fitted object
#' passed as \code{samples} supplies its own evaluator by default.
#' Standalone posterior draws require an evaluator. An explicitly supplied
#' alternative asserts that the draws have its posterior distribution and the
#' same evidence. Shared observations are checked against the fitted model or
#' the known outcomes in a saved runjags input dump. For example, an equivalent
#' model can integrate out Gaussian random effects exactly and use only draws
#' of the remaining parameters.
#' @param draws Posterior draws for the model-first form
#' \code{bridge_sampler(model, draws)}. As with draws passed as \code{samples},
#' supply a named-column matrix, \code{mcmc}, or \code{mcmc.list} with the
#' primitive coordinates needed by the evaluator or direct aliases.
#' Additional monitors are allowed. A finite discrete state summed out exactly
#' needs no draws.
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
#' @section Compiled JAGS models:
#' Use \code{bridge_sampler(fit)} for R2jags and runjags fits, as for an
#' RStan fit. With plain rjags, \code{coda.samples()} returns the saved draws
#' separately: use \code{bridge_sampler(draws, jags_model = model)}. The
#' evaluator can also be the second positional argument. The JAGS argument
#' name \code{bridge_model} is accepted as an alias for \code{jags_model}.
#' The method evaluates the fitted graph at
#' posterior and proposal draws using its priors, deterministic calculations
#' and likelihood. The same density is available through \code{\link{jags_log_posterior}}.
#' By default, scalar bounds, full-rank real arrays, individual
#' Dirichlet simplexes and Wishart matrices have automatic coordinate mappings.
#' A Dirichlet concentration can be stochastic when its zero components are
#' structurally fixed, including in an ordinary mean-times-concentration model.
#' More general expressions with a known fixed face can use a custom transform.
#' For full-rank variables with parent-dependent bounds, proposals on the
#' original scale are checked at the proposed parents. Unsupported geometry
#' requires an explicit mapping or an equivalent evaluator model. A valid
#' transformed proposal that cannot be represented on the natural scale
#' raises an error. Reparameterize the model or supply a suitable transform.
#'
#' \strong{Likelihood normalization.} Automatic bridge sampling evaluates
#' the JAGS model as written. Recovering the intended marginal likelihood
#' from zeros- or ones-trick encodings with arbitrary constants is unsupported.
#' For example, observing zero under \code{dpois(C - loglik[i])} contributes
#' \code{loglik[i] - C}. For \code{n} such observations, the reported log
#' marginal likelihood is shifted by \code{-n * C}, even though the posterior
#' draws have the intended distribution. Use fully normalized priors and
#' likelihoods, including in custom JAGS distributions. If the required
#' constants are known, the manual \code{log_posterior} interface can include them.
#'
#' Fits from R2jags and runjags can supply both the model and draws. For a
#' runjags fit produced in another process, its saved model and data can be
#' recompiled. A fit with a BUGS data-generation block needs a retained model
#' or an explicit \code{jags_model} with the original realized data.
#'
#' The optional native adapter requires JAGS 5 and rjags 5-5 or later. Unless
#' the distributor includes a matching adapter, its first use requires the
#' compiler and JAGS development headers for that R installation. Distributors
#' can run \code{Rscript tools/prebuild-jags.R} before building an R binary.
#' Worker processes must have access to the
#' same model modules. Use \code{packages} to load package-provided modules.
#' @examples
#' \dontrun{
#' con <- textConnection("model { mu ~ dnorm(0, 1); y ~ dnorm(mu, 1) }")
#' model <- rjags::jags.model(con, data = list(y = 0.5), n.chains = 2)
#' close(con)
#' draws <- rjags::coda.samples(model, "mu", n.iter = 2000)
#' result <- bridge_sampler(samples = draws, jags_model = model)
#' logml(result)
#' jags_log_posterior(model)(c(mu = 0.1))
#' }
#' @export
bridge_sampler.jags <- function(
  samples, draws = NULL, ..., jags_model = samples,
  repetitions = 1, method = "normal", cores = 1, use_neff = TRUE,
  maxiter = 1000, silent = FALSE, verbose = FALSE,
  discrete = NULL, max_states = 4096L, transform = NULL,
  packages = NULL, varlist = NULL, envir = .GlobalEnv
) {
  dots <- as.list(substitute(list(...)))[-1L]
  if (length(dots)) {
    if (!identical(names(dots), "bridge_model")) .jags_stop("Unexpected argument to the JAGS bridge method.")
    if (!missing(jags_model)) .jags_stop("Supply the JAGS evaluator only once.")
    jags_model <- ..1
  }
  method <- match.arg(method, c("normal", "warp3"))
  jags_model <- .jags_evaluator_model(jags_model, packages)
  backend <- .jags_prepare(jags_model)
  if (!identical(jags_model, samples)) {
    .jags_check_observations(samples, backend)
  }
  coordinates <- .jags_coordinates(backend$plan$nodes, discrete, max_states, transform)
  raw_score <- .jags_scorer(backend$spec, backend$dll$path, backend$plan,
                            backend$dll, covers = coordinates$covers)
  score <- .jags_bridge_callback(coordinates$score, raw_score)
  empty <- matrix(numeric(), 1L, 0L)
  if (is.null(draws) && length(coordinates$draw_names) && is.null(transform)) {
    .jags_stop("Supply posterior draws from coda.samples() using bridge_sampler(draws, jags_model = model).")
  }
  if (!is.null(draws) && !is.matrix(draws) && !inherits(draws, c("mcmc", "mcmc.list"))) {
    .jags_stop("draws must be a matrix, mcmc, or mcmc.list.")
  }
  chains <- if (is.null(draws)) list(empty) else if (inherits(draws, "mcmc.list")) draws else list(draws)
  chains <- lapply(chains, function(chain) {
    x <- as.matrix(chain)
    if (!is.numeric(x) || !nrow(x) || length(colnames(x)) != ncol(x) ||
        !.jags_valid_names(colnames(x))) {
      .jags_stop("Supply numeric posterior draws with unique, nonempty column names.")
    }
    coordinates$forward(x)
  })
  if (!length(chains)) .jags_stop("No posterior chains were supplied.")
  p <- ncol(chains[[1L]])
  if (p == 0L) {
    value <- score(numeric(), NULL)
    return(structure(list(logml = value, method = "exact", niter = 0L, mcse_logml = 0),
                     class = "bridge"))
  }
  if (is.null(draws)) .jags_stop("Supply posterior draws for the continuous bridge coordinates.")
  nr <- vapply(chains, nrow, integer(1))
  if (any(nr < 4L) || any(nr != nr[1L])) {
    .jags_stop("Each chain must contain the same number of draws, at least four.")
  }
  bounds <- stats::setNames(rep(Inf, p), colnames(chains[[1L]]))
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

.jags_check_observations <- function(fit, backend) {
  archived <- inherits(fit, "runjags")
  original <- if (archived) runjags::list.format(fit[["data"]]) else fit$data()
  replacement <- backend$spec$observed
  factors <- backend$plan$observations
  variables <- sub("\\[.*$", "", names(factors))
  labels <- function(name, x) {
    rjags::expand.name(name, if (is.null(dim(x))) length(x) else dim(x))
  }
  for (name in intersect(variables, intersect(names(original), names(replacement)))) {
    a <- original[[name]]
    b <- replacement[[name]]
    # Different factorizations can use different array shapes.
    if (!identical(dim(a), dim(b)) || length(a) != length(b) ||
        identical(as.double(a), as.double(b))) next
    if (archived) {
      # An input dump can omit generated values or mix observed cells with
      # fixed design inputs in the same array. Compare known outcome cells.
      changed <- which(!is.na(a) & !is.na(b) & a != b)
      if (!length(changed)) next
      changed <- labels(name, a)[changed]
      nodes <- factors[variables == name]
      observed <- Map(function(node, x) labels(node, x)[!is.na(x)], names(nodes), nodes)
      if (!any(changed %in% unlist(observed, use.names = FALSE))) next
    }
    .jags_stop("The evaluator and the fitted model disagree on observed data for ", name, ".")
  }
}

.jags_requested <- function(log_posterior, dot_names) {
  (is.list(log_posterior) && inherits(log_posterior, c("jags", "rjags", "runjags"))) ||
    (is.null(log_posterior) && any(c("jags_model", "bridge_model") %in% dot_names))
}

.jags_evaluator_model <- function(model, packages) {
  if (inherits(model, "rjags")) model <- model[["model"]]
  if (inherits(model, "runjags")) model <- .jags_runjags_model(model, packages)
  if (!inherits(model, "jags")) {
    .jags_stop("Supply a compiled JAGS model or a fit containing one in 'jags_model', ",
               "or supply a log_posterior callback.")
  }
  model
}

.jags_bridge_input <- function(samples, positional, options, ..., data, lb, ub,
                               rcppFile, param_types = NULL, packages) {
  if (!is.null(data) || !is.null(lb) || !is.null(ub) || !is.null(rcppFile) ||
      !all(param_types %in% "real")) {
    .jags_stop("The automatic JAGS evaluator uses the data and code of the fitted model ",
               "and determines its parameter bounds and types.")
  }
  keys <- names(options)
  if (length(keys) != length(options) || !.jags_valid_names(keys)) {
    .jags_stop("Additional arguments to the JAGS bridge method must have unique, nonempty names.")
  }
  other <- setdiff(keys, c("jags_model", "bridge_model", "discrete", "max_states", "transform"))
  if (length(other)) .jags_stop("Unexpected JAGS bridge argument: ", other[1L], ".")
  model_key <- intersect(keys, c("jags_model", "bridge_model"))
  if (length(model_key) > 1L || (length(model_key) == 1L && !is.null(positional))) {
    .jags_stop("Supply the JAGS evaluator only once.")
  }
  supplied <- length(model_key) > 0L || !is.null(positional)
  model <- if (length(model_key)) options[[model_key]] else if (supplied) positional else samples
  model <- .jags_evaluator_model(model, packages)
  options[model_key] <- NULL

  original <- model
  if (inherits(samples, "runjags")) {
    live <- samples[["method.options"]][["rjags"]]
    if (supplied) original <- if (inherits(live, "jags")) live else samples
    # as.runjags.jags() may record an absent mutation as NA rather than NULL.
    draws <- coda::as.mcmc.list(samples, add.mutate = !identical(samples$summary.pars$mutate, NA))
  } else if (inherits(samples, "rjags")) {
    if (supplied && inherits(samples[["model"]], "jags")) original <- samples[["model"]]
    draws <- .jags_r2jags_draws(samples)
  } else {
    # A coda object or matrix contains the draws alone; the caller identifies
    # the corresponding evaluator. Keep a multi-chain object intact.
    draws <- samples
  }
  do.call(bridge_sampler.jags,
          c(list(samples = original, draws = draws, jags_model = model, packages = packages, ...), options))
}

.jags_runjags_model <- function(fit, packages) {
  live <- fit[["method.options"]][["rjags"]]
  if (inherits(live, "jags")) return(live)
  code <- .jags_strip_comments(as.character(fit[["model"]]))
  if (grepl("\\bdata\\s*\\{", code, perl = TRUE)) {
    .jags_stop("This runjags fit did not retain its compiled data-generation block. ",
               "Supply jags_model with the original realized data.")
  }
  if (!requireNamespace("runjags", quietly = TRUE)) {
    .jags_stop("Rebuilding a saved runjags fit requires the runjags package. ",
               "Install it or supply jags_model.")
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
    coda::mcmc(x)
  })
  coda::mcmc.list(chains)
}

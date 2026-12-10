# The optional adapter belongs to the R session. Other bridge methods do not
# load rjags or require a compiler.
.jags_runtime <- new.env(parent = emptyenv())

.jags_version <- function() {
  if (requireNamespace("rjags", quietly = TRUE) && utils::packageVersion("rjags") >= "5-5") {
    version <- rjags::jags.version()
    if (version[[1L, 1L]] == 5L) return(as.character(version))
  }
  .jags_stop("The JAGS graph evaluator requires JAGS 5.x and rjags >= 5-5.")
}

.jags_strip_comments <- function(code) {
  gsub("(?s:/\\*.*?\\*/)|#[^\n]*", " ", paste(code, collapse = "\n"), perl = TRUE)
}

.jags_build_dll <- function(source, flags) {
  build <- tempfile("bridgesampling-jags-")
  if (!dir.create(build)) .jags_stop("Could not create the temporary JAGS adapter build directory.")
  built <- FALSE
  on.exit(if (!built) unlink(build, recursive = TRUE))
  if (!file.copy(source, file.path(build, "bridge_jags.cpp"))) {
    .jags_stop("Could not copy the JAGS adapter source into its build directory.")
  }
  # R CMD SHLIB can write intermediate files in its working directory. Run it
  # in a child R process so neither the caller's directory nor its compiler
  # environment needs to change.
  makevars <- paste0(
    c("PKG_CPPFLAGS = ", "PKG_CXXFLAGS = ", "PKG_LIBS = "),
    unlist(flags[c("CPPFLAGS", "CXXFLAGS", "LIBS")], use.names = FALSE)
  )
  writeLines(makevars, file.path(build, "Makevars"))
  writeLines(makevars, file.path(build, "Makevars.win"))
  script <- file.path(build, "build.R")
  writeLines(c(
    "setwd(commandArgs(TRUE)[1L])",
    "quit(status = tools::Rcmd(c('SHLIB', 'bridge_jags.cpp')))"
  ), script)
  output <- system2(
    file.path(R.home("bin"), "Rscript"),
    c("--vanilla", shQuote(script), shQuote(build)),
    stdout = TRUE, stderr = TRUE
  )
  path <- file.path(build, paste0("bridge_jags", .Platform$dynlib.ext))
  if (!is.null(attr(output, "status")) || !file.exists(path)) {
    .jags_stop("Could not compile the JAGS adapter. Install the R C++ build ",
               "tools and JAGS development headers matching rjags.\n",
               paste(output, collapse = "\n"))
  }
  path <- normalizePath(path, winslash = "/", mustWork = TRUE)
  built <- TRUE
  path
}

.jags_abi <- function(source, flags) {
  # Distinct Windows JAGS builds can share a version number and expose
  # incompatible C++ objects. Match the runtime binary independent of where
  # the user installed it. Unix SDKs can also encode an absolute library path.
  runtime <- NULL
  if (.Platform$OS.type == "windows") {
    binary <- file.path(flags$JAGS_ROOT, .Platform$r_arch, "bin", "libjags-5.dll")
    runtime <- unname(tools::md5sum(binary))
    if (is.na(runtime)) .jags_stop("Cannot identify the JAGS runtime at ", binary, ".")
  }
  list(platform = R.version$platform,
       R = paste(R.version$major, sub("\\..*$", "", R.version$minor), sep = "."),
       jags = as.character(flags$JAGS_VERSION), rjags = as.character(flags$RJAGS_VERSION),
       cxx = flags$CXXFLAGS, root = if (.Platform$OS.type == "unix") flags$JAGS_ROOT,
       runtime = runtime, source = unname(tools::md5sum(source)))
}

.jags_dll <- function(path = NULL) {
  if (!is.null(.jags_runtime$dll)) return(.jags_runtime$dll)
  .jags_version()
  flags <- rjags::pkg.compile.flags("ALL")
  source <- system.file("jags", "bridge_jags.cpp", package = "bridgesampling",
                        mustWork = TRUE)
  abi <- .jags_abi(source, flags)
  # Local PSOCK workers can load the parent's DLL. A saved callback can be
  # reopened on another installation or after the temporary DLL has expired.
  if (is.null(path) || !identical(attr(path, "abi"), abi) || !file.exists(path)) {
    binary <- file.path(dirname(source), "native", R.version$platform)
    path <- file.path(binary, paste0("bridge_jags", .Platform$dynlib.ext))
    manifest <- file.path(binary, "abi.rds")
    if (!file.exists(path) || !file.exists(manifest) || !identical(readRDS(manifest), abi)) {
      path <- .jags_build_dll(source, flags)
    }
  }
  dll <- dyn.load(as.character(path))
  .jags_runtime$dll <- list(
    path = structure(path, abi = abi),
    plan = getNativeSymbolInfo("bs_jags_plan", dll),
    score = getNativeSymbolInfo("bs_jags_score", dll)
  )
  .jags_runtime$dll
}

.jags_model_spec <- function(model) {
  version <- .jags_version()
  if (!inherits(model, "jags") || !is.function(model$ptr) ||
      !is.function(model$model) || !is.function(model$data) ||
      !is.function(model$state)) {
    .jags_stop("model must be an rjags::jags.model() object.")
  }
  # rjags retains the numeric constructor inputs in its model closure.
  # data() additionally contains observed node aliases, which cannot all be
  # supplied again as data when compiling the model.
  frame <- environment(model$ptr)
  if (!exists("data", envir = frame, inherits = FALSE)) {
    .jags_stop("Cannot recover the original rjags model inputs.")
  }
  inputs <- get("data", envir = frame, inherits = FALSE)
  observed <- model$data()
  code <- model$model()
  # BUGS grammar permits a single data block before the model block. Keep
  # declarations, remove the generator, and recover its realized quantities
  # from the fitted graph. Never draw replacement observations.
  text <- .jags_strip_comments(code)
  data_pos <- regexpr("\\bdata\\s*\\{", text, perl = TRUE)[1L]
  if (data_pos > 0L) {
    model_pos <- regexpr("\\bmodel\\s*\\{", text, perl = TRUE)[1L]
    if (model_pos <= data_pos) .jags_stop("Cannot isolate the JAGS data block.")
    block <- substr(text, data_pos, model_pos - 1L)
    code <- paste0(substr(text, 1L, data_pos - 1L), substr(text, model_pos, nchar(text)))
    identifiers <- function(x) {
      tokens <- regmatches(x, gregexpr("[a-zA-Z][a-zA-Z0-9._]*(?:\\s*\\()?", x,
                                       perl = TRUE))[[1L]]
      tokens[!grepl("\\($", tokens)]
    }
    used <- identifiers(code)
    for (name in intersect(intersect(identifiers(block), used), names(observed))) {
      value <- observed[[name]]
      if (is.null(inputs[[name]])) {
        inputs[[name]] <- value
      } else {
        missing <- is.na(inputs[[name]])
        if (any(missing)) {
          if (length(value) != length(missing)) {
            .jags_stop("Cannot recover generated values of JAGS variable ", name, ".")
          }
          inputs[[name]][missing] <- value[missing]
        }
      }
    }
    inputs <- inputs[intersect(names(inputs), used)]
    # The original symbol table also holds inputs used only by the data
    # generator. These do not occur in the scoring graph.
    observed <- observed[intersect(names(observed), used)]
  }
  states <- model$state(internal = TRUE)
  if (!length(states)) .jags_stop("The fitted JAGS model has no initialization state.")
  list(code = code, data = inputs, observed = observed, state = states[[1L]],
       modules = rjags::list.modules(), jags = version)
}

.jags_private_model <- function(spec) {
  if (!identical(spec$jags, .jags_version())) {
    .jags_stop("Rebuilding this model requires its original JAGS version ", spec$jags, ".")
  }
  missing <- setdiff(spec$modules, rjags::list.modules())
  for (module in missing) {
    tryCatch(rjags::load.module(module, quiet = TRUE), error = function(e) {
      .jags_stop("Cannot restore JAGS module ", module, ". Load its R package or ",
                 "supply it in 'packages' on parallel workers. ", conditionMessage(e))
    })
  }
  con <- textConnection(spec$code)
  on.exit(close(con))
  model <- tryCatch(
    rjags::jags.model(con, data = spec$data, inits = spec$state, n.chains = 1L,
                      n.adapt = 0L, quiet = TRUE),
    error = function(e) .jags_stop("Could not reconstruct the fitted JAGS graph ",
                                    "from its realized data. ", conditionMessage(e))
  )
  if (!identical(model$data(), spec$observed)) {
    .jags_stop("Rebuilt JAGS observations differ from the fitted graph. Supply an ",
               "equivalent evaluator model with its realized data supplied explicitly.")
  }
  model
}

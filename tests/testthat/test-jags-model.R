context("Bridge sampling from a compiled JAGS model")

jags_test_requirements <- function() {
  skip_if_not_installed("rjags", minimum_version = "5-5")
  skip_if(rjags::jags.version() < "5.0.0", "Requires JAGS 5")
  skip_if(!nzchar(Sys.which("make")) ||
            !any(nzchar(Sys.which(c("c++", "g++", "clang++")))),
          "The optional JAGS adapter needs a C++ build toolchain")
}

jags_test_model <- function(code, data, chains = 1L) {
  jags_test_requirements()
  input <- textConnection(code)
  on.exit(close(input))
  inits <- lapply(seq_len(chains), function(i) {
    list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 710L + i)
  })
  rjags::jags.model(input, data = data, inits = inits, n.chains = chains,
                    n.adapt = 0L, quiet = TRUE)
}

test_that("JAGS scores all factors and restores the fitted chains", {
  model <- jags_test_model("model {
    mu ~ dnorm(0, 0.25)
    b ~ dnorm(mu, 1) T(0,)
    eta <- mu + log(b)
    y ~ dnorm(eta, 4)
    calibration ~ dnorm(1, 2)
    replicate ~ dnorm(mu, 1)
  }", list(y = 0.4, calibration = 0.1), chains = 2L)
  model$sync()
  initial <- model$state(internal = TRUE)
  iteration <- model$iter()
  score <- jags_log_posterior(model)
  expect_false(is.null(attr(score, "nodes")))
  expect_true("replicate" %in% attr(score, "excluded"))
  point <- c(b = 0.8, mu = -0.5)
  reference <- dnorm(-0.5, 0, 2, log = TRUE) +
    dnorm(0.8, -0.5, 1, log = TRUE) - pnorm(-0.5, log.p = TRUE) +
    dnorm(0.4, -0.5 + log(0.8), 0.5, log = TRUE) +
    dnorm(0.1, 1, 1 / sqrt(2), log = TRUE)
  expect_equal(score(point), reference, tolerance = 1e-12)
  expect_equal(score(c(mu = -1, b = -0.2)), -Inf)
  expect_equal(score(rev(point)), reference, tolerance = 1e-12)
  expect_error(score(point["mu"]))
  expect_error(score(c(mu = -0.5, mu = 0.8)))
  model$sync()
  expect_identical(model$state(internal = TRUE), initial)
  expect_identical(model$iter(), iteration)
})

test_that("a mixed array of observed and missing stochastic nodes keeps its observed cell", {
  model <- jags_test_model("model {
    for (i in 1:2) { x[i] ~ dnorm(0, 1) }
    y ~ dnorm(x[1] + x[2], 1)
  }", list(x = c(NA_real_, 0.4), y = -0.1))
  score <- jags_log_posterior(model)
  expect_equal(score(c("x[1]" = 0.7)),
               dnorm(0.7, log = TRUE) + dnorm(0.4, log = TRUE) +
                 dnorm(-0.1, 1.1, 1, log = TRUE),
               tolerance = 1e-12)
  expect_error(score(c("x[1]" = 0.7, "x[2]" = 0.2)))
})

test_that("a serialized evaluator preserves generated data", {
  rjags_model <- jags_test_model("data { offset ~ dnorm(0, 1) }
    model { mu ~ dnorm(0, 1); y ~ dnorm(mu + offset, 1) }", list(y = 0.3))
  offset <- rjags_model$data()$offset
  expect_length(offset, 1L)
  reference <- dnorm(0.7, log = TRUE) + dnorm(0.3, 0.7 + offset, 1, log = TRUE)
  score <- jags_log_posterior(rjags_model)
  saved <- unserialize(serialize(score, NULL))
  expect_equal(score(c(mu = 0.7)), reference, tolerance = 1e-12)
  expect_equal(saved(c(mu = 0.7)), reference, tolerance = 1e-12)
})

test_that("a monitored direct alias can supply a stochastic coordinate", {
  model <- jags_test_model("model {
    mu ~ dnorm(0, 1); mirror <- mu; y ~ dnorm(mirror, 1)
  }", list(y = 0.3))
  draws <- as.matrix(rjags::coda.samples(model, c("mu", "mirror"), n.iter = 500L))
  exact <- dnorm(0.3, 0, sqrt(2), log = TRUE)
  set.seed(119)
  both <- bridge_sampler(model, draws, silent = TRUE)
  set.seed(119)
  alias <- bridge_sampler(model, draws[, "mirror", drop = FALSE], silent = TRUE)
  expect_equal(both$logml, alias$logml)
  expect_lt(abs(alias$logml - exact), 0.04)

  draws[1, "mirror"] <- draws[1, "mirror"] + 1
  expect_error(bridge_sampler(model, draws, silent = TRUE))
  duplicate <- cbind(mu = draws[, "mu"], mu = draws[, "mu"])
  expect_error(bridge_sampler(model, duplicate, silent = TRUE))
})

test_that("a data-block identifier can also name a truncation operator", {
  model <- jags_test_model("data { for (t in 1:T) { ys[t] <- y[t]/2 } }
    model { s ~ dnorm(0, 1) T(0,); for (i in 1:3) { ys[i] ~ dnorm(0, 1/(s*s)) } }",
    list(T = 3, y = c(.4, -.2, .6)))
  score <- jags_log_posterior(model)
  expect_equal(score(c(s = 1)), log(2) + dnorm(1, log = TRUE) +
                 sum(dnorm(c(.2, -.1, .3), log = TRUE)), tolerance = 1e-12)
})

test_that("the normalized factors use parent-dependent bounds and full integer support", {
  model <- jags_test_model("model {
    lo ~ dnorm(0, 1); x ~ dnorm(0, 1) T(lo,); y ~ dnorm(x,1)
  }", list(y = 0.2))
  score <- jags_log_posterior(model)
  expect_equal(score(c(lo = 0.3, x = 0.6)), dnorm(.3, log = TRUE) + dnorm(.6, log = TRUE) -
                 pnorm(.3, lower.tail = FALSE, log.p = TRUE) + dnorm(.2, .6, log = TRUE))
  expect_identical(score(c(lo = 0.7, x = 0.6)), -Inf)

  model <- jags_test_model("model {
    g ~ dbern(.5); n <- 1 + g; k ~ dbin(.4, n); y ~ dnorm(k,1)
  }", list(y = 0.8))
  ref <- sum(vapply(1:2, function(n) sum(dbinom(0:n, n, .4) * dnorm(.8, 0:n)), 0.0)) / 2
  expect_equal(logml(bridge_sampler(model, discrete = list(k = 0:2))), log(ref))
  expect_error(bridge_sampler(model, discrete = list(k = 0:1)), "cover|states")
  model <- jags_test_model("model { a ~ dnorm(0,1); b ~ dnorm(0,1); s ~ dsum(a,b) }",
                           list(s = 0.5))
  expect_error(jags_log_posterior(model), "equality")
  intrinsic <- jags_test_model("model { x[1:3] ~ drw1(1, pos[1:3]) }",
                               list(x = c(.2, .4, .1), pos = 1:3))
  expect_error(jags_log_posterior(intrinsic), "absolute marginal likelihood")
})

test_that("unrelated loaded modules are optional when rebuilding a model", {
  model <- jags_test_model("model { mu ~ dnorm(0, 1); y ~ dnorm(mu, 1) }", list(y = .1))
  loaded <- "glm" %in% rjags::list.modules()
  rjags::load.module("glm", quiet = TRUE)
  on.exit(if (!loaded) rjags::unload.module("glm", quiet = TRUE), add = TRUE)
  expect_false("glm" %in% attr(jags_log_posterior(model), "modules"))
})

test_that("support validation checks both posterior halves before warping", {
  model <- jags_test_model("model { x ~ dnorm(0,1); y ~ dunif(0,exp(x)) }", list(y = .1))
  for (i in c(3L, 18L)) {
    draws <- cbind(x = seq(-.5, .5, length.out = 20))
    draws[i, 1L] <- -10
    for (method in c("normal", "warp3")) {
      expect_error(bridge_sampler(model, draws, method = method, repetitions = 2L,
                                  cores = 2L, silent = TRUE),
                   "posterior draw has non-finite", class = "bridge_jags_error")
    }
  }
})

test_that("bridge workers evaluate the same target as the calling process", {
  model <- jags_test_model("model { mu ~ dnorm(0, 1); y ~ dnorm(mu, 1) }", list(y = 0.5))
  draws <- rjags::coda.samples(model, "mu", n.iter = 400L)
  set.seed(107)
  serial <- bridge_sampler(model, draws, cores = 1L, silent = TRUE)
  set.seed(107)
  parallel <- bridge_sampler(model, draws, cores = 2L, silent = TRUE)
  expect_equal(parallel$logml, serial$logml, tolerance = 1e-10)
})

test_that("R2jags fits supply their model and monitored draws", {
  jags_test_requirements()
  skip_if_not_installed("R2jags")
  sample_fit <- function(iterations) {
    con <- textConnection("model { mu ~ dnorm(0, 1); y ~ dnorm(mu, 1) }")
    on.exit(close(con))
    R2jags::jags(data = list(y = 0.3), parameters.to.save = "mu", model.file = con,
                 n.chains = 2L, n.iter = iterations, n.burnin = 100L, n.thin = 1L,
                 DIC = FALSE, progress.bar = "none", quiet = TRUE)
  }
  set.seed(118)
  fit <- sample_fit(500L)
  replacement <- sample_fit(120L)
  set.seed(1181)
  estimate <- bridge_sampler(fit, silent = TRUE)
  expect_lt(abs(estimate$logml - dnorm(0.3, 0, sqrt(2), log = TRUE)), 0.04)
  set.seed(1181)
  expect_equal(bridge_sampler(samples = fit, jags_model = replacement, silent = TRUE), estimate)
  set.seed(1181)
  expect_equal(bridge_sampler(fit, replacement, silent = TRUE), estimate)
  different <- jags_test_model("model { mu ~ dnorm(0, 1); y ~ dnorm(mu, 1) }",
                               list(y = -1))
  expect_error(bridge_sampler(fit, jags_model = different), "observed data for y")
  expect_error(bridge_sampler(fit, bridge_model = different), "observed data for y")
})

test_that("runjags fits supply their model and monitored draws", {
  jags_test_requirements()
  skip_if_not_installed("runjags")
  set.seed(119)
  model <- "model { mu ~ dnorm(0, 1); y ~ dnorm(mu, 1) }"
  inits <- lapply(1:2, function(i) {
    list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 730L + i)
  })
  fit <- runjags::run.jags(model, data = list(y = 0.3), method = "rjags",
                           monitor = "mu", n.chains = 2L, inits = inits,
                           adapt = 100L, burnin = 100L, sample = 400L,
                           summarise = FALSE, silent.jags = TRUE)
  set.seed(1191)
  estimate <- bridge_sampler(fit, silent = TRUE)
  expect_lt(abs(estimate$logml - dnorm(0.3, 0, sqrt(2), log = TRUE)), 0.04)
  set.seed(1191)
  expect_equal(bridge_sampler(samples = fit, jags_model = fit, silent = TRUE), estimate)
  set.seed(1191)
  expect_equal(bridge_sampler(fit, fit, silent = TRUE), estimate)
  different <- jags_test_model(model, list(y = -1))
  expect_error(bridge_sampler(fit, bridge_model = different), "observed data for y")
  # File-based runjags methods carry the model, data and chain states with no
  # live rjags pointer. Exercise that same public input after dropping the handle.
  fit$method.options$rjags <- NULL
  archived_model <- unserialize(serialize(different, NULL))
  expect_error(bridge_sampler(fit, bridge_model = archived_model), "observed data for y")
  set.seed(87)
  rebuilt <- bridge_sampler(fit, silent = TRUE)
  expect_lt(abs(rebuilt$logml - dnorm(0.3, 0, sqrt(2), log = TRUE)), 0.04)

  # A manual callback consumes its own data, bounds and additional arguments.
  manual <- function(x, data, jags_model) {
    dnorm(x["mu"], log = TRUE) + dnorm(data$y, x["mu"], 1, log = TRUE) + jags_model
  }
  manual_bridge <- bridge_sampler(fit, manual, data = list(y = 0.3), jags_model = 2,
                                  lb = c(mu = -Inf), ub = c(mu = Inf), silent = TRUE)
  expect_lt(abs(manual_bridge$logml - 2 - dnorm(0.3, 0, sqrt(2), log = TRUE)), 0.04)
})

test_that("a file-based runjags fit can use its explicit realized-data evaluator", {
  jags_test_requirements()
  skip_if_not_installed("runjags")
  # The archive has a known observation, a generated observation, and a
  # fixed covariate in the same array. Reverse the covariate coding in the
  # equivalent evaluator to check only stochastic outcome cells are compared.
  input <- list(y = c(0.3, NA_real_, 0.2))
  generated <- jags_test_model("data { y[2] ~ dnorm(0, 1) }
    model { mu ~ dnorm(0, 1); for (i in 1:2) { y[i] ~ dnorm(mu + y[3], 1) } }",
    input)
  observations <- generated$data()$y[1:2]
  converted <- runjags::as.runjags(generated, monitor = "mu", check = FALSE)
  fit <- runjags::extend.jags(converted, method = "rjags", adapt = 100L,
                              burnin = 100L, sample = 600L, summarise = FALSE,
                              silent.jags = TRUE)
  fit$method.options$rjags <- NULL
  fit$data <- runjags::dump.format(input)
  expect_error(bridge_sampler(fit), "data-generation block")
  alternative <- "model { mu ~ dnorm(0, 1); for (i in 1:2) { y[i] ~ dnorm(mu - y[3], 1) } }"
  replacement <- jags_test_model(alternative, list(y = c(observations, -0.2)))
  set.seed(124)
  result <- bridge_sampler(fit, bridge_model = replacement, silent = TRUE)
  exact <- mvtnorm::dmvnorm(observations, mean = rep(0.2, 2), sigma = diag(2) + 1, log = TRUE)
  expect_lt(abs(result$logml - exact), 0.04)
  shifted <- jags_test_model(alternative, list(y = c(observations + 1, -0.2)))
  expect_error(bridge_sampler(fit, bridge_model = shifted), "observed data for y")
})

test_that("a collapsed density uses the retained coordinates of multiple chains", {
  observed <- list(y = 0.5)
  fitted <- jags_test_model("model {
    mu ~ dnorm(0, 1); u ~ dnorm(mu, 1); y ~ dnorm(u, 1)
  }", observed, chains = 2L)
  collapsed <- jags_test_model("model {
    mu ~ dnorm(0, 1); y ~ dnorm(mu, 0.5)
  }", observed)
  draws <- rjags::coda.samples(fitted, "mu", n.iter = 1500L)
  iteration <- collapsed$iter()
  initial <- collapsed$state(internal = TRUE)
  expect_error(bridge_sampler(collapsed), "posterior draws", class = "bridge_jags_error")
  expect_error(bridge_sampler(fitted, draws, silent = TRUE), "u")
  set.seed(120)
  estimate <- bridge_sampler(fitted, draws, bridge_model = collapsed, silent = TRUE)
  set.seed(120)
  expect_equal(bridge_sampler(samples = draws, jags_model = collapsed, silent = TRUE),
               estimate)
  set.seed(120)
  expect_equal(bridge_sampler(draws, collapsed, silent = TRUE), estimate)
  set.seed(120)
  expect_equal(bridge_sampler(draws, bridge_model = collapsed, silent = TRUE), estimate)
  one <- coda::mcmc(as.matrix(draws[[1L]])[1:200, , drop = FALSE])
  set.seed(121)
  one_fit <- bridge_sampler(collapsed, draws = one, silent = TRUE)
  for (samples in list(one, as.matrix(one))) {
    set.seed(121)
    expect_equal(bridge_sampler(samples, collapsed, silent = TRUE), one_fit)
    set.seed(121)
    expect_equal(bridge_sampler(samples, jags_model = collapsed, silent = TRUE), one_fit)
  }
  exact <- dnorm(observed$y, 0, sqrt(3), log = TRUE)
  # Here the collapsed posterior is Gaussian, precisely the proposal family.
  expect_lt(abs(estimate$logml - exact), 0.03)
  different <- jags_test_model("model { mu ~ dnorm(0, 1); y ~ dnorm(mu, 0.5) }",
                                list(y = 3))
  expect_error(bridge_sampler(fitted, draws, bridge_model = different), "observed data")
  set.seed(120)
  warped <- bridge_sampler(fitted, draws, bridge_model = collapsed, method = "warp3",
                           repetitions = 2L, silent = TRUE)
  set.seed(120)
  expect_equal(bridge_sampler(draws, jags_model = collapsed, method = "warp3",
                              repetitions = 2L, silent = TRUE), warped)
  expect_identical(collapsed$iter(), iteration)
  expect_identical(collapsed$state(internal = TRUE), initial)
  expect_s3_class(warped, "bridge_list")
  expect_lt(max(abs(warped$logml - exact)), 0.03)

  transform <- list(
    forward = function(x) cbind(doubled = 2 * x[, "mu"]),
    inverse = function(z) c(mu = unname(z[1]) / 2),
    log_jacobian = function(z) -log(2)
  )
  set.seed(120)
  transformed <- bridge_sampler(fitted, draws, bridge_model = collapsed,
                                transform = transform, silent = TRUE)
  expect_lt(abs(transformed$logml - exact), 0.03)
})

test_that("manual draw callbacks receive their own jags_model argument", {
  x <- cbind(mu = qnorm(((1:60) - 0.5) / 60))
  token <- structure(list(offset = 1.5), class = "jags")
  reference <- function(s, data) dnorm(s, log = TRUE) + 2
  callback <- function(s, data, jags_model, bridge_model, draws, discrete, max_states, transform) {
    stopifnot(draws == 1, discrete == 2, max_states == 3, transform == 4)
    dnorm(s, log = TRUE) + jags_model$offset + bridge_model
  }
  for (samples in list(x, coda::mcmc(x), coda::mcmc.list(coda::mcmc(x), coda::mcmc(-x)))) {
    set.seed(524)
    expected <- bridge_sampler(samples, reference, data = NULL, lb = c(mu = -Inf),
                               ub = c(mu = Inf), silent = TRUE)
    set.seed(524)
    result <- bridge_sampler(samples, callback, jags_model = token, bridge_model = .5,
                             draws = 1, discrete = 2, max_states = 3, transform = 4,
                             data = NULL, lb = c(mu = -Inf), ub = c(mu = Inf),
                             silent = TRUE)
    expect_equal(result, expected)
  }
})

test_that("a draws-first JAGS call diagnoses conflicting evaluators and options", {
  model <- jags_test_model("model { mu ~ dnorm(0, 1); y ~ dnorm(mu, 1) }", list(y = 0.3))
  draws <- cbind(mu = seq(-1, 1, length.out = 20))
  args <- list(samples = draws, jags_model = model)
  for (extra in list(list(data = list(y = 0.3)), list(lb = c(mu = -Inf)),
                     list(ub = c(mu = Inf)), list(rcppFile = "unused.cpp"),
                     list(param_types = "simplex"))) {
    expect_error(do.call(bridge_sampler, c(args, extra)), class = "bridge_jags_error")
  }
  for (name in c("foo", "fo", "f", "p")) {
    expect_error(do.call(bridge_sampler, c(args, stats::setNames(list(1), name))),
                 "Unexpected", class = "bridge_jags_error")
  }
  expect_error(bridge_sampler(draws, jags_model = 1), class = "bridge_jags_error")
  expect_error(bridge_sampler(draws, model, 42), class = "bridge_jags_error")
  expect_error(bridge_sampler(draws, jags_model = model, bridge_model = model),
               class = "bridge_jags_error")
  expect_error(bridge_sampler(draws, model, jags_model = model), class = "bridge_jags_error")
})

test_that("draw subclasses can provide their own bridge method", {
  bridge_sampler.parity_draws <- function(samples, ..., jags_model) jags_model$value
  samples <- structure(cbind(mu = 1:5), class = c("parity_draws", "matrix", "array"))
  model <- structure(list(value = 17), class = "jags")
  expect_identical(bridge_sampler(samples, jags_model = model), 17)
})

test_that("two Dirichlet nodes are transformed as separate simplexes", {
  alpha <- rbind(c(2, 4, 3), c(5, 2, 3))
  observed <- c(2L, 1L)
  model <- jags_test_model("model {
    for (j in 1:2) {
      p[j, 1:3] ~ ddirch(a[j, 1:3])
      y[j] ~ dcat(p[j, 1:3])
    }
  }", list(a = alpha, y = observed))
  draws <- rjags::coda.samples(model, "p", n.iter = 2500L)
  set.seed(121)
  estimate <- bridge_sampler(model, draws, silent = TRUE)
  exact <- sum(log(alpha[cbind(1:2, observed)] / rowSums(alpha)))
  expect_lt(abs(estimate$logml - exact), 0.06)
})

test_that("the Wishart bridge uses independent matrix coordinates", {
  y <- c(0.35, -0.75)
  df <- 6L
  model <- jags_test_model("model {
    W[1:2,1:2] ~ dwish(I[,], nu)
    y[1:2] ~ dmnorm(m[], W[,])
  }", list(I = diag(2), nu = df, m = numeric(2), y = y))
  draws <- rjags::coda.samples(model, "W", n.iter = 2500L)
  set.seed(122)
  estimate <- bridge_sampler(model, draws, silent = TRUE)
  # Integrating the Wishart precision gives a bivariate Student density.
  exact <- -log(pi) + lgamma((df + 1) / 2) - lgamma((df - 1) / 2) -
    (df + 1) / 2 * log1p(sum(y^2))
  expect_lt(abs(estimate$logml - exact), 0.06)
})

test_that("finite discrete coordinates are summed with their prior masses", {
  dat <- list(q = 0.31, y = 0.6)
  model <- jags_test_model("model {
    z ~ dbern(q); mu ~ dnorm(0, 1); y ~ dnorm(mu + 2*z, 1)
  }", dat)
  draws <- rjags::coda.samples(model, "mu", n.iter = 2000L)
  set.seed(123)
  estimate <- bridge_sampler(model, draws, discrete = list(z = 0:1), silent = TRUE)
  exact <- log((1 - dat$q) * dnorm(dat$y, 0, sqrt(2)) +
               dat$q * dnorm(dat$y, 2, sqrt(2)))
  expect_lt(abs(estimate$logml - exact), 0.04)

  discrete_model <- jags_test_model("model { z ~ dbern(q); y ~ dnorm(2*z, 1) }", dat)
  indicators <- rjags::coda.samples(discrete_model, "z", n.iter = 20L)
  result <- bridge_sampler(discrete_model, indicators, silent = TRUE)
  expected <- log((1 - dat$q) * dnorm(dat$y) + dat$q * dnorm(dat$y, 2))
  expect_identical(class(result), "bridge")
  expect_identical(result$method, "exact")
  expect_identical(result$niter, 0L)
  expect_identical(result$mcse_logml, 0)
  expect_equal(result$logml, expected, tolerance = 1e-12)
  expect_equal(as.numeric(logml(result)), expected, tolerance = 1e-12)
  s <- summary(result)
  expect_s3_class(s, "summary.bridge")
  expect_equal(s$Logml_Estimate, expected)
  expect_identical(s$Repetitions, 0L)
  expect_output(print(s), "exact")
  expect_output(print(result), "exact")
  expect_identical(error_measures(result), list(re2 = 0, cv = 0, percentage = "0%"))
  expect_equal(bf(result, estimate, log = TRUE)$bf, expected - logml(estimate))
  expect_equal(unname(post_prob(result, estimate))[1L], plogis(expected - logml(estimate)))
  observed_only <- jags_test_model("model { y ~ dnorm(0, 1) }", list(y = dat$y))
  analytic <- bridge_sampler(observed_only)
  expect_identical(analytic$method, "exact")
  expect_equal(logml(analytic), dnorm(dat$y, log = TRUE))
  expect_error(bridge_sampler(discrete_model, indicators, max_states = 1L,
                              silent = TRUE))
  expect_error(bridge_sampler(discrete_model, indicators, discrete = list(z = 0L),
                              silent = TRUE))
})

test_that("latent multinomial counts are summed over the feasible compositions", {
  dat <- list(p = c(.2, .5, .3), n = 6L, q = .7, seen = 2L)
  model <- jags_test_model("model {
    x[1:3] ~ dmulti(p[], n)
    seen ~ dbin(q, x[1])
  }", dat)
  # 28 compositions, versus 343 combinations of the marginal ranges.
  ans <- bridge_sampler(model, discrete = list("x[2]" = 0:6), max_states = 28L)
  expect_equal(ans$logml, dbinom(dat$seen, dat$n, dat$p[1] * dat$q, log = TRUE),
               tolerance = 1e-12)
  expect_error(bridge_sampler(model, max_states = 27L), "max_states")
  expect_error(bridge_sampler(model, discrete = list("x[2]" = 0:5)), "omits states")
})

test_that("finite discrete parents can change which multinomial cells have mass", {
  model <- jags_test_model("model {
    g ~ dbern(q)
    p[1] <- g
    p[2] <- 1 - g
    x[1:2] ~ dmulti(p[], n)
    y ~ dbin(0.6, x[1])
  }", list(q = .3, n = 3L, y = 0L))
  expected <- log(.7 + .3 * dbinom(0, 3, .6))
  expect_equal(bridge_sampler(model, max_states = 8L)$logml, expected, tolerance = 1e-12)
})

test_that("an observed count stays fixed when summing a multinomial block", {
  # JAGS 5.0.2 cannot compile a partly observed dmulti node. Exercise the
  # coordinate contract for that mask against its normalized joint mass.
  p <- c(.25, .6, .15)
  labels <- paste0("x[", 1:3, "]")
  node <- list(name = "x", dist = "dmulti", labels = labels, aliases = as.list(labels),
               observed = c(TRUE, FALSE, FALSE), value = c(2, 1, 2), discrete = TRUE,
               lower = numeric(3), upper = rep(5, 3), fixed_support = TRUE)
  plan <- bridgesampling:::.jags_coordinates(list(node), list("x[2]" = 0:3), max_states = 4L)
  expected <- dbinom(2, 5, p[1], log = TRUE)
  ans <- plan$score(numeric(), function(x) dmultinom(c(2, x), prob = p, log = TRUE))
  expect_equal(ans, expected, tolerance = 1e-12)
  # The same partially observed law has this exact JAGS factorization.
  # 'seen' is a thinning of the first remaining count.
  model <- jags_test_model("model {
    x1 ~ dbin(p1, 5)
    remaining[1:2] ~ dmulti(p23[], 5 - x1)
    seen ~ dbin(q, remaining[1])
  }", list(x1 = 2L, p1 = p[1], p23 = p[2:3], q = .7, seen = 1L))
  expected <- expected + dbinom(1, 3, .7 * p[2] / sum(p[2:3]), log = TRUE)
  expect_equal(bridge_sampler(model, max_states = 4L)$logml, expected, tolerance = 1e-12)
})

test_that("custom charts preserve the dimension of full-rank continuous nodes", {
  named <- c("a", "b")
  nodes <- list(list(name = "ab", labels = named, aliases = as.list(named), dist = "dmnorm",
                     observed = c(FALSE, FALSE), discrete = FALSE, full_rank = TRUE))
  draws <- matrix(0, 4L, 0L)
  for (p in 0:1) {
    transform <- list(forward = function(x) matrix(0, nrow(x), p,
                          dimnames = list(NULL, if (p) "one" else NULL)),
                      inverse = function(z) c(a = 0, b = 0), log_jacobian = function(z) 0)
    plan <- bridgesampling:::.jags_coordinates(nodes, NULL, 1L, transform)
    expect_error(plan$forward(draws), "dimension")
  }
})

test_that("a positive hierarchical concentration preserves the Dirichlet face", {
  for (first in c("a", "0")) {
    code <- paste0("model {
      a ~ dgamma(2, 1)
      alpha[1] <- ", first, "
      alpha[2] <- a
      alpha[3] <- a
      p[1:3] ~ ddirch(alpha[])
      y ~ dcat(p[])
    }")
    model <- jags_test_model(code, list(y = 2L))
    nodes <- attr(jags_log_posterior(model), "nodes")
    simplex <- Filter(function(x) x$dist == "ddirch", nodes)[[1L]]
    expect_false(simplex$fixed_support)
    expect_true(simplex$fixed_face)
    draws <- rjags::coda.samples(model, c("a", "p"), n.iter = 4000L)
    set.seed(319)
    estimate <- bridge_sampler(model, draws, silent = TRUE)
    # Each active category is equally probable at every concentration.
    expect_lt(abs(estimate$logml + log(if (first == "0") 2 else 3)), .08)
  }
  variable <- jags_test_model("model {
    gate ~ dbern(.5)
    alpha[1] <- gate
    alpha[2] <- 1
    p[1:2] ~ ddirch(alpha[])
    y ~ dcat(p[])
  }", list(y = 2L))
  nodes <- attr(jags_log_posterior(variable), "nodes")
  expect_false(Filter(function(x) x$dist == "ddirch", nodes)[[1L]]$fixed_face)
  expect_error(bridgesampling:::.jags_coordinates(nodes, NULL, 16L), "fixed simplex face")
})

test_that("a mean-times-concentration Dirichlet hierarchy has the expected evidence", {
  a <- c(8, 12, 20)
  model <- jags_test_model("model {
    m[1:3] ~ ddirch(a[])
    conc ~ dgamma(12,1)
    for (k in 1:3) { alpha[k] <- conc * m[k] }
    for (j in 1:2) {
      p[j,1:3] ~ ddirch(alpha[])
      y[j] ~ dcat(p[j,1:3])
    }
  }", list(a = a, y = c(2L, 3L)))
  nodes <- attr(jags_log_posterior(model), "nodes")
  expect_true(all(vapply(Filter(function(n) n$dist == "ddirch", nodes),
                         function(n) n$fixed_face || n$fixed_support, logical(1))))
  stats::update(model, 500L, progress.bar = "none")
  draws <- rjags::coda.samples(model, c("m", "conc", "p"), n.iter = 5000L)
  set.seed(4721)
  answer <- bridge_sampler(model, draws, silent = TRUE)
  # Conditional on m the two observations are independent and each has
  # probability m[y]. The cross-moment of the parent Dirichlet is known.
  truth <- log(a[2] * a[3] / (sum(a) * (sum(a) + 1)))
  expect_lt(abs(answer$logml - truth), .08)
})

test_that("a Dirichlet regression accepts finite inner-product predictors", {
  X <- rbind(c(1, -1), c(1, 1))
  y <- c(1L, 2L)
  model <- jags_test_model("model {
    for (k in 1:2) { for (j in 1:2) { B[j,k] ~ dnorm(0, 4) } }
    for (i in 1:2) {
      for (k in 1:2) { log(alpha[i,k]) <- inprod(B[,k], X[i,]) }
      p[i,1:2] ~ ddirch(alpha[i,])
      y[i] ~ dcat(p[i,])
    }
  }", list(X = X, y = y))
  score <- jags_log_posterior(model)
  nodes <- Filter(function(n) n$dist == "ddirch", attr(score, "nodes"))
  expect_length(nodes, 2L)
  expect_true(all(vapply(nodes, function(n) n$fixed_face, logical(1))))
  B <- cbind(c(-.2, .5), c(.4, -.1))
  p <- rbind(c(.4, .6), c(.2, .8))
  point <- setNames(c(B, p), c("B[1,1]", "B[2,1]", "B[1,2]", "B[2,2]",
                                "p[1,1]", "p[2,1]", "p[1,2]", "p[2,2]"))
  alpha <- exp(X %*% B)
  expected <- sum(dnorm(B, sd = .5, log = TRUE)) + sum(lgamma(rowSums(alpha))) -
    sum(lgamma(alpha)) + sum((alpha - 1) * log(p)) + sum(log(p[cbind(1:2, y)]))
  expect_equal(score(point), expected, tolerance = 1e-12)
  point["B[1,1]"] <- -1000
  expect_error(score(point), "simplex face|concentration")

  # With g = 0 the log predictor can be -Inf, so its exponential can have
  # an atom at zero. The same dot product cannot certify this simplex face.
  gated <- jags_test_model("model {
    g ~ dbern(.75)
    B[1] <- log(g)
    B[2] <- 0
    log(alpha[1]) <- inprod(B[], x[])
    alpha[2] <- 1
    p[1:2] ~ ddirch(alpha)
    y ~ dcat(p)
  }", list(x = c(1, 1), y = 2L))
  expect_error(bridge_sampler(gated), "fixed simplex face")
})

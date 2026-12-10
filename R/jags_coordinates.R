# All nonnegative count vectors of length k with the specified total, starting
# with the total in the first category. The caller has checked the state cap.
.jags_count_compositions <- function(total, k, n) {
  states <- matrix(0, n, k)
  x <- numeric(k)
  x[1L] <- total
  for (i in seq_len(n)) {
    states[i, ] <- x
    if (i == n) break
    j <- max(which(x[-k] > 0))
    carry <- x[k]
    x[k] <- 0
    x[j] <- x[j] - 1
    x[j + 1L] <- carry + 1
  }
  states
}

# The native evaluator takes unobserved scalar cells in graph order, including
# redundant cells of structured nodes. The bridge takes independent real
# coordinates. Keep the two layouts separate and apply the Jacobian here.
.jags_coordinates <- function(nodes, discrete, max_states, transform = NULL) {
  if (!is.numeric(max_states) || length(max_states) != 1L ||
      !is.finite(max_states) || max_states < 1 || max_states != floor(max_states) ||
      max_states > .Machine$integer.max) {
    .jags_stop("max_states must be a positive, representable integer.")
  }
  if (!is.null(discrete) && (!is.list(discrete) || (length(discrete) &&
      (is.null(names(discrete)) || anyNA(names(discrete)) ||
       any(!nzchar(names(discrete))) || anyDuplicated(names(discrete)))))) {
    .jags_stop("discrete must be a list of integer supports with unique node names.")
  }
  if (!is.null(transform)) {
    required <- c("forward", "inverse", "log_jacobian")
    if (!is.list(transform) || !all(vapply(transform[required], is.function, logical(1)))) {
      .jags_stop("transform must provide forward(), inverse(), and log_jacobian().")
    }
  }

  raw_names <- unlist(lapply(nodes, function(s) s$labels[!s$observed]), use.names = FALSE)
  raw_names <- as.character(raw_names)
  if (anyNA(raw_names) || any(!nzchar(raw_names)) || anyDuplicated(raw_names)) {
    .jags_stop("The unobserved JAGS cells need unique, nonempty names.")
  }
  # Scalar and full-rank array nodes share a single, vectorized transformation.
  lower <- upper <- rep(NA_real_, length(raw_names))
  real_cells <- logical(length(raw_names))
  aliases <- stats::setNames(vector("list", length(raw_names)), raw_names)
  blocks <- list()
  domains <- list()
  discrete_indices <- integer()
  specified <- character()
  covers <- list(lower = lower, upper = upper)
  state_count <- 1
  min_dimension <- max_dimension <- 0
  for (node in nodes) {
    free <- which(!node$observed)
    if (!length(free)) next
    labels <- node$labels[free]
    at <- match(labels, raw_names)
    for (j in seq_along(free)) {
      aliases[[at[j]]] <- unique(c(labels[j], node$aliases[[free[j]]]))
    }
    if (node$discrete) {
      multinomial <- node$dist %in% c("dmulti", "dmultinom")
      if (length(node$labels) > 1L && !multinomial && !node$full_rank) {
        .jags_stop("Unknown discrete geometry for ", node$name, ". Supply a marginalized model.")
      }
      fixed_count <- multinomial && node$fixed_support
      if (fixed_count) {
        # The maximum over ALL cells is the fixed size. A single cell can
        # report zero support at the initial probabilities and acquire mass
        # at another state. Observed counts stay fixed in every completion.
        remaining <- max(node$upper) - sum(node$value[node$observed])
        if (!is.finite(remaining) || remaining < 0 || remaining != floor(remaining) || remaining >= 2^53) {
          .jags_stop("Invalid remaining multinomial count for ", node$name, ".")
        }
      }
      for (j in seq_along(free)) {
        cell <- at[j]
        name <- labels[j]
        lo <- ceiling(node$lower[free[j]])
        hi <- floor(node$upper[free[j]])
        if (fixed_count) {
          lo <- if (length(free) == 1L) remaining else 0
          hi <- remaining
        }
        keys <- aliases[[cell]]
        if (length(node$labels) == 1L) keys <- c(keys, node$name)
        key <- intersect(keys, names(discrete))
        if (length(key) > 1L) .jags_stop("Multiple discrete specifications for ", name, ".")
        if (length(key)) {
          values <- discrete[[key]]
          if (!is.numeric(values) || !length(values) || any(!is.finite(values)) ||
              any(abs(values) >= 2^53) || any(values != floor(values)) || anyDuplicated(values)) {
            .jags_stop("Supply distinct, exactly representable integers for ", name, ".")
          }
          values <- sort(as.double(values))
          if (any(diff(values) != 1)) .jags_stop("Supply a contiguous state cover for ", name, ".")
          if (!all(is.finite(c(lo, hi))) || lo < values[1] || hi > values[length(values)]) {
            .jags_stop("The discrete cover omits states of ", name, ".")
          }
          specified <- c(specified, key)
          # Fixed-size compositions below already exhaust all feasible counts.
          # Recheck covers for other laws at the proposed parent values.
          if (!fixed_count) {
            covers$lower[cell] <- lo <- values[1]
            covers$upper[cell] <- hi <- values[length(values)]
          }
        } else if (!node$fixed_support || !all(is.finite(c(lo, hi)))) {
          .jags_stop("Node ", name, " needs an exhaustive finite discrete cover or a marginalized model.")
        }
        if (!fixed_count) {
          n <- hi - lo + 1
          if (n < 1 || max(abs(c(lo, hi))) >= 2^53 || n > floor(max_states / state_count)) {
            .jags_stop("Cannot enumerate the discrete support of ", name, " within max_states.")
          }
          state_count <- state_count * n
          domains[[length(domains) + 1L]] <- matrix(seq(lo, hi), ncol = 1L)
        }
      }
      if (fixed_count) {
        ways <- round(choose(remaining + length(free) - 1, length(free) - 1))
        if (!is.finite(ways) || ways > floor(max_states / state_count)) {
          .jags_stop("Cannot enumerate the discrete support of ", node$name, " within max_states.")
        }
        state_count <- state_count * ways
        domains[[length(domains) + 1L]] <- .jags_count_compositions(remaining, length(free), ways)
      }
      discrete_indices <- c(discrete_indices, at)
      next
    }
    if (!is.null(transform)) {
      # For known geometry, the number of real coordinates is intrinsic to
      # the block and cannot be changed by a custom parameterization.
      rank <- if (node$full_rank) {
        length(free)
      } else if (node$dist %in% c("ddirch", "ddirich") &&
                 (node$fixed_support || isTRUE(node$fixed_face))) {
        max(0, sum(node$upper[free] > 0) - 1)
      } else if (node$dist == "dwish" && !any(node$observed)) {
        node$dim[1] * (as.double(node$dim[1]) + 1) / 2
      }
      if (!is.null(rank)) min_dimension <- min_dimension + rank
      max_dimension <- max_dimension + if (is.null(rank)) length(free) else rank
      next
    }
    if (node$dist %in% c("ddirch", "ddirich")) {
      if (!node$fixed_support && !isTRUE(node$fixed_face)) {
        .jags_stop("Cannot establish a fixed simplex face for ", node$name, ". ",
                   "Supply a transform for a known fixed face, or an equivalent ",
                   "marginalized model if the face can change.")
      }
      active <- which(!node$observed & node$upper > 0)
      mass <- 1 - sum(node$value[node$observed])
      if (length(active) && (!is.finite(mass) || mass <= 0)) {
        .jags_stop("No positive simplex mass remains for ", node$name, ".")
      }
      active_at <- at[match(active, free)]
      blocks[[length(blocks) + 1L]] <- list(type = "simplex", name = node$name,
        at = active_at, z = utils::head(active_at, -1L), mass = mass,
        zeros = setdiff(at, active_at))
    } else if (node$dist == "dwish") {
      if (any(node$observed) || length(node$dim) != 2L || node$dim[1] != node$dim[2]) {
        .jags_stop("Wishart node ", node$name, " needs a full square matrix or a custom transform.")
      }
      d <- node$dim[1]
      positions <- matrix(at, d, d)
      triangle <- lower.tri(positions, diag = TRUE)
      coords <- positions[triangle]
      mirror <- t(positions)[triangle]
      for (j in seq_along(coords)) {
        aliases[[coords[j]]] <- unique(c(aliases[[coords[j]]], aliases[[mirror[j]]]))
      }
      blocks[[length(blocks) + 1L]] <- list(type = "wishart", name = node$name,
        at = at, z = coords, d = d, triangle = triangle)
    } else {
      if (!node$full_rank) {
        .jags_stop("Unknown constrained geometry for ", node$name, " (", node$dist, "). Supply a transform.")
      }
      real_cells[at] <- TRUE
      # For parent-dependent support, the native evaluator checks the bounds at
      # the proposed parents, including separately for each discrete branch.
      lower[at] <- if (node$fixed_support) node$lower[free] else -Inf
      upper[at] <- if (node$fixed_support) node$upper[free] else Inf
      if (anyNA(lower[at]) || anyNA(upper[at]) || any(lower[at] >= upper[at])) {
        .jags_stop("Invalid full-rank coordinate bounds for ", node$name, ".")
      }
    }
  }
  unknown <- setdiff(names(discrete), specified)
  if (length(unknown)) .jags_stop("Unknown discrete node ", unknown[1], ".")
  covers <- if (any(!is.na(covers$lower))) covers else NULL
  states <- if (length(domains)) {
    rows <- lapply(domains, function(x) seq_len(nrow(x)))
    combinations <- do.call(expand.grid, c(rows, list(KEEP.OUT.ATTRS = FALSE)))
    do.call(cbind, Map(function(x, i) x[i, , drop = FALSE], domains, combinations))
  } else matrix(numeric(), 1L, 0L)

  real <- which(real_cells)
  low <- real[is.finite(lower[real]) & !is.finite(upper[real])]
  high <- real[!is.finite(lower[real]) & is.finite(upper[real])]
  bounded <- real[is.finite(lower[real]) & is.finite(upper[real])]
  if (any(!is.finite(upper[bounded] - lower[bounded]))) {
    .jags_stop("A finite JAGS interval is too wide to transform in double precision.")
  }
  active <- sort(c(real, unlist(lapply(blocks, "[[", "z"), use.names = FALSE)))
  draw_names <- raw_names[active]
  continuous <- setdiff(seq_along(raw_names), discrete_indices)
  z_names <- if (is.null(transform)) draw_names else NULL

  same_values <- function(x, y) {
    all(abs(x - y) <= 64 * .Machine$double.eps +
          sqrt(.Machine$double.eps) * pmax(abs(x), abs(y)))
  }
  inverse_custom <- function(z) {
    x <- transform$inverse(z)
    expected <- raw_names[continuous]
    if (!is.numeric(x) || !is.null(dim(x)) || length(x) != length(expected) ||
        !setequal(names(x), expected) || any(!is.finite(x))) {
      .jags_stop("transform$inverse must return the finite named values of every unobserved continuous JAGS cell.")
    }
    x[expected]
  }

  forward <- function(draws) {
    if (!is.matrix(draws) || !is.numeric(draws) || anyDuplicated(colnames(draws))) {
      .jags_stop("Expected a numeric draw matrix with unique cell names.")
    }
    # One underlying node can have several monitored names. Preserve any one
    # of them, but diagnose incompatible simultaneous readouts.
    result <- matrix(NA_real_, nrow(draws), length(raw_names), dimnames = list(NULL, raw_names))
    available <- logical(length(raw_names))
    for (i in continuous) {
      cols <- intersect(aliases[[i]], colnames(draws))
      if (!length(cols)) next
      value <- draws[, cols[1]]
      if (any(!is.finite(value))) .jags_stop("Nonfinite posterior values for ", cols[1], ".")
      for (other in cols[-1L]) {
        alternative <- draws[, other]
        if (any(!is.finite(alternative)) || !same_values(value, alternative)) {
          .jags_stop("Inconsistent posterior aliases ", cols[1], " and ", other, ".")
        }
      }
      available[i] <- TRUE
      result[, i] <- value
    }
    if (!is.null(transform)) {
      z <- transform$forward(draws)
      if (!is.matrix(z) || !is.numeric(z) || nrow(z) != nrow(draws) || any(!is.finite(z)) ||
          (ncol(z) > 0L && (is.null(colnames(z)) || anyNA(colnames(z)) ||
                             any(!nzchar(colnames(z))) || anyDuplicated(colnames(z))))) {
        .jags_stop("transform$forward must return a finite named real matrix with one row per draw.")
      }
      if (ncol(z) < min_dimension || ncol(z) > max_dimension) {
        .jags_stop("Custom bridge dimension ", ncol(z),
                   " is incompatible with the model's continuous coordinates (",
                   min_dimension, " to ", max_dimension, ").")
      }
      names_out <- as.character(colnames(z))
      if (!is.null(z_names) && !identical(z_names, names_out)) .jags_stop("Inconsistent transform column names.")
      present <- available[continuous]
      for (i in seq_len(nrow(z))) {
        natural <- inverse_custom(stats::setNames(as.numeric(z[i, ]), names_out))
        if (any(present) && !same_values(natural[present], result[i, continuous[present]])) {
          .jags_stop("The custom inverse does not reconstruct the monitored JAGS cells at posterior row ", i, ".")
        }
      }
      z_names <<- names_out
      return(z)
    }
    absent <- real[!available[real]]
    if (length(absent)) .jags_stop("Posterior draws are missing ", raw_names[absent[1]], ".")
    for (i in low) result[, i] <- log(result[, i] - lower[i])
    for (i in high) result[, i] <- log(upper[i] - result[, i])
    for (i in bounded) {
      x <- result[, i]
      result[, i] <- log(x - lower[i]) - log(upper[i] - x)
    }
    for (b in blocks) {
      if (b$type == "simplex") {
        zero <- b$zeros[available[b$zeros]]
        if (length(zero) && any(result[, zero] != 0)) {
          .jags_stop("Structural zero simplex cell is nonzero for ", b$name, ".")
        }
        if (!length(b$at)) next
        missing <- b$at[!available[b$at]]
        if (length(missing) > 1L) .jags_stop("Missing posterior simplex cells for ", b$name, ".")
        if (length(missing)) {
          given <- setdiff(b$at, missing)
          result[, missing] <- b$mass - rowSums(result[, given, drop = FALSE])
        }
        weights <- result[, b$at, drop = FALSE]
        if (any(weights <= 0) || !same_values(rowSums(weights), b$mass)) {
          .jags_stop("Invalid posterior simplex or redundant reference cell for ", b$name, ".")
        }
        if (length(b$z)) {
          result[, b$z] <- log(result[, b$z, drop = FALSE]) - log(weights[, ncol(weights)])
        }
      } else {
        absent <- b$z[!available[b$z]]
        if (length(absent)) .jags_stop("Posterior draws are missing ", raw_names[absent[1]], ".")
        cells <- result[, b$z, drop = FALSE]
        for (i in seq_len(nrow(cells))) {
          x <- matrix(0, b$d, b$d)
          x[b$triangle] <- cells[i, ]
          x[!b$triangle] <- t(x)[!b$triangle]
          L <- tryCatch(t(chol(x)), error = function(e) .jags_stop("Non-positive-definite draw for ", b$name, "."))
          diag(L) <- log(diag(L))
          result[i, b$z] <- L[b$triangle]
        }
      }
    }
    z <- result[, active, drop = FALSE]
    if (any(!is.finite(z))) .jags_stop("Posterior coordinates lie outside the open bridge support.")
    z
  }

  score <- function(z, eval_raw) {
    if (is.null(z_names) && !is.null(transform)) .jags_stop("Call the custom forward transform first.")
    if (!is.numeric(z) || length(z) != length(z_names) || any(!is.finite(z))) {
      .jags_stop("Expected one finite real proposal with the bridge coordinate dimension.")
    }
    if (!is.null(names(z))) {
      if (!setequal(names(z), z_names)) .jags_stop("Incorrect bridge proposal names.")
      z <- z[z_names]
    } else names(z) <- z_names
    raw <- numeric(length(raw_names))
    if (!is.null(transform)) {
      raw[continuous] <- inverse_custom(z)
      log_jac <- transform$log_jacobian(z)
      if (!is.numeric(log_jac) || length(log_jac) != 1L || !is.finite(log_jac)) {
        .jags_stop("transform$log_jacobian must return one finite log absolute Jacobian.")
      }
    } else {
      raw[active] <- z
      log_jac <- sum(raw[c(low, high)])
      raw[low] <- lower[low] + exp(raw[low])
      raw[high] <- upper[high] - exp(raw[high])
      if (length(bounded)) {
        v <- raw[bounded]
        width <- upper[bounded] - lower[bounded]
        log_jac <- log_jac + sum(log(width) + stats::plogis(v, log.p = TRUE) +
                                     stats::plogis(-v, log.p = TRUE))
        raw[bounded] <- lower[bounded] * stats::plogis(-v) + upper[bounded] * stats::plogis(v)
      }
      if (any(!is.finite(raw[real])) || any(raw[real] <= lower[real] | raw[real] >= upper[real])) {
        .jags_stop("A proposal cannot be represented inside its coordinate bounds.")
      }
      for (b in blocks) {
        if (b$type == "simplex") {
          if (!length(b$at)) next
          logp <- c(raw[b$z], 0)
          logp <- logp - max(logp)
          logp <- logp - log(sum(exp(logp)))
          raw[b$at] <- b$mass * exp(logp)
          if (any(raw[b$at] == 0)) .jags_stop("Unrepresentable simplex proposal for ", b$name, ".")
          log_jac <- log_jac + length(b$z) * log(b$mass) + sum(logp)
        } else {
          L <- matrix(0, b$d, b$d)
          L[b$triangle] <- raw[b$z]
          diagonal <- diag(L)
          log_jac <- log_jac + b$d * log(2) + sum((b$d + 2 - seq_len(b$d)) * diagonal)
          diag(L) <- exp(diagonal)
          proposed <- tcrossprod(L)
          if (any(!is.finite(proposed)) || any(diag(L) == 0)) .jags_stop("Unrepresentable Wishart proposal for ", b$name, ".")
          raw[b$at] <- as.vector(proposed)
        }
      }
    }
    if (!is.finite(log_jac)) .jags_stop("Unrepresentable log Jacobian at the proposed coordinates.")
    if (!length(discrete_indices)) return(eval_raw(raw) + log_jac)
    log_mass <- numeric(nrow(states))
    for (i in seq_along(log_mass)) {
      raw[discrete_indices] <- states[i, ]
      log_mass[i] <- eval_raw(raw)
    }
    largest <- max(log_mass)
    if (!is.finite(largest)) return(largest)
    largest + log(sum(exp(log_mass - largest))) + log_jac
  }
  list(draw_names = draw_names, forward = forward, score = score, covers = covers)
}

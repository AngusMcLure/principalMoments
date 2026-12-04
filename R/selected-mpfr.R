# Newton correction with ordered support and positive weights. No clipping.
mp_correct <- function(z, orders, target, ends, r, bits, maxit, budget = NULL, accuracy = 1e-8) {
  n <- length(z) - r
  scale <- abs(target)
  scale[scale == 0] <- mp_value(2, bits)^(-bits / 2)
  unpack <- function(z) c(z[n + seq_len(r)], ends)
  admissible <- function(z) {
    x <- z[n + seq_len(r)]
    all(z[seq_len(n)] > 0) && all(x > 0 & x < 1) && all(diff(x) > 0)
  }
  goal <- mp_value(accuracy, bits) / 100
  for (iteration in seq_len(maxit)) {
    if (!is.null(budget)) {
      budget$remaining <- budget$remaining - 1L
      if (budget$remaining < 0) stop("Continuation work budget exhausted; increase maxit or reduce dimension.", call. = FALSE)
    }
    x <- unpack(z)
    b <- mp_basis(orders, x)
    f <- methods::as(b %*% z[seq_len(n)], "mpfr") - target
    derivative <- mp_outer(orders, x[seq_len(r)], function(k, y) {
      k * y^Rmpfr::pmax(k - 1, 0)
    })
    for (j in seq_len(r)) derivative[, j] <- derivative[, j] * z[j]
    jac <- Rmpfr::cbind(b, derivative)
    logarithmic <- min(z) < mp_value("1e-8", bits)
    if (logarithmic) for (j in seq_along(z)) jac[, j] <- jac[, j] * z[j]
    step <- tryCatch(mp_solve(jac, -f), error = function(e) NULL)
    if (is.null(step)) {
      return(NULL)
    }
    if (max(abs(f / scale)) < goal && max(abs(step)) < goal) {
      return(z)
    }
    improved <- FALSE
    alpha <- mp_value(1, bits)
    if (logarithmic && max(abs(step)) > 10) alpha <- 10 / max(abs(step))
    for (j in 1:70) {
      candidate <- if (logarithmic) z * exp(alpha * step) else z + alpha * step
      if (admissible(candidate)) {
        new_f <- methods::as(mp_basis(orders, unpack(candidate)) %*% candidate[seq_len(n)], "mpfr") - target
        if (max(abs(new_f / scale)) < max(abs(f / scale))) {
          z <- candidate
          improved <- TRUE
          break
        }
      }
      alpha <- alpha / 2
    }
    if (!improved) {
      return(NULL)
    }
  }
  NULL
}

mp_selected <- function(moments, orders, bits, maxit, warm = NULL, accuracy = 1e-8) {
  d <- length(orders)
  e <- c(mp_value(0, bits), mp_value(orders, bits) / orders[1])
  target <- c(mp_value(1, bits), moments)
  start <- NULL
  out <- list()
  budget <- new.env(parent = emptyenv())
  budget$remaining <- 4L * maxit
  for (side in c("lower", "upper")) {
    upper <- side == "upper"
    r <- if (d %% 2L) (d + 1L) / 2L - as.integer(upper) else d / 2L
    ends <- if (d %% 2L) {
      if (upper) c(0, 1) else numeric()
    } else {
      as.numeric(upper)
    }
    ends <- mp_value(ends, bits)
    if (!is.null(warm)) {
      candidate <- warm[[side]]
      interior <- which(candidate$nodes > 0 & candidate$nodes < 1)
      endpoint <- which(candidate$nodes == 0 | candidate$nodes == 1)
      if (length(interior) == r && length(candidate$weights) == r + length(ends) &&
        all(candidate$weights > 0)) {
        initial <- c(
          mp_value(candidate$weights[c(interior, endpoint)], bits),
          mp_value(candidate$nodes[interior], bits)^orders[1]
        )
        corrected <- mp_correct(initial, e, target, ends, r, bits, min(maxit, 20L), budget, accuracy)
        if (!is.null(corrected)) {
          n <- length(corrected) - r
          nodes <- c(corrected[n + seq_len(r)], ends)
          idx <- order(nodes)
          out[[side]] <- list(
            nodes = nodes[idx]^(1 / mp_value(orders[1], bits)),
            weights = corrected[seq_len(n)][idx]
          )
          next
        }
      }
    }
    if (is.null(start)) start <- mp_consecutive(1 / mp_value(1:(d + 1L), bits), bits)
    rule <- start[[side]]
    interiors <- which(rule$nodes > 0 & rule$nodes < 1)
    endpoints <- which(rule$nodes == 0 | rule$nodes == 1)
    z <- c(rule$weights[c(interiors, endpoints)], rule$nodes[interiors])
    # Stage 1: deform consecutive exponents to the selected system for Uniform Y.
    # Stage 2: deform the uniform moment vector to the supplied target vector.
    for (stage in 1:2) {
      t <- 0
      dt <- if (stage == 1) 0.25 else 2
      base_end <- max(16, ceiling(mp_num(-log2(min(target[target > 0])))) + 4)
      end_t <- if (stage == 1) 1 else max(base_end, ceiling(bits * 0.6))
      next_probe <- base_end
      steps <- 0L
      while (t < end_t) {
        steps <- steps + 1L
        if (steps > 256L || dt < 2^-25) {
          stop("Unresolved generalized continuation; input may be ill-conditioned or on a boundary.",
            call. = FALSE
          )
        }
        next_t <- min(end_t, t + dt)
        exponents <- if (stage == 1) (1 - next_t) * mp_value(0:d, bits) + next_t * e else e
        mix <- if (next_t == end_t) mp_value(0, bits) else mp_value(2, bits)^(-next_t)
        wanted <- if (stage == 1) {
          1 / (1 + exponents)
        } else {
          mix / (1 + e) + (1 - mix) * target
        }
        next_z <- mp_correct(z, exponents, wanted, ends, r, bits, maxit, budget, accuracy)
        if (is.null(next_z)) {
          dt <- dt / 2
        } else {
          z <- next_z
          t <- next_t
          if (stage == 2 && t >= next_probe && t < end_t) {
            final_z <- mp_correct(z, e, target, ends, r, bits, min(maxit, 20L), budget, accuracy)
            if (!is.null(final_z)) {
              z <- final_z
              break
            }
            next_probe <- t + 16
          }
          dt <- min(if (stage == 1) 0.5 else 4, dt * 1.5)
        }
      }
    }
    n <- length(z) - r
    nodes <- c(z[n + seq_len(r)], ends)
    idx <- order(nodes)
    out[[side]] <- list(nodes = nodes[idx]^(1 / mp_value(orders[1], bits)), weights = z[seq_len(n)][idx])
  }
  out
}

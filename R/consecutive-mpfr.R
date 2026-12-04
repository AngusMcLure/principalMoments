# Stieltjes recurrence from moments, evaluated entirely at working precision.
mp_gauss <- function(m, n, bits) {
  if (!n) {
    return(list(nodes = mp_zeros(0, bits), weights = mp_zeros(0, bits)))
  }
  if (n == 1L) {
    return(list(nodes = m[2] / m[1], weights = m[1]))
  }
  if (m[1] <= 0) stop("Infeasible or unresolved modified moments.", call. = FALSE)
  inner <- function(p, q, shift = 0L) {
    indices <- outer(seq_along(p), seq_along(q), `+`) - 1L + shift
    sum(mp_outer(p, q) * m[indices])
  }
  alpha <- beta <- mp_zeros(n, bits)
  p <- mp_value(1, bits) / sqrt(m[1])
  previous <- mp_zeros(1, bits)
  for (j in seq_len(n)) {
    alpha[j] <- inner(p, p, 1L)
    if (j < n) {
      xp <- c(mp_value(0, bits), p)
      padded <- c(p, mp_value(0, bits))
      old <- c(previous, mp_zeros(length(xp) - length(previous), bits))
      next_p <- xp - alpha[j] * padded - beta[j] * old
      norm2 <- inner(next_p, next_p)
      if (norm2 <= 0) {
        stop("Infeasible or unresolved recurrence; use more accurate moments.",
          call. = FALSE
        )
      }
      beta[j + 1L] <- sqrt(norm2)
      previous <- p
      p <- next_p / beta[j + 1L]
    }
  }
  jac <- diag(mp_num(alpha), n)
  for (j in 2:n) jac[j, j - 1L] <- jac[j - 1L, j] <- mp_num(beta[j])
  nodes <- mp_value(sort(eigen(jac, symmetric = TRUE, only.values = TRUE)$values), bits)
  evaluate <- function(x) {
    a <- da <- mp_value(0, bits)
    b <- 1 / sqrt(m[1])
    db <- mp_value(0, bits)
    squares <- b * b
    for (j in seq_len(n)) {
      f <- (x - alpha[j]) * b - beta[j] * a
      df <- b + (x - alpha[j]) * db - beta[j] * da
      if (j < n) {
        a <- b
        da <- db
        b <- f / beta[j + 1L]
        db <- df / beta[j + 1L]
        squares <- squares + b * b
      }
    }
    list(f = f, df = df, weight = 1 / squares)
  }
  weights <- mp_zeros(n, bits)
  eps <- mp_value(2, bits)^(-bits + 24L)
  for (i in seq_len(n)) {
    for (j in 1:30) {
      val <- evaluate(nodes[i])
      correction <- val$f / val$df
      nodes[i] <- nodes[i] - correction
      if (abs(correction) < eps) break
    }
    weights[i] <- evaluate(nodes[i])$weight
  }
  if (any(nodes <= 0 | nodes >= 1) || any(diff(nodes) <= 0) || any(weights <= 0)) {
    stop("Unresolved quadrature support at working precision.", call. = FALSE)
  }
  list(nodes = nodes, weights = weights)
}

mp_consecutive <- function(m, bits) {
  d <- length(m) - 1L
  if (d %% 2L) {
    n <- (d + 1L) / 2L
    lower <- mp_gauss(m, n, bits)
    r <- n - 1L
    t <- if (r) m[2:(2 * r + 1)] - m[3:(2 * r + 2)] else mp_zeros(0, bits)
    upper <- mp_gauss(t, r, bits)
    w <- upper$weights / (upper$nodes * (1 - upper$nodes))
    right <- m[2] - sum(w * upper$nodes)
    upper <- list(
      nodes = c(mp_value(0, bits), upper$nodes, mp_value(1, bits)),
      weights = c(1 - sum(w) - right, w, right)
    )
  } else {
    n <- d / 2L
    lower <- mp_gauss(m[2:(2 * n + 1)], n, bits)
    w <- lower$weights / lower$nodes
    lower <- list(nodes = c(mp_value(0, bits), lower$nodes), weights = c(1 - sum(w), w))
    upper <- mp_gauss(m[1:(2 * n)] - m[2:(2 * n + 1)], n, bits)
    w <- upper$weights / (1 - upper$nodes)
    upper <- list(nodes = c(upper$nodes, mp_value(1, bits)), weights = c(w, 1 - sum(w)))
  }
  list(lower = lower, upper = upper)
}

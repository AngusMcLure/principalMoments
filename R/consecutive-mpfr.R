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
  gaussian <- function(m, n) mp_gauss(m, n, bits)
  zero <- mp_value(0, bits)
  one <- mp_value(1, bits)
  list(
    lower = consecutive_principal_rule(m, FALSE, gaussian, zero, one),
    upper = consecutive_principal_rule(m, TRUE, gaussian, zero, one)
  )
}

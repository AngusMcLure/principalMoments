# Shared mathematical structure of the principal rules on [0, 1].
# The count is the number of free interior nodes, not the total node count.
principal_support_pattern <- function(d, upper) {
  if (d %% 2L) {
    list(
      interior = (d + 1L) / 2L - as.integer(upper),
      endpoints = if (upper) c(0, 1) else numeric()
    )
  } else {
    list(interior = d / 2L, endpoints = if (upper) 1 else 0)
  }
}

consecutive_power_orders <- function(orders) {
  all(orders / orders[1] == seq_along(orders))
}

point_mass_rule <- function(point, one = 1) {
  list(nodes = point, weights = one)
}

endpoint_mixture_rule <- function(mean, endpoints = c(0, 1)) {
  list(nodes = endpoints, weights = c(1 - mean, mean))
}

# Gaussian quadrature of modified measures, followed by recovery of endpoint
# masses. The Gaussian solver and final validation belong to each backend.
# Supply precision-matched endpoints for MPFR so the resulting nodes retain
# their precision. Keep the arithmetic order of the original formulas.
consecutive_principal_rule <- function(m, upper, gaussian, zero = 0, one = 1) {
  d <- length(m) - 1L
  pattern <- principal_support_pattern(d, upper)
  r <- pattern$interior
  ends <- pattern$endpoints
  if (!length(ends)) {
    return(gaussian(m, r))
  }
  if (length(ends) == 2L) {
    # With only the first moment the Lobatto rule has no interior nodes.
    if (!r) return(endpoint_mixture_rule(m[2], c(zero, one)))
    g <- gaussian(m[2:(2 * r + 1)] - m[3:(2 * r + 2)], r)
    w <- g$weights / (g$nodes * (1 - g$nodes))
    right <- m[2] - sum(w * g$nodes)
    return(list(
      nodes = c(zero, g$nodes, one),
      weights = c(1 - sum(w) - right, w, right)
    ))
  }
  if (!upper) {
    g <- gaussian(m[2:(2 * r + 1)], r)
    w <- g$weights / g$nodes
    return(list(nodes = c(zero, g$nodes), weights = c(1 - sum(w), w)))
  }
  g <- gaussian(m[1:(2 * r)] - m[2:(2 * r + 1)], r)
  w <- g$weights / (1 - g$nodes)
  list(nodes = c(g$nodes, one), weights = c(w, 1 - sum(w)))
}

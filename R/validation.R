# Input validation. Keep backend-specific error messages at the call sites.
finite_numeric_vector <- function(x) {
  is.numeric(x) && !is.complex(x) && is.null(dim(x)) &&
    length(x) > 0L && all(is.finite(x))
}

valid_power_orders <- function(orders, moments) {
  finite_numeric_vector(orders) && length(moments) == length(orders) &&
    all(orders > 0) && all(diff(orders) > 0)
}

valid_maxit <- function(maxit) {
  finite_numeric_vector(maxit) && length(maxit) == 1L &&
    maxit >= 1 && maxit == floor(maxit)
}

validate_precision_controls <- function(tol, precision, accuracy, max_precision) {
  for (x in list(tol, accuracy, max_precision)) {
    if (!is.numeric(x) || is.complex(x) || length(x) != 1L || !is.finite(x) || x <= 0) {
      stop("Invalid tol, accuracy or max_precision.", call. = FALSE)
    }
  }
  if (tol >= 1 || accuracy >= 1 || max_precision < 128 || max_precision != floor(max_precision)) {
    stop("Invalid tol, accuracy or max_precision.", call. = FALSE)
  }
  if (!is.null(precision) && (!is.numeric(precision) || is.complex(precision) ||
    length(precision) != 1L || !is.finite(precision) || precision < 80 ||
    precision != floor(precision) || precision > max_precision)) {
    stop("Invalid precision.", call. = FALSE)
  }
}

# Absolute residual for double-precision rules. Supply mass when required.
double_moment_residual <- function(nodes, weights, orders, target) {
  max(abs(drop(outer(orders, nodes, function(k, x) x^k) %*% weights) - target))
}

# Strict MPFR support and relative moment checks; no clipping or normalisation.
mp_rule_residuals <- function(candidate, orders, m, bits) {
  relative_residuals <- numeric()
  residuals <- vapply(candidate, function(rule) {
    f <- methods::as(mp_basis(mp_value(c(0, orders), bits), rule$nodes) %*% rule$weights, "mpfr") - c(mp_value(1, bits), m)
    if (any(rule$weights < 0) || any(rule$nodes < 0 | rule$nodes > 1)) {
      return(Inf)
    }
    target_scale <- abs(c(mp_value(1, bits), m))
    target_scale[target_scale == 0] <- 1
    relative_residuals <<- c(relative_residuals, mp_num(max(abs(f) / target_scale)))
    mp_num(max(abs(f)))
  }, numeric(1))
  list(residuals = residuals, relative_residuals = relative_residuals)
}

# Callers retain their own shape checks and acceptance inequalities.
rule_refinement_change <- function(a, b) {
  mp_num(max(abs(a$nodes - b$nodes), abs(a$weights - b$weights)))
}

validate_bound_status <- function(representations) {
  if (identical(representations$diagnostics$status, "numerical_boundary")) {
    stop("Unresolved boundary membership: cannot claim sharp bounds at input precision.", call. = FALSE)
  }
}

# Holder's inequality makes log E(X^t) convex in t. Screen adjacent
# triples, including order zero, before starting generalised quadrature.
check_power_log_convexity <- function(m, orders) {
  if (all(m == 0)) return(invisible(NULL))
  if (any(m == 0)) {
    stop("Infeasible power moments: a zero moment forces all positive-order moments to vanish.",
      call. = FALSE
    )
  }

  # Take logs before converting to doubles so tiny MPFR moments survive.
  log_m <- c(0, mp_num(log(m)))
  powers <- c(0, orders)
  mid <- seq_along(orders)[-1L]
  left <- mid - 1L
  right <- mid + 1L
  span <- powers[right] - powers[left]
  chord <- ((powers[right] - powers[mid]) / span) * log_m[left] +
    ((powers[mid] - powers[left]) / span) * log_m[right]
  # Allow round-off in the input and chord, including point-mass equality.
  margin <- 64 * .Machine$double.eps * (1 + abs(log_m[mid]) + abs(chord))
  violation <- which(log_m[mid] > chord + margin)
  if (length(violation)) {
    i <- mid[violation[1L]]
    triple <- powers[(i - 1L):(i + 1L)]
    stop(sprintf("Infeasible power moments: log-convexity fails at orders %s.",
      paste(triple, collapse = ", ")), call. = FALSE)
  }
  invisible(NULL)
}

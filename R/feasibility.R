#' Check feasibility of power moments on the unit interval
#'
#' @param moments Vector of raw moments, excluding the zeroth moment (one).
#'   Supply finite numeric values, decimal strings, or an MPFR vector.
#' @param orders Positive, strictly increasing power orders. Defaults to consecutive integers.
#' @return A list with a character `status` and an explanatory `reason`.
#'   Status is `"feasible"`, `"infeasible"`, or `"unresolved"` at the
#'   available numerical precision. Malformed inputs raise an error.
#' @details The checker and representation constructors first check the range,
#'   monotonicity, endpoint and point-mass cases, and log-convexity of the
#'   moments. For two orders the sharp interval follows from Jensen's
#'   inequality and monotonicity.
#'
#'   For orders a, 2a, ... the checker tests the two Hausdorff matrices
#'   for the moments of X^a. For other orders it bounds each successive
#'   moment using the principal representations of the preceding moments.
#'   Ambiguous matrix ranks, failed prefix solves and comparisons too close
#'   to numerical endpoints can give `"unresolved"`. This assessment concerns
#'   the supplied moments and excludes sampling uncertainty.
#'
#'   When representations are needed, call the appropriate constructor directly.
#'   It checks the constructed rules against all supplied moments and skips
#'   the recursive feasibility test.
#' @examples
#' check_moment_feasibility(c(0.07, 0.02))
#' check_moment_feasibility(c(0.19, 0.02))
#' check_moment_feasibility(c(1/3, 1/4, 1/6), orders = c(2, 3, 5))
#' @export
check_moment_feasibility <- function(moments, orders = seq_along(moments)) {
  if (!valid_power_orders(orders, moments)) {
    stop("Supply strictly increasing positive orders, one per moment.", call. = FALSE)
  }
  m <- feasibility_inputs(moments)
  result <- screen_power_moments(m, orders)
  if (!is.null(result)) return(result)
  if (consecutive_power_orders(orders)) return(check_hausdorff_moments(m))
  check_selected_moments(m, orders)
}

# A NULL result means the caller needs a matrix test, sharp bounds, or
# construction of the requested rules. Never solve a prefix in this screen.
screen_power_moments <- function(m, orders) {
  if (any(m < 0 | m > 1)) {
    return(feasibility_result("infeasible", "A moment lies outside [0,1]."))
  }
  differences <- diff(m)
  if (any(differences > 0)) {
    return(feasibility_result("infeasible", "Moments increase with power on [0,1]."))
  }
  if (all(m == m[1L])) {
    return(feasibility_result("feasible", "An endpoint mixture reproduces the moments."))
  }
  if (any(m == 0 | m == 1)) {
    return(feasibility_result("infeasible", "A zero moment or a unit moment forces every moment to equal it."))
  }

  powers <- if (is_mp(m)) mp_value(orders, min(Rmpfr::getPrec(m))) else orders
  relative_orders <- powers / powers[1L]
  if (point_moments_at_precision(m, relative_orders)) {
    return(feasibility_result("feasible", "A point mass reproduces the moments at input precision."))
  }

  if (any(differences == 0)) {
    return(feasibility_result("infeasible", "Equal moments at two orders force all moments to be equal."))
  }

  # For two orders the log-convexity inequality through order zero is
  # exactly Jensen's lower bound. Compare on the original precision scale.
  pair <- check_second_moment(m, m[1L]^relative_orders[2L], orders)
  if (length(m) == 2L || pair$status == "infeasible") return(pair)
  violation <- check_power_log_convexity(m, orders)
  if (!is.null(violation)) return(violation)

  # Equality in Jensen's inequality determines all subsequent moments.
  if (point_moments_at_precision(m[1:2], relative_orders[1:2])) {
    predicted <- m[1L]^relative_orders
    separated <- abs(m - predicted) > feasibility_epsilon(m) * m
    if (any(separated)) {
      j <- which(separated)[1L]
      return(feasibility_result("infeasible", paste("Order", orders[j],
        "is incompatible with the point mass forced by the first two moments.")))
    }
    return(feasibility_result("unresolved", "The higher moments are too close to the point-mass boundary."))
  }
  if (pair$status == "unresolved" && !consecutive_power_orders(orders)) return(pair)
  NULL
}

# Constructors may still recover a rule in numerically ambiguous cases.
screen_for_representation <- function(m, orders) {
  result <- screen_power_moments(m, orders)
  if (identical(result$status, "infeasible")) {
    stop("Infeasible power moments: ", result$reason, call. = FALSE)
  }
  invisible(result)
}

feasibility_result <- function(status, reason) {
  list(status = status, reason = reason)
}

feasibility_inputs <- function(moments) {
  if (finite_numeric_vector(moments) && !is_mp(moments)) return(moments)
  if (is_mp(moments) && is.null(dim(moments)) && length(moments) &&
      all(is.finite(moments))) {
    bits <- max(Rmpfr::getPrec(moments))
  } else if (is.character(moments) && is.null(dim(moments)) && length(moments) &&
             !anyNA(moments) &&
             all(grepl("^[+-]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][+-]?[0-9]+)?$", moments))) {
    digits <- max(nchar(sub("[eE].*$", "", moments)))
    bits <- ceiling(digits * log2(10))
  } else {
    stop("Supply a non-empty vector of finite moments.", call. = FALSE)
  }
  # Guard digits for comparisons and matrix elimination. Keep MPFR objects
  # throughout, including when a decimal rounds to 0 or 1 as a double.
  mp_value(moments, max(160, 2 * bits + 64))
}

feasibility_epsilon <- function(m) {
  if (!is_mp(m)) return(16 * .Machine$double.eps)
  bits <- min(Rmpfr::getPrec(m))
  mp_value(2, bits)^(-bits / 2)
}

# Allow only arithmetic rounding in the reconstructed point moment. The
# working precision of parsed inputs includes guard digits beyond the input.
point_moments_at_precision <- function(m, powers) {
  predicted <- m[1L]^powers
  if (!is_mp(m)) return(all(m == predicted))
  bits <- min(Rmpfr::getPrec(m))
  all(abs(m - predicted) <= 8 * mp_value(2, bits)^(-bits) * m)
}

check_second_moment <- function(m, lower, orders) {
  gap <- m[2L] - lower
  margin <- feasibility_epsilon(m) * max(m[2L], lower)
  if (gap < -margin) {
    bound <- if (is_mp(lower)) Rmpfr::formatMpfr(lower, digits = 12L) else format(lower, digits = 12L)
    return(feasibility_result("infeasible", sprintf(
      "Order %s is below its Jensen lower bound of %s (log-convexity at orders 0, %s, %s).",
      orders[2L], bound, orders[1L], orders[2L]
    )))
  }
  if (gap > margin) {
    return(feasibility_result("feasible", "The second supplied moment lies within its sharp bounds."))
  }
  feasibility_result("unresolved", "The second moment is too close to its lower bound to classify.")
}

check_hausdorff_moments <- function(m) {
  if (is_mp(m)) {
    matrices <- localising_matrices(c(mp_value(1, min(Rmpfr::getPrec(m))), m))
    signs <- vapply(matrices, function(z) mp_psd_sign(z$matrix, feasibility_epsilon(m)),
                    integer(1))
    matrix_sign <- min(signs)
  } else {
    check <- hausdorff_spectrum(c(1, m))
    margin <- feasibility_epsilon(m) * (length(m) + 1)^2
    matrix_sign <- if (abs(check$minimum) <= margin) 0L else sign(check$minimum)
  }
  if (matrix_sign < 0) return(feasibility_result("infeasible", "A Hausdorff matrix has a negative direction."))
  if (matrix_sign > 0) return(feasibility_result("feasible", "Both Hausdorff matrices are positive definite."))
  feasibility_result("unresolved", "A Hausdorff matrix is too close to singularity to classify.")
}

# Check a symmetric MPFR matrix by diagonal pivoting and Schur complements.
# The guard band is in original matrix units on the unit interval.
mp_psd_sign <- function(a, margin) {
  repeat {
    diagonal <- a[seq.int(1L, length(a), by = nrow(a) + 1L)]
    if (any(diagonal < -margin)) return(-1L)
    pivot <- which(diagonal == max(diagonal))[1L]
    if (diagonal[pivot] <= margin) return(0L)
    if (nrow(a) == 1L) return(1L)
    column <- a[-pivot, pivot]
    a <- a[-pivot, -pivot, drop = FALSE] - mp_outer(column, column) / diagonal[pivot]
  }
}

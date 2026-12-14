#' Check feasibility of power moments on the unit interval
#'
#' @param moments Vector of raw moments, excluding the zeroth moment (one).
#'   Supply finite numeric values, decimal strings, or an MPFR vector.
#' @param orders Positive, strictly increasing power orders. Defaults to consecutive integers.
#' @return A list with a character `status` and an explanatory `reason`.
#'   Status is `"feasible"`, `"infeasible"`, or `"unresolved"` at the
#'   available numerical precision. Malformed inputs raise an error.
#' @details For orders d, 2d, ... the Hausdorff matrix conditions apply
#'   to the consecutive moments of X^d. A clearly negative direction proves
#'   infeasibility at working precision. Near-singular matrices can remain
#'   unresolved. Decimal strings and MPFR values retain their precision.
#'   For other ordered powers, the first two moments obey Jensen's inequality.
#'   Each subsequent moment must belong to the sharp interval determined by
#'   the preceding moments. A failed prefix solve or an endpoint comparison
#'   within numerical accuracy yields `"unresolved"`. The check concerns the
#'   supplied moments and excludes sampling uncertainty.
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
  if (any(m < 0 | m > 1)) {
    return(feasibility_result("infeasible", "A moment lies outside [0,1]."))
  }
  if (all(m == m[1L])) {
    return(feasibility_result("feasible", "An endpoint mixture reproduces the moments."))
  }
  if (any(diff(m) > 0)) {
    return(feasibility_result("infeasible", "Moments increase with power on [0,1]."))
  }
  if (any(m == 0 | m == 1)) {
    return(feasibility_result("infeasible", "A zero or unit moment forces all moments to equal it."))
  }
  powers <- if (is_mp(m)) mp_value(orders, min(Rmpfr::getPrec(m))) else orders
  relative_orders <- powers / powers[1L]
  if (point_moments_at_precision(m, relative_orders)) {
    return(feasibility_result("feasible", "A point mass reproduces the moments at input precision."))
  }
  if (length(m) == 2L) return(check_second_moment(m, m[1L]^relative_orders[2L]))
  if (all(relative_orders == seq_along(m))) return(check_hausdorff_moments(m))
  check_selected_moments(m, orders, relative_orders)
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

check_second_moment <- function(m, lower) {
  gap <- m[2L] - lower
  margin <- feasibility_epsilon(m) * max(m[2L], lower)
  if (gap < -margin) {
    return(feasibility_result("infeasible", paste(
      "The second supplied moment is below its Jensen lower bound of", format(lower)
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

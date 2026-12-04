#' Principal representations from selected power moments
#'
#' @inheritParams principal_representations
#' @param orders Strictly increasing finite positive real exponents, excluding 0.
#' @param maxit Maximum Newton iterations per correction; total corrections are also
#'   bounded by a budget of four times this value at each working precision.
#' @return An object inheriting from `generalised_principal_representations` and
#'   `principal_representations`, usable by [evaluate_representations()] and
#'   [power_moment_bounds()].
#' @details Support is `[0,1]`. Equally spaced powers reduce to consecutive moments.
#'   Other systems use MPFR Newton corrections with ordered nodes and positive
#'   weights. Warm starts are refined against relative moment equations; on
#'   failure, continuation first deforms a uniform quadrature's exponents and
#'   then its moments to the requested system. No clipping or missing-moment
#'   imputation is performed. Nonconvergence is not a proof of infeasibility.
#'   Numerical precision checks and local input-sensitivity estimates are not
#'   rigorous global uncertainty enclosures. Singular nontrivial boundaries can
#'   be unresolved; point masses and endpoint mixtures have analytic paths.
#' @export
#' @examples
#' reps <- generalised_principal_representations(1 / c(3, 4, 6), c(2, 3, 5))
#' power_moment_bounds(reps, 1)
generalised_principal_representations <- function(moments, orders, tol = 1e-9,
                                                  maxit = 100L, precision = NULL,
                                                  accuracy = 1e-8,
                                                  max_precision = 1024L) {
  validate_precision_controls(tol, precision, accuracy, max_precision)
  valid <- function(x) {
    is.numeric(x) && !is.complex(x) && is.null(dim(x)) &&
      length(x) > 0 && all(is.finite(x))
  }
  if (!valid(orders) || any(orders <= 0) || any(diff(orders) <= 0) ||
    length(moments) != length(orders)) {
    stop("Supply finite moments and equally long, strictly increasing positive orders.", call. = FALSE)
  }
  if (!valid(maxit) || length(maxit) != 1L || maxit < 1 || maxit != floor(maxit)) {
    stop("Invalid maxit.", call. = FALSE)
  }
  arithmetic <- all(orders / orders[1] == seq_along(orders))
  if (arithmetic) {
    result <- principal_representations(moments,
      tol = tol, precision = precision,
      accuracy = accuracy, max_precision = max_precision
    )
    if (is.null(result$high_precision)) {
      transformed <- lapply(result[c("lower", "upper")], function(rule) {
        rule$nodes <- rule$nodes^(1 / orders[1])
        rule
      })
      loss <- vapply(transformed, function(rule) {
        max(abs(drop(outer(orders, rule$nodes, function(k, x) x^k) %*%
          rule$weights) - moments))
      }, numeric(1))
      if (any(loss > tol)) {
        return(generalised_principal_representations(moments, orders, tol,
          maxit,
          precision = 128L, accuracy = accuracy,
          max_precision = max_precision
        ))
      }
      result$lower <- transformed$lower
      result$upper <- transformed$upper
    } else {
      for (side in c("lower", "upper")) {
        if (!is.null(result$precision_reference)) {
          result$precision_reference[[side]]$nodes <- result$precision_reference[[side]]$nodes^
            (1 / mp_value(orders[1], result$diagnostics$working_precision))
        }
        result$high_precision[[side]]$nodes <- result$high_precision[[side]]$nodes^(1 / mp_value(orders[1], result$diagnostics$working_precision))
        result[[side]]$nodes <- mp_num(result$high_precision[[side]]$nodes)
      }
    }
    result$orders <- orders
    if (!is.null(result$precision_reference)) {
      changes <- vapply(c("lower", "upper"), function(side) {
        a <- result$high_precision[[side]]
        b <- result$precision_reference[[side]]
        mp_num(max(abs(a$nodes - b$nodes), abs(a$weights - b$weights)))
      }, numeric(1))
      if (max(changes) > accuracy / 10) {
        stop("Unresolved power transformation: increase precision.", call. = FALSE)
      }
      result$diagnostics$refinement_change <- changes
    }
  } else {
    result <- precision_representations(moments, orders, tol, precision, accuracy,
      max_precision,
      maxit = maxit
    )
  }
  class(result) <- c("generalised_principal_representations", "principal_representations")
  result
}

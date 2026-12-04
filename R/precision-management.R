precision_representations <- function(moments, orders, tol, precision, accuracy,
                                      max_precision, consecutive = FALSE,
                                      maxit = 100L) {
  numeric_input <- is.numeric(moments) && !is_mp(moments)
  if ((!numeric_input && !is.character(moments) && !is_mp(moments)) ||
    is.complex(moments) || !is.null(dim(moments)) || !length(moments)) {
    stop("Supply a non-empty vector of finite moments.", call. = FALSE)
  }
  for (x in list(tol, accuracy, max_precision)) {
    if (!is.numeric(x) || is.complex(x) || length(x) != 1L || !is.finite(x) || x <= 0) {
      stop("Invalid tol, accuracy or max_precision.", call. = FALSE)
    }
  }
  if (tol >= 1 || accuracy >= 1 || max_precision < 128 || max_precision != floor(max_precision)) {
    stop("Invalid tol, accuracy or max_precision.", call. = FALSE)
  }
  if (!is.null(precision) && (!is.numeric(precision) || length(precision) != 1L ||
    !is.finite(precision) || precision < 80 || precision != floor(precision) || precision > max_precision)) {
    stop("Invalid precision.", call. = FALSE)
  }
  input_bits <- if (is_mp(moments)) min(Rmpfr::getPrec(moments)) else if (numeric_input) 53L else NA_integer_
  supplied_bits <- if (is_mp(moments)) {
    input_bits
  } else if (is.character(moments)) {
    digits <- nchar(gsub("[^0-9]", "", sub("[eE].*$", "", moments)))
    ceiling(max(digits) * log2(10))
  } else {
    53L
  }
  bits <- if (is.null(precision)) {
    # Avoid needlessly rounding accurate input down to a precision at which
    # its nearly-boundary moment vector may appear infeasible. Reserve room
    # for the independent refinement calculation.
    max(80L, min(floor(max_precision / 2L), max(128L, 4L * length(orders) + 64L, supplied_bits)))
  } else {
    precision
  }
  bits <- min(bits, max_precision)
  previous <- NULL
  warm <- if (!consecutive) {
    tryCatch(suppressWarnings(generalised_double(
      mp_num(mp_value(moments, 128)),
      orders, tol, maxit
    )), error = function(e) NULL)
  } else {
    NULL
  }
  if (numeric_input && !is.null(warm) && isTRUE(warm$boundary)) {
    warm$diagnostics$status <- "boundary_at_input_precision"
    warm$diagnostics$input_precision <- 53L
    warm$diagnostics$working_precision <- 53L
    return(warm)
  }
  last_error <- "precision refinement did not converge"
  repeat {
    m <- tryCatch(mp_value(moments, bits), error = function(e) NULL)
    if (is.null(m) || any(!is.finite(m)) || any(m < 0 | m > 1) || any(diff(m) > 0)) {
      stop("Infeasible or invalid moments on [0,1].", call. = FALSE)
    }
    candidate <- tryCatch(
      {
        # Exact endpoint mixtures and point masses (verified against every power).
        p <- m[1]^(1 / mp_value(orders[1], bits))
        predicted <- p^orders
        eps <- mp_value(2, bits)^(-bits + 12L)
        point <- length(m) > 1L && all(abs(predicted - m) <= eps * Rmpfr::pmax(abs(m), abs(predicted)))
        if (all(m == m[1]) && (length(m) > 1L || m[1] == 0 || m[1] == 1)) {
          rule <- list(nodes = mp_value(c(0, 1), bits), weights = c(1 - m[1], m[1]))
          keep <- rule$weights > 0
          rule <- lapply(rule, function(x) x[keep])
          list(lower = rule, upper = rule)
        } else if (point) {
          rule <- list(nodes = p, weights = mp_value(1, bits))
          list(lower = rule, upper = rule)
        } else if (consecutive) {
          mp_consecutive(c(mp_value(1, bits), m), bits)
        } else {
          mp_selected(m, orders, bits, maxit, warm, accuracy = min(accuracy, 100 * tol))
        }
      },
      error = function(e) {
        last_error <<- conditionMessage(e)
        NULL
      }
    )
    if (!is.null(candidate)) {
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
      if (max(residuals) <= tol && max(relative_residuals) < accuracy / 100 && !is.null(previous)) {
        changes <- vapply(c("lower", "upper"), function(side) {
          a <- previous[[side]]
          b <- candidate[[side]]
          if (length(a$nodes) != length(b$nodes)) {
            return(Inf)
          }
          mp_num(max(abs(a$nodes - b$nodes), abs(a$weights - b$weights)))
        }, numeric(1))
        if (max(changes) < accuracy / 10) {
          result <- list(
            moments = moments, orders = orders, support = c(0, 1), order = length(orders),
            high_precision = candidate, precision_reference = previous,
            boundary = length(candidate$lower$nodes) == length(candidate$upper$nodes) &&
              all(candidate$lower$nodes == candidate$upper$nodes) &&
              all(candidate$lower$weights == candidate$upper$weights)
          )
          for (side in c("lower", "upper")) {
            result[[side]] <- data.frame(
              nodes = mp_num(candidate[[side]]$nodes),
              weights = mp_num(candidate[[side]]$weights)
            )
          }
          sensitivity <- if (numeric_input) mp_sensitivity(candidate, orders, m, bits) else NA_real_
          if (numeric_input && sensitivity > accuracy) {
            stop("Unresolved input precision: rounded double moments cannot support the requested node/weight accuracy. Supply accurate decimal strings or MPFR moments.",
              call. = FALSE
            )
          }
          result$diagnostics <- list(
            status = "precision_checked", residuals = residuals,
            relative_residuals = relative_residuals,
            input_sensitivity = sensitivity,
            working_precision = bits, input_precision = input_bits,
            refinement_change = changes, accuracy = accuracy,
            input_interpretation = "Supplied values are constraints; input uncertainty is not a certified enclosure."
          )
          class(result) <- "principal_representations"
          return(result)
        }
      }
      previous <- candidate
      if (!consecutive) warm <- candidate
    }
    if (bits >= max_precision) break
    bits <- min(max_precision, bits * 2L)
  }
  stop(paste(
    "Generalised quadrature did not converge: unresolved precision calculation:", last_error,
    "Supply more accurate moments or increase max_precision."
  ), call. = FALSE)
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

# First-order sensitivity to one-ulp relative uncertainty in numeric input.
# This is a rejection diagnostic, not a rigorous global error enclosure.
mp_sensitivity <- function(rules, orders, moments, bits) {
  radius <- c(mp_value(0, bits), abs(moments) * mp_value(2, bits)^(-52L))
  estimates <- numeric()
  for (rule in rules) {
    interior <- which(rule$nodes > 0 & rule$nodes < 1)
    n <- length(rule$nodes)
    r <- length(interior)
    if (n + r != length(orders) + 1L) next
    k <- mp_value(c(0, orders), bits)
    jac <- mp_basis(k, rule$nodes)
    derivative <- mp_outer(k, rule$nodes[interior], function(k, x) k * x^(k - 1))
    for (j in seq_along(interior)) derivative[, j] <- derivative[, j] * rule$weights[interior[j]]
    jac <- Rmpfr::cbind(jac, derivative)
    identity <- mp_value(diag(length(k)), bits)
    dim(identity) <- c(length(k), length(k))
    inverse <- mp_solve(jac, identity)
    estimates <- c(estimates, mp_num(max(abs(inverse) %*% radius)))
  }
  if (length(estimates)) max(estimates) else 0
}

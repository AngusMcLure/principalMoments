# Check each prefix extension against its sharp interval. Fitting the full
# candidate would only establish feasibility when a solver succeeds.
check_selected_moments <- function(m, orders, relative_orders) {
  if (m[1L] == m[2L]) {
    return(feasibility_result("infeasible", "Equal first two moments force every power moment to equal them."))
  }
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
  first_pair <- check_second_moment(m, m[1L]^relative_orders[2L])
  if (first_pair$status != "feasible") return(first_pair)

  # power_moment_bounds() returns double endpoints and checks agreement of
  # functional evaluations at successive precisions against this accuracy.
  accuracy <- 1e-10
  for (j in seq.int(3L, length(m))) {
    prefix <- seq_len(j - 1L)
    bounds <- tryCatch({
      # Preserve high-precision inputs. For doubles request refinement as
      # well, including for prefixes that reduce to consecutive powers.
      initial_bits <- if (is_mp(m)) NULL else 128L
      reps <- generalised_principal_representations(m[prefix], orders[prefix],
        tol = 1e-12, accuracy = accuracy, precision = initial_bits)
      power_moment_bounds(reps, orders[j])
    }, error = identity)
    if (inherits(bounds, "error")) {
      return(feasibility_result("unresolved", paste("Cannot bound order", orders[j],
        "from its prefix.", conditionMessage(bounds))))
    }
    lower <- bounds[[1L]]
    upper <- bounds[[2L]]
    if (any(!is.finite(bounds)) || lower > upper) {
      return(feasibility_result("unresolved", paste("Unresolved interval for order", orders[j])))
    }
    if (m[j] < lower - accuracy || m[j] > upper + accuracy) {
      return(feasibility_result("infeasible", sprintf(
        "Order %s is outside its sharp interval [%s, %s] given the preceding moments.",
        orders[j], format(lower, digits = 12), format(upper, digits = 12)
      )))
    }
    if (m[j] <= lower + accuracy || m[j] >= upper - accuracy) {
      return(feasibility_result("unresolved", paste("Order", orders[j],
        "is too close to a sharp interval endpoint to classify.")))
    }
  }
  feasibility_result("feasible", "Each selected moment lies within its attainable interval.")
}

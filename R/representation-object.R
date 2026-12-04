# Internal result constructor. Preserve the public field layout of each backend.
new_principal_representations <- function(lower = NULL, upper = NULL,
                                          moments, support, order, boundary,
                                          diagnostics = NULL, orders = NULL,
                                          high_precision = NULL,
                                          precision_reference = NULL) {
  if (!is.null(high_precision)) {
    display_rule <- function(rule) {
      data.frame(nodes = mp_num(rule$nodes), weights = mp_num(rule$weights))
    }
    lower <- display_rule(high_precision$lower)
    upper <- display_rule(high_precision$upper)
  }
  result <- list(
    lower = lower, upper = upper, moments = moments,
    support = support, order = order, boundary = boundary
  )
  if (!is.null(high_precision)) {
    result$orders <- orders
    result$high_precision <- high_precision
    result$precision_reference <- precision_reference
    # Keep the established MPFR field order as well as the double layout.
    result <- result[c(
      "moments", "orders", "support", "order", "high_precision",
      "precision_reference", "boundary", "lower", "upper"
    )]
  }
  if (!is.null(diagnostics)) result$diagnostics <- diagnostics
  structure(result, class = "principal_representations")
}

as_generalised_representations <- function(result) {
  class(result) <- c("generalised_principal_representations", "principal_representations")
  result
}

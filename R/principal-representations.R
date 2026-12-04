#' Principal representations from consecutive moments
#'
#' @param moments E(X), ..., E(X^v), excluding m0=1. Accepts numeric vectors,
#'   decimal strings, or an Rmpfr vector. Strings and MPFR values preserve input
#'   precision; converting rounded doubles cannot recover lost information.
#' @param support Finite increasing support endpoints. Precision input currently
#'   requires `[0,1]`; numerical support transformation is available for doubles.
#' @param tol Absolute moment reproduction tolerance, separate from rank tests.
#' @param precision Working precision in bits; NULL selects the double backend
#'   for numeric inputs and the MPFR backend otherwise. Set explicitly to request
#'   MPFR arithmetic for numeric input. Precision refinement is automatic.
#' @param accuracy Required absolute stability of nodes and weights on refinement.
#' @param max_precision Maximum working precision in bits.
#' @return A `principal_representations` object with lower/upper node-weight data
#'   frames, metadata and diagnostics. MPFR output is retained in
#'   `high_precision` for evaluation; data frames are rounded display values.
#' @details Small raw eigenvalues do not establish exact boundary membership.
#'   Ambiguous long double-input sequences fail explicitly. The MPFR backend
#'   constructs orthogonal-polynomial recurrences and refines Gaussian nodes
#'   and Christoffel weights at increasing precision. Returned numerical results
#'   are precision-checked, not interval-arithmetic certificates. Diagnostics
#'   distinguish input precision and working precision. Arbitrary unrecognised
#'   singular boundary sequences may be reported as unresolved.
#' @importFrom Rmpfr mpfr
#' @export
#' @examples
#' reps <- principal_representations(1 / (2:4))
#' reps$lower
#' # Preserve precision from the start:
#' m <- 1 / Rmpfr::mpfr(2:7, 256)
#' reps <- principal_representations(m)
principal_representations <- function(moments, support = c(0, 1), tol = 1e-12,
                                      precision = NULL, accuracy = 1e-8,
                                      max_precision = 1024L) {
  validate_precision_controls(tol, precision, accuracy, max_precision)
  precise <- is.character(moments) || is_mp(moments) || !is.null(precision)
  if (!precise) {
    # Long exact endpoint mixtures and explicitly generated point sequences
    # need no numerical-rank decision. Keep these paths before the rank guard.
    unit <- is.numeric(support) && !is.complex(support) && length(support) == 2L &&
      all(is.finite(support)) && all(support == c(0, 1))
    valid <- is.numeric(moments) && !is.complex(moments) && is.null(dim(moments)) &&
      length(moments) > 10L && all(is.finite(moments)) && all(moments >= 0 & moments <= 1)
    if (unit && valid) {
      point <- all(moments == moments[1]^seq_along(moments))
      endpoints <- all(moments == moments[1])
      if (point || endpoints) {
        rule <- if (point) {
          data.frame(nodes = moments[1], weights = 1)
        } else {
          data.frame(nodes = c(0, 1), weights = c(1 - moments[1], moments[1]))
        }
        rule <- rule[rule$weights > 0, , drop = FALSE]
        rownames(rule) <- NULL
        return(structure(list(
          lower = rule, upper = rule, moments = moments, support = support,
          order = length(moments), boundary = TRUE, diagnostics = list(
            status = "boundary_at_input_precision", residuals = c(lower = 0, upper = 0),
            input_precision = 53L, working_precision = 53L
          )
        ), class = "principal_representations"))
      }
    }
    result <- principal_double(moments, support, tol)
    simple <- all(moments == moments[1]) ||
      all(abs(moments - moments[1]^seq_along(moments)) <=
        16 * .Machine$double.eps * pmax(abs(moments), 1e-300))
    result$diagnostics$status <- if (!result$boundary) "checked_double" else if (simple) "boundary_at_input_precision" else "numerical_boundary"
    result$diagnostics$input_precision <- 53L
    result$diagnostics$working_precision <- 53L
    return(result)
  }
  if (!identical(as.numeric(support), c(0, 1))) {
    stop("Precision input currently requires support [0,1]; rescale moments before rounding.",
      call. = FALSE
    )
  }
  precision_representations(moments, seq_along(moments), tol, precision, accuracy,
    max_precision,
    consecutive = TRUE
  )
}

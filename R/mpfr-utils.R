# Internal multiprecision arithmetic. MPFR values are retained until display.
is_mp <- function(x) inherits(x, "mpfr")
mp_num <- function(x) if (is_mp(x)) Rmpfr::asNumeric(x) else x
mp_value <- function(x, bits) {
  if (is_mp(x)) Rmpfr::roundMpfr(x, bits) else Rmpfr::mpfr(x, bits)
}
mp_zeros <- function(n, bits) Rmpfr::mpfr(rep(0, n), bits)
mp_outer <- function(x, y, fun = `*`) Rmpfr::outer(x, y, FUN = fun)

# Pivoted elimination supports vector or matrix RHS, without converting to double.
mp_solve <- function(a, b) {
  n <- nrow(a)
  vector <- is.null(dim(b))
  if (vector) dim(b) <- c(n, 1L)
  for (k in seq_len(n)) {
    pivot <- k - 1L + which(abs(a[k:n, k]) == max(abs(a[k:n, k])))[1L]
    if (a[pivot, k] == 0) stop("Unresolved singular moment system.", call. = FALSE)
    if (pivot != k) {
      a[c(k, pivot), ] <- a[c(pivot, k), ]
      b[c(k, pivot), ] <- b[c(pivot, k), ]
    }
    if (k < n) {
      for (i in (k + 1L):n) {
        factor <- a[i, k] / a[k, k]
        a[i, k:n] <- a[i, k:n] - factor * a[k, k:n]
        b[i, ] <- b[i, ] - factor * b[k, ]
      }
    }
  }
  x <- b * 0
  for (k in n:1L) {
    value <- b[k, ]
    if (k < n) {
      value <- value - a[k, (k + 1L):n, drop = FALSE] %*%
        x[(k + 1L):n, , drop = FALSE]
    }
    x[k, ] <- value / a[k, k]
  }
  if (vector) methods::as(x, "mpfr") else x
}

mp_basis <- function(orders, nodes) mp_outer(orders, nodes, function(k, x) x^k)

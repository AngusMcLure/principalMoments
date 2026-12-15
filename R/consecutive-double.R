principal_double <- function(moments, support = c(0, 1), tol = 1e-12) {
  if (!finite_numeric_vector(moments)) {
    stop("`moments` must be a non-empty finite numeric vector of m1, ..., mv.",
      call. = FALSE
    )
  }
  if (!is.numeric(support) || is.complex(support) || length(support) != 2L ||
    any(!is.finite(support)) || support[1] >= support[2]) {
    stop("`support` must contain two finite increasing endpoints.", call. = FALSE)
  }
  if (!is.numeric(tol) || is.complex(tol) || length(tol) != 1L || !is.finite(tol) ||
    tol <= 0 || tol >= 1) {
    stop("`tol` must be a finite number strictly between zero and one.",
      call. = FALSE
    )
  }
  v <- length(moments)
  unit <- all(support == c(0, 1))
  m <- c(1, moments)
  if (!unit) m <- normalise_moments(m, support)
  if (any(!is.finite(m))) {
    stop("Moment scaling overflowed; rescale the problem.", call. = FALSE)
  }
  # Rescaling other supports can perturb exact endpoint moments. In that
  # case use the tolerance-aware matrix test directly.
  screen <- if (unit) screen_for_representation(moments, seq_len(v))
  # Long, analytically recognised boundaries need no numerical rank decision.
  if (v > 10L && identical(screen$status, "feasible")) {
    rule <- if (all(moments == moments[1L])) {
      data.frame(endpoint_mixture_rule(moments[1L]))
    } else {
      data.frame(point_mass_rule(moments[1L]))
    }
    rule <- rule[rule$weights > 0, , drop = FALSE]
    rownames(rule) <- NULL
    return(new_principal_representations(
      lower = rule, upper = rule, moments = moments, support = support,
      order = v, boundary = TRUE, diagnostics = list(residuals = c(lower = 0, upper = 0))
    ))
  }
  check <- hausdorff_spectrum(m)
  checks <- check$matrices
  spectra <- check$spectra
  smallest <- check$minimum
  if (smallest < -tol) {
    stop("Infeasible moments on the specified support (negative localising eigenvalue).",
      call. = FALSE
    )
  }
  ratios <- vapply(spectra, function(z) {
    max(0, min(z$values)) / max(max(z$values), .Machine$double.eps)
  }, numeric(1))
  # Residual tolerance is not a rank threshold. Long/ill-conditioned raw
  # sequences must be resolved with precise input, not collapsed to a point.
  if (v > 10L && (smallest <= tol || min(ratios) < 1e-10)) {
    stop("Unresolved moment rank: supply accurate decimal/MPFR moments and use the precision backend.",
      call. = FALSE
    )
  }
  boundary <- smallest <= tol
  if (boundary) {
    j <- which(vapply(spectra, function(z) min(z$values), numeric(1)) <= tol)[1]
    z <- spectra[[j]]
    polynomial <- z$vectors[, which.min(z$values)]
    # A null localising polynomial vanishes wherever its multiplier is positive.
    nodes <- c(real_roots(polynomial, tol), checks[[j]]$endpoints)
    nodes <- sort(nodes[nodes >= -tol & nodes <= 1 + tol])
    nodes <- pmax(0, pmin(1, nodes))
    nodes <- nodes[c(TRUE, diff(nodes) > sqrt(.Machine$double.eps))]
    if (!length(nodes)) numerical_failure()
    design <- outer(0:v, nodes, function(k, x) x^k)
    weights <- tryCatch(qr.solve(design, m, tol = tol),
      error = function(e) numerical_failure()
    )
    weights[abs(weights) <= tol] <- 0
    lower <- upper <- checked_rule(nodes, weights, m, tol)
  } else {
    if (min(ratios) < 1e-9) {
      warning("Raw moment matrices are poorly conditioned; inspect residuals and sensitivity to `tol`.",
        call. = FALSE
      )
    }
    validate <- function(rule) checked_rule(rule$nodes, rule$weights, m, tol)
    lower <- validate(consecutive_principal_rule(m, FALSE, gaussian_rule))
    upper <- validate(consecutive_principal_rule(m, TRUE, gaussian_rule))
  }
  residual <- function(rule) {
    double_moment_residual(rule$nodes, rule$weights, 0:v, m)
  }
  diagnostics <- list(
    residuals = c(lower = residual(lower), upper = residual(upper)),
    min_eigenvalue = smallest, min_eigenvalue_ratio = min(ratios)
  )
  for (name in c("lower", "upper")) {
    rule <- get(name)
    rule$nodes <- support[1] + diff(support) * rule$nodes
    assign(name, rule)
  }
  new_principal_representations(
    lower = lower, upper = upper, moments = moments,
    support = support, order = v, boundary = boundary,
    diagnostics = diagnostics
  )
}

hausdorff_spectrum <- function(m) {
  matrices <- localising_matrices(m)
  spectra <- lapply(matrices, function(z) eigen(z$matrix, symmetric = TRUE))
  minimum <- min(vapply(spectra, function(z) min(z$values), numeric(1)))
  list(matrices = matrices, spectra = spectra, minimum = minimum)
}

normalise_moments <- function(m, support) {
  a <- support[1]
  width <- diff(support)
  vapply(0:(length(m) - 1L), function(k) {
    i <- 0:k
    sum(choose(k, i) * (-a)^(k - i) * m[i + 1L]) / width^k
  }, numeric(1))
}

moment_matrix <- function(m, n, shift = 0L) {
  outer(0:(n - 1L), 0:(n - 1L), function(i, j) m[i + j + shift + 1L])
}

localising_matrices <- function(m) {
  v <- length(m) - 1L
  if (v %% 2L == 0L) {
    n <- v / 2L
    list(
      list(matrix = moment_matrix(m, n + 1L), endpoints = numeric()),
      list(
        matrix = moment_matrix(m, n, 1L) - moment_matrix(m, n, 2L),
        endpoints = c(0, 1)
      )
    )
  } else {
    n <- (v + 1L) / 2L
    list(
      list(matrix = moment_matrix(m, n, 1L), endpoints = 0),
      list(
        matrix = moment_matrix(m, n) - moment_matrix(m, n, 1L),
        endpoints = 1
      )
    )
  }
}

# Golub-Welsch in a Cholesky-orthonormalised monomial basis.
# This avoids polynomial roots and Vandermonde solves for interior sequences.
gaussian_rule <- function(m, n) {
  # Avoid an unnecessary Cholesky/eigen round trip for a one-node rule.
  # A one-ulp node error near one is amplified by endpoint-singular integrands.
  if (n == 1L) {
    return(list(nodes = m[2] / m[1], weights = m[1]))
  }
  h <- moment_matrix(m, n)
  h1 <- moment_matrix(m, n, 1L)
  inverse <- tryCatch(backsolve(chol(h), diag(n)),
    error = function(e) numerical_failure()
  )
  jacobi <- crossprod(inverse, h1 %*% inverse)
  eig <- eigen((jacobi + t(jacobi)) / 2, symmetric = TRUE)
  ord <- order(eig$values)
  list(nodes = eig$values[ord], weights = m[1] * eig$vectors[1, ord]^2)
}

real_roots <- function(coefficients, tol) {
  while (length(coefficients) > 1L && abs(utils::tail(coefficients, 1)) < tol) {
    coefficients <- utils::head(coefficients, -1L)
  }
  if (length(coefficients) == 1L) {
    return(numeric())
  }
  roots <- polyroot(coefficients)
  Re(roots[abs(Im(roots)) < sqrt(tol)])
}

checked_rule <- function(nodes, weights, m, tol) {
  if (any(!is.finite(c(nodes, weights))) || any(nodes < -tol) ||
    any(nodes > 1 + tol) || any(weights < -tol)) {
    numerical_failure()
  }
  nodes <- pmax(0, pmin(1, nodes))
  weights <- pmax(0, weights)
  weights <- weights / sum(weights)
  residual <- double_moment_residual(nodes, weights, 0:(length(m) - 1L), m)
  if (!is.finite(residual) || residual > tol) numerical_failure()
  keep <- weights > 0
  data.frame(nodes = nodes[keep], weights = weights[keep])
}

numerical_failure <- function() {
  stop(paste(
    "Moment inversion could not reproduce all constraints at `tol`.",
    "The sequence may be infeasible or numerically ill-conditioned;",
    "rescale, reduce order, or assess tolerance sensitivity."
  ), call. = FALSE)
}

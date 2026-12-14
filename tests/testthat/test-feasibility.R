test_that("feasibility separates model decisions from bad input", {
  check <- check_moment_feasibility
  expect_named(check(0.4), c("status", "reason"))
  expect_identical(check(c(0.07, 0.02))$status, "feasible")
  expect_identical(check(c(0.19, 0.02))$status, "infeasible")
  expect_match(check(c(0.19, 0.02))$reason, "Jensen")
  expect_identical(check(c(0.19, 0.19^2))$status, "feasible")
  expect_identical(check(c(0.5, 0.25 - .Machine$double.eps))$status, "unresolved")
  expect_identical(check(c(0.7, 0.7, 0.7))$status, "feasible")
  expect_identical(check(1.01)$status, "infeasible")
  expect_identical(check(c(0.7, 0))$status, "infeasible")
  expect_identical(check(c(0.2, 0.3))$status, "infeasible")
  for (x in list(NA_real_, Inf, complex(real = 0.2), "oops", character(), list(0.2))) {
    expect_error(check(x))
  }
  expect_error(check(matrix(0.2)), "finite moments")
  expect_error(check(c(0.2, 0.1), c(1, 1)), "orders")
})

test_that("Hausdorff checks cover odd, even, and scaled consecutive orders", {
  for (orders in list(1:3, 1:4, 2 * (1:4))) {
    expect_identical(check_moment_feasibility(1 / (1 + orders), orders)$status, "feasible")
  }
  # The first two moments pass; the shifted moment matrix has negative determinant.
  x <- c(0.5, 0.3, 0.1)
  for (m in list(x, as.character(x), Rmpfr::mpfr(x, 128))) {
    expect_identical(check_moment_feasibility(m)$status, "infeasible")
  }
  expect_identical(check_moment_feasibility(c("0.5", "0.375", "0.3"))$status, "feasible")
  # Nontrivial singular boundary: the default double test declines a rank decision.
  expect_identical(check_moment_feasibility(c(0.25, 0.125, 0.0625))$status, "unresolved")
})

test_that("precise inputs retain meaningful differences lost in doubles", {
  expect_identical(check_moment_feasibility(c("0.19", "0.0361"))$status, "feasible")
  below <- "0.2499999999999999999999999999999999999999"
  above <- "0.2500000000000000000000000000000000000001"
  expect_identical(check_moment_feasibility(c("0.5", below))$status, "infeasible")
  expect_identical(check_moment_feasibility(c("0.5", above))$status, "feasible")
  expect_identical(check_moment_feasibility(Rmpfr::mpfr(c("0.5", below), 256))$status, "infeasible")
})

test_that("consecutive and scaled powers use the shared screens before the matrix test", {
  bad <- c(0.5, 0.3, 0.1)
  for (m in list(bad, as.character(bad), Rmpfr::mpfr(bad, 160L))) {
    expect_match(check_moment_feasibility(m)$reason, "log-convexity")
    expect_error(principal_representations(m), "Infeasible.*log-convexity")
    expect_error(generalised_principal_representations(m, c(5, 10, 15)),
                 "Infeasible.*log-convexity")
  }
  # These moments pass the log-convexity test but fail the Hausdorff test.
  for (m in list(c(0.5, 0.3, 0.19, 0.18), c("0.5", "0.3", "0.19", "0.18"))) {
    result <- check_moment_feasibility(m, 5 * (1:4))
    expect_identical(result$status, "infeasible")
    expect_match(result$reason, "Hausdorff")
  }
})

test_that("rescaling a non-unit support preserves endpoint solutions", {
  support <- c(0.3, 0.9)
  for (x in support) {
    reps <- principal_representations(x^(1:3), support = support)
    expect_equal(reps$lower$nodes, x, tolerance = 1e-10)
    expect_equal(reps$upper$nodes, x, tolerance = 1e-10)
  }
})

test_that("high-precision Jensen diagnostics include a readable lower bound", {
  x <- check_moment_feasibility(c("0.19", "0.02"))
  expect_identical(x$status, "infeasible")
  expect_match(x$reason, "0.0361", fixed = TRUE)
})

test_that("two arbitrary powers have analytic sharp bounds", {
  orders <- c(2, 5)
  m2 <- 0.25
  lower <- m2^(5/2)
  check <- function(last) check_moment_feasibility(c(m2, last), orders)$status
  expect_identical(check(lower / 2), "infeasible")
  expect_identical(check(lower), "feasible")
  expect_identical(check(0.1), "feasible")
  expect_identical(check(m2), "feasible")
  expect_identical(check(0.3), "infeasible")
  expect_identical(check_moment_feasibility(c("0.25", "0.03125"), orders)$status, "feasible")
  expect_identical(check_moment_feasibility(c(0.5, 0.25, 0.1), c(1, 2, 4))$status, "infeasible")
  expect_identical(check_moment_feasibility(c(0.5, 0.5, 0.4), c(1, 2, 4))$status, "infeasible")
})

test_that("selected moments are checked against the attainable next-power interval", {
  # For E(X)=1/2 and E(X^2)=1/3, E(X^4) ranges from 4/27 to 7/27.
  check <- function(x) check_moment_feasibility(c(0.5, 1/3, x), c(1, 2, 4))
  expect_identical(check(0.2)$status, "feasible")
  expect_identical(check(0.12)$status, "infeasible")
  expect_identical(check(0.29)$status, "infeasible")
  expect_match(check(0.12)$reason, "Order 4")
  expect_identical(check(4/27)$status, "unresolved")
  for (orders in list(c(2, 3, 5), c(0.5, 1.5, 2.25, 3))) {
    expect_identical(check_moment_feasibility(1/(1 + orders), orders)$status, "feasible")
  }
})

test_that("the checker and constructors reject the same clear violations early", {
  orders <- c(20, 30, 50)
  values <- c(0.876, 0.864, 0.818)
  for (m in list(values, as.character(values), Rmpfr::mpfr(values, 160L))) {
    check <- check_moment_feasibility(m, orders)
    expect_identical(check$status, "infeasible")
    expect_match(check$reason, "log-convexity.*20, 30, 50")
    expect_error(generalised_principal_representations(m, orders),
                 check$reason, fixed = TRUE)
  }

  # Same first two moments, but an upper-bound violation that passes
  # log-convexity and needs the sharp interval from the first two orders.
  high <- check_moment_feasibility(c(0.876, 0.864, 0.86), orders)
  expect_identical(high$status, "infeasible")
  expect_match(high$reason, "Order 50.*sharp interval")
  expect_identical(check_moment_feasibility(c(0.876, 0.864, 0.85), orders)$status,
                   "feasible")
})

test_that("only the standalone selected-order check solves prefix problems", {
  skip_if_not_installed("testthat", "3.1.7")
  local_mocked_bindings(
    check_selected_moments = function(...) stop("unexpected prefix solve")
  )
  orders <- c(2, 3, 5)
  expect_s3_class(generalised_principal_representations(1 / (1 + orders), orders),
                  "generalised_principal_representations")
  expect_identical(check_moment_feasibility(c(0.876, 0.864, 0.818), c(20, 30, 50))$status,
                   "infeasible")
  expect_identical(check_moment_feasibility(1 / (1 + 10 * (1:4)), 10 * (1:4))$status,
                   "feasible")
  expect_identical(check_moment_feasibility(c(0.3, 0.1), c(2, 5))$status, "feasible")
})

test_that("an unresolved prefix does not turn into a rejection", {
  skip_if_not_installed("testthat", "3.1.7")
  local_mocked_bindings(
    generalised_principal_representations = function(...) stop("insufficient precision")
  )
  result <- check_moment_feasibility(c(0.5, 1/3, 0.2), c(1, 2, 4))
  expect_identical(result$status, "unresolved")
  expect_match(result$reason, "order 4.*insufficient precision")
})

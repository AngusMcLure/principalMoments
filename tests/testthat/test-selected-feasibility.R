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

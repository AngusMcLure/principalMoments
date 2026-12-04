test_that("common validation preserves constructor error contracts", {
  expect_error(principal_representations(c(0.5, Inf)), "non-empty finite numeric vector")
  expect_error(principal_representations(c(0.5, 0.3), tol = 0), "Invalid tol")
  expect_error(principal_representations(0.5, precision = 79), "Invalid precision")
  expect_error(generalised_principal_representations(c(0.5, 0.3), c(2, 2)),
               "strictly increasing positive orders")
  expect_error(generalised_principal_representations(c(0.5, 0.3), c(2, 3), maxit = 1.5),
               "Invalid maxit")
  expect_error(generalised_double(c(0.5, 0.3), c(2, 3), maxit = 1.5),
               "Invalid `tol` or `maxit`", fixed = TRUE)
  expect_false(finite_numeric_vector(matrix(1)))
  expect_false(finite_numeric_vector(numeric()))
  expect_true(finite_numeric_vector(c(1, 2)))
})

test_that("residual checks retain mass, precision and support distinctions", {
  nodes <- c(0, 1)
  weights <- c(0.25, 0.5)
  expect_equal(double_moment_residual(nodes, weights, 0:1, c(1, 0.5)), 0.25)
  expect_equal(double_moment_residual(nodes, weights, 1, 0.5), 0)
  bits <- 128L
  rule <- list(nodes = mp_value(c(0, 1), bits), weights = mp_value(c(0.5, 0.5), bits))
  target <- mp_value(0.5, bits)
  checks <- mp_rule_residuals(list(lower = rule, upper = rule), 1, target, bits)
  expect_identical(checks$residuals, c(lower = 0, upper = 0))
  expect_equal(checks$relative_residuals, c(0, 0))
  bad <- rule
  bad$nodes[1] <- mp_value("-1e-20", bits)
  checks <- mp_rule_residuals(list(lower = bad, upper = rule), 1, target, bits)
  expect_identical(checks$residuals, c(lower = Inf, upper = 0))
  expect_equal(checks$relative_residuals, 0)
  expect_equal(rule_refinement_change(rule, rule), 0)
})

test_that("both bound APIs reject unresolved numerical boundaries", {
  ordinary <- principal_representations(c(0.5, 0.375))
  selected <- generalised_principal_representations(c(0.5, 0.375), c(2, 4))
  ordinary$diagnostics$status <- "numerical_boundary"
  selected$diagnostics$status <- "numerical_boundary"
  expect_error(functional_bounds(ordinary, exp, derivative = "positive"),
               "Unresolved boundary membership")
  expect_error(power_moment_bounds(selected, 1), "Unresolved boundary membership")
})

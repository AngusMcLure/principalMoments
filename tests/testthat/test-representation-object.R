test_that("double results preserve their public field layout and classes", {
  fields <- c("lower", "upper", "moments", "support", "order", "boundary",
              "diagnostics")
  ordinary <- principal_representations(c(0.5, 0.375))
  boundary <- principal_representations(rep(0.3, 11))
  for (result in list(ordinary, boundary)) {
    expect_identical(names(result), fields)
    expect_identical(class(result), "principal_representations")
    expect_identical(names(result$lower), c("nodes", "weights"))
    expect_identical(names(result$upper), c("nodes", "weights"))
  }
  expect_identical(boundary$diagnostics$status, "boundary_at_input_precision")

  selected <- generalised_principal_representations(c(0.5, 0.375), c(2, 4))
  classes <- c("generalised_principal_representations", "principal_representations")
  expect_identical(names(selected), c(fields, "orders"))
  expect_identical(class(selected), classes)

  selected_boundary <- generalised_principal_representations(rep(0.3, 3), c(2, 3, 5))
  expect_identical(names(selected_boundary), c(fields[1:6], "orders", "diagnostics"))
  expect_identical(class(selected_boundary), classes)
  expect_identical(selected_boundary$diagnostics$status, "boundary_at_input_precision")
})

test_that("precision results preserve MPFR rules and their public field layout", {
  fields <- c("moments", "orders", "support", "order", "high_precision",
              "precision_reference", "boundary", "lower", "upper", "diagnostics")
  ordinary <- principal_representations(c("0.5", "0.375"))
  selected <- generalised_principal_representations(c("0.5", "0.375"), c(2, 4))
  expect_identical(class(ordinary), "principal_representations")
  expect_identical(class(selected),
                   c("generalised_principal_representations", "principal_representations"))
  for (result in list(ordinary, selected)) {
    expect_identical(names(result), fields)
    expect_identical(result$diagnostics$status, "precision_checked")
    for (side in c("lower", "upper")) {
      expect_s4_class(result$high_precision[[side]]$nodes, "mpfr")
      expect_s4_class(result$precision_reference[[side]]$weights, "mpfr")
      expect_identical(result[[side]]$nodes,
                       Rmpfr::asNumeric(result$high_precision[[side]]$nodes))
      expect_identical(result[[side]]$weights,
                       Rmpfr::asNumeric(result$high_precision[[side]]$weights))
    }
  }
})

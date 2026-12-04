test_that("principal support patterns agree with all four classical rules", {
  expect_identical(principal_support_pattern(1L, FALSE),
                   list(interior = 1, endpoints = numeric()))
  expect_identical(principal_support_pattern(1L, TRUE),
                   list(interior = 0, endpoints = c(0, 1)))
  expect_identical(principal_support_pattern(4L, FALSE),
                   list(interior = 2, endpoints = 0))
  expect_identical(principal_support_pattern(4L, TRUE),
                   list(interior = 2, endpoints = 1))
  expect_true(consecutive_power_orders(c(25, 50, 75)))
  expect_false(consecutive_power_orders(c(2, 3, 5)))
})

test_that("shared consecutive construction reproduces closed forms at both precisions", {
  for (v in 1:4) {
    m <- 1 / (1:(v + 1L))
    double <- principal_representations(m[-1])
    precise <- principal_representations(1 / mp_value(2:(v + 1L), 128))
    for (side in c("lower", "upper")) {
      expect_equal(double[[side]], precise[[side]], tolerance = 1e-12)
      pattern <- principal_support_pattern(v, side == "upper")
      nodes <- double[[side]]$nodes
      expect_equal(sum(nodes > 0 & nodes < 1), pattern$interior)
      expect_equal(nodes[nodes == 0 | nodes == 1], pattern$endpoints)
      expect_s4_class(precise$high_precision[[side]]$nodes, "mpfr")
      expect_s4_class(precise$high_precision[[side]]$weights, "mpfr")
    }
  }
})

test_that("shared simple rules retain exact endpoint and point masses", {
  expect_identical(point_mass_rule(0.25), list(nodes = 0.25, weights = 1))
  expect_identical(endpoint_mixture_rule(0.25),
                   list(nodes = c(0, 1), weights = c(0.75, 0.25)))
  bits <- 128L
  point <- point_mass_rule(mp_value("0.25", bits), mp_value(1, bits))
  mixture <- endpoint_mixture_rule(mp_value("0.25", bits), mp_value(c(0, 1), bits))
  for (rule in list(point, mixture)) {
    expect_s4_class(rule$nodes, "mpfr")
    expect_s4_class(rule$weights, "mpfr")
    expect_equal(mp_num(sum(rule$weights)), 1)
    expect_equal(mp_num(sum(rule$nodes * rule$weights)), 0.25)
  }
})

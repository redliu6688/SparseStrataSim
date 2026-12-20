test_that("default removal order is reproducible and custom order is preserved", {
  factor_names <- c("A", "B", "C", "D")
  s1 <- strategy_remove_order(seed = 123)
  s2 <- strategy_remove_order(seed = 123)
  o1 <- SparseStrataSim:::resolve_remove_order_internal(s1, factor_names)
  o2 <- SparseStrataSim:::resolve_remove_order_internal(s2, factor_names)
  expect_equal(o1, o2)
  expect_setequal(o1, factor_names)

  custom <- strategy_remove_order(order = c("A", "D", "B", "C"))
  expect_equal(
    SparseStrataSim:::resolve_remove_order_internal(custom, factor_names),
    c("A", "D", "B", "C")
  )
})

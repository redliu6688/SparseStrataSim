test_that("S8-like partial crossing gives nine possible labels", {
  factors <- list(
    A = make_factor("A", c(0.5, 0.5), role = "noise"),
    B = make_factor("B", c(0.5, 0.5), role = "noise"),
    C = make_factor("C", c(0.5, 0.5), role = "noise"),
    D = make_factor("D", c(0.5, 0.4, 0.1), role = "noise")
  )
  grid <- expand.grid(A = c("0", "1"), B = c("0", "1"), C = c("0", "1"), D = c("0", "1", "2"), stringsAsFactors = FALSE)
  H <- SparseStrataSim:::apply_strategy_internal(
    grid,
    strategy_partial_cross("D", "2"),
    c("A", "B", "C", "D")
  )
  expect_equal(length(unique(H)), 9)
})

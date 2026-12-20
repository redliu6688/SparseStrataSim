test_that("a singleton is assigned once and complete blocks balance", {
  d <- data.frame(patient_id = 1:5, enroll_time = c(2,1,0,3,4),
                  cell = c("x","x","x","x","y"))
  set.seed(109)
  out <- assign_block_randomization_internal(d, "cell", 4L)
  expect_equal(sum(out$A_trt[1:4]), 2)
  expect_true(out$A_trt[5] %in% 0:1)
})

test_that("the primary and matched null seed ranges are disjoint", {
  expect_equal(null_seed_offset_internal(10000), 1e8)
  for (n in c(100000, 100001, 1e6)) {
    expect_gt(null_seed_offset_internal(n) + 1001, 1000 * n + 50)
  }
})

test_that("occupied zero and four event cells pool but five does not", {
  d <- data.frame(x = rep(letters[1:3], each = 5),
                  status = c(rep(0,5),rep(1,4),0,rep(1,5)))
  z <- apply_strategy_internal(d, strategy_pool_sparse(5L), "x")
  expect_identical(unname(z[1]), unname(z[6]))
  expect_false(z[6] == z[11])
})

test_that("stratification has the Cox partial likelihood meaning", {
  d <- data.frame(time = 1:8, status = rep(1,8),
                  A_trt = c(1,0,1,0,0,1,0,1))
  h <- rep(c("a","b"), each = 4)
  fit <- fit_cox_internal(d,h)
  expect_false(fit$failed)
  expect_equal(fit$beta, 0, tolerance = 1e-7)
  expected <- 2*(1/4 + 2/9 + 1/4)
  expect_equal(compute_logrank_info_internal(d,h), expected, tolerance = 1e-12)
  expect_equal(fit$se, 1/sqrt(expected), tolerance = 1e-7)
})

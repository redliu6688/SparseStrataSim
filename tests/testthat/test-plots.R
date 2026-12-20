test_that("metric catalog contains core result metrics", {
  metrics <- available_result_metrics()
  expect_true(all(c("power", "loghr_mse", "effective_information_ratio") %in% metrics$metric))
})

test_that("plotting functions return ggplot objects", {
  factors <- make_default_factor_set(n_prognostic = 1, binary_names = "A")
  result <- run_sparse_strata_sim(
    factors = factors,
    strategies = list(strategy_unstratified(), strategy_full()),
    n_total = 100,
    event_targets = c(FA = 50),
    treatment_hr = 0.70,
    censoring = make_censoring_model(dropout_rate = 0.05, dropout_time_months = 12),
    n_sim = 2,
    output = "simple",
    verbose = FALSE
  )

  expect_s3_class(plot_strategy_metric(result, "power", "FA"), "ggplot")
  expect_s3_class(plot_metric_by_strata(list(result), "power", "FA"), "ggplot")
})

test_that("PFS median presets are explicit", {
  expect_equal(pfs_median_preset("short"), 6)
  expect_equal(pfs_median_preset("moderate"), 8)
  expect_equal(pfs_median_preset("long"), 10)
})

test_that("event models store the requested baseline median", {
  expect_equal(make_event_model("weibull", 8, shape = 1.5)$baseline_median_months, 8)
  expect_equal(make_event_model("exponential", 8)$baseline_median_months, 8)
  expect_equal(make_event_model("lognormal", 8, sdlog = 0.8)$baseline_median_months, 8)
  expect_equal(make_event_model("loglogistic", 8, shape = 1.5)$baseline_median_months, 8)
})

test_that("dropout uses cumulative rate and time inputs", {
  model <- make_censoring_model(dropout_rate = 0.05, dropout_time_months = 12)
  expect_equal(model$distribution, "exponential")
  expect_equal(1 - exp(-model$exponential_rate * 12), 0.05, tolerance = 1e-12)
})

test_that("calendar-time run reaches named event targets", {
  factors <- make_default_factor_set(
    n_prognostic = 1,
    binary_names = "A",
    prevalence = 0.30,
    prognostic_hr = "moderate"
  )

  result <- run_sparse_strata_sim(
    factors = factors,
    strategies = list(strategy_unstratified(), strategy_full()),
    n_total = 120,
    event_targets = c(IA = 30, FA = 60),
    treatment_hr = 0.70,
    accrual = make_accrual_model("uniform", duration_months = 12),
    event_model = make_event_model("weibull", median_months = 8, shape = 1.5),
    censoring = make_censoring_model(dropout_rate = 0, dropout_time_months = 12),
    n_sim = 2,
    patient_output = "example",
    output = "full",
    verbose = FALSE
  )

  expect_equal(result$look_summary$look, c("IA", "FA"))
  expect_equal(result$look_summary$mean_actual_events, c(30, 60))
  expect_true(all(result$look_summary$mean_analysis_time_months > 0))
  expect_true(all(c("enroll_time", "latent_event_time", "dropout_time",
                    "observed_followup_time", "censor_reason_at_look") %in%
                  names(result$patient_data)))
  expect_equal(
    sum(result$patient_data$observed_status[
      result$patient_data$rep_id == 1 & result$patient_data$look == "FA"
    ], na.rm = TRUE),
    60
  )
  expect_true(all(c("power", "type1_error", "empirical_se", "loghr_mse",
                    "effective_information_ratio") %in% names(result$summary)))
  expect_true(all(is.finite(result$summary$type1_error)))
  expect_equal(result$summary$n_reps, rep(2, nrow(result$summary)))
  expect_equal(result$summary$n_null_reps, rep(2, nrow(result$summary)))
  expect_true(!is.null(result$null_raw))
  expect_true(all(result$null_raw$simulation_type == "matched_null"))
  expect_true(all(result$null_raw$hr_ref == 1))
})

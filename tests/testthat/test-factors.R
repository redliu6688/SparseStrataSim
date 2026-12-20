test_that("planned strata are counted correctly", {
  factors <- list(
    A = make_factor("A", c(0.7, 0.3), role = "prognostic"),
    B = make_factor("B", c(0.6, 0.4), role = "noise"),
    D = make_factor("D", c(0.5, 0.4, 0.1), role = "prognostic")
  )
  expect_equal(count_planned_strata(factors), 12)
})

test_that("noise factors have neutral effects", {
  f <- make_factor("N", c(0.8, 0.2), role = "noise")
  expect_equal(unname(f$prognostic_hr), c(1, 1))
  expect_null(f$treatment_hr_by_level)
})

test_that("reference-level prognostic HRs are assigned correctly", {
  f <- make_factor(
    "D", c(`0` = 0.5, `1` = 0.4, `2` = 0.1),
    role = "prognostic", reference_level = "0",
    prognostic_hr = c(`1` = 1.5, `2` = 2.25)
  )
  expect_equal(f$reference_level, "0")
  expect_equal(unname(f$prognostic_hr), c(1, 1.5, 2.25))
})

test_that("preset and numeric treatment HRs resolve", {
  expect_equal(treatment_hr_preset("moderate"), 0.70)
  expect_equal(SparseStrataSim:::resolve_treatment_hr_internal(0.72), 0.72)
})

test_that("predictive presets return one HR per level", {
  x <- predictive_hr_preset("strong", common_hr = 0.70,
                            n_levels = 3, prevalence = c(0.5, 0.4, 0.1))
  expect_length(x, 3)
  expect_true(all(x > 0))
  expect_equal(exp(sum(c(0.5, 0.4, 0.1) * log(x))), 0.70, tolerance = 1e-10)
})

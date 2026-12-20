test_that("default binary factors can be combined with custom multi-level factors", {
  C <- make_factor(
    name = "C",
    prevalence = c(`0` = 0.50, `1` = 0.30, `2` = 0.20),
    role = "prognostic",
    reference_level = "0",
    prognostic_hr = c(`1` = 1.50, `2` = 2.25)
  )
  D <- make_factor(
    name = "D",
    prevalence = c(`0` = 0.60, `1` = 0.25, `2` = 0.15),
    role = "prognostic",
    reference_level = "0",
    prognostic_hr = c(`1` = 1.40, `2` = 1.80)
  )

  factors <- make_default_factor_set(
    n_prognostic = 2,
    binary_names = c("A", "B"),
    prevalence = c(0.20, 0.30),
    prognostic_hr = "moderate",
    custom_factors = list(C, D)
  )

  expect_equal(names(factors), c("A", "B", "C", "D"))
  expect_equal(vapply(factors, function(x) length(x$levels), integer(1)), c(A=2L, B=2L, C=3L, D=3L))
  expect_equal(count_planned_strata(factors), 36)
})

test_that("custom factors can be added in a second step", {
  binary <- make_default_factor_set(
    n_prognostic = 2,
    binary_names = c("A", "B")
  )
  C <- make_factor("C", prevalence = c(0.5, 0.3, 0.2), role = "noise")
  D <- make_factor("D", prevalence = c(0.6, 0.25, 0.15), role = "noise")

  factors <- add_custom_factors(binary, C, D)
  expect_equal(names(factors), c("A", "B", "C", "D"))
  expect_equal(count_planned_strata(factors), 36)
})

test_that("duplicate factor names are rejected", {
  binary <- make_default_factor_set(n_prognostic = 1, binary_names = "A")
  duplicate_A <- make_factor("A", prevalence = c(0.5, 0.5), role = "noise")
  expect_error(add_custom_factors(binary, duplicate_A), "unique")
})

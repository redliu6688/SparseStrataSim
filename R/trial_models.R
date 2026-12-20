#' PFS median presets
#'
#' Convenience values for a reference-arm median progression-free survival.
#' These labels are package defaults rather than clinical standards.
#'
#' @param length One of short, moderate, or long.
#' @return Median survival in months.
#' @export
pfs_median_preset <- function(length = c("moderate", "short", "long")) {
  length <- match.arg(length)
  c(short = 6, moderate = 8, long = 10)[[length]]
}

resolve_median_months_internal <- function(x, name = "median_months") {
  if (is.character(x)) return(pfs_median_preset(x))
  assert_scalar_number(x, name, lower = 0.01)
  as.numeric(x)
}

#' Define a calendar-time accrual model
#'
#' @param distribution One of uniform, poisson, piecewise, or custom.
#' @param duration_months Accrual duration for uniform accrual. For Poisson
#'   accrual, this is used only when `patients_per_month` is omitted, in which
#'   case the rate is selected so the expected duration equals this value.
#' @param patients_per_month Constant Poisson enrollment rate.
#' @param monthly_rates Piecewise monthly Poisson rates. After the supplied
#'   schedule ends, the final positive rate is continued until the requested
#'   sample size is reached.
#' @param enrollment_times Exact patient enrollment times for custom accrual.
#' @return An accrual-model specification.
#' @export
make_accrual_model <- function(
    distribution = c("uniform", "poisson", "piecewise", "custom"),
    duration_months = 18,
    patients_per_month = NULL,
    monthly_rates = NULL,
    enrollment_times = NULL) {
  distribution <- match.arg(distribution)

  if (distribution == "uniform") {
    assert_scalar_number(duration_months, "duration_months", lower = 0.01)
  }

  if (distribution == "poisson") {
    if (!is.null(patients_per_month)) {
      assert_scalar_number(patients_per_month, "patients_per_month", lower = 0.001)
    } else {
      assert_scalar_number(duration_months, "duration_months", lower = 0.01)
    }
  }

  if (distribution == "piecewise") {
    if (is.null(monthly_rates) || !is.numeric(monthly_rates) ||
        length(monthly_rates) < 1L || any(!is.finite(monthly_rates)) ||
        any(monthly_rates < 0) || tail(monthly_rates, 1L) <= 0) {
      stop(
        "monthly_rates must contain non-negative finite monthly rates and end with a positive rate.",
        call. = FALSE
      )
    }
  }

  if (distribution == "custom") {
    if (is.null(enrollment_times) || !is.numeric(enrollment_times) ||
        length(enrollment_times) < 1L || any(!is.finite(enrollment_times)) ||
        any(enrollment_times < 0)) {
      stop("enrollment_times must contain non-negative finite times.", call. = FALSE)
    }
  }

  structure(
    list(
      distribution = distribution,
      duration_months = as.numeric(duration_months),
      patients_per_month = if (is.null(patients_per_month)) NULL else as.numeric(patients_per_month),
      monthly_rates = if (is.null(monthly_rates)) NULL else as.numeric(monthly_rates),
      enrollment_times = if (is.null(enrollment_times)) NULL else as.numeric(enrollment_times)
    ),
    class = "sss_accrual_model"
  )
}

#' Define a baseline event-time model
#'
#' The median is the reference-arm median for a patient at the reference level
#' of every factor. The selected distribution is used as the baseline survival
#' distribution under a proportional-hazards model.
#'
#' @param distribution One of weibull, exponential, lognormal, or loglogistic.
#' @param median_months Numeric median in months or one of short, moderate, long.
#' @param shape Weibull or log-logistic shape.
#' @param sdlog Log-normal standard deviation on the log scale.
#' @return An event-model specification.
#' @export
make_event_model <- function(
    distribution = c("weibull", "exponential", "lognormal", "loglogistic"),
    median_months = 8,
    shape = 1.5,
    sdlog = 0.8) {
  distribution <- match.arg(distribution)
  median_months <- resolve_median_months_internal(median_months)

  if (distribution %in% c("weibull", "loglogistic")) {
    assert_scalar_number(shape, "shape", lower = 0.05)
  }
  if (distribution == "lognormal") {
    assert_scalar_number(sdlog, "sdlog", lower = 0.01)
  }

  structure(
    list(
      distribution = distribution,
      median_months = as.numeric(median_months),
      baseline_median_months = as.numeric(median_months),
      shape = as.numeric(shape),
      sdlog = as.numeric(sdlog)
    ),
    class = "sss_event_model"
  )
}

#' Define exponential dropout censoring
#'
#' Dropout is always generated from an exponential distribution. The two main
#' inputs have a direct interpretation: `dropout_rate` is the cumulative
#' probability of dropout by `dropout_time_months` after enrollment. For
#' example, `dropout_rate = 0.05` and `dropout_time_months = 12` means 5 percent
#' dropout by 12 months.
#'
#' @param dropout_rate Cumulative dropout probability by
#'   `dropout_time_months`. Use 0 for no random dropout.
#' @param dropout_time_months Time horizon, in months, associated with
#'   `dropout_rate`.
#' @param max_followup_months Optional deterministic maximum follow-up after
#'   enrollment, separate from the event-driven analysis cutoff.
#' @return A censoring-model specification.
#' @export
make_censoring_model <- function(
    dropout_rate = 0.05,
    dropout_time_months = 12,
    max_followup_months = Inf) {
  assert_scalar_number(
    dropout_rate,
    "dropout_rate",
    lower = 0,
    upper = 0.999999
  )
  assert_scalar_number(
    dropout_time_months,
    "dropout_time_months",
    lower = 0.01
  )
  if (length(max_followup_months) != 1L || !is.numeric(max_followup_months) ||
      is.na(max_followup_months) || max_followup_months <= 0) {
    stop("max_followup_months must be one positive numeric value or Inf.", call. = FALSE)
  }

  exponential_rate <- if (dropout_rate <= 0) {
    0
  } else {
    -log(1 - dropout_rate) / dropout_time_months
  }

  structure(
    list(
      distribution = "exponential",
      dropout_rate = as.numeric(dropout_rate),
      dropout_time_months = as.numeric(dropout_time_months),
      exponential_rate = as.numeric(exponential_rate),
      max_followup_months = as.numeric(max_followup_months)
    ),
    class = "sss_censoring_model"
  )
}

validate_accrual_model_internal <- function(model, n_total) {
  if (!inherits(model, "sss_accrual_model")) {
    stop("accrual must be created with make_accrual_model().", call. = FALSE)
  }
  if (model$distribution == "custom" && length(model$enrollment_times) != n_total) {
    stop("Custom enrollment_times must contain exactly n_total values.", call. = FALSE)
  }
  invisible(TRUE)
}

validate_event_model_internal <- function(model) {
  if (!inherits(model, "sss_event_model")) {
    stop("event_model must be created with make_event_model().", call. = FALSE)
  }
  invisible(TRUE)
}

validate_censoring_model_internal <- function(model) {
  if (!inherits(model, "sss_censoring_model")) {
    stop("censoring must be created with make_censoring_model().", call. = FALSE)
  }
  invisible(TRUE)
}

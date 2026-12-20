#' Default simulation settings
#'
#' @return A named list of default settings.
#' @export
sparse_strata_defaults <- function() {
  list(
    n_total = 600L,
    event_targets = c(IA = 200L, FA = 350L),
    treatment_hr = 0.70,
    n_sim = 1000L,
    cores = 1L,
    seed = 20260728L,
    block_size = 4L,
    accrual = make_accrual_model("uniform", duration_months = 18),
    event_model = make_event_model("weibull", median_months = 8, shape = 1.5),
    censoring = make_censoring_model(
      dropout_rate = 0.05,
      dropout_time_months = 12,
      max_followup_months = Inf
    ),
    one_sided_alpha = 0.025,
    small_event_cutoff = 5L,
    predictive_mode = "centered",
    patient_output = "none"
  )
}

#' Prognostic hazard-ratio presets
#'
#' The returned HR is interpreted relative to a user-selected reference level,
#' whose prognostic HR is 1.
#'
#' @param strength One of weak, moderate, strong, or very_strong.
#' @return A scalar non-reference-level prognostic hazard ratio.
#' @export
prognostic_hr_preset <- function(strength = c("moderate", "weak", "strong", "very_strong")) {
  strength <- match.arg(strength)
  c(weak = 1.25, moderate = 1.50, strong = 2.00, very_strong = 3.00)[[strength]]
}

#' Common treatment hazard-ratio presets
#'
#' These are package defaults for convenient scenario construction; they are
#' not regulatory or industry standards.
#'
#' @param strength One of weak, moderate, strong, or very_strong.
#' @return A scalar common treatment hazard ratio.
#' @export
treatment_hr_preset <- function(strength = c("moderate", "weak", "strong", "very_strong")) {
  strength <- match.arg(strength)
  c(weak = 0.85, moderate = 0.70, strong = 0.60, very_strong = 0.50)[[strength]]
}

#' Predictive treatment-HR presets
#'
#' A predictive preset controls the ratio between the largest and smallest
#' factor-level treatment HRs. The profile is log-spaced and centered so that
#' its prevalence-weighted geometric mean equals `common_hr`.
#'
#' @param strength One of weak, moderate, strong, or very_strong.
#' @param common_hr Common treatment hazard ratio or a treatment-HR preset name.
#' @param n_levels Number of factor levels.
#' @param prevalence Optional prevalence vector used for centering.
#' @return A level-specific treatment-HR profile.
#' @export
predictive_hr_preset <- function(strength = c("moderate", "weak", "strong", "very_strong"),
                                 common_hr = 0.70,
                                 n_levels = 2L,
                                 prevalence = NULL) {
  strength <- match.arg(strength)
  if (is.character(common_hr)) common_hr <- treatment_hr_preset(common_hr)
  assert_scalar_number(common_hr, "common_hr", lower = 0.01, upper = 10)
  assert_scalar_number(n_levels, "n_levels", lower = 2, integer = TRUE)

  ratio <- c(weak = 1.10, moderate = 1.25, strong = 1.50, very_strong = 2.00)[[strength]]
  score <- seq(-0.5, 0.5, length.out = as.integer(n_levels))
  multiplier <- ratio^score

  if (is.null(prevalence)) {
    prevalence <- rep(1 / n_levels, n_levels)
  } else {
    prevalence <- as.numeric(prevalence)
    if (length(prevalence) != n_levels || any(!is.finite(prevalence)) ||
        any(prevalence <= 0) || abs(sum(prevalence) - 1) > 1e-8) {
      stop("prevalence must contain one positive probability per level and sum to 1.", call. = FALSE)
    }
  }

  multiplier <- multiplier / exp(sum(prevalence * log(multiplier)))
  common_hr * multiplier
}

resolve_treatment_hr_internal <- function(x, name = "treatment_hr") {
  if (is.character(x)) return(treatment_hr_preset(x))
  assert_scalar_number(x, name, lower = 0.01, upper = 10)
  as.numeric(x)
}

resolve_level_vector_internal <- function(x, levels, argument_name) {
  x_num <- as.numeric(x)
  if (!is.null(names(x)) && all(nzchar(names(x)))) {
    if (!all(names(x) %in% levels) || anyDuplicated(names(x))) {
      stop(argument_name, " has unknown or duplicated level names.", call. = FALSE)
    }
    out <- rep(NA_real_, length(levels))
    names(out) <- levels
    out[names(x)] <- x_num
    return(out)
  }
  x_num
}

resolve_prognostic_hr_internal <- function(prognostic_hr, levels, reference_level) {
  n_levels <- length(levels)
  nonref <- setdiff(levels, reference_level)

  if (is.null(prognostic_hr)) prognostic_hr <- "moderate"
  if (is.character(prognostic_hr)) prognostic_hr <- prognostic_hr_preset(prognostic_hr)

  if (!is.numeric(prognostic_hr) || any(!is.finite(prognostic_hr)) || any(prognostic_hr <= 0)) {
    stop("prognostic_hr must be a preset name or positive numeric HR value(s).", call. = FALSE)
  }

  out <- setNames(rep(NA_real_, n_levels), levels)
  out[reference_level] <- 1

  if (length(prognostic_hr) == 1L) {
    out[nonref] <- as.numeric(prognostic_hr)
  } else if (length(prognostic_hr) == n_levels - 1L) {
    tmp <- resolve_level_vector_internal(prognostic_hr, nonref, "prognostic_hr")
    if (length(tmp) != length(nonref) || anyNA(tmp)) {
      stop("prognostic_hr must provide one HR for each non-reference level.", call. = FALSE)
    }
    names(tmp) <- nonref
    out[nonref] <- tmp
  } else if (length(prognostic_hr) == n_levels) {
    tmp <- resolve_level_vector_internal(prognostic_hr, levels, "prognostic_hr")
    if (length(tmp) != n_levels || anyNA(tmp)) {
      stop("prognostic_hr must provide one HR for each factor level.", call. = FALSE)
    }
    names(tmp) <- levels
    if (abs(tmp[reference_level] - 1) > 1e-8) {
      warning(
        "prognostic_hr was normalized so reference_level='", reference_level,
        "' has HR 1.", call. = FALSE
      )
      tmp <- tmp / tmp[reference_level]
    }
    out <- tmp
  } else {
    stop(
      "prognostic_hr must be a preset name, one scalar HR, one HR per non-reference level, or one HR per level.",
      call. = FALSE
    )
  }

  out
}

resolve_predictive_profile_internal <- function(predictive_hr,
                                                treatment_hr_by_level,
                                                levels,
                                                prevalence,
                                                common_treatment_hr) {
  if (!is.null(predictive_hr) && !is.null(treatment_hr_by_level)) {
    stop("Use either predictive_hr or treatment_hr_by_level, not both.", call. = FALSE)
  }

  common_treatment_hr <- resolve_treatment_hr_internal(
    common_treatment_hr, "common_treatment_hr"
  )

  input <- predictive_hr %||% treatment_hr_by_level
  if (is.null(input)) input <- "moderate"

  if (is.character(input)) {
    out <- predictive_hr_preset(
      input,
      common_hr = common_treatment_hr,
      n_levels = length(levels),
      prevalence = prevalence
    )
  } else if (is.numeric(input) && length(input) == 1L) {
    if (!is.finite(input) || input <= 1) {
      stop(
        "A scalar predictive_hr must be greater than 1 and is interpreted as the max/min treatment-HR ratio.",
        call. = FALSE
      )
    }
    score <- seq(-0.5, 0.5, length.out = length(levels))
    multiplier <- as.numeric(input)^score
    multiplier <- multiplier / exp(sum(prevalence * log(multiplier)))
    out <- common_treatment_hr * multiplier
  } else if (is.numeric(input) && length(input) == length(levels)) {
    out <- resolve_level_vector_internal(input, levels, "predictive_hr")
    if (length(out) != length(levels) || anyNA(out)) {
      stop("predictive_hr must provide one treatment HR for each factor level.", call. = FALSE)
    }
  } else {
    stop(
      "predictive_hr must be a preset name, a scalar max/min ratio, or one treatment HR per factor level.",
      call. = FALSE
    )
  }

  if (any(!is.finite(out)) || any(out <= 0)) {
    stop("All factor-level treatment HRs must be positive and finite.", call. = FALSE)
  }
  names(out) <- levels
  out
}

#' Define one categorical stratification factor
#'
#' @param name Factor name.
#' @param prevalence Probability vector for factor levels. Values must sum to 1.
#' @param role One of noise, prognostic, predictive, or both.
#' @param prognostic_hr Prognostic HR input relative to `reference_level`. It may
#'   be a preset name, one scalar applied to all non-reference levels, one HR per
#'   non-reference level, or one HR per level.
#' @param treatment_hr_by_level Exact factor-level treatment-HR profile. Use this
#'   or `predictive_hr`, not both.
#' @param levels Optional level labels.
#' @param reference_level Reference factor level for prognostic HRs and direct
#'   predictive contrasts. The first level is used by default.
#' @param predictive_hr Predictive-effect input. It may be a preset name, a
#'   scalar max/min treatment-HR ratio, or one treatment HR per level.
#' @param common_treatment_hr Common treatment HR used to construct predictive
#'   presets. It may be numeric or a treatment-HR preset name.
#' @return An object of class sss_factor.
#' @export
make_factor <- function(name,
                        prevalence = c(0.70, 0.30),
                        role = c("noise", "prognostic", "predictive", "both"),
                        prognostic_hr = NULL,
                        treatment_hr_by_level = NULL,
                        levels = NULL,
                        reference_level = NULL,
                        predictive_hr = NULL,
                        common_treatment_hr = 0.70) {
  role <- match.arg(role)
  if (!is.character(name) || length(name) != 1L || !nzchar(name)) {
    stop("name must be one non-empty character value.", call. = FALSE)
  }
  prevalence_names <- names(prevalence)
  prevalence <- as.numeric(prevalence)
  if (length(prevalence) < 2L || any(!is.finite(prevalence)) || any(prevalence <= 0)) {
    stop("prevalence must contain at least two positive finite probabilities.", call. = FALSE)
  }
  if (abs(sum(prevalence) - 1) > 1e-8) {
    stop("prevalence must sum to 1.", call. = FALSE)
  }
  n_levels <- length(prevalence)
  if (is.null(levels)) {
    levels <- prevalence_names
    if (is.null(levels) || any(!nzchar(levels))) levels <- as.character(seq_len(n_levels) - 1L)
  }
  levels <- as.character(levels)
  if (length(levels) != n_levels || anyDuplicated(levels)) {
    stop("levels must contain one unique label per prevalence value.", call. = FALSE)
  }
  names(prevalence) <- levels

  if (is.null(reference_level)) reference_level <- levels[1L]
  reference_level <- as.character(reference_level)
  if (length(reference_level) != 1L || !reference_level %in% levels) {
    stop("reference_level must be one of the factor levels.", call. = FALSE)
  }

  has_prog <- role %in% c("prognostic", "both")
  has_pred <- role %in% c("predictive", "both")

  if (role == "noise") {
    if (!is.null(prognostic_hr) || !is.null(predictive_hr) || !is.null(treatment_hr_by_level)) {
      warning("role='noise' means no outcome effect; supplied effect values were ignored.", call. = FALSE)
    }
    prognostic_hr <- setNames(rep(1, n_levels), levels)
    treatment_hr_by_level <- NULL
  } else {
    if (has_prog) {
      prognostic_hr <- resolve_prognostic_hr_internal(
        prognostic_hr, levels = levels, reference_level = reference_level
      )
    } else {
      prognostic_hr <- setNames(rep(1, n_levels), levels)
    }

    if (has_pred) {
      treatment_hr_by_level <- resolve_predictive_profile_internal(
        predictive_hr = predictive_hr,
        treatment_hr_by_level = treatment_hr_by_level,
        levels = levels,
        prevalence = prevalence,
        common_treatment_hr = common_treatment_hr
      )
    } else {
      treatment_hr_by_level <- NULL
    }
  }

  structure(
    list(
      name = sanitize_name(name),
      levels = levels,
      prevalence = prevalence,
      reference_level = reference_level,
      role = role,
      prognostic_hr = prognostic_hr,
      treatment_hr_by_level = treatment_hr_by_level
    ),
    class = "sss_factor"
  )
}

#' Add custom categorical factors to an existing factor set
#'
#' @param base_factors Existing factor list, usually created with
#'   `make_default_factor_set()`.
#' @param ... Additional `sss_factor` objects created with `make_factor()`.
#' @param custom_factors Optional single `sss_factor` object or list of factors.
#' @return A named factor list containing the original and added factors.
#' @export
add_custom_factors <- function(base_factors = list(), ..., custom_factors = NULL) {
  dots <- list(...)

  normalize_factor_input <- function(x, argument_name) {
    if (is.null(x)) return(list())
    if (inherits(x, "sss_factor")) return(list(x))
    if (!is.list(x)) {
      stop(argument_name, " must be a factor created with make_factor() or a list of such factors.", call. = FALSE)
    }
    if (length(x) == 0L) return(list())
    ok <- vapply(x, inherits, logical(1), what = "sss_factor")
    if (!all(ok)) {
      stop("Every element of ", argument_name, " must be created with make_factor().", call. = FALSE)
    }
    x
  }

  base <- normalize_factor_input(base_factors, "base_factors")
  extra <- c(normalize_factor_input(dots, "..."),
             normalize_factor_input(custom_factors, "custom_factors"))
  out <- c(base, extra)

  if (length(out) < 1L) {
    stop("At least one factor is required.", call. = FALSE)
  }

  factor_names <- vapply(out, `[[`, character(1), "name")
  if (anyDuplicated(factor_names)) {
    dup <- unique(factor_names[duplicated(factor_names)])
    stop("Factor names must be unique. Duplicated name(s): ",
         paste(dup, collapse = ", "), ".", call. = FALSE)
  }
  names(out) <- factor_names
  out
}

#' Create a simple binary-factor design, optionally with custom factors
#'
#' @param n_prognostic Number of prognostic-only binary factors.
#' @param n_predictive Number of predictive-only binary factors.
#' @param n_both Number of binary factors that are both prognostic and predictive.
#' @param n_noise Number of binary noise factors. Noise factors have HR 1 by definition.
#' @param prevalence Non-reference-level prevalence; scalar or one value per
#'   automatically generated binary factor.
#' @param prognostic_hr Non-reference-level prognostic HR or preset name for
#'   automatically generated prognostic binary factors.
#' @param predictive_hr Predictive preset name, scalar max/min ratio, or binary
#'   factor-level treatment-HR profile for automatically generated predictive factors.
#' @param common_treatment_hr Common treatment HR or preset name.
#' @param binary_names Optional names for the automatically generated binary
#'   factors. When omitted, names such as P1, T1, B1, and N1 are used.
#' @param custom_factors Optional single custom factor or list of custom factors
#'   created with `make_factor()`. These factors are appended to the automatically
#'   generated binary factors.
#' @return A named list of factor specifications.
#' @export
make_default_factor_set <- function(n_prognostic = 4L,
                                    n_predictive = 0L,
                                    n_both = 0L,
                                    n_noise = 0L,
                                    prevalence = 0.30,
                                    prognostic_hr = "moderate",
                                    predictive_hr = "moderate",
                                    common_treatment_hr = 0.70,
                                    binary_names = NULL,
                                    custom_factors = NULL) {
  counts <- c(n_prognostic, n_predictive, n_both, n_noise)
  if (any(!is.numeric(counts)) || any(counts < 0) || any(counts != round(counts))) {
    stop("Factor counts must be non-negative integers.", call. = FALSE)
  }
  n_binary <- sum(counts)

  custom_list <- if (is.null(custom_factors)) {
    list()
  } else if (inherits(custom_factors, "sss_factor")) {
    list(custom_factors)
  } else if (is.list(custom_factors)) {
    custom_factors
  } else {
    stop("custom_factors must be created with make_factor() or be a list of such factors.", call. = FALSE)
  }
  if (length(custom_list) > 0L) {
    ok <- vapply(custom_list, inherits, logical(1), what = "sss_factor")
    if (!all(ok)) {
      stop("Every element of custom_factors must be created with make_factor().", call. = FALSE)
    }
  }

  if (n_binary < 1L && length(custom_list) < 1L) {
    stop("At least one automatically generated binary factor or custom factor is required.", call. = FALSE)
  }

  if (n_binary == 0L) {
    return(add_custom_factors(list(), custom_factors = custom_list))
  }

  if (length(prevalence) == 1L) prevalence <- rep(prevalence, n_binary)
  if (length(prevalence) != n_binary || any(prevalence <= 0) || any(prevalence >= 1)) {
    stop("prevalence must be one value or one value in (0,1) per automatically generated binary factor.", call. = FALSE)
  }

  roles <- c(
    rep("prognostic", n_prognostic),
    rep("predictive", n_predictive),
    rep("both", n_both),
    rep("noise", n_noise)
  )
  prefixes <- c(
    rep("P", n_prognostic),
    rep("T", n_predictive),
    rep("B", n_both),
    rep("N", n_noise)
  )
  within_index <- ave(seq_along(roles), prefixes, FUN = seq_along)
  default_names <- paste0(prefixes, within_index)

  if (is.null(binary_names)) {
    binary_names <- default_names
  } else {
    binary_names <- as.character(binary_names)
    if (length(binary_names) != n_binary || any(!nzchar(binary_names)) || anyDuplicated(binary_names)) {
      stop("binary_names must contain one unique, non-empty name per automatically generated binary factor.", call. = FALSE)
    }
  }

  binary_factors <- vector("list", n_binary)
  for (j in seq_len(n_binary)) {
    binary_factors[[j]] <- make_factor(
      name = binary_names[j],
      prevalence = c(`0` = 1 - prevalence[j], `1` = prevalence[j]),
      role = roles[j],
      prognostic_hr = if (roles[j] %in% c("prognostic", "both")) prognostic_hr else NULL,
      predictive_hr = if (roles[j] %in% c("predictive", "both")) predictive_hr else NULL,
      common_treatment_hr = common_treatment_hr,
      reference_level = "0"
    )
  }
  names(binary_factors) <- vapply(binary_factors, `[[`, character(1), "name")

  add_custom_factors(binary_factors, custom_factors = custom_list)
}

validate_factors <- function(factors) {
  if (!is.list(factors) || length(factors) < 1L) {
    stop("factors must be a non-empty list created with make_factor().", call. = FALSE)
  }
  ok <- vapply(factors, inherits, logical(1), what = "sss_factor")
  if (!all(ok)) stop("Every element of factors must be created with make_factor().", call. = FALSE)
  factor_names <- vapply(factors, `[[`, character(1), "name")
  if (anyDuplicated(factor_names)) stop("Factor names must be unique.", call. = FALSE)
  invisible(TRUE)
}

#' Count full planned combination strata
#'
#' @param factors Factor list.
#' @return Number of full Cartesian-product strata.
#' @export
count_planned_strata <- function(factors) {
  validate_factors(factors)
  prod(vapply(factors, function(x) length(x$levels), integer(1)))
}

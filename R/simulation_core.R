make_factor_label_internal <- function(dat, factor_names) {
  if (length(factor_names) == 0L) return(rep("ALL", nrow(dat)))
  apply(dat[, factor_names, drop = FALSE], 1L, paste, collapse = "_")
}

generate_factors_internal <- function(n, factors) {
  out <- vector("list", length(factors))
  for (j in seq_along(factors)) {
    f <- factors[[j]]
    out[[j]] <- sample(f$levels, n, replace = TRUE, prob = f$prevalence)
  }
  out <- as.data.frame(out, stringsAsFactors = FALSE)
  names(out) <- vapply(factors, `[[`, character(1), "name")
  out
}

generate_enrollment_times_internal <- function(n, accrual) {
  type <- accrual$distribution

  if (type == "uniform") {
    return(sort(stats::runif(n, min = 0, max = accrual$duration_months)))
  }

  if (type == "poisson") {
    rate <- accrual$patients_per_month
    if (is.null(rate)) rate <- n / accrual$duration_months
    return(cumsum(stats::rexp(n, rate = rate)))
  }

  if (type == "piecewise") {
    rates <- accrual$monthly_rates
    arrivals <- numeric(0)
    month <- 1L
    safety <- 0L
    while (length(arrivals) < n) {
      safety <- safety + 1L
      if (safety > 100000L) stop("Piecewise accrual did not reach n_total.", call. = FALSE)
      rate <- rates[min(month, length(rates))]
      n_month <- stats::rpois(1L, lambda = rate)
      if (n_month > 0L) {
        arrivals <- c(arrivals, (month - 1) + stats::runif(n_month))
      }
      month <- month + 1L
    }
    return(sort(arrivals)[seq_len(n)])
  }

  if (type == "custom") {
    return(sort(as.numeric(accrual$enrollment_times)))
  }

  stop("Unknown accrual distribution: ", type, call. = FALSE)
}

assign_block_randomization_internal <- function(dat, factor_names, block_size) {
  if (block_size %% 2L != 0L) stop("block_size must be even.", call. = FALSE)
  full_stratum <- make_factor_label_internal(dat, factor_names)
  treatment <- rep(NA_integer_, nrow(dat))

  for (h in unique(full_stratum)) {
    idx <- which(full_stratum == h)
    idx <- idx[order(dat$enroll_time[idx], dat$patient_id[idx])]
    n_h <- length(idx)
    n_blocks <- n_h %/% block_size
    remainder <- n_h %% block_size
    a_h <- integer(0)
    if (n_blocks > 0L) {
      for (b in seq_len(n_blocks)) {
        a_h <- c(
          a_h,
          sample(c(rep(0L, block_size / 2L), rep(1L, block_size / 2L)))
        )
      }
    }
    if (remainder > 0L) a_h <- c(a_h, stats::rbinom(remainder, 1L, 0.5))
    treatment[idx] <- a_h
  }
  dat$A_trt <- treatment
  dat$full_stratum <- full_stratum
  dat
}

compute_eta_beta_internal <- function(dat, factors, treatment_hr, predictive_mode,
                                      force_null = FALSE) {
  n <- nrow(dat)
  eta <- rep(0, n)
  beta <- if (force_null) rep(0, n) else rep(log(treatment_hr), n)

  for (f in factors) {
    z <- as.character(dat[[f$name]])
    eta <- eta + log(unname(f$prognostic_hr[z]))

    if (!force_null && !is.null(f$treatment_hr_by_level)) {
      profile <- f$treatment_hr_by_level
      if (predictive_mode == "centered") {
        centered_log <- log(profile) - sum(f$prevalence * log(profile))
        names(centered_log) <- f$levels
        beta <- beta + unname(centered_log[z])
      } else {
        ref_index <- match(f$reference_level, f$levels)
        shift <- log(profile / profile[ref_index])
        names(shift) <- f$levels
        beta <- beta + unname(shift[z])
      }
    }
  }
  list(eta = eta, beta = beta)
}

generate_event_times_internal <- function(lp, event_model) {
  n <- length(lp)
  target_hazard <- stats::rexp(n, rate = 1) / exp(lp)
  p0 <- 1 - exp(-target_hazard)
  p0 <- pmin(pmax(p0, .Machine$double.eps), 1 - .Machine$double.eps)

  type <- event_model$distribution
  if (type == "weibull") {
    scale <- event_model$median_months / (log(2)^(1 / event_model$shape))
    return(stats::qweibull(p0, shape = event_model$shape, scale = scale))
  }
  if (type == "exponential") {
    rate <- log(2) / event_model$median_months
    return(stats::qexp(p0, rate = rate))
  }
  if (type == "lognormal") {
    return(stats::qlnorm(p0, meanlog = log(event_model$median_months), sdlog = event_model$sdlog))
  }
  if (type == "loglogistic") {
    return(event_model$median_months * (p0 / (1 - p0))^(1 / event_model$shape))
  }
  stop("Unknown event distribution: ", type, call. = FALSE)
}

generate_dropout_times_internal <- function(n, censoring) {
  if (censoring$dropout_rate <= 0 || censoring$exponential_rate <= 0) {
    return(rep(Inf, n))
  }
  stats::rexp(n, rate = censoring$exponential_rate)
}

simulate_trial_internal <- function(settings, factors, seed, force_null = FALSE) {
  set.seed(seed)

  enroll_time <- generate_enrollment_times_internal(settings$n_total, settings$accrual)
  dat <- generate_factors_internal(settings$n_total, factors)
  dat$patient_id <- seq_len(settings$n_total)
  dat$enroll_time <- enroll_time

  factor_names <- vapply(factors, `[[`, character(1), "name")
  dat <- assign_block_randomization_internal(dat, factor_names, settings$block_size)

  effects <- compute_eta_beta_internal(
    dat,
    factors,
    treatment_hr = settings$treatment_hr,
    predictive_mode = settings$predictive_mode,
    force_null = force_null
  )
  dat$prognostic_linear_predictor <- effects$eta
  dat$individual_log_treatment_hr <- effects$beta
  dat$individual_treatment_hr <- exp(effects$beta)

  lp <- effects$eta + dat$A_trt * effects$beta
  dat$latent_event_time <- generate_event_times_internal(lp, settings$event_model)
  dat$dropout_time <- generate_dropout_times_internal(settings$n_total, settings$censoring)
  dat$max_followup_time <- rep(settings$censoring$max_followup_months, settings$n_total)

  dat$calendar_event_time <- dat$enroll_time + dat$latent_event_time
  dat$calendar_dropout_time <- dat$enroll_time + dat$dropout_time
  dat$calendar_max_followup_time <- dat$enroll_time + dat$max_followup_time
  dat$event_observable_before_cutoff <- as.integer(
    dat$latent_event_time <= dat$dropout_time &
      dat$latent_event_time <= dat$max_followup_time
  )
  dat$observable_event_calendar_time <- ifelse(
    dat$event_observable_before_cutoff == 1L,
    dat$calendar_event_time,
    Inf
  )

  observed_event_times <- sort(dat$observable_event_calendar_time[is.finite(dat$observable_event_calendar_time)])
  max_target <- max(settings$event_targets)
  if (length(observed_event_times) < max_target) return(NULL)

  cuts <- observed_event_times[settings$event_targets]
  names(cuts) <- names(settings$event_targets)

  list(
    dat = dat,
    cuts = cuts,
    enrollment_complete_time = max(dat$enroll_time),
    baseline_median_months = settings$event_model$baseline_median_months
  )
}

make_look_data_internal <- function(sim, look) {
  cut <- unname(sim$cuts[[look]])
  dat <- sim$dat[sim$dat$enroll_time <= cut, , drop = FALSE]
  administrative_time <- pmax(cut - dat$enroll_time, 0)

  dat$analysis_cutoff_months <- cut
  dat$administrative_time <- administrative_time
  dat$time <- pmin(
    dat$latent_event_time,
    dat$dropout_time,
    dat$max_followup_time,
    administrative_time
  )
  dat$status <- as.integer(
    dat$event_observable_before_cutoff == 1L &
      dat$calendar_event_time <= cut
  )
  dat$calendar_observed_time <- dat$enroll_time + dat$time

  reason <- rep("administrative_cutoff", nrow(dat))
  reason[dat$status == 1L] <- "event"
  non_event <- dat$status == 0L
  reason[non_event & dat$dropout_time <= dat$max_followup_time &
           dat$dropout_time <= administrative_time] <- "random_dropout"
  reason[non_event & dat$max_followup_time < dat$dropout_time &
           dat$max_followup_time <= administrative_time] <- "maximum_followup"
  dat$censor_reason <- reason
  dat
}

make_patient_output_internal <- function(sim, rep_id) {
  out <- lapply(names(sim$cuts), function(look) {
    cut <- unname(sim$cuts[[look]])
    included <- sim$dat$enroll_time <= cut
    dat <- sim$dat
    administrative_time <- pmax(cut - dat$enroll_time, 0)
    observed_time <- rep(NA_real_, nrow(dat))
    status <- rep(NA_integer_, nrow(dat))
    reason <- rep("not_yet_enrolled", nrow(dat))

    if (any(included)) {
      observed_time[included] <- pmin(
        dat$latent_event_time[included],
        dat$dropout_time[included],
        dat$max_followup_time[included],
        administrative_time[included]
      )
      status[included] <- as.integer(
        dat$event_observable_before_cutoff[included] == 1L &
          dat$calendar_event_time[included] <= cut
      )
      reason[included] <- "administrative_cutoff"
      idx_event <- which(included & !is.na(status) & status == 1L)
      idx_dropout <- which(
        included & !is.na(status) & status == 0L &
          dat$dropout_time <= dat$max_followup_time &
          dat$dropout_time <= administrative_time
      )
      idx_max_followup <- which(
        included & !is.na(status) & status == 0L &
          dat$max_followup_time < dat$dropout_time &
          dat$max_followup_time <= administrative_time
      )
      reason[idx_event] <- "event"
      reason[idx_dropout] <- "random_dropout"
      reason[idx_max_followup] <- "maximum_followup"
    }

    data.frame(
      rep_id = rep_id,
      look = look,
      analysis_cutoff_months = cut,
      dat,
      included_at_look = included,
      observed_followup_time = observed_time,
      observed_status = status,
      censor_reason_at_look = reason,
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  })
  do.call(rbind, out)
}

look_timing_internal <- function(dat, sim, look, event_target) {
  n_enrolled <- nrow(dat)
  data.frame(
    look = look,
    event_target = as.integer(event_target),
    cutoff_calendar_time_months = unname(sim$cuts[[look]]),
    enrollment_complete_time_months = sim$enrollment_complete_time,
    enrollment_complete_by_look = as.integer(sim$enrollment_complete_time <= sim$cuts[[look]]),
    n_enrolled_at_look = n_enrolled,
    enrollment_fraction_at_look = n_enrolled / nrow(sim$dat),
    actual_events_at_look = sum(dat$status),
    median_followup_months = stats::median(dat$time),
    mean_followup_months = mean(dat$time),
    event_proportion = mean(dat$censor_reason == "event"),
    random_dropout_proportion = mean(dat$censor_reason == "random_dropout"),
    administrative_censoring_proportion = mean(dat$censor_reason == "administrative_cutoff"),
    maximum_followup_censoring_proportion = mean(dat$censor_reason == "maximum_followup"),
    stringsAsFactors = FALSE
  )
}

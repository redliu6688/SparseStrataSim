resolve_patient_replicates_internal <- function(patient_output, n_sim) {
  if (is.character(patient_output)) {
    patient_output <- match.arg(patient_output, c("none", "example", "all"))
    if (patient_output == "none") return(integer(0))
    if (patient_output == "example") return(1L)
    return(seq_len(n_sim))
  }

  if (is.numeric(patient_output)) {
    ids <- unique(as.integer(patient_output))
    if (length(ids) < 1L || any(!is.finite(ids)) || any(ids < 1L) || any(ids > n_sim)) {
      stop("Numeric patient_output must contain replicate IDs between 1 and n_sim.", call. = FALSE)
    }
    return(sort(ids))
  }

  stop("patient_output must be 'none', 'example', 'all', or numeric replicate IDs.", call. = FALSE)
}

validate_run_settings_internal <- function(settings, factors, strategies) {
  validate_factors(factors)
  validate_strategies(strategies, factors)
  assert_scalar_number(settings$n_total, "n_total", lower = 10, integer = TRUE)
  if (is.null(names(settings$event_targets)) || any(!nzchar(names(settings$event_targets)))) {
    stop("event_targets must be named, for example c(IA=200, FA=350).", call. = FALSE)
  }
  if (any(settings$event_targets <= 0) || any(settings$event_targets >= settings$n_total)) {
    stop("Every event target must be between 1 and n_total - 1.", call. = FALSE)
  }
  if (is.unsorted(settings$event_targets, strictly = TRUE)) {
    stop("event_targets must be strictly increasing.", call. = FALSE)
  }
  assert_scalar_number(settings$treatment_hr, "treatment_hr", lower = 0.01, upper = 10)
  assert_scalar_number(settings$n_sim, "n_sim", lower = 1, integer = TRUE)
  if (!is.finite(settings$seed) ||
      settings$seed + null_seed_offset_internal(settings$n_sim) +
        1000 * settings$n_sim + 50 > .Machine$integer.max) {
    stop("The seed range exceeds R's integer limits. Reduce n_sim or seed.", call. = FALSE)
  }
  assert_scalar_number(settings$cores, "cores", lower = 1, integer = TRUE)
  assert_scalar_number(settings$block_size, "block_size", lower = 2, integer = TRUE)
  if (settings$block_size %% 2L != 0L) stop("block_size must be even.", call. = FALSE)
  assert_scalar_number(settings$one_sided_alpha, "one_sided_alpha", lower = 1e-6, upper = 0.5)
  if (!settings$predictive_mode %in% c("centered", "direct")) {
    stop("predictive_mode must be 'centered' or 'direct'.", call. = FALSE)
  }
  validate_accrual_model_internal(settings$accrual, settings$n_total)
  validate_event_model_internal(settings$event_model)
  validate_censoring_model_internal(settings$censoring)
  invisible(TRUE)
}

run_replicate_internal <- function(rep_id, settings, factors, strategies,
                                   force_null = FALSE, seed_offset = 0L) {
  seed0 <- as.double(settings$seed) + seed_offset + rep_id * 1000
  sim <- NULL
  attempt <- 0L
  while (is.null(sim) && attempt < 50L) {
    attempt <- attempt + 1L
    sim <- simulate_trial_internal(
      settings, factors, seed0 + attempt, force_null = force_null
    )
  }
  if (is.null(sim)) {
    stop(
      "Unable to generate enough observable events after 50 attempts. Consider a larger sample size, lower event target, less censoring, or longer maximum follow-up.",
      call. = FALSE
    )
  }

  factor_names <- vapply(factors, `[[`, character(1), "name")
  has_predictive <- any(vapply(
    factors,
    function(x) x$role %in% c("predictive", "both"),
    logical(1)
  ))
  beta_ref <- if (force_null) 0 else if (has_predictive) NA_real_ else log(settings$treatment_hr)
  rows <- list()
  timing_rows <- list()

  for (look in names(settings$event_targets)) {
    dat <- make_look_data_internal(sim, look)
    total_events <- sum(dat$status)
    timing_rows[[length(timing_rows) + 1L]] <- look_timing_internal(
      dat,
      sim,
      look,
      settings$event_targets[[look]]
    )

    H_full <- apply_strategy_internal(dat, strategy_full(), factor_names)
    H_unstrat <- rep("ALL", nrow(dat))
    info_full <- compute_logrank_info_internal(dat, H_full)
    info_unstrat <- compute_logrank_info_internal(dat, H_unstrat)

    for (strategy in strategies) {
      H <- apply_strategy_internal(dat, strategy, factor_names)
      fit <- fit_cox_internal(dat, H)
      info <- compute_logrank_info_internal(dat, H)
      sparse <- sparse_diagnostics_internal(dat, H, settings$small_event_cutoff)
      covered <- if (!is.na(beta_ref) && is.finite(fit$beta) && is.finite(fit$se)) {
        as.integer(
          beta_ref >= fit$beta - 1.96 * fit$se &&
            beta_ref <= fit$beta + 1.96 * fit$se
        )
      } else {
        NA_integer_
      }

      rows[[length(rows) + 1L]] <- data.frame(
        rep_id = rep_id,
        look = look,
        strategy = strategy$name,
        strategy_type = strategy$type,
        simulation_type = if (force_null) "matched_null" else "primary",
        beta_ref = beta_ref,
        hr_ref = if (is.na(beta_ref)) NA_real_ else exp(beta_ref),
        beta_hat = fit$beta,
        hr_hat = if (is.finite(fit$beta)) exp(fit$beta) else NA_real_,
        se_beta = fit$se,
        p_one_sided = fit$p_one_sided,
        reject = as.integer(
          is.finite(fit$p_one_sided) &&
            fit$p_one_sided < settings$one_sided_alpha
        ),
        squared_error_loghr = if (!is.na(beta_ref) && is.finite(fit$beta)) {
          (fit$beta - beta_ref)^2
        } else {
          NA_real_
        },
        covered = covered,
        warning = as.integer(fit$warning),
        failed = as.integer(fit$failed),
        stable = as.integer(fit$stable),
        warning_message = fit$warning_message,
        generation_attempts = attempt,
        total_events = total_events,
        cutoff_calendar_time_months = unname(sim$cuts[[look]]),
        n_enrolled_at_look = nrow(dat),
        enrollment_fraction_at_look = nrow(dat) / settings$n_total,
        median_followup_months = stats::median(dat$time),
        random_dropout_proportion = mean(dat$censor_reason == "random_dropout"),
        administrative_censoring_proportion = mean(dat$censor_reason == "administrative_cutoff"),
        maximum_followup_censoring_proportion = mean(dat$censor_reason == "maximum_followup"),
        info_null = info,
        deff = 4 * info,
        deff_ratio = if (total_events > 0L) 4 * info / total_events else NA_real_,
        info_ratio_vs_full = if (info_full > 0) info / info_full else NA_real_,
        info_ratio_vs_unstrat = if (info_unstrat > 0) info / info_unstrat else NA_real_,
        n_analysis_strata = unname(sparse["n_analysis_strata"]),
        p_no_event = unname(sparse["p_no_event"]),
        p_small = unname(sparse["p_small"]),
        event_share_small = unname(sparse["event_share_small"]),
        p_one_arm_event = unname(sparse["p_one_arm_event"]),
        stringsAsFactors = FALSE
      )
    }
  }

  patient_data <- if (!force_null && rep_id %in% settings$patient_replicates) {
    make_patient_output_internal(sim, rep_id)
  } else {
    NULL
  }

  list(
    analysis = do.call(rbind, rows),
    look_timing = do.call(rbind, timing_rows),
    patient_data = patient_data
  )
}

# Reserve 1,000 seeds per replicate. At most 50 are used.
# Preserve the original seed offset for runs through 100,000 replicates.
null_seed_offset_internal <- function(n) {
  max(100000000, 1000 * as.double(n))
}

run_paired_replicate_internal <- function(rep_id, settings, factors, strategies) {
  primary <- run_replicate_internal(
    rep_id = rep_id,
    settings = settings,
    factors = factors,
    strategies = strategies,
    force_null = FALSE,
    seed_offset = 0L
  )
  matched_null <- run_replicate_internal(
    rep_id = rep_id,
    settings = settings,
    factors = factors,
    strategies = strategies,
    force_null = TRUE,
    seed_offset = null_seed_offset_internal(settings$n_sim)
  )
  list(primary = primary, matched_null = matched_null)
}

summarize_look_timing_internal <- function(raw_timing, settings) {
  groups <- split(raw_timing, raw_timing$look)
  out <- lapply(groups, function(x) {
    data.frame(
      look = x$look[1L],
      event_target = x$event_target[1L],
      n_reps = nrow(x),
      mean_analysis_time_months = safe_mean(x$cutoff_calendar_time_months),
      analysis_time_q05_months = safe_quantile(x$cutoff_calendar_time_months, 0.05),
      median_analysis_time_months = safe_quantile(x$cutoff_calendar_time_months, 0.50),
      analysis_time_q95_months = safe_quantile(x$cutoff_calendar_time_months, 0.95),
      mean_enrollment_completion_time_months = safe_mean(x$enrollment_complete_time_months),
      enrollment_complete_by_look_rate = safe_mean(x$enrollment_complete_by_look),
      mean_n_enrolled = safe_mean(x$n_enrolled_at_look),
      mean_enrollment_fraction = safe_mean(x$enrollment_fraction_at_look),
      mean_actual_events = safe_mean(x$actual_events_at_look),
      median_followup_months = safe_mean(x$median_followup_months),
      mean_followup_months = safe_mean(x$mean_followup_months),
      event_proportion = safe_mean(x$event_proportion),
      dropout_proportion = safe_mean(x$random_dropout_proportion),
      administrative_censoring_proportion = safe_mean(x$administrative_censoring_proportion),
      maximum_followup_censoring_proportion = safe_mean(x$maximum_followup_censoring_proportion),
      stringsAsFactors = FALSE
    )
  })
  ans <- do.call(rbind, out)
  ans <- ans[match(names(settings$event_targets), ans$look), , drop = FALSE]
  rownames(ans) <- NULL
  ans
}

summarize_raw_internal <- function(raw, null_raw, settings, factors, look_summary) {
  keys <- interaction(raw$look, raw$strategy, drop = TRUE)
  groups <- split(raw, keys)
  planned_strata <- count_planned_strata(factors)
  predictive_present <- any(vapply(
    factors,
    function(x) x$role %in% c("predictive", "both"),
    logical(1)
  ))
  is_null_scenario <- !predictive_present && abs(log(settings$treatment_hr)) < 1e-12

  null_rate_table <- stats::aggregate(
    reject ~ look + strategy,
    data = null_raw,
    FUN = function(z) mean(z, na.rm = TRUE)
  )
  names(null_rate_table)[names(null_rate_table) == "reject"] <- "type1_error"
  null_n_table <- stats::aggregate(
    rep_id ~ look + strategy,
    data = null_raw,
    FUN = length
  )
  names(null_n_table)[names(null_n_table) == "rep_id"] <- "n_null_reps"
  null_rate_table <- merge(
    null_rate_table, null_n_table,
    by = c("look", "strategy"), all = TRUE, sort = FALSE
  )

  out <- lapply(groups, function(x) {
    beta <- x$beta_hat[is.finite(x$beta_hat)]
    beta_ref <- unique(x$beta_ref)[1L]
    mean_log_hr <- safe_mean(beta)
    loghr_bias <- if (!is.na(beta_ref)) mean_log_hr - beta_ref else NA_real_
    loghr_mse <- if (!is.na(beta_ref)) safe_mean(x$squared_error_loghr) else NA_real_
    rejection_probability <- mean(x$reject, na.rm = TRUE)
    null_match <- null_rate_table[
      null_rate_table$look == x$look[1L] &
        null_rate_table$strategy == x$strategy[1L],
      ,
      drop = FALSE
    ]
    matched_type1_error <- if (nrow(null_match) == 1L) {
      null_match$type1_error[1L]
    } else {
      NA_real_
    }
    n_null_reps <- if (nrow(null_match) == 1L) {
      null_match$n_null_reps[1L]
    } else {
      0L
    }

    data.frame(
      look = x$look[1L],
      strategy = x$strategy[1L],
      strategy_type = x$strategy_type[1L],
      n_reps = nrow(x),
      n_null_reps = n_null_reps,
      n_planned_strata = planned_strata,
      event_target = unname(settings$event_targets[[x$look[1L]]]),
      events_per_planned_stratum = unname(settings$event_targets[[x$look[1L]]]) / planned_strata,
      true_log_hr = beta_ref,
      true_hr = unique(x$hr_ref)[1L],
      power = if (is_null_scenario) NA_real_ else rejection_probability,
      type1_error = matched_type1_error,
      mean_log_hr = mean_log_hr,
      median_log_hr = if (length(beta) > 0L) stats::median(beta) else NA_real_,
      mean_hr = safe_mean(x$hr_hat),
      median_hr = safe_quantile(x$hr_hat, 0.50),
      empirical_se = safe_sd(beta),
      mean_model_based_se = safe_mean(x$se_beta),
      loghr_bias = loghr_bias,
      absolute_loghr_bias = abs(loghr_bias),
      loghr_mse = loghr_mse,
      loghr_rmse = sqrt(loghr_mse),
      coverage = safe_mean(x$covered),
      finite_estimate_rate = mean(is.finite(x$beta_hat) & is.finite(x$se_beta)),
      stable_fit_rate = mean(x$stable, na.rm = TRUE),
      primary_retry_rate = mean(x$generation_attempts > 1L),
      null_retry_rate = mean(null_raw$generation_attempts[
        null_raw$look == x$look[1L] & null_raw$strategy == x$strategy[1L]
      ] > 1L),
      failure_rate = mean(x$failed, na.rm = TRUE),
      warning_rate = mean(x$warning, na.rm = TRUE),
      effective_information = safe_mean(x$deff),
      effective_information_ratio = safe_mean(x$deff_ratio),
      information_loss_ratio = 1 - safe_mean(x$deff_ratio),
      effective_information_ratio_q05 = safe_quantile(x$deff_ratio, 0.05),
      information_ratio_vs_full = safe_mean(x$info_ratio_vs_full),
      information_ratio_vs_unstratified = safe_mean(x$info_ratio_vs_unstrat),
      mean_number_analysis_strata = safe_mean(x$n_analysis_strata),
      no_event_strata_proportion = safe_mean(x$p_no_event),
      sparse_strata_proportion = safe_mean(x$p_small),
      sparse_event_share = safe_mean(x$event_share_small),
      one_arm_event_strata_proportion = safe_mean(x$p_one_arm_event),
      stringsAsFactors = FALSE
    )
  })
  summary <- do.call(rbind, out)
  rownames(summary) <- NULL

  full_rows <- summary[summary$strategy_type == "full", c("look", "mean_log_hr")]
  names(full_rows)[2L] <- "full_mean_log_hr"
  summary <- merge(summary, full_rows, by = "look", all.x = TRUE, sort = FALSE)
  summary$loghr_shift_from_full <- summary$mean_log_hr - summary$full_mean_log_hr
  summary$absolute_loghr_shift_from_full <- abs(summary$loghr_shift_from_full)

  timing_keep <- c(
    "look", "mean_analysis_time_months",
    "analysis_time_q05_months", "analysis_time_q95_months",
    "mean_n_enrolled", "mean_enrollment_fraction",
    "median_followup_months", "dropout_proportion",
    "administrative_censoring_proportion",
    "maximum_followup_censoring_proportion"
  )
  summary <- merge(
    summary,
    look_summary[, timing_keep, drop = FALSE],
    by = "look",
    all.x = TRUE,
    sort = FALSE
  )
  summary <- summary[
    order(match(summary$look, names(settings$event_targets)), summary$strategy),
    ,
    drop = FALSE
  ]
  rownames(summary) <- NULL
  summary
}

simple_summary_internal <- function(summary) {
  keep <- c(
    "look", "strategy", "strategy_type", "n_reps", "n_null_reps",
    "n_planned_strata", "event_target", "events_per_planned_stratum",
    "mean_analysis_time_months", "mean_n_enrolled",
    "mean_enrollment_fraction", "median_followup_months",
    "power", "type1_error", "mean_hr", "empirical_se",
    "loghr_bias", "absolute_loghr_bias", "loghr_mse",
    "loghr_shift_from_full", "absolute_loghr_shift_from_full",
    "coverage", "effective_information_ratio", "information_loss_ratio",
    "sparse_event_share", "one_arm_event_strata_proportion",
    "warning_rate", "stable_fit_rate"
  )
  summary[, keep, drop = FALSE]
}

#' Run a calendar-time sparse-strata survival simulation
#'
#' @param factors Factor specifications.
#' @param strategies Strategy specifications. Defaults are generated from factors.
#' @param n_total Sample size.
#' @param event_targets Named event targets, such as c(IA=200, FA=350).
#' @param treatment_hr Common treatment HR when no predictive factors are present.
#'   Accepts a numeric HR or one of weak, moderate, strong, or very_strong.
#' @param accrual Calendar-time accrual model created with make_accrual_model().
#' @param event_model Baseline survival model created with make_event_model().
#' @param censoring Random and maximum-follow-up censoring model created with
#'   make_censoring_model().
#' @param n_sim Number of primary simulation replicates. The same number of
#'   matched null replicates is run automatically with every individual
#'   treatment HR set to 1, so type I error is available for every strategy.
#' @param cores Number of PSOCK workers. Use 1 for a pilot run.
#' @param seed Base random seed.
#' @param block_size Permuted-block size within each full randomization stratum.
#' @param one_sided_alpha One-sided significance level.
#' @param small_event_cutoff Sparse-stratum event threshold.
#' @param predictive_mode centered preserves the common log-HR anchor; direct
#'   treats profiles as factor-level contrasts relative to the reference level.
#' @param patient_output none, example, all, or numeric replicate IDs. Patient
#'   output includes enrollment, latent event, dropout, calendar, and look-level
#'   observed follow-up variables.
#' @param output simple omits replicate-level analysis and timing output; full
#'   retains them.
#' @param verbose Print progress information.
#' @return An object of class sparse_strata_result containing primary and
#'   matched-null operating characteristics.
#' @export
run_sparse_strata_sim <- function(
    factors = make_default_factor_set(),
    strategies = NULL,
    n_total = 600L,
    event_targets = c(IA = 200L, FA = 350L),
    treatment_hr = 0.70,
    accrual = make_accrual_model("uniform", duration_months = 18),
    event_model = make_event_model("weibull", median_months = 8, shape = 1.5),
    censoring = make_censoring_model(
      dropout_rate = 0.05,
      dropout_time_months = 12,
      max_followup_months = Inf
    ),
    n_sim = 1000L,
    cores = 1L,
    seed = 20260728L,
    block_size = 4L,
    one_sided_alpha = 0.025,
    small_event_cutoff = 5L,
    predictive_mode = c("centered", "direct"),
    patient_output = c("none", "example", "all"),
    output = c("simple", "full"),
    verbose = TRUE) {
  predictive_mode <- match.arg(predictive_mode)
  output <- match.arg(output)
  if (is.character(patient_output) && length(patient_output) > 1L) {
    patient_output <- patient_output[1L]
  }

  treatment_hr_input <- treatment_hr
  treatment_hr <- resolve_treatment_hr_internal(treatment_hr, "treatment_hr")
  event_target_names <- names(event_targets)
  event_targets <- as.integer(event_targets)
  if (is.null(event_target_names)) {
    event_target_names <- paste0("Look", seq_along(event_targets))
  }
  names(event_targets) <- event_target_names

  if (is.null(strategies)) {
    strategies <- default_sparse_strata_strategies(factors, small_event_cutoff)
  }
  strategies <- resolve_strategy_orders_internal(strategies, factors)
  patient_replicates <- resolve_patient_replicates_internal(patient_output, as.integer(n_sim))

  settings <- list(
    n_total = as.integer(n_total),
    event_targets = event_targets,
    treatment_hr = treatment_hr,
    treatment_hr_input = treatment_hr_input,
    accrual = accrual,
    event_model = event_model,
    censoring = censoring,
    n_sim = as.integer(n_sim),
    cores = as.integer(cores),
    seed = as.integer(seed),
    block_size = as.integer(block_size),
    one_sided_alpha = one_sided_alpha,
    small_event_cutoff = as.integer(small_event_cutoff),
    predictive_mode = predictive_mode,
    patient_output = patient_output,
    patient_replicates = patient_replicates
  )
  validate_run_settings_internal(settings, factors, strategies)

  if (verbose) {
    message("SparseStrataSim calendar-time simulation")
    message("  Planned strata: ", count_planned_strata(factors))
    message("  Event targets: ", paste(names(event_targets), event_targets, sep = "=", collapse = ", "))
    message("  Accrual: ", accrual$distribution)
    message(
      "  Event model: ", event_model$distribution,
      "; reference median = ", round(event_model$baseline_median_months, 2), " months"
    )
    message(
      "  Dropout: ", round(100 * censoring$dropout_rate, 1),
      "% by ", censoring$dropout_time_months, " months (exponential)"
    )
    message("  Primary replicates: ", n_sim, "; matched null replicates: ", n_sim)
    message("  Cores: ", cores)
  }

  ids <- seq_len(settings$n_sim)
  if (settings$cores > 1L) {
    cl <- parallel::makeCluster(settings$cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, library(SparseStrataSim))
    replicate_results <- parallel::parLapply(
      cl,
      ids,
      function(i, settings, factors, strategies) {
        run_paired_replicate_internal(i, settings, factors, strategies)
      },
      settings = settings,
      factors = factors,
      strategies = strategies
    )
  } else {
    replicate_results <- lapply(ids, function(i) {
      if (verbose && (i == 1L || i %% max(1L, floor(settings$n_sim / 10L)) == 0L)) {
        message("  Completed ", i, " / ", settings$n_sim)
      }
      run_paired_replicate_internal(i, settings, factors, strategies)
    })
  }

  primary_results <- lapply(replicate_results, `[[`, "primary")
  null_results <- lapply(replicate_results, `[[`, "matched_null")

  raw <- do.call(rbind, lapply(primary_results, `[[`, "analysis"))
  null_raw <- do.call(rbind, lapply(null_results, `[[`, "analysis"))
  look_timing_raw <- do.call(rbind, lapply(primary_results, `[[`, "look_timing"))
  patient_list <- lapply(primary_results, `[[`, "patient_data")
  patient_list <- patient_list[!vapply(patient_list, is.null, logical(1))]
  patient_data <- if (length(patient_list) > 0L) do.call(rbind, patient_list) else NULL

  look_summary <- summarize_look_timing_internal(look_timing_raw, settings)
  summary_full <- summarize_raw_internal(
    raw = raw,
    null_raw = null_raw,
    settings = settings,
    factors = factors,
    look_summary = look_summary
  )
  summary_simple <- simple_summary_internal(summary_full)

  result <- list(
    summary = if (output == "simple") summary_simple else summary_full,
    summary_full = summary_full,
    look_summary = look_summary,
    raw = if (output == "full") raw else NULL,
    null_raw = if (output == "full") null_raw else NULL,
    look_timing_raw = if (output == "full") look_timing_raw else NULL,
    patient_data = patient_data,
    settings = settings,
    factors = factors,
    strategies = strategies,
    output = output
  )
  class(result) <- "sparse_strata_result"
  result
}

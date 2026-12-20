event_count_by_stratum_internal <- function(dat, H) {
  out <- stats::aggregate(dat$status, by = list(H = H), FUN = sum)
  names(out)[2L] <- "events"
  out
}

has_small_internal <- function(dat, factor_names, cutoff) {
  H <- make_factor_label_internal(dat, factor_names)
  counts <- event_count_by_stratum_internal(dat, H)
  any(counts$events < cutoff)
}

remove_until_no_small_internal <- function(dat, factor_names, order, cutoff) {
  kept <- factor_names
  removed <- character(0)
  for (f in order) {
    if (!has_small_internal(dat, kept, cutoff)) break
    kept <- setdiff(kept, f)
    removed <- c(removed, f)
    if (length(kept) == 0L) break
  }
  list(kept = kept, removed = removed)
}

apply_strategy_internal <- function(dat, strategy, factor_names) {
  type <- strategy$type
  if (type == "unstratified") return(rep("ALL", nrow(dat)))
  if (type == "full") return(make_factor_label_internal(dat, factor_names))

  if (type == "collapse") {
    dat2 <- dat
    old <- as.character(dat2[[strategy$factor]])
    new <- rep(NA_character_, length(old))
    used <- character(0)
    for (g in names(strategy$groups)) {
      vals <- strategy$groups[[g]]
      new[old %in% vals] <- g
      used <- c(used, vals)
    }
    if (any(is.na(new))) {
      stop("Collapse strategy ", strategy$name, " does not map all observed levels of ", strategy$factor, ".", call. = FALSE)
    }
    dat2[[strategy$factor]] <- new
    return(make_factor_label_internal(dat2, factor_names))
  }

  if (type == "pool_sparse") {
    H0 <- make_factor_label_internal(dat, factor_names)
    counts <- event_count_by_stratum_internal(dat, H0)
    small <- counts$H[counts$events < strategy$cutoff]
    return(ifelse(H0 %in% small, "POOLED_SMALL", H0))
  }

  if (type == "remove_order") {
    remove_order <- resolve_remove_order_internal(strategy, factor_names)
    rr <- remove_until_no_small_internal(dat, factor_names, remove_order, strategy$cutoff)
    return(make_factor_label_internal(dat, rr$kept))
  }

  if (type == "partial_cross") {
    z <- as.character(dat[[strategy$factor]])
    other <- setdiff(factor_names, strategy$factor)
    H_other <- make_factor_label_internal(dat, other)
    rare <- z %in% strategy$rare_levels
    H <- character(length(z))
    H[rare] <- paste0(strategy$factor, "_RARE_", z[rare])
    if (strategy$combine_common) {
      H[!rare] <- paste0(strategy$factor, "_COMMON_", H_other[!rare])
    } else {
      H[!rare] <- paste0(strategy$factor, "_", z[!rare], "_", H_other[!rare])
    }
    return(H)
  }

  stop("Unknown strategy type: ", type, call. = FALSE)
}

fit_cox_internal <- function(dat, H) {
  dat$H_analysis <- factor(H)
  warnings <- character(0)
  fit <- withCallingHandlers(
    tryCatch({
      if (nlevels(dat$H_analysis) <= 1L) {
        survival::coxph(survival::Surv(time, status) ~ A_trt,
                        data = dat, ties = "efron",
                        control = survival::coxph.control(iter.max = 30))
      } else {
        survival::coxph(survival::Surv(time, status) ~ A_trt + strata(H_analysis),
                        data = dat, ties = "efron",
                        control = survival::coxph.control(iter.max = 30))
      }
    }, error = function(e) e),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )

  if (inherits(fit, "error")) {
    return(list(beta = NA_real_, se = NA_real_, p_one_sided = NA_real_,
                warning = TRUE, failed = TRUE, stable = FALSE,
                warning_message = conditionMessage(fit)))
  }
  sm <- tryCatch(summary(fit), error = function(e) NULL)
  if (is.null(sm) || !"A_trt" %in% rownames(sm$coefficients)) {
    return(list(beta = NA_real_, se = NA_real_, p_one_sided = NA_real_,
                warning = TRUE, failed = TRUE, stable = FALSE,
                warning_message = "Cox summary failed or treatment coefficient missing."))
  }
  beta <- unname(sm$coefficients["A_trt", "coef"])
  se <- unname(sm$coefficients["A_trt", "se(coef)"])
  extreme <- !is.finite(beta) || !is.finite(se) || abs(beta) > 5 || se > 3
  stable <- is.finite(beta) && is.finite(se) && length(warnings) == 0L && !extreme
  list(
    beta = beta,
    se = se,
    p_one_sided = if (is.finite(beta) && is.finite(se) && se > 0) stats::pnorm(beta / se) else NA_real_,
    warning = length(warnings) > 0L,
    failed = FALSE,
    stable = stable,
    warning_message = paste(unique(warnings), collapse = " | ")
  )
}

sparse_diagnostics_internal <- function(dat, H, cutoff) {
  tmp <- data.frame(H = H, A_trt = dat$A_trt, status = dat$status)
  total_events <- sum(tmp$status)
  counts <- event_count_by_stratum_internal(dat, H)
  event_share_small <- if (total_events > 0L) {
    sum(counts$events[counts$events < cutoff]) / total_events
  } else NA_real_

  one_arm <- 0L
  event_strata <- 0L
  for (h in unique(H)) {
    e0 <- sum(tmp$status[tmp$H == h & tmp$A_trt == 0L])
    e1 <- sum(tmp$status[tmp$H == h & tmp$A_trt == 1L])
    if (e0 + e1 > 0L) {
      event_strata <- event_strata + 1L
      if (e0 == 0L || e1 == 0L) one_arm <- one_arm + 1L
    }
  }
  c(
    n_analysis_strata = length(unique(H)),
    p_no_event = mean(counts$events == 0L),
    p_small = mean(counts$events < cutoff),
    event_share_small = event_share_small,
    p_one_arm_event = if (event_strata > 0L) one_arm / event_strata else NA_real_
  )
}

compute_logrank_info_internal <- function(dat, H) {
  df <- data.frame(time = dat$time, status = dat$status, A_trt = dat$A_trt, H = H)
  info <- 0
  for (h in unique(df$H)) {
    sub <- df[df$H == h, , drop = FALSE]
    event_times <- sort(unique(sub$time[sub$status == 1L]))
    for (tt in event_times) {
      risk <- sub[sub$time >= tt, , drop = FALSE]
      Y <- nrow(risk)
      if (Y <= 1L) next
      Y1 <- sum(risk$A_trt == 1L)
      Y0 <- Y - Y1
      d <- sum(sub$status == 1L & sub$time == tt)
      finite_factor <- if (Y > 1L) (Y - d) / (Y - 1L) else 0
      info <- info + d * (Y1 * Y0) / (Y^2) * finite_factor
    }
  }
  info
}

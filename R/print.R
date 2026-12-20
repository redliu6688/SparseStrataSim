#' @export
print.sparse_strata_result <- function(x, ...) {
  cat("SparseStrataSim calendar-time result\n")
  cat("  Planned strata:", count_planned_strata(x$factors), "\n")
  cat("  Primary replicates:", x$settings$n_sim, "\n")
  cat("  Matched null replicates:", x$settings$n_sim, "\n")
  cat(
    "  Event targets:",
    paste(names(x$settings$event_targets), x$settings$event_targets, sep = "=", collapse = ", "),
    "\n"
  )
  cat("  Accrual model:", x$settings$accrual$distribution, "\n")
  cat(
    "  Event model:", x$settings$event_model$distribution,
    "with reference median", round(x$settings$event_model$baseline_median_months, 2),
    "months\n"
  )
  cat(
    "  Dropout:", round(100 * x$settings$censoring$dropout_rate, 1),
    "% by", x$settings$censoring$dropout_time_months,
    "months (exponential)\n"
  )
  invisible(x)
}

#' @export
summary.sparse_strata_result <- function(object, ...) {
  object$summary
}

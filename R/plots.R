metric_spec_internal <- function() {
  data.frame(
    metric = c(
      "power", "type1_error", "mean_hr", "empirical_se",
      "loghr_bias", "absolute_loghr_bias", "loghr_mse",
      "coverage", "effective_information_ratio", "information_loss_ratio",
      "sparse_event_share", "one_arm_event_strata_proportion",
      "warning_rate", "stable_fit_rate", "mean_analysis_time_months"
    ),
    label = c(
      "Power", "Type I error", "Mean estimated HR", "Empirical log-HR SE",
      "Log-HR bias", "Absolute log-HR bias", "Log-HR MSE",
      "95% coverage", "Effective information retained", "Information loss",
      "Events in sparse strata", "One-arm event strata",
      "Warning rate", "Stable-fit rate", "Mean analysis time (months)"
    ),
    percent = c(
      TRUE, TRUE, FALSE, FALSE,
      FALSE, FALSE, FALSE,
      TRUE, TRUE, TRUE,
      TRUE, TRUE,
      TRUE, TRUE, FALSE
    ),
    stringsAsFactors = FALSE
  )
}

#' List metrics available for plotting
#'
#' @return A data frame containing supported metric names and display labels.
#' @export
available_result_metrics <- function() {
  metric_spec_internal()
}

resolve_metric_internal <- function(metric) {
  if (!is.character(metric) || length(metric) != 1L || !nzchar(metric)) {
    stop("metric must be one non-empty character value.", call. = FALSE)
  }
  aliases <- c(
    mse = "loghr_mse",
    log_hr_mse = "loghr_mse",
    bias = "loghr_bias",
    absolute_bias = "absolute_loghr_bias",
    deff_ratio = "effective_information_ratio",
    information_retained = "effective_information_ratio",
    information_loss = "information_loss_ratio",
    one_arm_strata = "one_arm_event_strata_proportion",
    analysis_time = "mean_analysis_time_months"
  )
  if (metric %in% names(aliases)) metric <- unname(aliases[[metric]])
  spec <- metric_spec_internal()
  if (!metric %in% spec$metric) {
    stop(
      "Unsupported metric. Use one of: ",
      paste(spec$metric, collapse = ", "),
      call. = FALSE
    )
  }
  metric
}

final_look_internal <- function(result) {
  tail(names(result$settings$event_targets), 1L)
}

format_percent_axis_internal <- function(x) {
  paste0(formatC(100 * x, format = "f", digits = 0), "%")
}

#' Plot one result metric across analysis strategies
#'
#' This function does not run a simulation. It visualizes an existing
#' `sparse_strata_result` object. No plots are created automatically by the
#' package; the user must call this function.
#'
#' @param result A `sparse_strata_result` object.
#' @param metric Metric name returned by `available_result_metrics()`.
#' @param look Analysis look. Defaults to the final look.
#' @param plot_type Either bar or point.
#' @param sort_strategies If TRUE, order strategies by the selected metric.
#' @return A ggplot object.
#' @export
plot_strategy_metric <- function(result,
                                 metric = "power",
                                 look = NULL,
                                 plot_type = c("bar", "point"),
                                 sort_strategies = FALSE) {
  if (!inherits(result, "sparse_strata_result")) {
    stop("result must come from run_sparse_strata_sim().", call. = FALSE)
  }
  metric <- resolve_metric_internal(metric)
  plot_type <- match.arg(plot_type)
  if (is.null(look)) look <- final_look_internal(result)

  dat <- result$summary_full[result$summary_full$look == look, , drop = FALSE]
  if (nrow(dat) == 0L) stop("Requested look was not found: ", look, call. = FALSE)
  if (!metric %in% names(dat)) stop("Metric is not present in the result summary.", call. = FALSE)
  dat$value <- dat[[metric]]
  dat <- dat[is.finite(dat$value), , drop = FALSE]
  if (nrow(dat) == 0L) {
    alternative <- if (metric == "power") "type1_error" else NULL
    stop(
      "The selected metric has no finite values at this look.",
      if (!is.null(alternative)) paste0(" For a null scenario, use metric='", alternative, "'.") else "",
      call. = FALSE
    )
  }

  if (sort_strategies) {
    dat$strategy <- factor(dat$strategy, levels = dat$strategy[order(dat$value)])
  } else {
    dat$strategy <- factor(dat$strategy, levels = dat$strategy)
  }

  spec <- metric_spec_internal()
  label <- spec$label[match(metric, spec$metric)]
  is_percent <- spec$percent[match(metric, spec$metric)]

  p <- ggplot2::ggplot(dat, ggplot2::aes(x = strategy, y = value))
  if (plot_type == "bar") {
    p <- p + ggplot2::geom_col(
      ggplot2::aes(fill = strategy),
      width = 0.68,
      show.legend = FALSE
    )
  } else {
    p <- p + ggplot2::geom_point(
      ggplot2::aes(color = strategy),
      size = 2.6,
      show.legend = FALSE
    ) +
      ggplot2::geom_segment(
        ggplot2::aes(xend = strategy, y = 0, yend = value, color = strategy),
        linewidth = 0.45,
        show.legend = FALSE
      )
  }

  if (metric %in% c("loghr_bias", "absolute_loghr_bias")) {
    p <- p + ggplot2::geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4)
  }
  if (metric == "mean_hr" && any(is.finite(dat$true_hr))) {
    p <- p + ggplot2::geom_hline(
      yintercept = unique(dat$true_hr[is.finite(dat$true_hr)])[1L],
      linetype = 2,
      linewidth = 0.45
    )
  }
  if (is_percent) {
    p <- p + ggplot2::scale_y_continuous(labels = format_percent_axis_internal)
  }

  p +
    ggplot2::labs(
      title = paste0(label, " by analysis strategy"),
      subtitle = paste0("Analysis look: ", look),
      x = "Analysis strategy",
      y = label
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
      panel.grid.minor = ggplot2::element_blank()
    )
}

#' Combine summaries from designs with different numbers of planned strata
#'
#' @param results A `sparse_strata_result` object or a list of result objects.
#' @param design_names Optional names for the designs. Named-list values are used
#'   by default.
#' @return A combined data frame suitable for `plot_metric_by_strata()`.
#' @export
collect_strata_results <- function(results, design_names = NULL) {
  if (inherits(results, "sparse_strata_result")) results <- list(results)
  if (!is.list(results) || length(results) < 1L ||
      !all(vapply(results, inherits, logical(1), what = "sparse_strata_result"))) {
    stop("results must be a sparse_strata_result or a list of such objects.", call. = FALSE)
  }

  if (is.null(design_names)) {
    design_names <- names(results)
    if (is.null(design_names) || any(!nzchar(design_names))) {
      design_names <- paste0("Design_", seq_along(results))
    }
  }
  if (length(design_names) != length(results)) {
    stop("design_names must have one value per result object.", call. = FALSE)
  }

  rows <- lapply(seq_along(results), function(i) {
    dat <- results[[i]]$summary_full
    dat$design <- as.character(design_names[i])
    dat$final_look <- final_look_internal(results[[i]])
    dat
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Plot one metric as the number of planned strata changes
#'
#' Each input result should represent a design with a different factor
#' structure. Analysis methods are displayed as different colors and lines.
#'
#' @param results A list of `sparse_strata_result` objects or a data frame from
#'   `collect_strata_results()`.
#' @param metric Metric name returned by `available_result_metrics()`.
#' @param look Optional common analysis-look name. If NULL, the final look from
#'   each result object is used.
#' @param log_x If TRUE, display planned strata on a log10 scale.
#' @return A ggplot object.
#' @export
plot_metric_by_strata <- function(results,
                                  metric = "power",
                                  look = NULL,
                                  log_x = TRUE) {
  metric <- resolve_metric_internal(metric)
  dat <- if (is.data.frame(results)) results else collect_strata_results(results)
  required <- c("look", "strategy", "n_planned_strata", metric)
  missing <- setdiff(required, names(dat))
  if (length(missing) > 0L) {
    stop("Combined results are missing: ", paste(missing, collapse = ", "), call. = FALSE)
  }

  if (is.null(look)) {
    if (!"final_look" %in% names(dat)) {
      stop("When using a data frame, provide look or include a final_look column.", call. = FALSE)
    }
    dat <- dat[dat$look == dat$final_look, , drop = FALSE]
    look_label <- "Final analysis"
  } else {
    dat <- dat[dat$look == look, , drop = FALSE]
    look_label <- paste0("Analysis look: ", look)
  }

  dat$value <- dat[[metric]]
  dat <- dat[is.finite(dat$value), , drop = FALSE]
  if (nrow(dat) == 0L) stop("No finite values are available for the selected metric.", call. = FALSE)
  dat <- dat[order(dat$n_planned_strata, dat$strategy), , drop = FALSE]

  spec <- metric_spec_internal()
  label <- spec$label[match(metric, spec$metric)]
  is_percent <- spec$percent[match(metric, spec$metric)]

  p <- ggplot2::ggplot(
    dat,
    ggplot2::aes(
      x = n_planned_strata,
      y = value,
      color = strategy,
      linetype = strategy,
      group = strategy
    )
  ) +
    ggplot2::geom_line(linewidth = 0.75, na.rm = TRUE) +
    ggplot2::geom_point(size = 2.0, na.rm = TRUE)

  if (log_x) {
    breaks <- sort(unique(dat$n_planned_strata))
    p <- p + ggplot2::scale_x_log10(breaks = breaks, labels = breaks)
  }
  if (is_percent) {
    p <- p + ggplot2::scale_y_continuous(labels = format_percent_axis_internal)
  }
  if (metric %in% c("loghr_bias", "absolute_loghr_bias")) {
    p <- p + ggplot2::geom_hline(yintercept = 0, linetype = 2, linewidth = 0.4)
  }

  p +
    ggplot2::labs(
      title = paste0(label, " as planned strata increase"),
      subtitle = look_label,
      x = if (log_x) "Number of planned strata (log scale)" else "Number of planned strata",
      y = label,
      color = "Analysis strategy",
      linetype = "Analysis strategy"
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      legend.position = "bottom",
      panel.grid.minor = ggplot2::element_blank()
    )
}

#' @export
plot.sparse_strata_result <- function(x,
                                      metric = "power",
                                      look = NULL,
                                      plot_type = c("bar", "point"),
                                      ...) {
  plot_strategy_metric(
    result = x,
    metric = metric,
    look = look,
    plot_type = match.arg(plot_type),
    ...
  )
}

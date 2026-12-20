\name{result_plots}
\alias{available_result_metrics}
\alias{plot_strategy_metric}
\alias{collect_strata_results}
\alias{plot_metric_by_strata}
\alias{plot.sparse_strata_result}
\title{Plot Sparse-Strata Simulation Metrics}
\usage{
available_result_metrics()

plot_strategy_metric(result, metric = "power", look = NULL,
  plot_type = c("bar", "point"), sort_strategies = FALSE)

collect_strata_results(results, design_names = NULL)

plot_metric_by_strata(results, metric = "power", look = NULL,
  log_x = TRUE)

\method{plot}{sparse_strata_result}(x, metric = "power", look = NULL,
  plot_type = c("bar", "point"), ...)
}
\arguments{
  \item{result,x}{A result from \code{run_sparse_strata_sim()}.}
  \item{metric}{A supported metric returned by \code{available_result_metrics()}.}
  \item{look}{Analysis look. The final look is used by default.}
  \item{plot_type}{Bar or point display for one-result strategy comparison.}
  \item{sort_strategies}{Order methods by the selected metric.}
  \item{results}{A result object, list of results, or combined summary data frame.}
  \item{design_names}{Optional names for designs in a list.}
  \item{log_x}{Display the number of planned strata on a log10 scale.}
  \item{...}{Additional arguments passed to \code{plot_strategy_metric()}.}
}
\description{Optionally compare methods for one selected result metric or plot the metric as planned strata increase. No plots are created automatically.}
\value{The plotting functions return a ggplot object. \code{collect_strata_results()} returns a combined data frame.}

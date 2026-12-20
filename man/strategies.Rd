\name{strategy_full}
\alias{strategy_unstratified}
\alias{strategy_full}
\alias{strategy_collapse}
\alias{strategy_pool_sparse}
\alias{strategy_remove_order}
\alias{strategy_partial_cross}
\alias{default_sparse_strata_strategies}
\title{Define sparse-strata analysis strategies}
\usage{
strategy_unstratified(name = "R0_unstratified")
strategy_full(name = "R1_full")
strategy_collapse(factor, groups, name = "R2_level_collapse")
strategy_pool_sparse(cutoff = 5L, name = "R3_pool_sparse")
strategy_remove_order(order = NULL, cutoff = 5L, seed = 20260728L,
  name = "R4_remove_random_order")
strategy_partial_cross(factor, rare_levels, combine_common = TRUE,
  name = "R5_partial_cross")
default_sparse_strata_strategies(factors, small_event_cutoff = 5L,
  remove_order = NULL, remove_seed = 20260728L)
}
\description{Constructors for unstratified, full, level-collapse, sparse-pooling, factor-removal, and partial-crossing analyses.}
\details{
When \code{strategy_remove_order(order=NULL)} is used, one reproducible random order is generated from all factor names using \code{seed}; that order is fixed across replicates and looks. Supply a character vector to \code{order} for a custom pre-specified order.
}
\arguments{
  \item{name}{Unique strategy label in the simulation output.}
  \item{factor}{Name of the factor to coarsen or partially cross.}
  \item{groups}{Named list of original levels for each collapsed category.}
  \item{cutoff, small_event_cutoff}{An occupied stratum is sparse if it has fewer events than this threshold.}
  \item{order, remove_order}{Character vector of factor names in removal order, or NULL to use a seeded order.}
  \item{seed, remove_seed}{Integer seed for choosing a fixed removal order.}
  \item{rare_levels}{Factor levels to exclude from further crossing.}
  \item{combine_common}{Whether to group the remaining common levels together.}
  \item{factors}{List of factor specifications used in the trial.}
}
\value{A strategy specification or, for the default constructor, a list of strategies.}

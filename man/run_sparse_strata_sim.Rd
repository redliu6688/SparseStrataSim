\name{run_sparse_strata_sim}
\alias{run_sparse_strata_sim}
\title{Run a Calendar-Time Sparse-Strata Survival Simulation}
\usage{
run_sparse_strata_sim(factors = make_default_factor_set(), strategies = NULL,
  n_total = 600L, event_targets = c(IA = 200L, FA = 350L),
  treatment_hr = 0.70,
  accrual = make_accrual_model("uniform", duration_months = 18),
  event_model = make_event_model("weibull", median_months = 8, shape = 1.5),
  censoring = make_censoring_model(dropout_rate = 0.05,
    dropout_time_months = 12, max_followup_months = Inf),
  n_sim = 1000L, cores = 1L, seed = 20260728L, block_size = 4L,
  one_sided_alpha = 0.025, small_event_cutoff = 5L,
  predictive_mode = c("centered", "direct"),
  patient_output = c("none", "example", "all"),
  output = c("simple", "full"), verbose = TRUE)
}
\arguments{
  \item{factors}{Factor specifications.}
  \item{strategies}{Analysis strategy specifications.}
  \item{n_total}{Total sample size.}
  \item{event_targets}{Named event targets such as \code{c(IA=200, FA=350)}.}
  \item{treatment_hr}{Numeric or preset common treatment HR for the primary simulation.}
  \item{accrual}{Accrual model from \code{make_accrual_model()}.}
  \item{event_model}{Baseline survival model from \code{make_event_model()}.}
  \item{censoring}{Exponential dropout model from \code{make_censoring_model()}.}
  \item{n_sim}{Number of primary replicates. The same number of matched-null replicates is run automatically. Null seeds are offset by the larger of 100 million and 1000 times the number of replicates. Simulation stops if the requested seed range exceeds the integer limit.}
  \item{cores}{Number of PSOCK workers.}
  \item{seed}{Base random seed.}
  \item{block_size}{Even permuted-block size within full randomization strata.}
  \item{one_sided_alpha}{One-sided significance level.}
  \item{small_event_cutoff}{Sparse-stratum event threshold.}
  \item{predictive_mode}{Centered or direct predictive-effect construction.}
  \item{patient_output}{None, example, all, or numeric replicate IDs for the primary simulation.}
  \item{output}{Simple or full result retention.}
  \item{verbose}{Print progress.}
}
\description{Simulates patient enrollment, latent event times, exponential dropout, event-driven calendar cutoffs, and sparse-strata Cox analyses.}
\details{For each primary replicate, the package also runs a matched-null replicate using the same factor definitions, accrual model, survival distribution, censoring model, randomization procedure, event targets, and analysis strategies. In the matched-null simulation, every individual treatment hazard ratio is set to 1, including treatment-effect modifiers from predictive factors. Therefore, \code{type1_error} is populated for every strategy and look. Primary and matched-null simulations use separate reproducible random-number streams. Within each original stratum the complete blocks are balanced. Remaining assignments are independent fair Bernoulli draws. Each simulation can make up to 50 attempts to reach the final event target. Inspect \code{primary_retry_rate} and \code{null_retry_rate} in \code{summary_full}. Results are conditional on reaching the target. Power and type I error use one-sided Cox Wald tests separately at each look.}
\value{An object of class \code{sparse_strata_result} containing strategy summaries, a look-timing summary, optional primary and matched-null replicate-level data, optional primary patient-level data, settings, factors, and strategies.}

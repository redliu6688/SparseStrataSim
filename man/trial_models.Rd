\name{trial_models}
\alias{pfs_median_preset}
\alias{make_accrual_model}
\alias{make_event_model}
\alias{make_censoring_model}
\title{Calendar-Time Trial Model Constructors}
\description{Construct accrual, baseline event-time, and exponential dropout specifications for calendar-time event-driven simulation.}
\usage{
pfs_median_preset(length = c("moderate", "short", "long"))

make_accrual_model(distribution = c("uniform", "poisson", "piecewise", "custom"),
  duration_months = 18, patients_per_month = NULL,
  monthly_rates = NULL, enrollment_times = NULL)

make_event_model(distribution = c("weibull", "exponential", "lognormal",
  "loglogistic"), median_months = 8, shape = 1.5, sdlog = 0.8)

make_censoring_model(dropout_rate = 0.05, dropout_time_months = 12,
  max_followup_months = Inf)
}
\arguments{
  \item{length}{PFS median preset: short, moderate, or long.}
  \item{distribution}{Accrual or event-time distribution.}
  \item{duration_months}{Uniform accrual duration or expected Poisson accrual duration.}
  \item{patients_per_month}{Constant Poisson enrollment rate.}
  \item{monthly_rates}{Piecewise monthly Poisson enrollment rates.}
  \item{enrollment_times}{Exact custom enrollment times.}
  \item{median_months}{Reference-arm median survival in months or a PFS median preset.}
  \item{shape}{Weibull or log-logistic shape.}
  \item{sdlog}{Log-normal baseline standard deviation on the log scale.}
  \item{dropout_rate}{Cumulative dropout probability by \code{dropout_time_months}.}
  \item{dropout_time_months}{Time horizon in months associated with \code{dropout_rate}.}
  \item{max_followup_months}{Optional deterministic maximum follow-up after enrollment.}
}
\value{A model specification used by \code{run_sparse_strata_sim()}.}
\details{The event-model median is the reference-arm median for a patient at the reference level of every factor. Dropout is always exponential. For example, \code{dropout_rate=0.05} and \code{dropout_time_months=12} gives 5 percent cumulative dropout by 12 months.}

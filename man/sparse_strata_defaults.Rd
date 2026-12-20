\name{sparse_strata_defaults}
\alias{sparse_strata_defaults}
\alias{prognostic_hr_preset}
\alias{treatment_hr_preset}
\alias{predictive_hr_preset}
\title{SparseStrataSim Defaults and HR Presets}
\usage{
sparse_strata_defaults()

prognostic_hr_preset(strength = c("moderate", "weak", "strong", "very_strong"))

treatment_hr_preset(strength = c("moderate", "weak", "strong", "very_strong"))

predictive_hr_preset(strength = c("moderate", "weak", "strong", "very_strong"),
  common_hr = 0.70, n_levels = 2L, prevalence = NULL)
}
\description{Returns default calendar-time simulation settings and convenient HR presets.}
\value{A settings list, scalar HR, or factor-level treatment-HR profile.}
\arguments{
  \item{strength}{Magnitude of the hazard ratio or interaction.}
  \item{common_hr}{Positive reference treatment hazard ratio for centering.}
  \item{n_levels}{Number of factor levels.}
  \item{prevalence}{Optional probabilities for the levels, in order.}
}

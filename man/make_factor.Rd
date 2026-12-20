\name{make_factor}
\alias{make_factor}
\alias{make_default_factor_set}
\alias{add_custom_factors}
\alias{count_planned_strata}
\title{Create and combine stratification-factor specifications}
\usage{
make_factor(name, prevalence = c(0.70, 0.30),
  role = c("noise", "prognostic", "predictive", "both"),
  prognostic_hr = NULL, treatment_hr_by_level = NULL, levels = NULL,
  reference_level = NULL, predictive_hr = NULL,
  common_treatment_hr = 0.70)

make_default_factor_set(n_prognostic = 4L, n_predictive = 0L,
  n_both = 0L, n_noise = 0L, prevalence = 0.30,
  prognostic_hr = "moderate", predictive_hr = "moderate",
  common_treatment_hr = 0.70, binary_names = NULL,
  custom_factors = NULL)

add_custom_factors(base_factors = list(), ..., custom_factors = NULL)

count_planned_strata(factors)
}
\arguments{
  \item{name}{Factor name.}
  \item{prevalence}{For \code{make_factor()}, a probability vector for all factor levels. For \code{make_default_factor_set()}, the non-reference prevalence for each automatically generated binary factor.}
  \item{role}{One of \code{"noise"}, \code{"prognostic"}, \code{"predictive"}, or \code{"both"}.}
  \item{prognostic_hr}{A prognostic HR preset or numeric HR input relative to the reference level.}
  \item{treatment_hr_by_level}{Exact treatment HR for every factor level.}
  \item{levels}{Optional factor-level labels.}
  \item{reference_level}{Reference factor level.}
  \item{predictive_hr}{Predictive-effect preset, scalar heterogeneity ratio, or level-specific treatment-HR profile.}
  \item{common_treatment_hr}{Common treatment HR or preset name.}
  \item{n_prognostic, n_predictive, n_both, n_noise}{Numbers of automatically generated binary factors in each role.}
  \item{binary_names}{Optional names for the automatically generated binary factors.}
  \item{custom_factors}{A custom factor or list of custom factors created with \code{make_factor()}.}
  \item{base_factors}{An existing factor list.}
  \item{...}{Additional custom factors created with \code{make_factor()}.}
  \item{factors}{A factor list.}
}
\description{
Creates simple binary factors, factor-specific categorical designs, or mixed designs that combine automatically generated binary factors with custom multi-level factors.
}
\details{
The level supplied in \code{reference_level} has prognostic HR 1. Other prognostic HRs are interpreted relative to that level. The automatically generated portion of \code{make_default_factor_set()} is binary. Custom factors supplied through \code{custom_factors} may have any number of categorical levels.
}
\examples{
C <- make_factor(
  "C",
  prevalence = c(`0` = 0.5, `1` = 0.3, `2` = 0.2),
  role = "prognostic",
  prognostic_hr = c(`1` = 1.5, `2` = 2.25)
)
D <- make_factor(
  "D",
  prevalence = c(`0` = 0.6, `1` = 0.25, `2` = 0.15),
  role = "prognostic",
  prognostic_hr = c(`1` = 1.4, `2` = 1.8)
)
factors <- make_default_factor_set(
  n_prognostic = 2,
  binary_names = c("A", "B"),
  custom_factors = list(C, D)
)
count_planned_strata(factors) # 36
}

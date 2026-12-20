\name{write_sparse_strata_results}
\alias{write_sparse_strata_results}
\alias{export_factor_template}
\title{Export Sparse-Strata Simulation Results and Factor Templates}
\usage{
write_sparse_strata_results(result, out_dir = "SparseStrataSim_results",
  prefix = "sparse_strata")

export_factor_template(path = "factor_template.csv")
}
\arguments{
  \item{result}{A \code{sparse_strata_result} object.}
  \item{out_dir}{Output directory.}
  \item{prefix}{File-name prefix.}
  \item{path}{Destination path for the factor template.}
}
\description{Writes strategy summaries, calendar-time look summaries, settings, optional primary replicate-level data, optional matched-null replicate-level data, and optional patient-level data. Plots are not created automatically. The template function writes an editable CSV describing factor inputs.}
\value{The export functions invisibly return the written path or paths.}

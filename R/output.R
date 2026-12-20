#' Write simulation results to a directory
#'
#' No figures are created. The function writes tabular simulation, calendar-time,
#' settings, matched-null, and optional patient-level outputs.
#'
#' @param result A sparse_strata_result object.
#' @param out_dir Output directory.
#' @param prefix File-name prefix.
#' @return Invisibly returns written paths.
#' @export
write_sparse_strata_results <- function(result, out_dir = "SparseStrataSim_results",
                                        prefix = "sparse_strata") {
  if (!inherits(result, "sparse_strata_result")) {
    stop("result must come from run_sparse_strata_sim().", call. = FALSE)
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  prefix <- sanitize_name(prefix)
  paths <- list(
    summary_simple = file.path(out_dir, paste0(prefix, "_summary_simple.csv")),
    summary_full = file.path(out_dir, paste0(prefix, "_summary_full.csv")),
    look_summary = file.path(out_dir, paste0(prefix, "_look_timing_summary.csv")),
    settings = file.path(out_dir, paste0(prefix, "_settings.rds"))
  )

  utils::write.csv(simple_summary_internal(result$summary_full), paths$summary_simple, row.names = FALSE)
  utils::write.csv(result$summary_full, paths$summary_full, row.names = FALSE)
  utils::write.csv(result$look_summary, paths$look_summary, row.names = FALSE)
  saveRDS(
    list(
      settings = result$settings,
      factors = result$factors,
      strategies = result$strategies
    ),
    paths$settings
  )

  if (!is.null(result$raw)) {
    paths$raw <- file.path(out_dir, paste0(prefix, "_raw_analysis_results.csv"))
    utils::write.csv(result$raw, paths$raw, row.names = FALSE)
  }
  if (!is.null(result$null_raw)) {
    paths$null_raw <- file.path(out_dir, paste0(prefix, "_matched_null_raw_results.csv"))
    utils::write.csv(result$null_raw, paths$null_raw, row.names = FALSE)
  }
  if (!is.null(result$look_timing_raw)) {
    paths$look_timing_raw <- file.path(out_dir, paste0(prefix, "_raw_look_timing.csv"))
    utils::write.csv(result$look_timing_raw, paths$look_timing_raw, row.names = FALSE)
  }
  if (!is.null(result$patient_data)) {
    paths$patient_data_csv <- file.path(out_dir, paste0(prefix, "_patient_data.csv"))
    paths$patient_data_rds <- file.path(out_dir, paste0(prefix, "_patient_data.rds"))
    utils::write.csv(result$patient_data, paths$patient_data_csv, row.names = FALSE)
    saveRDS(result$patient_data, paths$patient_data_rds)
  }
  invisible(paths)
}

#' Export an editable factor template
#'
#' @param path Destination CSV path.
#' @return Invisibly returns path.
#' @export
export_factor_template <- function(path = "factor_template.csv") {
  template <- data.frame(
    name = c("A", "B", "D"),
    role = c("prognostic", "noise", "both"),
    levels = c("0|1", "0|1", "0|1|2"),
    prevalence = c("0.70|0.30", "0.80|0.20", "0.50|0.40|0.10"),
    reference_level = c("0", "0", "0"),
    prognostic_hr = c("moderate", "", "1|1.5|2.25"),
    predictive_hr = c("", "", "0.60|0.70|0.82"),
    stringsAsFactors = FALSE
  )
  utils::write.csv(template, path, row.names = FALSE, na = "")
  invisible(path)
}

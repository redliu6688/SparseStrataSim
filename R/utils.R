`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

assert_scalar_number <- function(x, name, lower = -Inf, upper = Inf,
                                 integer = FALSE) {
  if (length(x) != 1L || !is.numeric(x) || !is.finite(x)) {
    stop(name, " must be one finite numeric value.", call. = FALSE)
  }
  if (x < lower || x > upper) {
    stop(name, " must be between ", lower, " and ", upper, ".", call. = FALSE)
  }
  if (integer && abs(x - round(x)) > sqrt(.Machine$double.eps)) {
    stop(name, " must be an integer.", call. = FALSE)
  }
  invisible(TRUE)
}

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  mean(x)
}

safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(NA_real_)
  stats::sd(x)
}

safe_quantile <- function(x, prob) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  as.numeric(stats::quantile(x, prob = prob, names = FALSE, type = 7))
}

sanitize_name <- function(x) {
  x <- gsub("[^A-Za-z0-9_]+", "_", x)
  x <- gsub("_+", "_", x)
  gsub("^_|_$", "", x)
}

strategy_label <- function(x) {
  labels <- c(
    unstratified = "Unstratified",
    full = "Full stratification",
    collapse = "Level collapse",
    pool_sparse = "Sparse pooling",
    remove_order = "Remove random/custom order",
    partial_cross = "Partial crossing"
  )
  unname(labels[x] %||% x)
}

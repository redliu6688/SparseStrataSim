new_strategy <- function(type, name, ...) {
  structure(list(type = type, name = sanitize_name(name), ...), class = "sss_strategy")
}

#' Analysis strategy constructors
#'
#' @param name Strategy name.
#' @return A strategy specification.
#' @export
strategy_unstratified <- function(name = "R0_unstratified") {
  new_strategy("unstratified", name)
}

#' @rdname strategy_unstratified
#' @export
strategy_full <- function(name = "R1_full") {
  new_strategy("full", name)
}

#' @rdname strategy_unstratified
#' @param factor Factor to collapse.
#' @param groups Named list mapping new levels to original levels.
#' @export
strategy_collapse <- function(factor, groups, name = "R2_level_collapse") {
  if (!is.character(factor) || length(factor) != 1L) stop("factor must be one name.", call. = FALSE)
  if (!is.list(groups) || is.null(names(groups)) || any(!nzchar(names(groups)))) {
    stop("groups must be a named list, for example list(D0='0', D12=c('1','2')).", call. = FALSE)
  }
  groups <- lapply(groups, as.character)
  new_strategy("collapse", name, factor = sanitize_name(factor), groups = groups)
}

#' @rdname strategy_unstratified
#' @param cutoff Sparse-event threshold.
#' @export
strategy_pool_sparse <- function(cutoff = 5L, name = "R3_pool_sparse") {
  assert_scalar_number(cutoff, "cutoff", lower = 1, integer = TRUE)
  new_strategy("pool_sparse", name, cutoff = as.integer(cutoff))
}

#' @rdname strategy_unstratified
#' @param order Optional pre-specified factor-removal order. If omitted, a
#'   reproducible random order is generated from all supplied factors.
#' @param seed Seed used only when `order=NULL`.
#' @export
strategy_remove_order <- function(order = NULL,
                                  cutoff = 5L,
                                  seed = 20260728L,
                                  name = "R4_remove_random_order") {
  assert_scalar_number(cutoff, "cutoff", lower = 1, integer = TRUE)
  assert_scalar_number(seed, "seed", lower = 0, integer = TRUE)

  if (is.null(order)) {
    return(new_strategy(
      "remove_order", name,
      order = NULL,
      random_order = TRUE,
      seed = as.integer(seed),
      cutoff = as.integer(cutoff)
    ))
  }

  if (!is.character(order) || length(order) < 1L || anyDuplicated(order)) {
    stop("order must contain unique factor names, or be NULL for a random order.", call. = FALSE)
  }
  new_strategy(
    "remove_order", name,
    order = sanitize_name(order),
    random_order = FALSE,
    seed = as.integer(seed),
    cutoff = as.integer(cutoff)
  )
}

#' @rdname strategy_unstratified
#' @param rare_levels Levels placed in standalone strata.
#' @param combine_common If TRUE, all non-rare levels are combined and crossed
#'   with the remaining factors.
#' @export
strategy_partial_cross <- function(factor, rare_levels,
                                   combine_common = TRUE,
                                   name = "R5_partial_cross") {
  if (!is.character(factor) || length(factor) != 1L) stop("factor must be one name.", call. = FALSE)
  if (!is.character(rare_levels) || length(rare_levels) < 1L) {
    rare_levels <- as.character(rare_levels)
  }
  new_strategy(
    "partial_cross", name,
    factor = sanitize_name(factor),
    rare_levels = as.character(rare_levels),
    combine_common = isTRUE(combine_common)
  )
}

resolve_remove_order_internal <- function(strategy, factor_names) {
  if (!is.null(strategy$resolved_order)) return(strategy$resolved_order)
  if (!isTRUE(strategy$random_order)) return(strategy$order)

  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)

  set.seed(strategy$seed)
  sample(factor_names, length(factor_names), replace = FALSE)
}

resolve_strategy_orders_internal <- function(strategies, factors) {
  factor_names <- vapply(factors, `[[`, character(1), "name")
  lapply(strategies, function(s) {
    if (s$type == "remove_order") {
      s$resolved_order <- resolve_remove_order_internal(s, factor_names)
    }
    s
  })
}

validate_strategies <- function(strategies, factors) {
  if (!is.list(strategies) || length(strategies) < 1L) stop("strategies must be a non-empty list.", call. = FALSE)
  if (!all(vapply(strategies, inherits, logical(1), what = "sss_strategy"))) {
    stop("Every strategy must be created with a strategy_*() constructor.", call. = FALSE)
  }
  names0 <- vapply(strategies, `[[`, character(1), "name")
  if (anyDuplicated(names0)) stop("Strategy names must be unique.", call. = FALSE)
  factor_names <- vapply(factors, `[[`, character(1), "name")
  for (s in strategies) {
    if (s$type %in% c("collapse", "partial_cross") && !s$factor %in% factor_names) {
      stop("Strategy ", s$name, " refers to unknown factor ", s$factor, ".", call. = FALSE)
    }
    if (s$type == "remove_order" && !isTRUE(s$random_order) && !all(s$order %in% factor_names)) {
      stop("Strategy ", s$name, " has unknown factors in its removal order.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' Create default strategies for a factor set
#'
#' The default set contains unstratified, full, sparse pooling, and a
#' reproducible random factor-removal order. If a multi-level factor exists, a
#' non-reference-level collapse is also added. A rare-level partial-cross
#' strategy is added when a level prevalence is at most 0.10.
#'
#' @param factors Factor list.
#' @param small_event_cutoff Sparse threshold.
#' @param remove_order Optional custom removal order. If omitted, the package
#'   uses a reproducible random order.
#' @param remove_seed Seed for the default random order.
#' @return A list of strategy specifications.
#' @export
default_sparse_strata_strategies <- function(factors,
                                              small_event_cutoff = 5L,
                                              remove_order = NULL,
                                              remove_seed = 20260728L) {
  validate_factors(factors)
  out <- list(
    strategy_unstratified(),
    strategy_full()
  )

  multi <- which(vapply(factors, function(x) length(x$levels) > 2L, logical(1)))
  if (length(multi) > 0L) {
    f <- factors[[multi[1L]]]
    out[[length(out) + 1L]] <- strategy_collapse(
      factor = f$name,
      groups = setNames(
        list(f$reference_level, setdiff(f$levels, f$reference_level)),
        c(paste0(f$name, "_ref"), paste0(f$name, "_other"))
      )
    )
  }
  out[[length(out) + 1L]] <- strategy_pool_sparse(small_event_cutoff)
  out[[length(out) + 1L]] <- strategy_remove_order(
    order = remove_order,
    cutoff = small_event_cutoff,
    seed = remove_seed
  )

  rare_candidates <- lapply(factors, function(x) names(x$prevalence)[x$prevalence <= 0.10])
  idx <- which(vapply(rare_candidates, length, integer(1)) > 0L)
  if (length(idx) > 0L) {
    f <- factors[[idx[1L]]]
    out[[length(out) + 1L]] <- strategy_partial_cross(f$name, rare_candidates[[idx[1L]]])
  }
  out
}

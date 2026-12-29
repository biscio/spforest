#' Run tree-growing jobs sequentially or in parallel
#'
#' Internal helper shared by the forest functions to dispatch tree
#' computations to \code{\link[base]{lapply}} or
#' \code{\link[future.apply]{future_lapply}}, with optional progress
#' reporting via progressr.
#'
#' @param x Vector of job indices, typically \code{seq_len(Ntree)}.
#' @param tree_fun Function applied to each element of \code{x}; must be
#'   safe to call on a worker (no reliance on the local RNG state).
#' @param parallel Controls parallelism and random-seed handling, with the
#'   same semantics as the \code{future.seed} argument of
#'   \code{\link[future.apply]{future_lapply}}: \code{FALSE} forces
#'   sequential evaluation with \code{lapply}; any other valid value enables
#'   parallel evaluation and is passed as \code{future.seed}. A parallel
#'   backend must have been registered with \code{\link[future]{plan}}.
#' @param verbose If TRUE, report progress with progressr (if installed).
#' @param nchunks Positive integer. When running in parallel, the jobs are
#'   grouped into \code{nchunks} contiguous chunks, each processed by one
#'   future: the globals of \code{tree_fun} are then exported to the workers
#'   once per chunk instead of once per job, which matters when they carry
#'   large data. The default \code{1} keeps one future per job. Results stay
#'   reproducible for a fixed \code{parallel} seed.
#'
#' @return A list with one element per element of \code{x}, in the same order.
#' @keywords internal
run_forest_trees <- function(x, tree_fun, parallel = TRUE, verbose = FALSE,
                             nchunks = 1L) {
  if (!is_valid_future_seed(parallel)) {
    stop('"parallel" must have the same form as the argument "future.seed" of the package "future.apply", for example an integer, a valid L\'Ecuyer seed, TRUE or FALSE.')
  }

  if (is.null(parallel)) {
    stop('"parallel" must not be NULL: use FALSE for sequential evaluation or a valid future.seed value (an integer, TRUE, or a L\'Ecuyer-CMRG seed).')
  }

  sequential <- is(future::plan(), "sequential")

  if (parallel != FALSE && sequential) {
    stop('"parallel != FALSE" but no parallel backend has been set with future::plan. To enable parallelism, we rely on the package future which allows for a fine control of the parallelism backend: https://future.futureverse.org/index.html. Adding "future::plan(\"multisession\", workers = N)" before the function, where N is the desired number of cores to use, will work in most cases.')
  }

  if (parallel == FALSE && !sequential) {
    message('"parallel = FALSE" but a parallel backend with future::plan has been detected. No parallelism will be applied. Consider "parallel = TRUE" to enable parallelism.')
  }

  if (verbose && requireNamespace("progressr", quietly = TRUE)) {
    progressr::handlers(global = TRUE)
    on.exit(progressr::handlers(global = FALSE), add = TRUE)
    p <- progressr::progressor(along = x)
    orig_tree_fun <- tree_fun
    tree_fun <- function(i) {
      out <- orig_tree_fun(i)
      p(sprintf("tree %d/%d", i, length(x)))
      out
    }
  }

  if (parallel == FALSE) {
    return(lapply(x, FUN = tree_fun))
  }

  # Group the jobs into nchunks contiguous chunks, one future per chunk, so
  # that the globals of tree_fun are exported to the workers once per chunk
  # rather than once per job. Reproducible for a fixed future.seed.
  nchunks <- max(1L, min(as.integer(nchunks), length(x)))
  if (nchunks > 1L) {
    chunks <- split(x, cut(seq_along(x), breaks = nchunks, labels = FALSE))
    res <- future.apply::future_lapply(
      seq_along(chunks),
      FUN = function(ci) lapply(chunks[[ci]], FUN = tree_fun),
      future.seed = parallel
    )
    return(unlist(res, recursive = FALSE))
  }

  future.apply::future_lapply(x, FUN = tree_fun, future.seed = parallel)
}


#' Validate argument compatible with future.seed of future
#'
#' Checks whether an object is a valid value for the `future.seed` argument used by
#' the future framework.
#'
#' A valid seed is one of:
#' \itemize{
#'   \item `NULL`
#'   \item a single non-missing logical value
#'   \item a single integer value
#'   \item a length-7 integer vector representing an L'Ecuyer-CMRG seed, where
#'   the first element satisfies `seed[1] %% 10000L == 407L`
#' }
#'
#' @param seed An object to validate.
#'
#' @return A single logical value, `TRUE` if `seed` is a valid for future.seed,
#'  otherwise `FALSE`.
#' @export
#' @examples
#' is_valid_future_seed(NULL)
#' is_valid_future_seed(TRUE)
#' is_valid_future_seed(FALSE)
#' is_valid_future_seed(c(FALSE, TRUE, TRUE))
#' is_valid_future_seed(42L)
#' is_valid_future_seed(c(10407L, 1L, 2L, 3L, 4L, 5L, 6L))
#' is_valid_future_seed(c(10407L, 1L, 2L, 3L, 4L, 5L, 6L))
#' is_valid_future_seed(c(10408L, 1L, 2L, 3L, 4L, 5L, 6L))
#' is_valid_future_seed(c(1L, 2L))
#' is_valid_future_seed(c(1, 2))
is_valid_future_seed <- function(seed) {
  if (is.null(seed)) {
    return(TRUE)
  }

  if (is.logical(seed)) {
    return(length(seed) == 1L && !is.na(seed))
  }

  getFromNamespace("is_lecyer_cmrg_seed", "future")(seed) || (is.numeric(seed) && length(seed) == 1L && is.finite(seed))
}

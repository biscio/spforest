#' Out-of-bag point indices of one tree
#'
#' Internal helper shared by \code{\link{OOBscr}}, \code{\link{OOBppmscr}} and
#' \code{\link{importance}}.
#'
#' @param forest A fitted \code{spforest} object.
#' @param i Integer, index of the tree.
#'
#' @returns Integer vector of point indices (in \code{seq_len(forest$X$n)})
#'   that are out-of-bag for tree \code{i}; \code{integer(0)} when every point
#'   is in-bag.
#' @keywords internal
oob_points <- function(forest, i) {
  n <- forest$X$n
  if (is.null(forest$p)) {
    stop("the forest has no 'p' component: out-of-bag indices are only defined for forests grown with covariates (tesscovforest/spforest with listcovariates).")
  }
  if (forest$p == 0) {
    # bootstrap: pt_intree[[i]] holds sampled indices (with replacement)
    setdiff(seq_len(n), unique(forest$pt_intree[[i]]))
  } else {
    # thinning: pt_intree[[i]] is a 0/1 vector
    which(forest$pt_intree[[i]] != 1)
  }
}


#' OOB forest
#'
#' @param forest spforest
#'
#' @return A number.
#' @export
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE)
#' forest <- spforest(
#'   X = spatstat.data::bei,
#'   listcovariates = spatstat.data::bei.extra,
#'   Ntree = 3,
#'   minpts = 300,
#'   mtry = 1,
#'   parallel = FALSE
#' )
#' OOBscr(forest)
OOBscr <- function(forest) {
  if (is.null(forest$trees)) {
    stop("OOB scores require the individual trees of the forest: they are only available for covariate-based forests (see tesscovforest), not for tessellation-based ones (tessforest).")
  }
  X <- forest$X # this is always the root

  oobtrees <- lapply(seq_along(forest$trees),
    FUN = function(i) {
      OOBval <- rep(NA, X$n)

      OOBpts <- oob_points(forest, i)
      if (length(OOBpts) == 0) {
        # All points are in-bag, nothing to do.
        return(OOBval)
      }

      ### OOB prediction
      OOBval[OOBpts] <- predict.sptree(
        object = forest$trees[[i]],
        newdata = X[OOBpts]
      )

      OOBval
    }
  )

  logterm <- log(rowMeans(do.call(cbind, oobtrees), na.rm = TRUE))
  if (all(is.na(logterm))) NA else sum(logterm, na.rm = TRUE)
}


#' Find best OOB parameter combination
#'
#' @param X The point pattern as a \code{\link[spatstat.geom]{ppp}} .
#' @param listcovariates list of covariates
#' @param params A list containing entries mtry, minpts and minvol, and,
#'   optionally, Ntree.
#' @param ... Other arguments passed to spforest.
#'
#' @details
#' A spatial random forest is generated from the combinations of all the
#' arguments given in params. If Ntree is not given, it is set to 50 by default.
#' The arguments ... are passed to the function \code{\link{spforest}}.
#'
#' @return A dataframe with one column per entry of \code{params}, plus an
#'   OOB column.
#' @export
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE)
#' X <- spatstat.data::bei
#' listcovariates <- spatstat.data::bei.extra
#' params <- list(mtry = c(1, 2), minpts = c(200, 300, 500), minvol = 50000, Ntree = 10)
#' OOBoptim(X = X, listcovariates = listcovariates, params = params, parallel = FALSE)
OOBoptim <- function(X, listcovariates, params, ...) {
  if (!"mtry" %in% names(params)) {
    stop("The arguments 'params' must have an entry named 'mtry'.")
  }
  if (!"minpts" %in% names(params)) {
    stop("The arguments 'params' must have an entry named 'minpts'.")
  }
  if (!"minvol" %in% names(params)) {
    stop("The arguments 'params' must have an entry named 'minvol'.")
  }
  if (!"Ntree" %in% names(params)) {
    params$Ntree <- 50
  }

  argu <- expand.grid(params)

  argu$OOB <- vapply(seq_len(nrow(argu)), function(i) {
    forest <- spforest(
      X = X,
      listcovariates = listcovariates,
      mtry = argu$mtry[i],
      minpts = argu$minpts[i],
      minvol = argu$minvol[i],
      Ntree = argu$Ntree[i],
      ...
    )
    return(OOBscr(forest))
  }, numeric(1))


  return(argu)
}


#' OOB ppm
#'
#' @param forest  spforest
#' @param covariates list of covariates considered
#' @param parallel Controls parallelism and random-seed handling for the
#'   per-tree ppm fits. If \code{FALSE}, fits are run sequentially with
#'   \code{\link[base]{lapply}}. Any other value enables parallel evaluation
#'   via \code{\link[future.apply]{future_lapply}} and is passed directly as
#'   its \code{future.seed} argument; a parallel backend must then have been
#'   registered with \code{\link[future]{plan}}.
#'
#' @return A number
#' @export
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE)
#' forest <- spforest(
#'   X = spatstat.data::bei,
#'   listcovariates = spatstat.data::bei.extra,
#'   Ntree = 3,
#'   minpts = 300,
#'   mtry = 1,
#'   parallel = FALSE
#' )
#' \donttest{
#' # ppm fits are slow: OOB ppm score on the forest above
#' OOBppmscr(forest, covariates = spatstat.data::bei.extra, parallel = FALSE)
#' }
OOBppmscr <- function(forest, covariates, parallel = TRUE) {
  if (is.null(forest$trees)) {
    stop("OOB scores require the individual trees of the forest: they are only available for covariate-based forests (see tesscovforest), not for tessellation-based ones (tessforest).")
  }
  X <- forest$X # this is always the root

  OOBppm <- run_forest_trees(
    x = seq_along(forest$trees),
    tree_fun = function(i) {
      OOBval <- rep(NA, X$n)

      OOBpts <- oob_points(forest, i)
      if (length(OOBpts) == 0L || length(OOBpts) == X$n) {
        return(OOBval)
      }

      # OOB sample
      Xout <- X[OOBpts]
      Xin <- X[-OOBpts]

      modfit <- spatstat.model::ppm(Xin, ~., data = covariates)

      OOBval[OOBpts] <- spatstat.model::predict.ppm(modfit, locations = Xout)

      OOBval
    },
    parallel = parallel
  )

  logterm <- log(rowMeans(do.call(cbind, OOBppm), na.rm = TRUE))
  if (all(is.na(logterm))) NA else sum(logterm, na.rm = TRUE)
}

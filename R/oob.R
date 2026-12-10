#' OOB forest
#'
#' @param forest spforest
#'
#' @return A number.
#' @export
#'
#' @examples
#' forest <- spforest(
#'   X = spatstat.data::bei,
#'   listcovariates = spatstat.data::bei.extra,
#'   Ntree = 3,
#'   minpts = 300,
#'   mtry = 1,
#'   parallel = F
#' )
#' OOBscr(forest)
OOBscr <- function(forest) {
  X <- forest$X # this is always the root

  oobtrees <- lapply(1:length(forest$trees),
    FUN = function(i) {
      OOBval <- rep(NA, X$n)

      if (forest$p == 0) {
        torm <- unique(forest$pt_intree[[i]])
        if (length(torm) == X$n) { # If all points are drawn in the bootstrap,
          # then nothing do do.
          return(OOBval)
        }
        OOBpts <- 1:X$n
        OOBpts <- OOBpts[!(OOBpts %in% torm)]
      } else {
        # vector of same length as number of pts in X
        OOBpts <- (forest$pt_intree[[i]] != 1)
        if (all(!OOBpts)) {
          # If no points in OOBpts, then nothing do do.
          return(OOBval)
        }
      }

      # OOB sample
      Xout <- X[OOBpts]

      ### OOB prediction
      pts_pred_OOB <- predict.sptree(
        object = forest$trees[[i]],
        newdata = Xout
      )

      OOBval[OOBpts] <- pts_pred_OOB

      return(OOBval)
    }
  )

  logterm <- log(rowMeans(do.call(cbind, oobtrees), na.rm = TRUE))
  if (all(is.na(logterm))) {
    output <- NA
  } else {
    output <- sum(logterm, na.rm = TRUE)
  }

  return(output)
}


#' Find best OOB parameter combination
#'
#' @param X The point pattern as a \code{\link[spatstat.geom]{ppp}} .
#' @param listcovariates list of covariates
#' @param params A list containing entries mtry, minpts and, optionally, Ntree.
#' @param ... Other arguments passed to spforest.
#'
#' @details
#' A spatial random forest is generated from the combinations of all the
#' arguments given in params. If Ntree is not given, it is set to 50 by defaults.
#' The arguments ... are passed to the function \code{\link{spforest}}.
#'
#' @return A dataframe with 3 columns: mtry, minpts and OOB
#' @export
#'
#' @examples
#' X <- spatstat.data::bei
#' listcovariates <- spatstat.data::bei.extra
#' params <- list(mtry = c(1, 2), minpts = c(200, 300, 500), Ntree = 10)
#' OOBoptim(X = X, listcovariates = listcovariates, params = params, parallel = F)
OOBoptim <- function(X, listcovariates, params, ...) {
  if (!"mtry" %in% names(params)) {
    stop("The arguments 'params' must have an entry named 'mtry'.")
  }
  if (!"minpts" %in% names(params)) {
    stop("The arguments 'params' must have an entry named 'minpts'.")
  }
  if (!"minarea" %in% names(params)) {
    stop("The arguments 'params' must have an entry named 'minarea'.")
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
      minarea = argu$minarea[i],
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
#' @examples
#' forest <- spforest(
#'   X = spatstat.data::bei,
#'   listcovariates = spatstat.data::bei.extra,
#'   Ntree = 3,
#'   minpts = 300,
#'   mtry = 1,
#'   parallel = F
#' )
#' # OOBppmscr(forest, covariates = spatstat.data::bei.extra)
OOBppmscr <- function(forest, covariates, parallel = TRUE) {
  X <- forest$X # this is always the root

  OOBppm <- run_forest_trees(
    x = seq_along(forest$trees),
    tree_fun = function(i) {
      # vector of same length as number of pts in X
      OOBpts <- (forest$pt_intree[[i]] != 1)
      OOBval <- rep(NA, X$n)

      # OOB sample
      Xout <- X[OOBpts]
      Xin <- X[!OOBpts]

      modfit <- spatstat.model::ppm(Xin, ~., data = covariates)

      OOBval[OOBpts] <- spatstat.model::predict.ppm(modfit, locations = Xout)

      # OOB score
      return(OOBval)
    },
    parallel = parallel
  )

  # Return the average error of all the trees
  output <- sum(log(rowMeans(do.call(cbind, OOBppm), na.rm = TRUE)), na.rm = TRUE)
  return(output)
}

#' Random intensity forest
#'
#' Estimate the intensity of a spatial point process by random intensity forest.
#'
#' @param X A spatial point process as a \code{\link[spatstat.geom]{ppp}} object.
#' @param listcovariates A list of covariates as \code{\link[spatstat.geom]{im}} objects.
#' @param Ntree Number of trees in the forest.
#' @param minpts A positive integer.
#' The minimum number of points after which we try to split a cell one last time.
#' @param minarea A positive integer
#' @param mtry Probability of choosing a covariate.
#' @param randmtry Logical. If \code{TRUE}, \code{mtry} must be between 0 and 1 and
#' represents the probability to use each covariate at each split. If \code{FALSE}, \code{mtry}
#' covariates are randomly chosen at each split.
#' @param p A number in \eqn{[0,1)}
#' controlling the thinning process applied to \code{X}.
#' See \code{\link[spforest]{tesscovforest}} for details.
#' @param score A score to choose among "lcv", "lcv2", "ent", "star", "ise", "isecv".
#' @param threshold Minimum area to allow to split cell.
#' @param gamma An integer. The number of points used for random tessellation.
#' @param dimyx A vector of two integers. The dimensions of the output image passed
#' to \code{\link[spatstat.geom]{as.im}}.
#' @param test.connected Logical. If \code{TRUE},
#' \code{\link[spatstat.geom]{connected}} is applied to the tessellation to split tiles
#' in different connected components. It is only useful if the windows of
#' observation of \code{X} is not convex.
#' @param verbose If TRUE, display progress bar.
#' @param parallel Controls parallelism and random-seed handling for generating trees.
#'   If \code{FALSE}, trees are fitted sequentially with \code{\link[base]{lapply}},
#'   regardless of any \code{\link[future]{plan}} that may be active.
#'   Any other value enables parallel tree generation via
#'   \code{\link[future.apply]{future_lapply}} and is passed directly as its
#'   \code{future.seed} argument.
#'   When \code{parallel != FALSE}, a parallel backend \strong{must} have been
#'   registered beforehand with \code{\link[future]{plan}} (e.g.
#'   \code{future::plan("multisession", workers = N)}), otherwise the function
#'   returns an error.
#'   See \code{\link[future.apply]{future_lapply}} and the
#'   \href{https://future.futureverse.org/index.html}{future package documentation}
#'   for details on supported backends and seed formats.
#' @details
#' If \code{listcovariates} is not \code{NULL},
#' the function computes a random intensity forest using
#' \code{\link{tesscovforest}}. Otherwise, it computes a random intensity forest
#' using \code{\link{tessforest}}.
#' All arguments are passed to the corresponding function.
#'
#' @return An object of class \code{\link{spforest}}.
#' @export
#'
#' @examples
#' forestwithcov <- spforest(
#'   X = spatstat.data::bei,
#'   listcovariates = spatstat.data::bei.extra,
#'   Ntree = 5,
#'   minpts = 200,
#'   mtry = 2
#' )
#' plot(forestwithcov)
#' forestwithtoutcov <- tessforest(
#'   X = bei,
#'   gamma = 50,
#'   dimyx = c(101, 201),
#'   Ntree = 100
#' )
#' plot(forestwithtoutcov)
spforest <- function(X,
                     listcovariates = NULL,
                     Ntree = 10,
                     minpts = spatstat.geom::npoints(X) / 10,
                     minarea = -1,
                     mtry = floor(0.7*length(listcovariates)),
                     randmtry = FALSE,
                     p = 0,
                     score = "lcv",
                     threshold = 2 * smallest_pixelarea(listcovariates),
                     gamma = NULL,
                     dimyx = c(50, 50),
                     test.connected = FALSE,
                     verbose = FALSE,
                     parallel = TRUE) {
  if (!is.null(X$mesh)) {
    # gamma <- spatstat.geom::npoints(X)^(2 / 3)
    if (is.null(gamma)) {
      gamma0 <- nrow(X$pp)^(2 / 3)
    } else {
      gamma0 <- gamma
    }

    triangle_density <- manifold_forest(
      Ntrees = Ntree,
      intensity = gamma0,
      mesh = X$mesh,
      pointsech = X$pp,
      verbose = verbose
    )

    output <- list(
      tridensity = triangle_density,
      mesh = X$mesh,
      pp = X$pp
    )

    class(output) <- "spforestmesh"

    return(output)
  }

  if (is.null(listcovariates)) {
    output <- tessforest(X,
      Ntree = Ntree,
      gamma = gamma,
      dimyx = dimyx,
      test.connected = test.connected,
      verbose = verbose,
      parallel = parallel
    )
  } else {

    newlistcov <- lapply(listcovariates,
                         FUN = function(i) {
    imfcttoreal(Z=i, X=X)
    })

    output <- tesscovforest(X,
      listcovariates = newlistcov,
      Ntree = Ntree,
      minpts = minpts,
      minarea = minarea,
      mtry = mtry,
      randmtry = randmtry,
      p = p,
      score = score,
      threshold = threshold,
      verbose = verbose,
      parallel = parallel
    )
  }

  return(output)
}

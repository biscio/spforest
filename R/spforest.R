#' Random intensity forest
#'
#' Estimate the intensity of a spatial point process by random intensity forest.
#'
#' @param X A spatial point process as a \code{\link[spatstat.geom]{ppp}} object.
#'   If \code{X} carries a \code{mesh} component (a mesh on a surface), the
#'   forest is instead computed on the manifold with
#'   \code{\link{manifold_forest}} and a \code{spforestmesh} object is returned.
#' @param listcovariates A list of covariates as \code{\link[spatstat.geom]{im}}
#'   objects, or \code{NULL} (default) for a forest built from random
#'   tessellations only. Factor-valued images are converted to numeric ones
#'   internally with \code{\link{imfcttoreal}}.
#' @param Ntree A positive integer. The number of trees in the forest.
#' @param minpts A positive number. The minimum number of points in a cell
#'   below which the cell is no longer split. Only used when \code{listcovariates} is not \code{NULL}.
#' @param minvol A positive number. The minimum cell area below which the cell
#'   is no longer split. The default \code{-1} disables this criterion.
#'   Only used when \code{listcovariates} is not \code{NULL}.
#' @param mtry Controls how many covariates are considered at each split:
#'   a number in \eqn{[0,1)} if \code{randmtry = TRUE}, otherwise an integer
#'   count of randomly chosen covariates. Only used when
#'   \code{listcovariates} is not \code{NULL}.
#' @param randmtry Logical. If \code{TRUE}, \code{mtry} must be between 0 and 1 and
#' represents the probability to use each covariate at each split. If \code{FALSE}, \code{mtry}
#' covariates are randomly chosen at each split. Only used when
#' \code{listcovariates} is not \code{NULL}.
#' @param p A number in \eqn{[0,1)}
#' controlling the sampling of points used to grow each tree.
#' \code{p = 0} (default) draws a bootstrap sample of the same size as
#' \code{X} with replacement; \code{p > 0} keeps each point of \code{X}
#' independently with probability \code{p} (thinning).
#' See \code{\link[spforest]{tesscovforest}} for details.
#' Only used when \code{listcovariates} is not \code{NULL}.
#' @param score A score to choose among "lcv", "lcv2", "ent", "ise", "isecv".
#' Only used when \code{listcovariates} is not \code{NULL}.
#' @param threshold Minimum cell area required to attempt a split. Only used
#'   when \code{listcovariates} is not \code{NULL}.
#' @param gamma An integer. The number of points used to generate the random
#'   tessellation when \code{listcovariates} is \code{NULL} and \code{X} has no
#'   \code{mesh} component; if \code{NULL} (default), chosen by
#'   \code{\link{gamma_choice}}. When \code{X} has a \code{mesh} component,
#'   \code{gamma} is instead passed as the \code{intensity} argument of
#'   \code{\link{manifold_forest}} (the number of dummy points sampled on the
#'   mesh for each tree).
#' @param dimyx A vector of two integers. The dimensions of the output image passed
#' to \code{\link[spatstat.geom]{as.im}}.
#' Only used when \code{listcovariates} is \code{NULL}.
#' @param test.connected Logical. If \code{TRUE},
#' \code{\link[spatstat.geom]{connected}} is applied to the tessellation to split tiles
#' in different connected components. It is only useful if the windows of
#' observation of \code{X} is not convex.
#' Only used when \code{listcovariates} is \code{NULL}.
#' @param verbose If \code{TRUE}, display a progress bar.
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
#'   Ignored for manifold forests, which are grown sequentially.
#' @param cpp Logical. Only used when \code{listcovariates} is not \code{NULL}
#'   (i.e. when the forest is computed by \code{\link{tesscovforest}}): if
#'   \code{TRUE}, each tree is grown by the C++ implementation compiled from
#'   \code{src/} instead of the R code; with the same RNG stream the results
#'   are identical. If \code{FALSE} (default), the R implementation is used.
#'   Ignored for tessellation-based and manifold forests.
#' @details
#' The function dispatches to the appropriate forest builder:
#' \itemize{
#'   \item if \code{X} has a \code{mesh} component, a manifold forest is
#'     computed with \code{\link{manifold_forest}};
#'   \item else if \code{listcovariates} is not \code{NULL}, a covariate-based
#'     random intensity forest is computed with \code{\link{tesscovforest}},
#'     and \code{minpts}, \code{minvol}, \code{mtry}, \code{randmtry},
#'     \code{p}, \code{score}, \code{threshold} and \code{cpp} apply;
#'   \item otherwise, a tessellation-based random intensity forest is computed
#'     with \code{\link{tessforest}}, and \code{gamma}, \code{dimyx} and
#'     \code{test.connected} apply.
#' }
#' Only the arguments relevant to the chosen builder are passed to it: a
#' manifold forest receives \code{Ntree}, \code{gamma} (as \code{intensity})
#' and \code{verbose} only, and is grown sequentially, so \code{parallel} and
#' \code{cpp} are ignored.
#'
#' @return An object of class \code{"spforest"} (see
#'   \code{\link{spforest.object}}), or of class \code{"spforestmesh"} (see
#'   \code{\link{new_spforestmesh}}) when \code{X} has a \code{mesh} component.
#' @export
#'
#' @seealso \code{\link{tessforest}}, \code{\link{tesscovforest}},
#'   \code{\link{manifold_forest}}, \code{\link{spforest.object}}
#'
#' @references Biscio, C. and Lavancier, F. (2025). Nonparametric intensity
#'   estimation of spatial point processes by random forests.
#'   arXiv:2511.09307. \url{https://arxiv.org/abs/2511.09307}
#'
#' @examples
#' forestwithcov <- spforest(
#'   X = spatstat.data::bei,
#'   listcovariates = spatstat.data::bei.extra,
#'   Ntree = 5,
#'   minpts = 200,
#'   mtry = 2,
#'   parallel = FALSE
#' )
#' plot(forestwithcov)
#' forestwithoutcov <- spforest(
#'   X = spatstat.data::bei,
#'   gamma = 50,
#'   dimyx = c(51, 101),
#'   Ntree = 50,
#'   parallel = FALSE
#' )
#' plot(forestwithoutcov)
#' \dontrun{
#' # Manifold forest (requires rgl, Rvcg, RANN)
#' res <- pptomesh(
#'   X = spatstat.data::bei,
#'   elev = spatstat.data::bei.extra$elev
#' )
#' forestonmesh <- spforest(X = res, Ntree = 10)
#' plot(forestonmesh)
#' }
spforest <- function(X,
                     listcovariates = NULL,
                     Ntree = 10,
                     minpts = spatstat.geom::npoints(X) / 10,
                     minvol = -1,
                     mtry = max(1, floor(0.7*length(listcovariates))),
                     randmtry = FALSE,
                     p = 0,
                     score = "lcv",
                     threshold = 2 * smallest_pixelarea(listcovariates),
                     gamma = NULL,
                     dimyx = c(50, 50),
                     test.connected = FALSE,
                     verbose = FALSE,
                     parallel = TRUE,
                     cpp = FALSE) {
  if (!is.null(X$mesh)) {
    gamma0 <- if (is.null(gamma)) nrow(X$pp)^(2 / 3) else gamma

    triangle_density <- manifold_forest(
      Ntrees = Ntree,
      intensity = gamma0,
      mesh = X$mesh,
      pointsech = X$pp,
      verbose = verbose
    )

    return(new_spforestmesh(
      tridensity = triangle_density,
      mesh = X$mesh,
      pp = X$pp
    ))
  }

  if (is.null(listcovariates)) {
    return(tessforest(
      X,
      Ntree = Ntree,
      gamma = gamma,
      dimyx = dimyx,
      test.connected = test.connected,
      verbose = verbose,
      parallel = parallel
    ))
  }

  # NB: cannot write lapply(listcovariates, imfcttoreal, X = X): lapply's first
  # formal is also named X, so the named X = X would capture the ppp and push
  # listcovariates into FUN. Use an explicit wrapper instead.
  newlistcov <- lapply(listcovariates, function(i) imfcttoreal(Z = i, X = X))

  tesscovforest(
    X,
    listcovariates = newlistcov,
    Ntree = Ntree,
    minpts = minpts,
    minvol = minvol,
    mtry = mtry,
    randmtry = randmtry,
    p = p,
    score = score,
    threshold = threshold,
    verbose = verbose,
    parallel = parallel,
    cpp = cpp
  )
}

#' spforest.object
#'
#' S3 class used to define random forest intensity
#'
#' @name spforest.object
#' @rdname spforest.object
#'
#' @details
#' This class represents a spatial intensity forest and includes information
#' about the original point pattern and how the random intensity forest has been computed.
#' We recommend to always generate an \code{spforest.object} object with the function
#' \code{\link[spforest]{spforest}}.
#' If \code{RFI} is a spatial intensity forest, it contains
#' \itemize{
#' \item \code{imforest}, a pixel image as
#' \code{\link[spatstat.geom]{im.object}} object representing the value of
#' the estimated intensity on the window of \code{X}.
#' \item \code{trees}, a list of the spatial intensity trees as \code{\link{sptree.object}}.
#' \item \code{ntrees}, the number of trees in the forest.
#' \item \code{pt_intree}, a list where the \eqn{i}-th element
#' is a vector containing the index of the points of \code{X} used
#' to compute the \eqn{i}-th intensity tree.
#' \item \code{X}, the original point pattern as a \code{\link[spatstat.geom]{ppp}} object.
#' \item \code{listcov}, the list of the covariates passed in the argument \code{listcovariates}
#' of \code{\link[spforest]{spforest}} as \code{\link[spatstat.geom]{im}} objects.
#'  If \code{NULL}, independent random tessellations have been used instead of
#'  a given list of covariates.
#' \item \code{p}, a number in \eqn{[0,1)}
#' passed in the argument \code{p}
#' of \code{\link[spforest]{spforest}}.
#' controlling the thinning process applied to \code{X}
#' before computing a tree intensity estimator.
#' \item \code{mtry}, the argument \code{mtry}
#' of \code{\link[spforest]{spforest}}.
#' \item \code{tesselations}, only present for tessellation-based forests
#' (\code{listcov = NULL}): the list of the tessellations used to grow
#' each tree.
#' }
#' The class \code{spforest.object} has methods
#' \code{\link[spforest]{print.spforest}},  \code{\link[spforest]{plot.spforest}}
#' and  \code{\link[spforest]{predict.spforest}}.
NULL

#' Printing spatial intensity forest
#'
#' @param x A spatial intensity forest returned by \code{\link[spforest]{spforest}}
#' @param ... Additional arguments
#'
#' @return A description of the random intensity forest with
#' the number of points, number of covariates, and number of trees used.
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
#' print(forest)
print.spforest <- function(x, ...) {
  cat(paste(
    "Spatial intensity forest with", x$ntrees,
    "trees of a point pattern with",
    x$X$n, "points.\n\n"
  ))


  if (is.null(x$listcov)) {
    cat("No covariate has been given: each tree has been generated with a random tessellation.\n")
  } else {
    cat(length(x$listcov), "covariates used: ")
    cat(paste0(paste(names(x$listcov), collapse = ", "), "."), "\n")
  }
}

#' Forest prediction
#'
#' Given a random forest intensity estimator obtained by
#' \code{\link[spforest]{spforest}}, evaluate the intensity at new locations.
#'
#' @param object A spatial intensity forest \code{\link[spforest]{spforest.object}}.
#' @param newdata A matrix, a \code{c(x,y)} vector or
#' \code{\link[spatstat.geom]{ppp.object}} to be taken
#' as the new locations where the estimated intensity is evaluated.
#' @param ... Ignored.
#'
#' @details \code{predict.spforest} return the values of the
#' estimated intensity, obtained by evaluating the pixels values of \code{as.im(object)}
#' at locations given by \code{newdata}.
#'
#' @return A vector of numeric values corresponding to the estimated intensity
#' at the locations given by \code{object}. Currently \code{newdata} can be:
#' \itemize{
#' \item a vector of length 2 \code{c(x,y)},
#' representing the \eqn{x} and \eqn{y} coordinates of a single location.
#' \item a matrix with two columns, representing the \eqn{x} and \eqn{y}
#' coordinates of the new locations.
#' \item a \code{\link[spatstat.geom]{ppp.object}} representing
#' the coordinates of the new locations.
#' }
#' If \code{newdata} is missing or \code{NULL},
#' the intensity is evaluated at the points of \code{object$X}.
#' @export
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE)
#' RFI <- spforest(
#'   X = spatstat.data::bei,
#'   listcovariates = spatstat.data::bei.extra,
#'   Ntree = 10,
#'   minpts = 200,
#'   mtry = 1,
#'   parallel = FALSE
#' )
#' predict(RFI, c(100, 100))
#' newloc <- spatstat.random::runifpoint(n = 10, win = spatstat.data::bei$w)
#' predict(RFI, newloc)
predict.spforest <- function(object, newdata, ...) {
  X <- if (missing(newdata)) object$X else as_ppp_newdata(newdata, object)
  if (is.null(X)) {
    return(NULL)
  }
  as.im(object)[X, drop = FALSE]
}


#' Plot spatial intensity forest
#'
#' Plot a \code{\link{spforest.object}}.
#'
#' @param x A spatial intensity forest returned by \code{\link[spforest]{spforest}}
#' @param ... additional arguments
#' @param main A title for the plot.
#'
#' @details
#' This function first convert an \code{\link{spforest}}
#' as an \code{\link[spatstat.geom]{im}} object and then plot it with
#' \code{\link[spatstat.geom]{plot.im}}. All arguments in \code{...} are passed to
#' \code{\link[spatstat.geom]{plot.im}}.
#' @return Same as \code{\link[spatstat.geom]{plot.im}}.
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
#' plot(forest)
plot.spforest <- function(x, ..., main = "Spatial Intensity Forest") {
  output <- spatstat.geom::plot.im(as.im.spforest(x), main = main, ...)
  invisible(output)
}

#' Plot spatial intensity forest on a manifold
#'
#' Plot a \code{\link{spforest.object}}.
#'
#' @param x A spforestmesh object
#' @param points Logical. If TRUE, also plot the points of the pattern.
#' @param colorbar Logical. If TRUE, add a colorbar.
#' @param log Logical. If TRUE, plot the log of the intensity.
#' @param offset Offset added before taking the log.
#' @param ... additional arguments
#'
#' @details The mesh of \code{x} is drawn in an RGL window, with each triangle
#'   coloured according to its estimated intensity (\code{tridensity}), using
#'   \code{\link{plot_manifold_intensity}}. When \code{log = TRUE}, the log of
#'   \code{x + offset} is plotted instead of \code{x}.
#' @export
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE) && requireNamespace("fields", quietly = TRUE) && requireNamespace("rgl", quietly = TRUE) && requireNamespace("Rvcg", quietly = TRUE) && requireNamespace("RANN", quietly = TRUE)
#' res <- pptomesh(X=spatstat.data::bei,
#' elev= spatstat.data::bei.extra$elev)
#' forest <- spforest(X = res)
#' ## Open an RGL window with the package rgl
#' plot(log(forest+exp(-8)))
plot.spforestmesh <- function(x, points = FALSE, colorbar = FALSE, log = FALSE, offset = exp(-8), ...) {
  if (!requireNamespace("rgl", quietly = TRUE)) {
    stop("The package rgl must be installed.")
  }

  if (!is(x, "spforestmesh")) {
    stop("The object to plot must be of the class spforestmesh")
  }

  if (isTRUE(log)) {
    y <- log(x + offset)
  } else {
    y <- x
  }

  output <- plot_manifold_intensity(y,
    points = points,
    colorbar = colorbar,
    zoom = 0.65,
    nticks = 10,
    lasttick = TRUE,
    ...
  )

  invisible(output)
}



#' Convert to Pixel Image
#'
#' Wrapper function to extract imforest from an \code{\link{spforest.object}}.
#'
#' @param X A spforest object
#' @param ...  ignored
#'
#' @return A pixel image \code{\link[spatstat.geom]{im.object}}.
#' @import spatstat.geom
#' @import spatstat.model
#' @import spatstat.random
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
#' spatstat.geom::as.im(forest)
as.im.spforest <- function(X, ...) {
  X$imforest
}



#' Merge two forests with same parameters
#'
#' Given two random forest intensity estimates,
#' merge them into one \code{\link{spforest}[spforest.object]}.
#'
#' @param x,y Two \code{\link{spforest}[spforest.object]} with identical entries
#' \code{p}, \code{mtry}, \code{listcov} and \code{X}.
#' @param ... Ignored
#'
#' @details
#' The function merges two \code{\link{spforest}[spforest.object]} by concatenating
#' their entries \code{trees}, \code{pt_intree} and
#' averaging their intensity estimates given by their entries \code{imforest}.
#' If any of the entries \code{p}, \code{mtry}, \code{listcov} or \code{X} is different,
#' the function returns an error.
#' @return An \code{\link[spforest]{spforest.object}}
#' combining the information of \code{x} and \code{y}.
#' @export
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE)
#' forest1 <- spforest(
#'   X = spatstat.data::bei,
#'   listcovariates = spatstat.data::bei.extra,
#'   Ntree = 3,
#'   minpts = 300,
#'   mtry = 1,
#'   parallel = FALSE
#' )
#' forest2 <- spforest(
#'   X = spatstat.data::bei,
#'   listcovariates = spatstat.data::bei.extra,
#'   Ntree = 5,
#'   minpts = 300,
#'   mtry = 1,
#'   parallel = FALSE
#' )
#' merge(forest1, forest2)
merge.spforest <- function(x, y, ...) {
  if (!identical(x$p, y$p)) {
    stop("The parameter p must be the same in both forests.")
  }
  if (!identical(x$mtry, y$mtry)) {
    stop("The parameter mtry must be the same in both forests.")
  }
  if (!identical(x$listcov, y$listcov)) {
    stop("The covariates (listcov) must be the same in both forests.")
  }
  if (!identical(x$X, y$X)) {
    stop("The point patterns must be identical in both forests.")
  }

  output <- list(
    imforest = (x$imforest + y$imforest) / 2,
    trees = c(x$trees, y$trees),
    ntrees = x$ntrees + y$ntrees,
    pt_intree = c(x$pt_intree, y$pt_intree),
    X = x$X,
    listcov = x$listcov,
    p = x$p,
    mtry = x$mtry
  )

  if (is.null(x$listcov)) {
    output$tesselations <- c(x$tesselations, y$tesselations)
  }

  return(structure(output, class = "spforest"))
}


#' Extract a smaller forest
#'
#' Given a random forest intensity estimate, return a random forest intensity estimated
#' with a only subset of all the trees.
#'
#' @param forest A \code{\link{spforest}[spforest.object]} .
#' @param whichtrees A vector indicating which trees to use in the
#' new forest.
#'
#' @details The function extracts the trees indicated in \code{whichtrees}
#' from \code{forest} and returns a new \code{\link{spforest}[spforest.object]}.
#' The intensity estimate of the new forest is obtained by averaging the intensity
#' estimates of the selected trees. All the other arguments are updated accordingly.
#' @return A \code{\link{spforest}[spforest.object]} .
#' @export
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE)
#' bigforest <- spforest(
#'   X = spatstat.data::bei,
#'   listcovariates = spatstat.data::bei.extra,
#'   Ntree = 3,
#'   minpts = 300,
#'   mtry = 1,
#'   parallel = FALSE
#' )
#' smallforest <- extractforest(
#'   forest = bigforest,
#'   whichtrees = c(1, 2)
#' )
extractforest <- function(forest, whichtrees) {
  if (!is.numeric(whichtrees) || length(whichtrees) == 0L || anyNA(whichtrees) ||
    any(whichtrees != floor(whichtrees)) ||
    any(whichtrees < 1 | whichtrees > forest$ntrees)) {
    stop("'whichtrees' must be integer indices between 1 and forest$ntrees (",
      forest$ntrees, ").")
  }

  tessellation_forest <- is.null(forest$trees)
  if (tessellation_forest) {
    if (is.null(forest$tesselations)) {
      stop("Tree extraction requires the tessellations stored in the forest.")
    }
    trees1 <- NULL
    imsubtrees <- lapply(forest$tesselations[whichtrees], FUN = function(tess) {
      intensity_from_tess(forest$X, tess, forest$imforest$dim)
    })
  } else {
    trees1 <- forest$trees[whichtrees]
    imsubtrees <- lapply(trees1, FUN = function(i) {
      i$im
    })
  }

  imforest1 <- Reduce("+", imsubtrees) / length(whichtrees)
  if (!is.null(forest$p) && forest$p != 0) {
    imforest1 <- imforest1 / forest$p
  }

  output <- list(
    imforest = imforest1,
    trees = trees1,
    ntrees = length(whichtrees),
    pt_intree = forest$pt_intree[whichtrees],
    X = forest$X,
    listcov = forest$listcov,
    p = forest$p,
    mtry = forest$mtry
  )
  if (tessellation_forest) {
    output$tesselations <- forest$tesselations[whichtrees]
  }
  return(structure(output, class = "spforest"))
}

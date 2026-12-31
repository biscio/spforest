#' Find the smallest pixel area in a list of images
#'
#' @importFrom grDevices colorRamp colorRampPalette rgb
#' @importFrom methods is
#' @importFrom stats IQR runif sd setNames
#' @importFrom utils getFromNamespace
#' @param x A list of pixel images (\code{\link[spatstat.geom]{im.object}}),
#' or \code{NULL}.
#'
#' @return The smallest pixel area among the images in \code{x},
#' or \code{NULL} if \code{x} is \code{NULL}.
#' @export
#'
#' @examples
#' smallest_pixelarea(spatstat.data::bei.extra)
smallest_pixelarea <- function(x) {
  if (is.null(x)) {
    return(NULL)
  }

  allarea <- sapply(x, FUN = function(i) {
    y <- unclass(i)[c("xstep", "ystep")]
    pixelarea <- y$xstep * y$ystep
  })

  return(min(allarea))
}


#' Tessellation intensity by rule of thumb
#'
#' @param X The observed data point pattern,
#' as a \code{\link[spatstat.geom]{ppp.object}}.
#'
#' @return A number.
#' @export
#'
#' @examples
#' gamma_choice(spatstat.random::rpoispp(100))
gamma_choice <- function(X) {
  gamma0 <- floor(mean(c(
    grDevices::nclass.FD(X$x),
    grDevices::nclass.FD(X$y)
  ))^2)

  return(gamma0)
}

#' Minimum area for the stopping criterion by rule of thumb
#'
#' @param X The observed data point pattern,
#' as a \code{\link[spatstat.geom]{ppp.object}}.
#'
#' @return A number.
#' @export
#'
#' @examples
#' area_choice(spatstat.random::rpoispp(100))
area_choice <- function(X) {
  4 * mean(c(IQR(X$x), IQR(X$y)))^2 / npoints(X)^{2 / 3}
}


#' Randomise input for tree
#'
#' @param listcovariates list of covariates used
#' @param mtry If \code{randmtry = TRUE}, the probability (in \code{[0, 1]})
#' of using each covariate at each split. If \code{randmtry = FALSE}
#' (default), the number of covariates randomly chosen at each split.
#' @param randmtry Logical. If \code{TRUE}, \code{mtry} must be between 0 and 1 and
#' represents the probability to use each covariate at each split. If \code{FALSE}, \code{mtry}
#' covariates are randomly chosen at each split.
#'
#' @return A vector of 0 and 1 of the same length as \code{listcovariates},
#' indicating which covariates are used at a split.
#' @export
#'
#' @examples
#' rand_covar(
#'   listcovariates = list(1, 1, 1, 1, 1),
#'   mtry = 3
#' )
rand_covar <- function(listcovariates, mtry = 1, randmtry = FALSE) {
  nbcov <- 0

  if (length(listcovariates) == 0) {
    stop("'listcovariates' must be a non-empty list of covariates.")
  }

  if (randmtry) {
    if (mtry > 1) {
      stop("mtry must be at most one when randmtry = TRUE.
           Decrease it or set randmtry to FALSE.")
    }
    if (mtry <= 0) {
      stop("mtry must be strictly positive when randmtry = TRUE.
           Increase it or set randmtry to FALSE.")
    }
    while (nbcov == 0) {
      usedcov <- stats::rbinom(
        n = length(listcovariates),
        size = 1,
        prob = mtry
      )
      nbcov <- sum(usedcov)
    }
  } else {
    if (mtry > length(listcovariates)) {
      stop("mtry is larger than the number of covariates.")
    }
    if (mtry < 1) {
      stop("mtry is strictly smaller than one.
           Increase it or set randmtry to TRUE.")
    }
    if (mtry != floor(mtry)) {
      stop("mtry must be a whole number of covariates
           when randmtry = FALSE.")
    }
    usedcov <- sample(
      c(
        rep(1, mtry),
        rep(0, length(listcovariates) - mtry)
      ),
      replace = FALSE
    )
  }

  return(usedcov)
}


#' Tree prediction for importance
#'
#' @param object A spatial intensity tree returned
#' by \code{\link{tesscovtree}}
#' @param newdata An xy vector \code{c(x, y)}, a two-column matrix of
#' coordinates, or a \code{\link[spatstat.geom]{ppp.object}}. If missing,
#' the points of \code{object$X} are used.
#' @param ... Additional arguments
#'
#' @details
#' To compute the importance, we need to keep the structure
#' of a tree and not just the pixel image of the intensity that
#' it outputs.
#'
#' @return A numeric vector with the predicted intensity at each location of
#'   \code{newdata}.
#' @export
#'
#' @examples
#' vecval0 <- lapply(beisoilres, FUN = function(i) {
#'   c(spatstat.geom::as.matrix.im(i))
#' })
#' arbre <- tesscovtree(
#'   X = spatstat.data::bei,
#'   vecval = vecval0,
#'   areapixel = beisoilres[[1]]$xstep * beisoilres[[1]]$ystep,
#'   dimcov = beisoilres[[1]]$dim,
#'   covrangex = beisoilres[[1]]$xrange,
#'   covrangey = beisoilres[[1]]$yrange,
#'   listcovariates = beisoilres,
#'   mtry = 1,
#'   minpts = 500
#' )
#' predicttree(object = arbre, newdata = c(100, 100))
predicttree <- function(object, newdata, ...) {
  # Test if the covariates are im objects
  whichcovim <- unlist(lapply(
    object$listcov,
    spatstat.geom::is.im
  ))
  if (!all(whichcovim)) {
    stop("It appears that in predicttree, the covariates of the
             tree are not spatstat im objects.")
  }

  X <- if (missing(newdata)) object$X else as_ppp_newdata(newdata, object)
  if (is.null(X)) {
    return(NULL)
  }

  valsplits <- lapply(object$listcov, FUN = function(j) {
    j[X]
  })

  trees <- lapply(object$tree, FUN = function(i) {
    c(
      i$status,
      i$split_var,
      i$split_val,
      i$intensity_pred,
      i$left_daughter,
      i$right_daughter
    )
  })

  vapply(seq_len(spatstat.geom::npoints(X)), function(i) {
    node <- trees[[1]]
    while (node[1] == 1) {
      child <- if (valsplits[[node[2]]][i] < node[3]) node[5] else node[6]
      node <- trees[[child]]
    }
    node[4]
  }, numeric(1))
}

#' Find the parent of a node in a binary tree
#'
#' Given node IDs and the left/right daughter ID vectors of the tree, returns
#' the parent node ID (or \code{NA_integer_} when it cannot be found
#' unambiguously). Internal helper.
#'
#' @param ID Integer vector of node IDs to look up.
#' @param idleft Integer vector of left-daughter IDs, one per node.
#' @param idright Integer vector of right-daughter IDs, one per node.
#'
#' @return Integer vector of parent IDs, same length as \code{ID}, with
#'   \code{NA_integer_} where no unique parent exists.
#' @keywords internal
findparent <- function(ID, idleft, idright) {
  vapply(ID, FUN = function(i) {
    if (i %% 2 == 0) {
      parent <- which(i == idleft)
    } else {
      parent <- which(i == idright)
    }

    if (length(parent) != 1) {
      return(NA_integer_)
    }
    parent
  }, FUN.VALUE = integer(1))
}


#' Convert factor image to real image
#'
#' Convert a factor-valued image (\code{\link{im.object}}) to a
#' real-valued image by replacing each factor level
#' with the corresponding intensity value computed from the point pattern X.
#'
#' @param Z A pixel image (\code{\link{im.object}}) of type "factor".
#' @param X The point pattern from which to compute intensity values.
#'
#' @return A real-valued pixel image. If \code{Z} is not real-valued meaning that Z$type is "real", the same image is returned unchanged.
#' @export
#'
#' @examples
#' Z <- beisoilres[[1]]
#' X <- spatstat.data::bei
#' Y <- cut(Z, quantile(Z), include.lowest = TRUE)
#' plot(Y)
#' imfcttoreal(Z = Y, X = X)
imfcttoreal <- function(Z, X) {
  if (Z$type != "real") {
    newval <- sapply(
      spatstat.geom::split.ppp(x = X, f = Z, include.lowest = TRUE),
      FUN = function(i) {
        spatstat.geom::intensity(i)
      }
    )
    Y <- Z
    Y$type <- "real"
    Y$v <- newval[as.character(Y$v)]
    return(spatstat.geom::as.im(Y))
  } else {
    return(Z)
  }
}


#' Convert new data to a \code{ppp} object
#'
#' Internal helper shared by \code{\link{predict.spforest}},
#' \code{\link{predict.sptree}} and \code{\link{predicttree}}:
#' \code{NULL} returns the training pattern, a \code{ppp} is returned as-is
#' (an empty one becomes \code{NULL}), a length-2 vector \code{c(x, y)} or a
#' two-column matrix gives point locations in the window of the training
#' pattern. Any other input raises an error.
#'
#' @param newdata \code{NULL}, a \code{ppp} object, a numeric vector of length
#'   2, or a two-column numeric matrix of coordinates.
#' @param object A fitted \code{spforest} or \code{sptree} object, used for
#'   its training window.
#'
#' @return A \code{ppp} object, or \code{NULL}.
#' @keywords internal
as_ppp_newdata <- function(newdata, object) {
  if (is.null(newdata)) {
    return(object$X)
  }
  if (spatstat.geom::is.ppp(newdata)) {
    return(if (newdata$n == 0) NULL else newdata)
  }
  if (is.vector(newdata)) {
    if (!is.numeric(newdata) || length(newdata) != 2) {
      stop("'newdata' must be a numeric vector of length 2, c(x, y).")
    }
    return(spatstat.geom::ppp(newdata[1], newdata[2], window = object$X$window))
  }
  if (is.matrix(newdata)) {
    if (!is.numeric(newdata) || ncol(newdata) != 2) {
      stop("'newdata' must be a numeric matrix with two columns.")
    }
    return(spatstat.geom::ppp(newdata[, 1], newdata[, 2], window = object$X$window))
  }
  stop("'newdata' must be a vector of length 2, a two-column matrix or a ppp object.")
}

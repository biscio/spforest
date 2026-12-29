#' Find the small pixel area in list of images
#'
#' @importFrom grDevices colorRamp colorRampPalette rgb
#' @importFrom methods is
#' @importFrom stats IQR runif sd setNames
#' @param x A list of pixel images of class \code{\link[spatstat.geom]{im.object}},
#'   or \code{NULL}.
#'
#' @return The smallest pixel area among the images, or \code{NULL} if
#'   \code{x} is \code{NULL}.
#' @export
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE)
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

#' Minimum Area for stopping criterion by rule of thumb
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


check_mtry <- function(mtry, nbcov, randmtry) {
  if (length(randmtry) != 1L || !is.logical(randmtry) || is.na(randmtry)) {
    stop("randmtry must be TRUE or FALSE.")
  }
  if (length(mtry) != 1L || !is.numeric(mtry) || is.na(mtry) || !is.finite(mtry)) {
    stop("mtry must be a single finite number.")
  }
  if (nbcov < 1L) {
    stop("At least one covariate is required.")
  }
  if (randmtry) {
    if (mtry <= 0 || mtry > 1) {
      stop("mtry must be in (0, 1] when randmtry = TRUE.")
    }
  } else if (mtry < 1 || mtry > nbcov || mtry != floor(mtry)) {
    stop("mtry must be a whole number between 1 and the number of covariates.")
  }
  invisible(TRUE)
}

#' Randomise input for tree
#'
#' @param listcovariates list of covariates used
#' @param mtry Probability of choosing a covariate.
#' @param randmtry Logical. If \code{TRUE}, \code{mtry} must be in (0, 1] and
#' represents the probability to use each covariate at each split. If \code{FALSE}, \code{mtry}
#' covariates are randomly chosen at each split.
#'
#' @return a vector of 0 and 1
#' @export
#'
#' @examples
#' rand_covar(
#'   listcovariates = list(1, 1, 1, 1, 1),
#'   mtry = 3
#' )
rand_covar <- function(listcovariates, mtry = 1, randmtry = FALSE) {
  nbcov <- length(listcovariates)
  check_mtry(mtry, nbcov, randmtry)

  if (randmtry) {
    nselected <- 0
    while (nselected == 0) {
      usedcov <- stats::rbinom(
        n = nbcov,
        size = 1,
        prob = mtry
      )
      nselected <- sum(usedcov)
    }
  } else {
    usedcov <- sample(
      c(
        rep(1, mtry),
        rep(0, nbcov - mtry)
      ),
      replace = FALSE
    )
  }

  return(usedcov)
}


#' Tree prediction for importance
#'
#' @param object A spatial intensity tree returned
#' by tesscovtree of tesstree functions
#' @param newdata a xy vector or a ppp object
#' @param ... Additional argument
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
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE)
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
  # Test if the covariates are im object
  whichcovim <- unlist(lapply(
    object$listcov,
    spatstat.geom::is.im
  ))
  if (!all(whichcovim)) {
    stop("It appears that in predict.sptree, the covariates of the
             tree are not spatstat im objects")
  }

  X <- if (missing(newdata)) object$X else as_ppp_newdata(newdata, object)
  if (is.null(X)) {
    return(NULL)
  }

  valsplits <- lapply(object$listcov, FUN = function(j) {
    j[X, drop = FALSE]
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
      value <- valsplits[[node[2]]][i]
      child <- if (!is.na(value) && value < node[3]) node[5] else node[6]
      node <- trees[[child]]
    }
    node[4]
  }, numeric(1))
}

#' Find the parent of a node in a binary tree
#'
#' Given node IDs and the left/right daughter ID vectors of the tree, returns
#' the parent node ID (or \code{NULL} when it cannot be found unambiguously).
#' Internal helper.
#'
#' @param ID Integer vector of node IDs to look up.
#' @param idleft Integer vector of left-daughter IDs, one per node.
#' @param idright Integer vector of right-daughter IDs, one per node.
#'
#' @returns An integer vector of parent IDs when every element of \code{ID}
#'   has exactly one parent. Otherwise, a list of the same length as \code{ID}
#'   containing parent IDs and \code{NULL} for elements without a unique parent.
#' @keywords internal
findparent <- function(ID, idleft, idright) {
  sapply(ID, FUN = function(i) {
    if (i %% 2 == 0) {
      parent <- which(i == idleft)
    } else {
      parent <- which(i == idright)
    }

    if (length(parent) != 1) {
      return(NULL)
    } else {
      return(parent)
    }
  })
}


#' Convert factor image to real image
#'
#' Convert a categorical image (\code{\link[spatstat.geom]{im.object}}) to a
#' real-valued image by replacing each category level
#' with the corresponding intensity value computed from the point pattern X.
#'
#' @param Z A pixel image (\code{\link[spatstat.geom]{im.object}}) of type
#'   "factor" or "character".
#' @param X The point pattern from which to compute intensity values.
#'
#' @returns A real-valued pixel image. If the image is not categorical,
#'   meaning that Z$type is neither "factor" nor "character", then the same
#'   image is returned.
#' @export
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE)
#' Z <- beisoilres[[1]]
#' X <- spatstat.data::bei
#' Y <- cut(Z, quantile(Z), include.lowest = TRUE)
#' plot(Y)
#' imfcttoreal(Z = Y, X = X)
imfcttoreal <- function(Z, X) {
  if (Z$type %in% c("factor", "character")) {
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


# Coerce \code{newdata} into a ppp object on the window of \code{object$X}.
# \code{NULL} falls back to \code{object$X}; a length-2 vector is read as
#' Convert new data to a \code{ppp} object
#'
#' Internal helper shared by \code{\link{predict.spforest}},
#' \code{\link{predict.sptree}} and \code{\link{predicttree}}:
#' \code{NULL} returns the training pattern, a \code{ppp} is returned as-is
#' (an empty one becomes \code{NULL}), a length-2 vector \code{c(x, y)} or a
#' two-column matrix gives point locations in the window of the training
#' pattern.
#'
#' @param newdata \code{NULL}, a \code{ppp} object, a numeric vector of length
#'   2, or a two-column numeric matrix of coordinates.
#' @param object A fitted \code{spforest} or \code{sptree} object, used for
#'   its training window.
#'
#' @returns A \code{ppp} object, or \code{NULL}.
#' @keywords internal
as_ppp_newdata <- function(newdata, object) {
  if (is.null(newdata)) {
    return(object$X)
  }
  if (spatstat.geom::is.ppp(newdata)) {
    return(if (newdata$n == 0) NULL else newdata)
  }
  if (is.numeric(newdata) && is.null(dim(newdata))) {
    if (length(newdata) != 2L || any(!is.finite(newdata))) {
      stop("newdata must be a finite numeric vector of length 2.")
    }
    return(spatstat.geom::ppp(newdata[1], newdata[2], window = object$X$window))
  }
  if (is.matrix(newdata)) {
    if (!is.numeric(newdata) || ncol(newdata) != 2L || any(!is.finite(newdata))) {
      stop("newdata must be a finite numeric matrix with two columns.")
    }
    if (nrow(newdata) == 0L) {
      return(NULL)
    }
    return(spatstat.geom::ppp(newdata[, 1], newdata[, 2], window = object$X$window))
  }
  stop("newdata must be NULL, a numeric vector, a numeric matrix or a ppp object")
}

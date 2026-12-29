#' Spatial Intensity tree function without covariate
#'
#' @param X The observed data point pattern,
#' as a \code{\link[spatstat.geom]{ppp.object}}.
#' @param gamma An integer. The number of points used to generate random tessellation.
#' @param dimyx A vector of two integers representing the dimensions of the output image passed
#' to \code{\link[spatstat.geom]{as.im}}.
#' @param test.connected Logical. If \code{TRUE},
#' \code{\link[spatstat.geom]{connected}} is applied to the tessellation to split tiles
#' in different connected components. It is only useful if the window of
#' observation of \code{X} is not convex.
#'
#' @details
#' The function generates a spatial intensity 
#' tree from a point pattern \code{X} using an independently 
#' generated Voronoi tessellation.
#' If the point pattern \code{X} is on a rectangular window,
#' the algorithm generates a Voronoi tessellation from
#' \code{gamma} points
#' uniformly sampled on the window of \code{X}, fattened by
#' \eqn{2 / \sqrt{\gamma}} to avoid border effect.
#' The intensity tree at coordinates \eqn{(x, y)}
#' is the number of points of \code{X} in the tile
#' of the tessellation containing \eqn{(x, y)}
#' divided by the area of the tile.
#'
#' If the point pattern \code{X} is on a non-rectangular window,
#' the algorithm generates a Voronoi tessellation
#' on the enclosing rectangle of the window of \code{X},
#' fattened by \eqn{2 / \sqrt{\gamma}}.
#' The tessellation is then intersected 
#' with the window of \code{X} and,
#' if \code{test.connected = TRUE},
#' the function \code{\link[spatstat.geom]{connected}} is used
#' to split non-connected cells.
#'
#' @return A list with two elements: \code{intensityim}, a pixel image of class
#'   \code{\link[spatstat.geom]{im.object}} giving the estimated intensity, and
#'   \code{intensitytess}, the \code{\link[spatstat.geom]{tess}} object of the
#'   tessellation intersected with the window of \code{X}. When
#'   \code{test.connected = TRUE}, \code{intensitytess} is the tessellation
#'   \emph{before} \code{\link[spatstat.geom]{connected}} is applied, while
#'   \code{intensityim} is computed from the connected-components tessellation.
#' @export
#'
#' @examples
#' Z <- tesstree(
#'   X = spatstat.data::bei,
#'   gamma = 100,
#'   dimyx = c(101, 201),
#'   test.connected = FALSE
#' )
#' plot(Z$intensityim)
tesstree <- function(X,
                     gamma = 100,
                     dimyx = c(128, 128),
                     test.connected = FALSE) {
  # gamma is the nb of points (not the intensity)
  wind <- spatstat.geom::Window(X)
  enclose.rect <- spatstat.geom::owin(wind$xrange, wind$yrange)

  tol <- 2 / sqrt(gamma) # in order to add points outside the window
  # Alternative to avoid a polygonal windows.
  tess.points <- spatstat.geom::runifrect(
    gamma,
    spatstat.geom::owin(
      xrange = enclose.rect$xrange + c(-tol, tol),
      yrange = enclose.rect$yrange + c(-tol, tol)
    )
  )

  del <- spatstat.geom::dirichlet(tess.points) # associated tessellation
  tmp <- spatstat.geom::intersect.tess(del, wind) # intersected with the windows
  tmp0 <- tmp
  if (test.connected) {
    tmp <- spatstat.geom::connected(tmp)
  }

  delarea <- spatstat.geom::tile.areas(tmp) # collect the areas

  # mX <- marks(cut(X, tmp)) ## the alternative is very slightly quicker
  mX <- spatstat.geom::tileindex(X$x, X$y, tmp)

  tile_ids <- if (test.connected) levels(tmp$image) else names(tmp$tiles)
  ptintess <- vapply(
    tile_ids,
    FUN = function(i) sum(mX == i, na.rm = TRUE),
    FUN.VALUE = integer(1)
  )
  # Guard against zero-area tiles produced by the intersection
  intensity_values <- ptintess / delarea
  intensity_values[delarea <= 0] <- 0
  return(list(intensityim = spatstat.geom::as.im(tmp, values = intensity_values, dimyx = dimyx),
              intensitytess = tmp0))
}



#' Spatial Intensity tree function with covariates
#'
#' @param X The observed data point pattern.
#' @param vecval A list. The i-th element is the values of 
#' a i-th covariate in \code{listcovariates} at the points of \code{X}.
#' @param areapixel The pixel area used for all covariate.
#' @param dimcov The element \code{dim} of the covariates which are
#' \code{\link[spatstat.geom]{im}}.
#' @param covrangex The element \code{xrange} of the covariates which are
#' \code{\link[spatstat.geom]{im}}.
#' @param covrangey The element \code{yrange} of the covariates which are
#' \code{\link[spatstat.geom]{im}}.
#' @param listcovariates A list with all the covariates used for the tree. The
#' covariates must be given as im object from the package spatstat.
#' @param minpts A positive integer.
#' The minimum number of points required in a cell to attempt a split.
#' Cells with \code{minpts} points or fewer are not split.
#' @param minvol A positive number. The minimum area required in a cell to
#' attempt a split. Cells with area \code{minvol} or smaller are not split.
#' The default \code{-1} disables this criterion.
#' @param mtry Controls how many covariates are considered at each split.
#' If \code{randmtry = TRUE}, a probability in \eqn{(0, 1)} that each covariate
#' is independently selected. If \code{randmtry = FALSE}, a positive integer
#' giving the number of covariates randomly chosen at each split.
#' @param randmtry Logical. If \code{TRUE}, \code{mtry} is interpreted as a
#' probability (see above). If \code{FALSE}, \code{mtry} is interpreted as a
#' count of covariates.
#' @param score A score to choose among "lcv", "lcv2", "ent", "ise", "isecv".
#' @param threshold A positive number. The minimum area required for **each
#' child cell** of a split for the split to be considered valid. Splits
#' producing a child smaller than \code{threshold} are rejected.
#' @param inforest Logical. Indicates if the function is run in a forest or not.
#' @param valpts Optionally, the values of each covariate at the points of
#'   \code{X}, as a list with one numeric vector per element of
#'   \code{listcovariates} (i.e. \code{lapply(listcovariates, function(i) i[X])}).
#'   If \code{NULL} (default), they are computed from \code{listcovariates}
#'   and \code{X}. \code{\link{tesscovforest}} passes them precomputed so that
#'   they are extracted from the covariate images only once per forest instead
#'   of once per tree.
#'
#' @details
#' The function generates a spatial intensity 
#' tree from a point pattern \code{X} using a tessellation 
#' build from covariates. The covariates need to be 
#' input in a vectorised form in \code{vecval}. 
#' 
#' The tessellation is built iteratively, starting from
#' the full window of \code{X} as the first cell. A cell is no longer split
#' when it contains \code{minpts} points or fewer, or when its area is smaller
#' than \code{minvol}. Additionally, a split is
#' only accepted if both child cells have area strictly greater than
#' \code{threshold}.
#'
#' At each step, we look to split the cell
#' according to the sub and sup level sets of
#' the vectorised covariate in \code{vecval}.
#' We choose among them the split that
#' gives the maximal score, given by \code{score}.
#' Moreover, at each step, only a random subset of
#' covariates is used, controlled by \code{mtry} and \code{randmtry}.
#' 
#' The arguments \code{dimcov}, \code{covrangex} and \code{covrangey}, 
#' are passed to \code{\link[spatstat.geom]{im}} to return 
#' a pixel image of the spatial intensity tree. 
#' 
#' The function output an object of class  \code{sptree} which 
#' contains the point pattern \code{X}. 
#' This is useful for information purposes. 
#' However, if the function is run 
#' as part of an intensity tessellation forest, 
#' it uses a lot of memory to create many copies of \code{X}. 
#' To avoid this, set \code{inforest = TRUE}.
#'
#' @return An object of class \code{sptree} (see \code{\link{sptree.object}}):
#'   a list with components \code{tree} (the list of the nodes of the tree),
#'   \code{X}, \code{namecov}, \code{listcov} (only when \code{inforest = FALSE})
#'   and \code{im}, the pixel image of the estimated intensity.
#' @export
#'
#' @examples
#' vecval0 <- lapply(beisoilres, FUN = function(i) {
#'   c(spatstat.geom::as.matrix.im(i))
#' })
#' mytree <- tesscovtree(
#'   X = spatstat.data::bei,
#'   vecval = vecval0,
#'   areapixel = beisoilres[[1]]$xstep * beisoilres[[1]]$ystep,
#'   dimcov = beisoilres[[1]]$dim,
#'   covrangex = beisoilres[[1]]$xrange,
#'   covrangey = beisoilres[[1]]$yrange,
#'   listcovariates = beisoilres,
#'   mtry = 1,
#'   minpts = 500,
#'   minvol = 20
#' )
#' plot(mytree)
tesscovtree <- function(X,
                        vecval,
                        areapixel,
                        dimcov,
                        covrangex,
                        covrangey,
                        listcovariates,
                        minpts = 500,
                        minvol = -1,
                        mtry = 1,
                        randmtry = FALSE,
                        score = "lcv",
                        threshold = spatstat.geom::area(X) / 1e4,
                        inforest = FALSE,
                        valpts = NULL) {
  if (is.null(valpts)) {
    valpts <- lapply(listcovariates,
      FUN = function(i) {
        i[X]
      }
    )
  }

  # Sparse cell representation: for each covariate, the indices of the pixels
  # (resp. points of X) where the cell is live, i.e. where the covariate is
  # not NA. The full vectors vecval / valpts are kept read-only and shared
  # by all the nodes of the tree.
  pix <- lapply(vecval, FUN = function(v) which(!is.na(v)))
  pts <- lapply(valpts, FUN = function(v) which(!is.na(v)))

  root <- new_node(
    nodeID = 1,
    nodeCov = pix,
    nodeValpts = pts,
    nX = spatstat.geom::npoints(X),
    areaX = spatstat.geom::area(X$window),
    intensity_pred = spatstat.geom::npoints(X) / spatstat.geom::area(X$window)
  )

  # Check if there is something to do on the initial point pattern.
  if (spatstat.geom::area.owin(X$window) <= threshold |
    spatstat.geom::npoints(X) <= minpts) {
    root$status <- 0
    # Strip the cell index lists and branch on inforest exactly like the
    # growth path below, so an early-stopped tree has the same structure
    # (and field types) as a grown one.
    root$nodeCov <- NULL
    root$nodeValpts <- NULL
    if (inforest) {
      output <- list(
        tree = list(root),
        X = NULL,
        namecov = names(listcovariates),
        im = spatstat.geom::as.im(root$intensity_pred, W = X$window)
      )
    } else {
      output <- list(
        tree = list(root),
        X = X,
        namecov = names(listcovariates),
        listcov = listcovariates,
        im = spatstat.geom::as.im(root$intensity_pred, W = X$window)
      )
    }
    class(output) <- "sptree"
    return(output)
  }

  # Preallocated node storage. Nodes are appended in growth order and
  # processed through a FIFO queue of node IDs, which visits the nodes in the
  # same order as repeatedly scanning the whole node list (breadth-first).
  cap <- 16L
  nodes <- vector("list", cap)
  nodes[[1L]] <- root
  n_nodes <- 1L
  todo <- integer(cap) # preallocated FIFO buffer of node IDs to process
  todo[1L] <- 1L
  tlen <- 1L
  head <- 1L

  while (head <= tlen) {
    i <- todo[head]
    head <- head + 1L
    node <- nodes[[i]]

    ## Select randomly covariates
    usedcov <- rand_covar(
      listcovariates = listcovariates,
      mtry = mtry,
      randmtry = randmtry
    )

    if (node$nX <= minpts) {
      res.split <- "Not enough points to attempt to split"
    }
    else if (node$areaX <= minvol) {
      res.split <- "Cells too small to attempt to split"
    }
    else {
      # Split the cell, if the split is valid under the chosen parameters
      res.split <- splitcell_core(
        vecval = vecval,
        valpts = valpts,
        pix = node$nodeCov,
        pts = node$nodeValpts,
        usecovariates = usedcov,
        areapixel = areapixel,
        score = score,
        threshold = threshold
      )
    }

    if (is.character(res.split)) {
      node$status <- 0
      node$already_split <- TRUE
      node$whystop <- res.split
      node$scrsplit <- NA
    } else {
      if (n_nodes + 2L > cap) {
        cap <- 2L * cap
        length(nodes) <- cap
        length(todo) <- cap
      }

      # Define the children
      areasub <- areapixel * length(res.split$pixsub[[res.split$split_var]])
      areasup <- areapixel * length(res.split$pixsup[[res.split$split_var]])

      childleft <- new_node(
        nodeID = n_nodes + 1L,
        nodeCov = res.split$pixsub,
        nodeValpts = res.split$ptssub,
        nX = res.split$nsub,
        areaX = areasub,
        intensity_pred = res.split$nsub / areasub
      )

      childright <- new_node(
        nodeID = n_nodes + 2L,
        nodeCov = res.split$pixsup,
        nodeValpts = res.split$ptsup,
        nX = res.split$nsup,
        areaX = areasup,
        intensity_pred = res.split$nsup / areasup
      )

      # Update the parent
      node$left_daughter <- n_nodes + 1L
      node$right_daughter <- n_nodes + 2L
      node$split_var <- res.split$split_var
      node$split_val <- res.split$split_val
      node$already_split <- TRUE
      node$scrsplit <- res.split$scrsplit
      node$scrdcr <- res.split$scrdcr

      # Append the children
      nodes[[n_nodes + 1L]] <- childleft
      nodes[[n_nodes + 2L]] <- childright
      n_nodes <- n_nodes + 2L
      tlen <- tlen + 2L
      todo[tlen - 1L] <- n_nodes - 1L
      todo[tlen] <- n_nodes
    }
    nodes[[i]] <- node
  }

  intensity_tree <- nodes[seq_len(n_nodes)]

  idterm <- sapply(intensity_tree, FUN = function(i) {
    i$status
  })

  # Accumulate the intensity of the terminal cells into a single pixel vector
  # (terminal cells are disjoint), then build one im object. This avoids
  # allocating one full image per terminal node and summing them afterwards.
  imgvec <- numeric(length(vecval[[1]]))
  for (node in intensity_tree[idterm == 0]) {
    imgvec[node$nodeCov[[1]]] <- node$intensity_pred
  }
  img <- spatstat.geom::im(
    matrix(imgvec,
      nrow = dimcov[1],
      ncol = dimcov[2], byrow = FALSE
    ),
    xrange = covrangex,
    yrange = covrangey
  )

  for (i in seq_along(intensity_tree)) {
    intensity_tree[[i]]$nodeCov <- NULL
    intensity_tree[[i]]$nodeValpts <- NULL
  }

  if (inforest) {
    output <- list(
      tree = intensity_tree,
      X = NULL,
      namecov = names(listcovariates),
      im = spatstat.geom::as.im(img, W = X$window)
    )
  } else {
    output <- list(
      tree = intensity_tree,
      X = X,
      namecov = names(listcovariates),
      listcov = listcovariates,
      im = spatstat.geom::as.im(img, W = X$window)
    )
  }

  class(output) <- "sptree" # For when I will define class

  return(output)
}

#' Constructor for one node of an \code{sptree}
#'
#' Builds the list with the 15 fields every node of a covariate tree carries.
#' The varying fields are arguments; the rest get their fresh-node defaults
#' (unsplit, status 1, no scores yet). Centralising this keeps the three call
#' sites in \code{\link{tesscovtree}} (root and two children) from drifting
#' apart if a field is added or renamed.
#'
#' @param nodeID Integer. Position of the node in the tree list.
#' @param nodeCov List of covariate level-set images for the cell, one element
#'   per covariate.
#' @param nodeValpts List of covariate values at the points of the cell, one
#'   element per covariate.
#' @param nX Integer. Number of points of \code{X} in the cell.
#' @param areaX Number. Area of the cell.
#' @param intensity_pred Number. Predicted intensity in the cell,
#'   \code{nX / areaX}.
#'
#' @return A list with fields \code{nodeID}, \code{nodeCov}, \code{nodeValpts},
#'   \code{left_daughter}, \code{right_daughter}, \code{nX}, \code{areaX},
#'   \code{split_var}, \code{split_val}, \code{status}, \code{intensity_pred},
#'   \code{already_split}, \code{whystop}, \code{scrsplit}, \code{scrdcr}.
#' @keywords internal
new_node <- function(nodeID,
                     nodeCov,
                     nodeValpts,
                     nX,
                     areaX,
                     intensity_pred) {
  list(
    nodeID = nodeID,
    nodeCov = nodeCov,
    nodeValpts = nodeValpts,
    left_daughter = NA,
    right_daughter = NA,
    nX = nX,
    areaX = areaX,
    split_var = NA,
    split_val = NA,
    status = 1,
    intensity_pred = intensity_pred,
    already_split = FALSE,
    whystop = NULL,
    scrsplit = NA,
    scrdcr = NA
  )
}

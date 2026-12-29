#' Random intensity tessellation forest without covariates
#'
#' Estimate the intensity of a spatial point process by a random forest of
#' spatial intensity trees, each built from an independent random Voronoi
#' tessellation.
#'
#' @inheritParams tesstree
#' @param Ntree A positive integer. The number of trees in the forest.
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
#'
#' @details
#' The function grows \code{Ntree} independent spatial intensity trees with
#' \code{\link{tesstree}} and averages their intensity images.
#'
#' Each tree is built from a Voronoi tessellation generated from
#' \code{gamma} random points sampled in the window of \code{X} (see
#' \code{\link{tesstree}} for details on the tessellation construction). The
#' intensity estimate of a tree at a pixel is the number of points of
#' \code{X} falling in the tile containing that pixel, divided by the area of
#' the tile. If \code{gamma = NULL}, a default value is chosen by
#' \code{\link{gamma_choice}}.
#'
#' The forest estimate stored in \code{imforest} is the pixel-wise average of
#' the intensity images of all trees. The arguments \code{X}, \code{gamma},
#' \code{dimyx}, and \code{test.connected} are passed to
#' \code{\link{tesstree}}.
#'
#' @return An object of class \code{\link{spforest}} (see
#'   \code{\link{spforest.object}}). Its \code{imforest} component is a pixel
#'   image of class \code{\link[spatstat.geom]{im.object}} giving the estimated
#'   intensity on the window of \code{X}.
#' @export
#'
#' @seealso \code{\link{spforest}}, \code{\link{tesscovforest}},
#'   \code{\link{tesstree}}, \code{\link{gamma_choice}}
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE)
#' Z <- tessforest(
#'   X = spatstat.data::bei,
#'   gamma = 100,
#'   dimyx = c(101, 201),
#'   test.connected = FALSE,
#'   Ntree = 5,
#'   parallel = FALSE
#' )
#' plot(Z)
tessforest <- function(X,
                       Ntree = 1,
                       gamma = 100,
                       dimyx = c(50, 50),
                       test.connected = FALSE,
                       verbose = FALSE,
                       parallel = TRUE) {
  if (is.null(gamma)) {
    gamma <- gamma_choice(X)
  }

  listtree <- run_forest_trees(
    x = seq_len(Ntree),
    tree_fun = function(i) {
      tesstree(
        X = X,
        gamma = gamma,
        dimyx = dimyx,
        test.connected = test.connected
      )
    },
    parallel = parallel,
    verbose = verbose
  )

  listim <- lapply(listtree, FUN = function(i) i$intensityim)
  listtess <- lapply(listtree, FUN = function(i) i$intensitytess)


  output <- list(
    imforest = Reduce("+", listim) / length(listim),
    trees = NULL,
    ntrees = length(listim),
    pt_intree = replicate(length(listim), seq_len(X$n), simplify = FALSE),
    X = X,
    listcov = NULL,
    p = 0,
    mtry = NULL,
    tesselations = listtess
  )
  class(output) <- "spforest"

  return(output)
}


#' Random intensity forest with covariates
#'
#' Estimate the intensity of a spatial point process by a random forest of
#' covariate-based spatial intensity trees.
#'
#' @param X A spatial point process as a \code{\link[spatstat.geom]{ppp}}
#'   object.
#' @param listcovariates A list of covariates as \code{\link[spatstat.geom]{im}}
#'   objects. Factor-valued images are converted to numeric ones internally with
#'   \code{\link{imfcttoreal}} when called from \code{\link{spforest}}.
#' @param Ntree A positive integer. The number of trees in the forest.
#' @param minpts A positive integer. The minimum number of points in a cell
#'   below which the cell is no longer split.
#' @param minvol A positive number. The minimum cell area below which the cell
#'   is no longer split. The default \code{-1} disables this criterion.
#' @param mtry Controls how many covariates are considered at each split:
#'   a number in \eqn{(0,1]} if \code{randmtry = TRUE}, otherwise an integer
#'   count of randomly chosen covariates.
#' @param randmtry Logical. If \code{TRUE}, \code{mtry} must be in (0, 1] and
#'   represents the probability to use each covariate at each split. If
#'   \code{FALSE}, \code{mtry} covariates are randomly chosen at each split.
#' @param p A number in \eqn{[0,1)} controlling the sampling of points used to
#'   grow each tree. \code{p = 0} (default) draws a bootstrap sample of the same
#'   size as \code{X} with replacement; \code{p > 0} keeps each point of
#'   \code{X} independently with probability \code{p} (thinning).
#' @param score A score to choose among \code{"lcv"}, \code{"lcv2"},
#'   \code{"ent"}, \code{"ise"}, \code{"isecv"}. See Details.
#' @param threshold A positive number. The minimum cell area required to attempt
#'   a split. By default, the smallest pixel area in \code{listcovariates}
#'   (see \code{\link{smallest_pixelarea}}).
#' @param verbose If \code{TRUE}, display a progress bar.
#' @param parallel Controls parallelism and random-seed handling for generating trees.
#'   If \code{FALSE}, trees are fitted sequentially with \code{\link[base]{lapply}},
#'   regardless of any \code{\link[future]{plan}} that may be active.
#'   Any other value enables parallel tree generation via
#'   \code{\link[future.apply]{future_lapply}} and is passed directly as its
#'   \code{future.seed} argument. In parallel, the trees are grouped into
#'   about twice the number of workers chunks, so that the data shared with
#'   the workers (covariate pixel values, point values) is exported once per
#'   chunk instead of once per tree.
#'   When \code{parallel != FALSE}, a parallel backend \strong{must} have been
#'   registered beforehand with \code{\link[future]{plan}} (e.g.
#'   \code{future::plan("multisession", workers = N)}), otherwise the function
#'   returns an error.
#'   See \code{\link[future.apply]{future_lapply}} and the
#'   \href{https://future.futureverse.org/index.html}{future package documentation}
#'   for details on supported backends and seed formats.
#' @param cpp Logical. If \code{TRUE}, each tree is grown by the C++
#'   implementation (compiled from \code{src/}) instead of the R code; with
#'   the same RNG stream the results are identical. If \code{FALSE} (default),
#'   the R implementation is used.
#'
#' @details
#' The function grows \code{Ntree} covariate-based intensity trees with
#' \code{\link{tesscovtree}} and averages their intensity images.
#'
#' For each tree, the points of \code{X} are first sampled: bootstrapped
#' (sampled with replacement, same size as \code{X}) if \code{p = 0}, or
#' thinned (each point kept independently with probability \code{p}) if
#' \code{p > 0}. A covariate-based intensity tree is then fitted on the
#' sampled points via \code{\link{tesscovtree}}. When \code{p > 0}, the
#' forest intensity image is additionally divided by \code{p} to correct for
#' the thinning.
#'
#' Two stopping criteria control when a cell is no longer split: when it
#' contains fewer than \code{minpts} points, or when its area falls below
#' \code{minvol} (if enabled). Additionally, no split is attempted on a cell
#' whose area is below \code{threshold}. In principle these criteria can be used
#' jointly, but empirically it is more convenient to rely on \code{minpts}
#' alone; by default \code{threshold} is set to the smallest pixel area in
#' \code{listcovariates}, and it does not make sense to set it smaller than
#' that.
#'
#' To increase diversity between trees, only a random subset of covariates is
#' considered at each split, controlled by \code{mtry} and \code{randmtry}.
#'
#' Let \eqn{n_1} and \eqn{n_2} be the number of points in the two child regions
#' \eqn{W_1}, \eqn{W_2} of a split, and let \eqn{|W|} denote the area of a
#' region \eqn{W}. The available split scores are:
#' \itemize{
#' \item \code{"lcv"}, \eqn{n_1 \log((n_1-1)/|W_1|)\mathbf{1}_{n_1>1} +
#' n_2\log((n_2-1)/|W_2|) \mathbf{1}_{n_2>1}}
#' \item \code{"lcv2"}, the same as \code{"lcv"}, except that each child with
#' \eqn{n_i \le 1} contributes \eqn{-\infty} instead of \eqn{0}.
#' \item \code{"ent"}, \eqn{n_1\log(n_1/|W_1|)\mathbf{1}_{n_1\ge1} +
#' n_2\log(n_2/|W_2|) \mathbf{1}_{n_2\ge1}}
#' \item \code{"ise"}, \eqn{-\frac{n_1^2}{|W_1|} - \frac{n_2^2}{|W_2|}}
#' \item \code{"isecv"}, \eqn{-\frac{n_1^2-2n_1}{|W_1|} -
#' \frac{n_2^2-2n_2}{|W_2|}}
#' }
#' Empirically, no score has been found to consistently outperform the others
#' in terms of integrated squared error.
#'
#' @return An object of class \code{\link{spforest}} (see
#'   \code{\link{spforest.object}}). Its \code{imforest} component is a pixel
#'   image of class \code{\link[spatstat.geom]{im.object}} giving the estimated
#'   intensity on the window of \code{X}.
#' @export
#'
#' @seealso \code{\link{spforest}}, \code{\link{tessforest}},
#'   \code{\link{tesscovtree}}, \code{\link{spforest.object}}
#'
#' @references Biscio, C. and Lavancier, F. (2025). Nonparametric intensity
#'   estimation of spatial point processes by random forests.
#'   arXiv:2511.09307. \url{https://arxiv.org/abs/2511.09307}
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE)
#' forest <- tesscovforest(
#'   X = spatstat.data::bei,
#'   listcovariates = spatstat.data::bei.extra,
#'   Ntree = 3,
#'   minpts = 100,
#'   mtry = 2,
#'   p = 0,
#'   parallel = FALSE
#' )
#' plot(forest)
tesscovforest <- function(X,
                          listcovariates = NULL,
                          Ntree = 10,
                          minpts = spatstat.geom::npoints(X) / 10,
                          minvol = -1,
                          mtry = max(1L, min(2L, length(listcovariates))),
                          randmtry = FALSE,
                          p = 0,
                          score = "lcv",
                          threshold = smallest_pixelarea(listcovariates),
                          verbose = FALSE,
                          parallel = TRUE,
                          cpp = FALSE) {
  if (!is.list(listcovariates) || length(listcovariates) == 0L ||
    !all(vapply(listcovariates, spatstat.geom::is.im, logical(1)))) {
    stop("listcovariates must be a non-empty list of im objects.")
  }
  check_mtry(mtry, length(listcovariates), randmtry)

  if (!do.call(spatstat.geom::compatible.im, unname(listcovariates))) {
    listcovariates <- do.call(
      spatstat.geom::harmonise.im,
      listcovariates
    )
    warning("The im objects in listcovariates have been
    harmonised with the function harmonise.im.")
  }

  # Used in all trees
  areapixel <- listcovariates[[1]]$xstep * listcovariates[[1]]$ystep
  vecval <- lapply(listcovariates, FUN = function(i) {
    if (!spatstat.geom::is.im(i)) {
      stop("Elements of listcovar must be an im object")
    }
    c(as.matrix.im(i))
  })
  dimcov <- listcovariates[[1]]$dim
  covrangex <- listcovariates[[1]]$xrange
  covrangey <- listcovariates[[1]]$yrange
  # Covariate values at the points of X, extracted from the covariate images
  # once per forest; each tree only indexes them (cheap) instead of
  # re-extracting them with im[Xintree].
  valpts_all <- lapply(listcovariates, FUN = function(i) i[X, drop = FALSE])
  # In the forest path, tesscovtree only needs the number and the names of
  # the covariates (for rand_covar and namecov); the pixel values travel in
  # vecval and the point values in valpts_all. Passing this stub instead of
  # the full im objects keeps the data exported to parallel workers small.
  listcov_stub <- setNames(vector("list", length(listcovariates)),
    names(listcovariates)
  )

  # Precomputed inputs for the C++ tree growth, only when cpp = TRUE: the
  # two cbind copies double the covariate data in memory and are exported to
  # the workers in parallel runs, so they must not exist on the R path.
  if (cpp) {
    vecmat <- do.call(cbind, vecval)   # npix x ncov
    valmat <- do.call(cbind, valpts_all) # npoints(X) x ncov
  }
  area_window <- spatstat.geom::area(X$window)
  score_id <- match(score, c("lcv", "lcv2", "ent", "ise", "isecv"))
  if (is.na(score_id)) {
    stop('score must be one of "lcv", "lcv2", "ent", "ise", "isecv"')
  }
  # R callback giving the 0/1 used-covariate vector at each node; it uses
  # R's RNG, so the cpp = TRUE path consumes the same random stream (in the
  # same order) as the R path. This inlines rand_covar() with the exact same
  # draws and the same validation, but without the per-call overhead of
  # building c(rep(1, mtry), rep(0, ...)) and dispatching sample():
  # sample(v) with length(v) = n is v[sample.int(n)], and v = c(rep(1, mtry),
  # rep(0, n - mtry)) gives v[p] == as.numeric(p <= mtry).
  rand_covar_fun <- function() {
    nbcov <- length(listcov_stub)
    check_mtry(mtry, nbcov, randmtry)
    if (randmtry) {
      usedcov <- stats::rbinom(n = nbcov, size = 1, prob = mtry)
      while (sum(usedcov) == 0) {
        usedcov <- stats::rbinom(n = nbcov, size = 1, prob = mtry)
      }
      return(usedcov)
    }
    as.numeric(sample.int(nbcov) <= mtry)
  }

  plantingtree <- function(i) {
    if (p == 0) { # bootstrap case, with replacement
      ptintree <- sample.int(n = X$n, size = X$n, replace = TRUE)
    } else {
      ptintree <- stats::rbinom(n = X$n, size = 1, prob = p)
      safety <- 1
      while (sum(ptintree) == 0 & safety <= 1e3) {
        ptintree <- stats::rbinom(n = X$n, size = 1, prob = p)
        safety <- safety + 1
      }
      if (safety > 1e3) {
        stop("Check your parameters, there is no point sampled in the trees")
      }
    }

    if (!cpp) {
      # The R tree growth needs the thinned pattern and the covariate values
      # at its points; the cpp path only needs row indices into valmat.
      Xintree <- if (p == 0) X[ptintree] else X[ptintree == 1]
      valpts <- lapply(valpts_all, FUN = function(v) v[if (p == 0) ptintree else which(ptintree == 1)])
    }

    if (cpp) {
      # tesscovtree_cpp expects 1-based row indices into valmat: the
      # bootstrap sample itself, or the positions kept by the thinning mask
      ptidx <- if (p == 0) ptintree else which(ptintree == 1)
      res <- tesscovtree_cpp(
        vecmat = vecmat,
        valmat = valmat,
        ptintree = ptidx,
        area_window = area_window,
        areapixel = areapixel,
        minpts = minpts,
        minvol = minvol,
        score_id = score_id,
        threshold = threshold,
        rand_covar = rand_covar_fun
      )
      if (res$early) {
        root <- new_node(
          nodeID = 1,
          nodeCov = lapply(vecval, function(v) which(!is.na(v))),
          nodeValpts = lapply(valpts_all, function(v) which(!is.na(v[ptidx]))),
          nX = length(ptidx),
          areaX = area_window,
          intensity_pred = res$const
        )
        root$status <- 0
        tree <- list(
          tree = list(root),
          X = if (p == 0) X[ptintree] else X[ptintree == 1],
          namecov = names(listcovariates),
          im = spatstat.geom::as.im(res$const, W = X$window)
        )
      } else {
        img <- im(
          matrix(res$im, nrow = dimcov[1], ncol = dimcov[2], byrow = FALSE),
          xrange = covrangex,
          yrange = covrangey
        )
        tree <- list(
          tree = res$nodes,
          X = NULL,
          namecov = names(listcovariates),
          im = spatstat.geom::as.im(img, W = X$window)
        )
      }
      class(tree) <- "sptree"
    } else {
      tree <- tesscovtree(
        X = Xintree,
        vecval = vecval,
        areapixel = areapixel,
        dimcov = dimcov,
        covrangex = covrangex,
        covrangey = covrangey,
        listcovariates = listcov_stub,
        minpts = minpts,
        minvol = minvol,
        mtry = mtry,
        randmtry = randmtry,
        score = score,
        threshold = threshold,
        inforest = TRUE,
        valpts = valpts
      )
    }

    return(list(
      sptree = tree,
      pt_intree = ptintree
    ))
  }


  # In parallel, export the closure's globals once per chunk (about twice
  # the number of workers) instead of once per tree.
  nchunks <- if (isFALSE(parallel)) {
    1L
  } else {
    max(1L, min(Ntree, 2L * future::nbrOfWorkers()))
  }

  treeinforest <- run_forest_trees(
    x = seq_len(Ntree),
    tree_fun = plantingtree,
    parallel = parallel,
    verbose = verbose,
    nchunks = nchunks
  )

  # Computation of the image: sum the raw pixel matrices of the trees (they
  # all share the same grid) and rebuild a single im object from the first
  # tree, avoiding one im addition (with its window checks) per tree.
  list_im <- lapply(treeinforest, FUN = function(i) {
    i$sptree$im
  })
  imforest <- list_im[[1L]]
  imforest$v <- Reduce("+", lapply(list_im, FUN = function(m) m$v)) / length(treeinforest)
  if (p != 0) {
    imforest$v <- imforest$v / p
  }

  output <- list(
    imforest = imforest,
    trees = lapply(treeinforest,
      FUN = function(i) {
        i$sptree
      }
    ),
    ntrees = length(list_im),
    pt_intree = lapply(treeinforest,
      FUN = function(i) {
        i$pt_intree
      }
    ),
    X = X,
    listcov = listcovariates,
    p = p,
    mtry = mtry
  )

  class(output) <- "spforest"

  return(output)
}

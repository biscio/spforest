#' Splitting cell
#'
#' @param X The observed data point pattern.
#' @param valpts A list. Values of each covariates at the points of \code{X}.
#' @param vecval A list. Values of the covariates at each pixel.
#' @param usecovariates  Vector of 0 and 1 values indicating which covariates
#' to choose
#' @param areapixel The pixel area used in each covariates.
#' @param score A score to choose among "lcv", "lcv2", "ent", "ise", "isecv".
#' @param threshold Minimum threshold to allow to split cell.
#'
#' @return A list with components \code{split_var} (index of the covariate
#'   used for the split), \code{split_val} (the split value),
#'   \code{valptssub}/\code{valptssup} (covariate values at the points of the
#'   two children), \code{sublevels}/\code{suplevels} (covariate pixel values
#'   of the two children, \code{NA} outside each child), \code{nsub}/\code{nsup}
#'   (number of points in the two children), \code{whystop} (\code{NULL} when
#'   the cell was split) and \code{scrsplit}/\code{scrdcr} (the split score and
#'   its decrease with respect to the parent cell); or a character string
#'   explaining why the cell cannot be split.
#' @export
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE)
#' listcovariates <- spforest::beisoilres
#' X <- spatstat.data::bei
#' valpts <- lapply(listcovariates,
#'   FUN = function(i) {
#'     i[X, drop = FALSE]
#'   }
#' )
#' vecval <- lapply(spforest::beisoilres, FUN = function(i) {
#'   if (!spatstat.geom::is.im(i)) {
#'     stop("Elements of listcovar must be an im object")
#'   }
#'   c(spatstat.geom::as.matrix.im(i))
#' })
#' usecovariates <- c(rep(1, 5), rep(0, 5), rep(1, 5))
#' areapixel <- listcovariates[[1]]$xstep * listcovariates[[1]]$ystep
#' score <- "lcv"
#' A <- splitcell(
#'   X = X,
#'   valpts = valpts,
#'   vecval = vecval,
#'   usecovariates = usecovariates,
#'   areapixel = areapixel,
#'   threshold = 100
#' )
splitcell <- function(X,
                      valpts,
                      vecval,
                      usecovariates,
                      areapixel,
                      score = "lcv",
                      threshold = spatstat.geom::area(X) / 1e4) {
  # Work on the sparse representation of the cell: for each covariate, the
  # indices of the pixels (resp. points) where the cell is live (non-NA).
  pix <- lapply(vecval, FUN = function(v) which(!is.na(v)))
  pts <- lapply(valpts, FUN = function(v) which(!is.na(v)))

  res <- splitcell_core(
    vecval = vecval,
    valpts = valpts,
    pix = pix,
    pts = pts,
    usecovariates = usecovariates,
    areapixel = areapixel,
    score = score,
    threshold = threshold
  )

  if (is.character(res)) {
    return(res)
  }

  # Rebuild the full NA-padded level-set vectors of the children
  splitsub <- (vecval[[res$split_var]] < res$split_val)
  subvalpts <- (valpts[[res$split_var]] < res$split_val)
  nsub <- sum(subvalpts, na.rm = TRUE)
  nsup <- sum(!subvalpts, na.rm = TRUE)

  idx_sub <- which(subvalpts)
  valptssub <- lapply(valpts, function(j) {
    j[-idx_sub] <- NA
    j
  })
  valptssup <- lapply(valpts, function(j) {
    j[idx_sub] <- NA
    j
  })
  idx_not_sub <- which(!splitsub | is.na(splitsub))
  idx_not_sup <- which(splitsub | is.na(!splitsub))

  sublevels <- lapply(vecval, function(j) { j[idx_not_sub] <- NA_real_; j })
  suplevels <- lapply(vecval, function(j) { j[idx_not_sup] <- NA_real_; j })

  list(
    split_var = res$split_var,
    split_val = res$split_val,
    valptssub = valptssub,
    valptssup = valptssup,
    sublevels = sublevels,
    nsub = nsub,
    suplevels = suplevels,
    nsup = nsup,
    whystop = NULL,
    scrsplit = res$scrsplit,
    scrdcr = res$scrdcr
  )
}


#' Core of \code{\link{splitcell}} on a sparse cell representation
#'
#' Same computation as \code{\link{splitcell}}, but the cell is described by
#' index vectors instead of full NA-padded vectors: \code{pix[[j]]} (resp.
#' \code{pts[[j]]}) are the indices of the pixels (resp. points) where the
#' j-th covariate is non-NA in the cell, i.e. where the cell is live.
#' \code{vecval} and \code{valpts} are the full vectors, only read, never
#' copied. This avoids copying \code{ncov * npix} values at every split.
#'
#' @param vecval A list of full covariate pixel vectors (read-only here).
#' @param valpts A list of covariate values at the points of \code{X} (read-only).
#' @param pix A list of integer vectors, one per covariate: live pixel indices.
#' @param pts A list of integer vectors, one per covariate: live point indices.
#' @param usecovariates Vector of 0 and 1 indicating which covariates to use.
#' @param areapixel The pixel area used in each covariate.
#' @param score A score to choose among "lcv", "lcv2", "ent", "ise", "isecv".
#' @param threshold Minimum threshold to allow to split cell.
#'
#' @return Either a character string (why the cell cannot be split), or a list
#'   with \code{split_var}, \code{split_val}, \code{pixsub}/\code{pixsup},
#'   \code{ptssub}/\code{ptsup} (live index sets of the children),
#'   \code{nsub}, \code{nsup}, \code{scrsplit}, \code{scrdcr} and
#'   \code{whystop = NULL}.
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE)
#' # Same setup as in the examples of splitcell()
#' listcovariates <- spforest::beisoilres
#' X <- spatstat.data::bei
#' valpts <- lapply(listcovariates, FUN = function(i) i[X, drop = FALSE])
#' vecval <- lapply(listcovariates, FUN = function(i) c(spatstat.geom::as.matrix.im(i)))
#' areapixel <- listcovariates[[1]]$xstep * listcovariates[[1]]$ystep
#'
#' # On the root cell, the live indices are the non-NA entries of each vector
#' pix <- lapply(vecval, FUN = function(v) which(!is.na(v)))
#' pts <- lapply(valpts, FUN = function(v) which(!is.na(v)))
#'
#' usecovariates <- c(rep(1, 5), rep(0, 5), rep(1, 5))
#' core <- spforest:::splitcell_core(
#'   vecval = vecval,
#'   valpts = valpts,
#'   pix = pix,
#'   pts = pts,
#'   usecovariates = usecovariates,
#'   areapixel = areapixel,
#'   score = "lcv",
#'   threshold = 100
#' )
#'
#' # It chooses the same split as the full-vector interface splitcell()
#' full <- splitcell(
#'   X = X,
#'   valpts = valpts,
#'   vecval = vecval,
#'   usecovariates = usecovariates,
#'   areapixel = areapixel,
#'   score = "lcv",
#'   threshold = 100
#' )
#' stopifnot(
#'   identical(core$split_var, full$split_var),
#'   identical(core$split_val, full$split_val),
#'   identical(core$nsub, full$nsub),
#'   identical(core$nsup, full$nsup),
#'   identical(core$scrsplit, full$scrsplit),
#'   identical(core$scrdcr, full$scrdcr)
#' )
#'
#' # and its sparse children are exactly the live indices of the full
#' # NA-padded level-set vectors returned by splitcell()
#' k <- core$split_var
#' stopifnot(identical(core$pixsub[[k]], which(!is.na(full$sublevels[[k]]))))
#' stopifnot(identical(core$pixsup[[k]], which(!is.na(full$suplevels[[k]]))))
#' stopifnot(identical(core$ptssub[[k]], which(!is.na(full$valptssub[[k]]))))
#' stopifnot(identical(core$ptsup[[k]], which(!is.na(full$valptssup[[k]]))))
#' @keywords internal
splitcell_core <- function(vecval,
                           valpts,
                           pix,
                           pts,
                           usecovariates,
                           areapixel,
                           score = "lcv",
                           threshold) {
  used <- which(usecovariates == 1)
  ncov <- length(vecval)

  ### Values of each used covariate over the live pixels/points of the cell,
  ### subsetted once and reused for the median, the counts and the split
  vals_pix <- lapply(used, FUN = function(j) vecval[[j]][pix[[j]]])
  vals_pts <- lapply(used, FUN = function(j) valpts[[j]][pts[[j]]])

  ### Median of each used covariate over the live pixels of the cell
  mediancov <- vapply(vals_pix, FUN = stats::median, FUN.VALUE = numeric(1L))

  ### Pixel counts on each side of the median split, per used covariate
  nsub_pix <- vapply(
    seq_along(used),
    FUN = function(k) sum(vals_pix[[k]] < mediancov[k]),
    FUN.VALUE = numeric(1L)
  )
  npix <- vapply(vals_pix, length, FUN.VALUE = numeric(1L))
  nsup_pix <- npix - nsub_pix
  Wsub_all <- areapixel * nsub_pix
  Wsup_all <- areapixel * nsup_pix

  too_small <- (Wsub_all <= threshold) | (Wsup_all <= threshold)

  ### Point counts per covariate
  n1_all <- vapply(
    seq_along(used),
    FUN = function(k) sum(vals_pts[[k]] < mediancov[k]),
    FUN.VALUE = numeric(1L)
  )
  n2_all <- vapply(
    seq_along(used),
    FUN = function(k) sum(vals_pts[[k]] >= mediancov[k]),
    FUN.VALUE = numeric(1L)
  )

  scr_parent <- score.pp(
    n0 = length(pts[[used[1]]]),
    W0area = areapixel * length(pix[[used[1]]]),
    score = score
  )

  ### Score all covariates at once (score.split / score.pp are already vectorised)
  scr_cov <- score.split(n1_all, n2_all, Wsub_all, Wsup_all, score)
  scr_sub <- score.pp(n1_all, Wsub_all, score)
  scr_sup <- score.pp(n2_all, Wsup_all, score)

  ### Apply threshold mask
  scr_cov[too_small] <- -Inf
  scr_sub[too_small] <- NA
  scr_sup[too_small] <- NA

  ## Go out if all the score are -Inf
  if (all(is.infinite(scr_cov))) {
    return("All split scores are -Inf, cell too small")
  }

  allscr <- rep(NA, ncov)
  allscr[used] <- scr_cov

  # which.max returns the first maximum, the same tie-breaking as
  # sort(scr_cov, index.return = TRUE, decreasing = TRUE)$ix[1]
  id_best_scr <- which.max(scr_cov)

  split_var <- which.max(allscr)
  split_val <- mediancov[id_best_scr]

  ### Live pixels/points on the sub side of the chosen split
  ### (split_var is necessarily one of the used covariates)
  k <- which(used == split_var)
  subpix <- pix[[split_var]][vals_pix[[k]] < split_val]
  subpts <- pts[[split_var]][vals_pts[[k]] < split_val]

  ### Children live index sets, via a logical mask over the full grid (much
  ### faster than a %in% per covariate)
  insub <- logical(length(vecval[[1]]))
  insub[subpix] <- TRUE
  pixsub <- lapply(pix, FUN = function(idx) idx[insub[idx]])
  pixsup <- lapply(pix, FUN = function(idx) idx[!insub[idx]])
  inpt <- logical(length(valpts[[1]]))
  inpt[subpts] <- TRUE
  ptssub <- lapply(pts, FUN = function(idx) idx[inpt[idx]])
  ptsup <- lapply(pts, FUN = function(idx) idx[!inpt[idx]])

  list(
    split_var = split_var,
    split_val = split_val,
    pixsub = pixsub,
    pixsup = pixsup,
    ptssub = ptssub,
    ptsup = ptsup,
    nsub = length(subpts),
    nsup = length(pts[[split_var]]) - length(subpts),
    whystop = NULL,
    scrsplit = max(allscr, na.rm = TRUE),
    scrdcr = scr_sub[id_best_scr] + scr_sup[id_best_scr] - scr_parent
  )
}

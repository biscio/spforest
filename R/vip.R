#' Importance of one covariate
#'
#' @param forest A spforest object
#' @param id_cov The index in the list of covariates used in the argument
#' \code{listcovariates} passed to \code{\link[spforest]{spforest}}.
#' @param viptype An integer in \{1,2,3,4\} selecting the importance measure:
#'   1 = OOB root mean squared error after shuffling the covariate,
#'   2 = same, normalised by the standard deviation of the differences,
#'   3 = sum of the split scores of the nodes splitting on the covariate,
#'   4 (default) = sum of the score decreases of the nodes splitting on the covariate.
#'
#' @return A vector of the importance of the covariate \code{id_cov}
#' in the list of covariates of \code{forest}, for each tree.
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
#' importance(forest, id_cov = 1)
importance <- function(forest, id_cov, viptype = 4) {
  if (!viptype %in% c(1, 2, 3, 4)) {
    stop("viptype must be one of 1, 2, 3, 4.")
  }
  # listZ <- forest$listcovsp
  X <- forest$X # this is always the root
  Z <- forest$listcov[[id_cov]] # list of cov

  vip_tree <- NULL

  for (i in seq_along(forest$trees)) {
    if (viptype == 3) {
      # Impurity like the randomForest R package - page 6 of the help

      splitvar <- lapply(forest$trees[[i]]$tree, FUN = function(j) {
        j$split_var
      }) |> unlist()

      splitscr <- lapply(forest$trees[[i]]$tree, FUN = function(j) {
        j$scrsplit
      }) |> unlist()

      vip_tree[[i]] <- sum(splitscr[splitvar == id_cov], na.rm = TRUE)
    }

    if (viptype == 4) {
      # Impurity like the randomForest R package - page 6 of the help
      # Look at the decrease of the scores between parent and children

      splitvar <- lapply(forest$trees[[i]]$tree, FUN = function(j) {
        j$split_var
      }) |> unlist()

      splitdcr <- lapply(forest$trees[[i]]$tree, FUN = function(j) {
        j$scrdcr
      }) |> unlist()

      vip_tree[[i]] <- sum(splitdcr[splitvar == id_cov], na.rm = TRUE)
    }

    if (viptype %in% c(3, 4)) {
      next
    }

    OOBpts <- oob_points(forest, i)
    if (length(OOBpts) == 0) {
      vip_tree[[i]] <- NA_real_
      warning(sprintf("Tree %d has no out-of-bag points; its importance is NA.", i))
      next
    }
    Xout <- X[OOBpts]

    # Shuffle the chosen covariate value
    dimmat <- Z$dim
    Z$v <- matrix(Z$v[sample.int(length(Z$v))],
      ncol = dimmat[2]
    )

    listZ_shuf <- forest$listcov
    listZ_shuf[[id_cov]] <- Z

    # Shuffle the tree
    treepert <- forest$trees[[i]]
    treepert$listcov <- listZ_shuf

    ### OOB prediction for shuffled covariate
    pts_pred_OOB_pert <- predicttree(
      object = treepert,
      newdata = Xout
    )

    ### OOB prediction
    # tree when in a forest do not have listcov. I add it
    forest$trees[[i]]$listcov <- forest$listcov
    pts_pred_OOB <- predict.sptree(
      object = forest$trees[[i]],
      newdata = Xout
    )

    differr <- pts_pred_OOB_pert - pts_pred_OOB

    if (viptype == 1) {
      # OOB mean square error of the tree
      vip_tree[[i]] <- sqrt(mean(differr^2, na.rm = TRUE))
    }

    if (viptype == 2) {
      # like the randomForest R package - page 6 of the help
      errsd <- sd(differr,
        na.rm = TRUE
      )
      vip_tree[[i]] <- ifelse(errsd == 0,
        mean(abs(differr), na.rm = TRUE),
        mean(abs(differr), na.rm = TRUE) / errsd
      )
    }
  }

  # Return the error of all the trees
  return(unlist(vip_tree))
}


#' Importance of all the covariates
#'
#' @param forest A spforest object
#' @param viptype An integer in \{1,2,3,4\} selecting the importance measure,
#'   passed to \code{\link[spforest]{importance}}.
#' @param treesdetails Logical. If TRUE, returns a matrix where each column
#' contains the importance of a variable for each tree. Otherwise, returns
#' the mean importance of each variable over all trees.
#'
#' @return A vector of the importance of all the covariates of
#' \code{forest} as returned by \code{\link[spforest]{importance}}.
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
#' vip(forest)
vip <- function(forest, viptype = 4, treesdetails = FALSE) {
  if (is.null(forest$listcov)) {
    stop("There is no covariates on which computing the importance.")
  }

  if (!viptype %in% c(1, 2, 3, 4)) {
    stop("viptype must be one of 1, 2, 3, 4.")
  }

  vipvals <- sapply(
    X = seq_along(forest$listcov),
    FUN = function(i) {
      importance(forest,
        id_cov = i,
        viptype = viptype
      )
    }
  )
  # sapply drops the matrix structure when there is a single covariate
  if (!is.matrix(vipvals)) {
    vipvals <- matrix(vipvals, nrow = length(forest$trees))
  }

  if (!is.null(names(forest$listcov))) {
    if (is.matrix(vipvals)) {
      colnames(vipvals) <- names(forest$listcov)
    } else {
      names(vipvals) <- names(forest$listcov)
    }
  }

  if (treesdetails) {
    return(vipvals)
  } else {
    output <- colMeans(vipvals)
    return(output)
  }
}


#' Vip barplot of forest
#'
#' @param x A \code{\link{spforest.object}} with \code{listcov} not \code{NULL},
#'   or a numeric vector/matrix of importance values to plot directly.
#' @param sorted Logical. If TRUE, the variables are sorted by importance.
#' @param viptype An integer in \{1,2,3,4\} passed to \code{\link[spforest]{importance}}.
#' @param ... Arguments passed to \code{\link[graphics]{barplot}}.
#'
#' @details
#' First the function \code{\link[spforest]{importance}} is called to
#' compute the importance of each covariate in each tree \code{x}.
#' Then, a barplot is drawn to visualize the distribution
#' of the importance of each covariate, averaged over all the trees.
#' @return Variable importance plot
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
#' vipplot(forest, sorted = TRUE)
vipplot <- function(x,
                    sorted = FALSE,
                    viptype = 4, ...) {
  
  if (is(x, "spforest")) {
    output <- vip(x, viptype = viptype, treesdetails = FALSE)
  } 
  
  if (is.vector(x)) {
    output <- x
    if (is.null(names(output))) {
      names(output) <- paste0("var", seq_along(x))
    }
  }
  
  if (is.matrix(x)) {
    graphics::boxplot(x, ...)
    return(invisible(x))
  }

  if (sorted) {
    output <- sort(output,
      decreasing = TRUE
    )
  }

  graphics::barplot(output,
    names.arg = names(output),
    ...
  )

  return(invisible(output))
}


#' Boxplot forest
#'
#' Plot the boxplot of the importance of each covariate
#' in each tree of the random forest intensity
#'
#' @importFrom graphics boxplot
#' @param x A \code{\link{spforest.object}} with \code{listcov} not \code{NULL}.
#' @param viptype An integer in \{1,2,3,4\} passed to \code{\link[spforest]{importance}}.
#' @param ... Arguments passed to \code{\link[graphics]{boxplot}}.
#'
#' @details
#' First the function \code{\link[spforest]{importance}} is called to
#' compute the importance of each covariate in each tree \code{x}.
#' Then, a boxplot is drawn to visualize the distribution of the
#' importance of each covariate.
#'
#' @return The result of \code{\link[graphics]{boxplot}}, i.e. a list with the
#'   boxplot statistics.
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
#' boxplot(forest)
boxplot.spforest <- function(x, viptype = 4, ...) {
  vipval <- sapply(X = seq_along(x$listcov), FUN = function(i) {
    importance(x, id_cov = i, viptype = viptype)
  })

  df <- data.frame(
    vipval = as.vector(vipval),
    var = rep(names(x$listcov), each = length(x$trees))
  )

  graphics::boxplot(vipval ~ var,
    data = df,
    xlab = "Variables",
    ylab = "Variable Importance",
    ...
  )
}

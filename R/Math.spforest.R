#' Mathematical functions on manifold forests
#'
#' Apply a mathematical function of the \code{Math} group generic
#' (e.g. \code{log}, \code{exp}, \code{sqrt}) to the estimated
#' intensities of a \code{spforestmesh} object. The function is applied
#' element-wise to the entry \code{tridensity}; the mesh and the point
#' pattern are kept unchanged.
#'
#' @param x An object of class \code{spforestmesh}.
#' @param ... Additional arguments passed to the function,
#' e.g. \code{base} for \code{log}.
#'
#' @return An object of class \code{spforestmesh}.
#' @export
#'
#' @examples
#' forest <- spforest(X = simppface, Ntree = 2)
#' log(forest + exp(-8))
Math.spforestmesh <- function(x, ...) {
  new_spforestmesh(
    tridensity = do.call(.Generic, list(x$tridensity, ...)),
    mesh = x$mesh,
    pp = x$pp
  )
}



#' Arithmetic operations on manifold forests
#'
#' Apply an operation of the \code{Ops} group generic (e.g. \code{+},
#' \code{-}, \code{*}, \code{/}) to the estimated intensities of
#' \code{spforestmesh} objects. The operation is applied element-wise to
#' the entry \code{tridensity}; the mesh and the point pattern are kept
#' unchanged. Combining two \code{spforestmesh} objects requires that both
#' have been estimated on the same mesh; their \code{tridensity} entries
#' are then combined element-wise. Comparison operators (\code{==},
#' \code{>}, ...) and \code{!} return an object whose \code{tridensity}
#' entry is logical.
#'
#' @param e1,e2 Objects of class \code{spforestmesh}, or numeric scalars or
#' vectors. At least one of \code{e1} and \code{e2} must be a
#' \code{spforestmesh} object; if both are, they must share the same mesh.
#' If \code{e2} is missing, the unary operation (e.g. \code{-e1}) is
#' applied to the estimated intensities of \code{e1}.
#'
#' @return An object of class \code{spforestmesh}.
#' @export
#'
#' @examples
#' forest <- spforest(X = simppface, Ntree = 2)
#' forest + forest
#' 2 - forest
#' log(forest + exp(-8))
Ops.spforestmesh <- function(e1, e2 = NULL) {
  if (missing(e2)) {
    # unary operation, e.g. -x
    return(new_spforestmesh(
      tridensity = do.call(.Generic, list(e1$tridensity)),
      mesh = e1$mesh,
      pp = e1$pp
    ))
  }

  if (is(e1, "spforestmesh") && is(e2, "spforestmesh")) {
    if (!identical(e1$mesh, e2$mesh)) {
      stop("Both spforestmesh objects must be defined on the same mesh.")
    }
    m <- do.call(.Generic, list(e1$tridensity, e2$tridensity))
    return(new_spforestmesh(tridensity = m, mesh = e1$mesh, pp = e1$pp))
  }

  if (is(e1, "spforestmesh")) {
    m <- do.call(.Generic, list(e1$tridensity, e2))
    return(new_spforestmesh(tridensity = m, mesh = e1$mesh, pp = e1$pp))
  }

  # e2 is the spforestmesh, e1 a numeric
  m <- do.call(.Generic, list(e1, e2$tridensity))
  new_spforestmesh(tridensity = m, mesh = e2$mesh, pp = e2$pp)
}

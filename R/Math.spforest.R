#' Dispatch standard math functions
#'
#' @param x An object of class \code{spforestmesh}
#' @param ... Additional arguments passed to the function
#'
#' @returns An object of class \code{spforestmesh}
#' @export
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE) && requireNamespace("fields", quietly = TRUE) && requireNamespace("rgl", quietly = TRUE) && requireNamespace("Rvcg", quietly = TRUE) && requireNamespace("RANN", quietly = TRUE)
#' res <- pptomesh(X=spatstat.data::bei,
#' elev= spatstat.data::bei.extra$elev)
#' forest <- spforest(X = res)
#' log(forest+exp(-8))
Math.spforestmesh <- function(x, ...) {
  new_spforestmesh(
    tridensity = do.call(.Generic, list(x$tridensity, ...)),
    mesh = x$mesh,
    pp = x$pp
  )
}



#' Standard binary operations Ops
#'
#' @param e1 An object of class \code{spforestmesh}
#' @param e2 Either a numeric or an object of class \code{spforestmesh}
#'
#' @returns An object of class \code{spforestmesh} for arithmetic operations,
#'   or a logical vector for comparisons and unary \code{!}.
#' @export
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE) && requireNamespace("fields", quietly = TRUE) && requireNamespace("rgl", quietly = TRUE) && requireNamespace("Rvcg", quietly = TRUE) && requireNamespace("RANN", quietly = TRUE)
#' res <- pptomesh(X=spatstat.data::bei,
#' elev= spatstat.data::bei.extra$elev)
#' forest <- spforest(X = res)
#' forest + forest
Ops.spforestmesh <- function(e1, e2 = NULL) {
  if (is.null(e2)) {
    value <- do.call(.Generic, list(e1$tridensity))
    if (.Generic == "!") {
      return(value)
    }
    return(new_spforestmesh(value, e1$mesh, e1$pp))
  }

  comparison <- .Generic %in% c("<", ">", "<=", ">=", "==", "!=")
  if (is(e1, "spforestmesh")) {
    left <- e1$tridensity
    right <- if (is(e2, "spforestmesh")) e2$tridensity else e2
    mesh <- e1$mesh
    pp <- e1$pp
  } else {
    left <- e1
    right <- e2$tridensity
    mesh <- e2$mesh
    pp <- e2$pp
  }

  value <- do.call(.Generic, list(left, right))
  if (comparison) {
    return(value)
  }
  new_spforestmesh(value, mesh, pp)
}

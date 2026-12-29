#' Score of a split
#'
#' @description
#' It is used to compute the score.
#'
#'
#' @param n1 Number of points in left child
#' @param n2 Number of points in right child
#' @param W1area Area of left child
#' @param W2area Area of right child
#' @param score The score to use
#'
#' @return A numeric number
#'
#' @details
#' The score of a split is the sum of the scores of the two children,
#' computed from the number of points \code{n1}, \code{n2} and the areas
#' \code{W1area}, \code{W2area} of the children.
#'
#' @export
#'
#' @examples
#' score.split(n1 = 5, n2 = 5, W1area = 5, W2area = 5)
score.split <- function(n1, n2, W1area, W2area, score = "lcv") {
  stopifnot(score %in% c("lcv", "lcv2", "ent", "star", "ise", "isecv"))

  switch(score,
    # likelihood cross validation
    lcv = {
      val1 <- rep(0, length(n1))
      val2 <- rep(0, length(n2))
      val1[W1area > 0 & n1 > 1] <- n1[W1area > 0 & n1 > 1] *
        log((n1[W1area > 0 & n1 > 1] - 1) / W1area[W1area > 0 & n1 > 1])
      val2[W2area > 0 & n2 > 1] <- n2[W2area > 0 & n2 > 1] *
        log((n2[W2area > 0 & n2 > 1] - 1) / W2area[W2area > 0 & n2 > 1])
      val1 + val2
    },
    # After some simulations lcv2 does not appear to change the result
    lcv2 = ifelse(n1 > 1, n1 * log((n1 - 1) / W1area), -Inf) +
      ifelse(n2 > 1, n2 * log((n2 - 1) / W2area), -Inf),
    # Poisson entropy (idem lcv without the -1)
    ent = ifelse(n1 >= 1, n1 * log(n1 / W1area), 0) +
      ifelse(n2 >= 1, n2 * log(n2 / W2area), 0),
    # integrated square error (negated, since the score is maximised)
    ise = -n1^2 / W1area - n2^2 / W2area,
    # CV integrated square error
    isecv = -(n1^2 - 2 * n1) / W1area - (n2^2 - 2 * n2) / W2area
  )
}



#' Score parent
#'
#' @param n0 Number of points in point process
#' @param W0area Area of the ppp
#' @param score The score to use
#'
#' @return A number
#' @export
#'
#' @examples
#' score.pp(n0 = 5, W0area = 5)
score.pp <- function(n0, W0area, score = "lcv") {
  stopifnot(score %in% c("lcv", "lcv2", "ent", "star", "ise", "isecv"))

  switch(score,
    # likelihood cross validation
    lcv = {
      val <- rep(0, length(n0))
      val[W0area > 0 & n0 > 1] <- n0[W0area > 0 & n0 > 1] *
        log((n0[W0area > 0 & n0 > 1] - 1) / W0area[W0area > 0 & n0 > 1])
      val
    },
    lcv2 = ifelse(n0 > 1, n0 * log((n0 - 1) / W0area), -Inf),
    # Poisson entropy (idem lcv without the -1)
    ent = ifelse(n0 >= 1, n0 * log(n0 / W0area), 0),
    # integrated square error (negated, since the score is maximised)
    ise = -n0^2 / W0area,
    # CV integrated square error
    isecv = -(n0^2 - 2 * n0) / W0area
  )
}

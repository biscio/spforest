#' @title Raw soil data for bei
#'
#' @description Raw soil covariates for the Barro Colorado Island (BCI) plot,
#'   companion to the \code{bei} point pattern of the 'spatstat.data' package.
#'   The soil concentrations come from the BCI soil maps
#'   (\url{https://forestgeo.si.edu/sites/neotropics/barro-colorado-island/bci-maps/bci-soil-maps}).
#'   Obtained with the following code:
#'
#'     library(spatstat.data)
#'     ## Al, B, ..., pH are the raw concentration grids downloaded from the
#'     ## BCI soil maps above (one 25 x 50 grid per element)
#'     beisoil <- list(
#'       bei.extra$elev, bei.extra$grad,
#'       Al, B, Ca, Cu, Fe, K, Mg, Mn, P, Zn, N, Nmin, pH
#'     )
#'     names(beisoil) <- c(
#'       "elev", "grad", "Al", "B", "Ca",
#'       "Cu", "Fe", "K", "Mg", "Mn",
#'       "P", "Zn", "N", "Nmin", "pH"
#'     )
#'     save(beisoil, file = "data/beisoil.rda", compress = "xz")
#'
#' @source Soil Maps of Barro Colorado Island 50 ha Plot, ForestGEO,
#'   \url{https://forestgeo.si.edu/sites/neotropics/barro-colorado-island/bci-maps/bci-soil-maps}.
#'   Data collected and analysed by Jim Dalling, Robert John, Kyle Harms,
#'   Robert Stallard and Joe Yavitt. Funding: NSF DEB021104, 021115, 0212284,
#'   0212818 and OISE 0314581; STRI Soils Initiative and CTFS. Field
#'   assistance: Paolo Segre and Juan Di Trani.
#' @references John, R., Dalling, J.W., Harms, K.E., Yavitt, J.B.,
#'   Stallard, R.F., Mirabello, M., Hubbell, S.P., Valencia, R., Navarrete, H.,
#'   Vallejo, M. and Foster, R.B. (2007). Soil nutrients influence spatial
#'   distributions of tropical tree species. Proceedings of the National
#'   Academy of Sciences 104(3), 864-869.
#'   \doi{10.1073/pnas.0604666104}.
#' @format A list of 15 named \code{im} objects: \code{elev} and \code{grad}
#'   on a 101 x 201 grid, and the 13 soil concentrations \code{Al}, \code{B},
#'   \code{Ca}, \code{Cu}, \code{Fe}, \code{K}, \code{Mg}, \code{Mn},
#'   \code{P}, \code{Zn}, \code{N}, \code{Nmin} and \code{pH} on a 25 x 50
#'   grid:
#' \describe{
#'   \item{elev}{Elevation.}
#'   \item{grad}{Slope gradient.}
#'   \item{Al}{Aluminium concentration.}
#'   \item{B}{Boron concentration.}
#'   \item{Ca}{Calcium concentration.}
#'   \item{Cu}{Copper concentration.}
#'   \item{Fe}{Iron concentration.}
#'   \item{K}{Potassium concentration.}
#'   \item{Mg}{Magnesium concentration.}
#'   \item{Mn}{Manganese concentration.}
#'   \item{P}{Phosphorus concentration.}
#'   \item{Zn}{Zinc concentration.}
#'   \item{N}{Nitrogen concentration.}
#'   \item{Nmin}{Mineral nitrogen concentration, N(min).}
#'   \item{pH}{Soil pH.}
#' }
"beisoil"

#' @title Smoothed soil data for bei
#'
#' @description Soil covariates for the BCI plot, put at a common resolution
#'   and smoothed by kriging. Obtained with the following code; one first
#'   needs to download the BCI soil data from
#'   \url{https://forestgeo.si.edu/sites/neotropics/barro-colorado-island/bci-maps/bci-soil-maps}.
#'
#'     library(readxl)
#'     library(dplyr)
#'     library(spatstat.data)
#'     library(gstat)
#'     library(sp)
#'
#'     bci.blocks20 <- rename(read_xls("bci.block20.data.xls", sheet = 2), "Nmin" = "N(min)")
#'
#'     boxcox <- function(x, lambda = 1) {
#'       if (lambda == 0) {
#'         return(log(x))
#'       } else {
#'         return((x^lambda - 1) / lambda)
#'       }
#'     }
#'
#'     boxcoxinv <- function(x, lambda = 1) {
#'       if (lambda == 0) {
#'         return(exp(x))
#'       } else {
#'         return((lambda * x + 1)^(1 / lambda))
#'       }
#'     }
#'
#'     smoothbci <- function(z,
#'                           lambda = 1,
#'                           degreg = 2,
#'                           model = "Exp",
#'                           nugget = 0.9552,
#'                           psill = 4.54,
#'                           effrange = 179.1,
#'                           block = c(20, 20)) {
#'       mod <- lm(boxcox(bci.blocks20[[z]]) ~ poly(x, y, degree = degreg),
#'         data = bci.blocks20
#'       )
#'       spatialres <- data.frame(
#'         x = bci.blocks20$x,
#'         y = bci.blocks20$y,
#'         z = residuals(mod)
#'       )
#'       g <- gstat(
#'         data = spatialres,
#'         formula = z ~ 1,
#'         locations = ~ x + y
#'       )
#'       coordinates(spatialres) <- ~ x + y
#'
#'       res.fit <- fit.variogram(variogram(g),
#'         model = vgm(
#'           psill = psill,
#'           model = model,
#'           range = effrange,
#'           nugget = nugget
#'         )
#'       )
#'
#'       ## Create new grid
#'       newseqx <- seq(0, 1000, by = 5)
#'       newseqy <- seq(0, 500, by = 5)
#'       newgrid <- expand.grid(x = newseqx, y = newseqy)
#'       gridded(newgrid) <- ~ x + y
#'
#'       res.kriged <- krige(
#'         formula = z ~ 1,
#'         spatialres,
#'         newgrid,
#'         model = res.fit,
#'         block = block
#'       )
#'
#'       newval <- res.kriged[["var1.pred"]] + predict(mod, as.data.frame(newgrid))
#'
#'       mat <- matrix(boxcoxinv(newval),
#'         nrow = length(newseqx),
#'         ncol = length(newseqy),
#'         byrow = FALSE
#'       )
#'
#'       return(as.im(t(mat), W = as.owin(bei.extra[[1]])))
#'     }
#'
#'     argu <- data.frame(
#'       z = c(
#'         "Al", "B", "Ca", "Cu", "Fe", "K",
#'         "Mg", "Mn", "P", "Zn", "N", "Nmin", "pH"
#'       ),
#'       lambda = c(1, 0.5, 0.5, 1, 0.5, 0, 0.5, 0.5, 0.5, 0.5, 0, 0.5, 1),
#'       degreg = c(rep(2, 11), 1, 2),
#'       model = c(rep("Exp", 10), "Sph", "Sph", "Exp"),
#'       nugget = c(
#'         10801.7, 0.04053, 21.29, 0.9552, 2.95,
#'         0.0875, 5.73, 2.846, 0.4556, 0.00662,
#'         0.0754, 6.23, 0.0172
#'       ),
#'       psill = c(
#'         68415.3, 0.3649, 425.6, 4.54, 15.83,
#'         0.2193, 64.27, 133.5, 1.471, 2.135, 0.0986, 2.192, 0.1403
#'       ),
#'       effrange = c(
#'         155.0, 100.0, 56.5, 179.1, 146.6,
#'         78.5, 85.2, 212.8, 204.5, 33.3, 239.5, 141.1, 220.7
#'       )
#'     )
#'
#'     tib <- lapply(seq_len(nrow(argu)), function(i) do.call(smoothbci, as.list(argu[i, ])))
#'
#'     bcismooth <- append(bei.extra, tib)
#'     names(bcismooth) <- c("elev", "grad", argu$z)
#'
#'     ## Round to 6 significant digits before saving to reduce the file size
#'     bcismooth <- lapply(bcismooth, function(im) {
#'       im$v <- signif(im$v, 6)
#'       im
#'     })
#'     save(bcismooth, file = "data/bcismooth.rda", compress = "xz", compression_level = 9)
#'
#' @source Soil Maps of Barro Colorado Island 50 ha Plot, ForestGEO,
#'   \url{https://forestgeo.si.edu/sites/neotropics/barro-colorado-island/bci-maps/bci-soil-maps}.
#'   Data collected and analysed by Jim Dalling, Robert John, Kyle Harms,
#'   Robert Stallard and Joe Yavitt. Funding: NSF DEB021104, 021115, 0212284,
#'   0212818 and OISE 0314581; STRI Soils Initiative and CTFS. Field
#'   assistance: Paolo Segre and Juan Di Trani.
#' @references John, R., Dalling, J.W., Harms, K.E., Yavitt, J.B.,
#'   Stallard, R.F., Mirabello, M., Hubbell, S.P., Valencia, R., Navarrete, H.,
#'   Vallejo, M. and Foster, R.B. (2007). Soil nutrients influence spatial
#'   distributions of tropical tree species. Proceedings of the National
#'   Academy of Sciences 104(3), 864-869.
#'   \doi{10.1073/pnas.0604666104}.
#' @format A list of 15 named \code{im} objects on a common 5 m grid
#'   (101 x 201 pixels), with the same names and order as \code{beisoilres}:
#' \describe{
#'   \item{elev}{Elevation.}
#'   \item{grad}{Slope gradient.}
#'   \item{Al}{Aluminium concentration.}
#'   \item{B}{Boron concentration.}
#'   \item{Ca}{Calcium concentration.}
#'   \item{Cu}{Copper concentration.}
#'   \item{Fe}{Iron concentration.}
#'   \item{K}{Potassium concentration.}
#'   \item{Mg}{Magnesium concentration.}
#'   \item{Mn}{Manganese concentration.}
#'   \item{P}{Phosphorus concentration.}
#'   \item{Zn}{Zinc concentration.}
#'   \item{N}{Nitrogen concentration.}
#'   \item{Nmin}{Mineral nitrogen concentration, N(min).}
#'   \item{pH}{Soil pH.}
#' }
"bcismooth"

#' @title Soil data for bei at a common resolution
#'
#' @description Soil covariates for the BCI plot resampled onto the common
#'   grid of \code{beisoil[["elev"]]}. Obtained with the following code,
#'   starting from the \code{beisoil} list documented in \code{?beisoil}:
#'
#'     ## Put them at the same resolution
#'     beisoilres <- NULL
#'     beisoilres[[1]] <- beisoil[[1]]
#'     beisoilres[[2]] <- beisoil[[2]]
#'     for (i in 3:15) {
#'       W <- commonGrid(beisoil[[1]], beisoil[[i]])
#'       beisoilres[[i]] <- beisoil[[i]][W, drop = FALSE]
#'       rm(W)
#'     }
#'     names(beisoilres) <- names(beisoil)
#'     save(beisoilres, file = "data/beisoilres.rda", compress = "xz")
#'
#' @source Soil Maps of Barro Colorado Island 50 ha Plot, ForestGEO,
#'   \url{https://forestgeo.si.edu/sites/neotropics/barro-colorado-island/bci-maps/bci-soil-maps}.
#'   Data collected and analysed by Jim Dalling, Robert John, Kyle Harms,
#'   Robert Stallard and Joe Yavitt. Funding: NSF DEB021104, 021115, 0212284,
#'   0212818 and OISE 0314581; STRI Soils Initiative and CTFS. Field
#'   assistance: Paolo Segre and Juan Di Trani.
#' @references John, R., Dalling, J.W., Harms, K.E., Yavitt, J.B.,
#'   Stallard, R.F., Mirabello, M., Hubbell, S.P., Valencia, R., Navarrete, H.,
#'   Vallejo, M. and Foster, R.B. (2007). Soil nutrients influence spatial
#'   distributions of tropical tree species. Proceedings of the National
#'   Academy of Sciences 104(3), 864-869.
#'   \doi{10.1073/pnas.0604666104}.
#' @format A list of 15 named \code{im} objects on a common 5 m grid
#'   (101 x 201 pixels), with the same names as \code{beisoil}:
#' \describe{
#'   \item{elev}{Elevation.}
#'   \item{grad}{Slope gradient.}
#'   \item{Al}{Aluminium concentration.}
#'   \item{B}{Boron concentration.}
#'   \item{Ca}{Calcium concentration.}
#'   \item{Cu}{Copper concentration.}
#'   \item{Fe}{Iron concentration.}
#'   \item{K}{Potassium concentration.}
#'   \item{Mg}{Magnesium concentration.}
#'   \item{Mn}{Manganese concentration.}
#'   \item{P}{Phosphorus concentration.}
#'   \item{Zn}{Zinc concentration.}
#'   \item{N}{Nitrogen concentration.}
#'   \item{Nmin}{Mineral nitrogen concentration, N(min).}
#'   \item{pH}{Soil pH.}
#' }
"beisoilres"

#' @title Simulated point pattern on a 3D mesh
#'
#' @description A simulated inhomogeneous point pattern on the \code{humface}
#'   mesh from the 'Rvcg' package. Obtained with the following code:
#'
#'     library(Rvcg)
#'     library(rgl)
#'     library(spforest)
#'     data("humface")
#'
#'     features <- features_mesh(humface)
#'     tricenter <- features$tricenter
#'     nearest <- RANN::nn2(tricenter, rbind(humface$vb[, 7440][1:3]), k = 2000)
#'     ## subset the mesh to the 2000 triangles nearest to vertex 7440
#'     meshspot <- humface
#'     meshspot$it <- meshspot$it[, nearest$nn.idx]
#'
#'     set.seed(28)
#'     X <- dummypponmesh(mesh = meshspot, n = 300, weights = FALSE)
#'     Y <- dummypponmesh(mesh = humface, n = 850, weights = FALSE)
#'     Z <- Y
#'     Z$pp <- rbind(X$pp, Y$pp)
#'
#'     g <- function(pts) {
#'       (0.2 * pts[1] - 0.9 * pts[2] + pts[3] + 70) < 0
#'     }
#'
#'     idside <- sapply(seq_len(nrow(Z$pp)), FUN = function(i) {
#'       g(Z$pp[i, ])
#'     })
#'
#'     simppface <- list(mesh = Z$mesh, pp = Z$pp[!idside, ])
#'
#'     save(simppface, file = "data/simppface.rda", compress = "xz")
#'
#' @format A list with two components: \code{mesh}, the 3D mesh (an 'Rvcg'
#'   \code{mesh3d} object), and \code{pp}, a numeric matrix with one row per
#'   point and three columns of coordinates.
"simppface"

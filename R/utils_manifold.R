#' Internal constructor for \code{spforestmesh} objects
#'
#' Builds an object of class \code{"spforestmesh"} from a triangle-density
#' vector, a 3D mesh and the projected points. Shared by
#' \code{\link{Math.spforestmesh}} and \code{\link{Ops.spforestmesh}}.
#'
#' @param tridensity Numeric vector with one entry per triangle of
#'   \code{mesh}, giving the estimated intensity of each triangle.
#' @param mesh A 3D mesh object of class \code{"mesh3d"}, as built by
#'   \code{\link{pptomesh}}.
#' @param pp Numeric matrix with three columns: the 3D coordinates of the
#'   observed points projected onto \code{mesh} (the \code{pp} component
#'   returned by \code{\link{pptomesh}}).
#'
#' @returns An object of class \code{"spforestmesh"}: a list with components
#'   \code{tridensity}, \code{mesh} and \code{pp}.
#' @keywords internal
new_spforestmesh <- function(tridensity, mesh, pp) {
  structure(
    list(tridensity = tridensity, mesh = mesh, pp = pp),
    class = "spforestmesh"
  )
}

#' Build a 3D mesh from points and elevation data
#'
#' @param X A point pattern (of class "ppp")
#' @param elev An image (of class "im") representing the elevation
#' @param correction A numeric value to scale the elevation data for visual representation.
#'
#' @returns A list with two elements: \code{mesh}, a 3D mesh object, and \code{pp},
#' a matrix of 3D coordinates of the points projected onto the mesh.
#' @export
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE) && requireNamespace("fields", quietly = TRUE) && requireNamespace("rgl", quietly = TRUE)
#' res <- pptomesh(
#'   X = spatstat.data::bei,
#'   elev = spatstat.data::bei.extra$elev
#' )
pptomesh <- function(X, elev, correction = 6) {
  if (!requireNamespace("fields", quietly = TRUE)) {
    stop("The package fields must be installed to project points onto the mesh.")
  }
  if (!spatstat.geom::is.subset.owin(
    spatstat.geom::as.owin(X),
    spatstat.geom::as.owin(elev)
  )) {
    warning("The window of 'X' is not contained in the window of 'elev'; ",
      "projected points may be NA.")
  }
  z <- correction * spatstat.geom::as.matrix.im(elev)
  nx <- ncol(z)
  ny <- nrow(z)

  vb <- t(cbind(
    expand.grid(
      x = elev$xcol,
      y = elev$yrow
    ),
    as.vector(t(z)),
    1
  ))

  # triangles
  faces <- matrix(0, nrow = 3, ncol = 2 * (nx - 1) * (ny - 1))
  k <- 1
  for (i in seq_len(nx - 1)) {
    for (j in seq_len(ny - 1)) {
      v0 <- (j - 1) * nx + i
      faces[, k] <- v0 + c(0, 1, nx)
      faces[, k + 1] <- v0 + c(1, nx + 1, nx)
      k <- k + 2
    }
  }

  mesh <- rgl::mesh3d(vertices = vb, triangles = faces)

  surface <- list(x = elev$xcol, y = elev$yrow, z = t(z))
  P <- matrix(c(X$x, X$y), ncol = 2)
  zP <- fields::interp.surface(surface, P)

  pointsech <- matrix(c(X$x, X$y, zP), ncol = 3)

  return(list(mesh = mesh, pp = pointsech))
}

#' Sample points inside mesh faces
#'
#' Samples \code{n} faces (with replacement, optionally with probabilities
#' \code{prob}) and draws one uniform point in each via random barycentric
#' coordinates. Internal helper shared by \code{\link{dummypponmesh}} and
#' \code{\link{sample_points_manifold}}.
#'
#' @param vertices Numeric matrix of vertex coordinates, one row per vertex.
#' @param faces Integer matrix with three columns: vertex indices of each face.
#' @param n Number of points to sample.
#' @param prob Optional numeric vector of sampling probabilities, one per face.
#'
#' @returns An \code{n x 3} numeric matrix of 3D points.
#' @keywords internal
sample_faces_barycentric <- function(vertices, faces, n, prob = NULL) {
  sampled_faces <- if (is.null(prob)) {
    sample(seq_len(nrow(faces)), size = n, replace = TRUE)
  } else {
    sample(seq_len(nrow(faces)), size = n, replace = TRUE, prob = prob)
  }

  random_barycentric <- function() {
    u <- runif(1)
    v <- runif(1)
    if (u + v > 1) {
      u <- 1 - u
      v <- 1 - v
    }
    c(u, v, 1 - u - v)
  }

  t(vapply(sampled_faces, function(i) {
    A <- vertices[faces[i, 1], ]
    B <- vertices[faces[i, 2], ]
    C <- vertices[faces[i, 3], ]
    lambda <- random_barycentric()
    lambda[1] * A + lambda[2] * B + lambda[3] * C
  }, numeric(3)))
}

#' Dummy point pattern on a mesh
#'
#' @param mesh A 3D mesh object (of class "mesh3d")
#' @param n Number of points to sample
#' @param weights Logical, whether to use weights for sampling
#' @param dimweight Dimension on which the weights are applied to (1 for x, 2 for y, 3 for z)
#' @param thres threshold value for weighting
#' @param p weight parameter
#'
#' @returns A list with two elements: \code{mesh}, the input mesh, and \code{pp}.
#' @export
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE) && requireNamespace("fields", quietly = TRUE) && requireNamespace("rgl", quietly = TRUE) && requireNamespace("Rvcg", quietly = TRUE)
#' res <- pptomesh(
#'   X = spatstat.data::bei,
#'   elev = spatstat.data::bei.extra$elev
#' )
#' dummypponmesh(
#'   mesh = res$mesh,
#'   n = 100,
#'   weights = TRUE,
#'   dimweight = 3,
#'   thres = 15
#' )
dummypponmesh <- function(mesh,
                          n,
                          weights = TRUE,
                          dimweight = 1,
                          thres = 15,
                          p = 0.7) {
  features <- features_mesh(mesh)

  # Higher probability for triangles whose dimweight coordinate exceeds thres
  prob <- NULL
  if (weights) {
    x_weights <- features$tricenter[, dimweight]
    prob <- ifelse(x_weights >= thres, p, 1 - p)
  }

  sampled_points <- sample_faces_barycentric(
    features$vertices, features$faces, n, prob
  )

  list(mesh = mesh, pp = sampled_points)
}

#' Sample points on a mesh
#'
#' @param tricenter Center of each triangle of the mesh
#' @param vertices Coordinates of each triangle vertex in the mesh
#' @param faces Indices of each triangle vertex in the mesh
#' @param n Number of points to sample
#' @param weights Logical, whether to use weights for sampling
#' @param dimweight Dimension on which the weights are applied to (1 for x, 2 for y, 3 for z)
#' @param triarea Optional numeric vector of triangle areas, one per face. When
#'   supplied with \code{weights = TRUE}, these areas are used as sampling weights
#'   instead of the coordinate-based weights.
#'
#' @returns A matrix of sampled 3D points of size n x 3.
#' @export
#'
#' @examplesIf requireNamespace("Rvcg", quietly = TRUE)
#' library(Rvcg)
#' data("humface")
#'
#' features <- features_mesh(humface)
#' tricenter <- features$tricenter
#' vertices <- features$vertices
#' faces <- features$faces
#' sample_points_manifold(tricenter,
#'   vertices,
#'   faces,
#'   n = 100,
#'   weights = TRUE,
#'   dimweight = 3
#' )
sample_points_manifold <- function(tricenter,
                                   vertices,
                                   faces,
                                   n,
                                   weights = TRUE,
                                   dimweight = 3,
                                   triarea = NULL) {
  prob <- NULL
  if (weights) {
    if (!is.null(triarea)) {
      if (length(triarea) != nrow(faces) || anyNA(triarea) ||
        any(!is.finite(triarea)) || any(triarea < 0) || sum(triarea) <= 0) {
        stop("triarea must contain one non-negative area per face, with a positive total.")
      }
      prob <- triarea
    } else {
      x_weights <- tricenter[, dimweight]
      x_weights <- x_weights - min(x_weights)
      x_weights <- x_weights^2
      mx <- max(x_weights)
      prob <- if (mx > 0) x_weights / mx else NULL
    }
  }

  sample_faces_barycentric(vertices, faces, n, prob)
}

#' Compute centres, areas, vertices, faces of triangular 3D mesh
#'
#' @param mesh A 3D mesh object (of class "mesh3d")
#'
#' @returns A list with four elements: \code{tricenter}, the centres of each triangle;
#' \code{triarea}, the area of each triangle; \code{vertices}, the coordinates of each vertex;
#' \code{faces}, the indices of each triangle vertex.
#' @export
#'
#' @examplesIf requireNamespace("Rvcg", quietly = TRUE)
#' library(Rvcg)
#' data("humface")
#'
#' features <- features_mesh(humface)
features_mesh <- function(mesh) {
  if (!requireNamespace("Rvcg", quietly = TRUE)) {
    stop("The package Rvcg must be installed to compute mesh features.")
  }
  # 1. Extract the vertices of the mesh
  vertices <- t(mesh$vb[1:3, ]) # N x 3
  faces <- t(mesh$it) # M x 3

  # 2. Compute the centre of each triangle
  triangle_centers <- t(apply(faces, 1, function(f) {
    colMeans(vertices[f, ])
  }))

  # Area of each triangle
  triangle_areas <- Rvcg::vcgArea(mesh, perface = TRUE)[[2]]
  return(list(
    tricenter = triangle_centers,
    triarea = triangle_areas,
    vertices = vertices,
    faces = faces
  ))
}

#' Tree intensity on 3D manifold
#'
#' @param intensity Number of dummy points to sample
#' @param tricenter Centres of each triangle of the mesh
#' @param triarea Areas of each triangle of the mesh
#' @param vertices Coordinates of each triangle vertex in the mesh
#' @param faces Indices of each triangle vertex in the mesh
#' @param pointsech Coordinates of each point of the observed point pattern on the mesh
#'
#' @returns A numeric vector of length equal to the number of triangles,
#' representing the estimated intensity for each triangle.
#' @export
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE) && requireNamespace("fields", quietly = TRUE) && requireNamespace("rgl", quietly = TRUE) && requireNamespace("Rvcg", quietly = TRUE) && requireNamespace("RANN", quietly = TRUE)
#' res <- pptomesh(
#'   X = spatstat.data::bei,
#'   elev = spatstat.data::bei.extra$elev
#' )
#' features <- features_mesh(res$mesh)
#' manifold_tree(
#'   intensity = 200,
#'   tricenter = features$tricenter,
#'   triarea = features$triarea,
#'   vertices = features$vertices,
#'   faces = features$faces,
#'   pointsech = res$pp
#' )
manifold_tree <- function(intensity,
                          tricenter,
                          triarea,
                          vertices,
                          faces,
                          pointsech) {
  if (!requireNamespace("RANN", quietly = TRUE)) {
    stop("The package RANN must be installed.")
  }

  # Sample the dummy points
  points3D <- sample_points_manifold(
    tricenter,
    vertices,
    faces,
    n = intensity,
    triarea = triarea
  )
  # For each triangle, find the nearest dummy point
  nearest <- RANN::nn2(points3D, tricenter, k = 1) # k = 1 gives the nearest one

  # Index of the nearest dummy point for each triangle
  assigned_points <- nearest$nn.idx[, 1]

  # Group the triangles by dummy point
  ntriangles <- nrow(tricenter)
  triangles_by_point <- split(seq_len(ntriangles), assigned_points)

  # Total area of the partition of each dummy point that owns triangles
  point_ids <- as.integer(names(triangles_by_point))
  partition_areas <- vapply(
    triangles_by_point,
    function(idx) sum(triarea[idx]),
    numeric(1)
  )

  # For each dummy point, how many observed points are nearest to it
  point_to_point <- RANN::nn2(points3D, pointsech, k = 1)$nn.idx[, 1]
  point_counts <- table(factor(point_to_point,
    levels = seq_len(nrow(points3D))
  ))

  # Density of each partition (observed points / partition area), aligned
  # with the groups via their dummy-point ids
  densities <- as.numeric(point_counts)[point_ids] / partition_areas

  # Assign the density of the partition to each of its triangles
  triangle_density <- numeric(ntriangles)
  for (j in seq_along(triangles_by_point)) {
    triangle_density[triangles_by_point[[j]]] <- densities[j]
  }

  return(triangle_density)
}

#' Random intensity forest on a 3D manifold
#'
#' Estimate the intensity of a spatial point process observed on a 3D surface
#' (manifold) by averaging independent manifold trees.
#'
#' @param Ntrees A positive integer. The number of trees in the forest.
#' @param intensity A positive integer. The number of dummy points sampled on
#'   the mesh to generate each random partition (passed as \code{intensity} to
#'   \code{\link{manifold_tree}}). In \code{\link{spforest}}, if
#'   \code{gamma = NULL} this defaults to \eqn{n^{2/3}} where \eqn{n} is the
#'   number of observed points.
#' @param mesh A 3D mesh object of class \code{"mesh3d"} (as produced by
#'   \code{mesh3d}), representing the surface on which the point
#'   process is observed. See \code{\link{pptomesh}} to build one from a point
#'   pattern and an elevation image.
#' @param pointsech A numeric matrix with three columns giving the 3D
#'   coordinates of each observed point projected onto the mesh (the
#'   \code{pp} component of the object returned by \code{\link{pptomesh}}).
#' @param verbose Logical. If \code{TRUE}, display a progress bar via
#'   \code{progressr}.
#'
#' @details
#' The function grows \code{Ntrees} independent manifold trees with
#' \code{\link{manifold_tree}} and returns the average of their triangle-wise
#' intensity estimates.
#'
#' Each tree works as follows. First, \code{intensity} dummy points are
#' sampled on the triangles of the mesh with probability proportional to
#' triangle area (see \code{\link{sample_points_manifold}}). Each triangle is
#' then assigned to its nearest dummy point, which defines a random partition of
#' the mesh into cells. Each observed point in \code{pointsech} is assigned to
#' its nearest dummy point. The intensity estimate of a cell is the number of
#' observed points assigned to its dummy point divided by the total area of
#' the triangles in the cell. Every triangle receives the intensity of the cell
#' it belongs to.
#'
#' The forest estimate for each triangle is the average of its intensity
#' across the \code{Ntrees} trees.
#'
#' @return A numeric vector of length equal to the number of triangles in
#'   \code{mesh}, giving the estimated intensity for each triangle.
#' @export
#'
#' @seealso \code{\link{manifold_tree}}, \code{\link{features_mesh}},
#'   \code{\link{sample_points_manifold}}, \code{\link{pptomesh}},
#'   \code{\link{spforest}}
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE) && requireNamespace("fields", quietly = TRUE) && requireNamespace("rgl", quietly = TRUE) && requireNamespace("Rvcg", quietly = TRUE) && requireNamespace("RANN", quietly = TRUE)
#' res <- pptomesh(
#'   X = spatstat.data::bei,
#'   elev = spatstat.data::bei.extra$elev
#' )
#' forest <- manifold_forest(
#'   Ntrees = 10,
#'   intensity = 200,
#'   mesh = res$mesh,
#'   pointsech = res$pp,
#'   verbose = FALSE
#' )
manifold_forest <- function(Ntrees,
                            intensity,
                            mesh,
                            pointsech,
                            verbose = FALSE) {
  if (!requireNamespace("rgl", quietly = TRUE)) {
    stop("The package rgl must be installed")
  }

  features <- features_mesh(mesh)

  one_tree <- function(j) {
    manifold_tree(
      intensity = intensity,
      tricenter = features$tricenter,
      triarea = features$triarea,
      vertices = features$vertices,
      faces = features$faces,
      pointsech = pointsech
    )
  }

  if (verbose && requireNamespace("progressr", quietly = TRUE)) {
    progressr::handlers(global = TRUE)
    on.exit(progressr::handlers(global = FALSE), add = TRUE)
    p <- progressr::progressor(along = seq_len(Ntrees))
    listmeshtree <- lapply(seq_len(Ntrees), function(j) {
      out <- one_tree(j)
      p(sprintf("tree %d/%d", j, Ntrees))
      out
    })
  } else {
    listmeshtree <- lapply(seq_len(Ntrees), one_tree)
  }

  Reduce("+", listmeshtree) / Ntrees
}


#' Plot manifold intensity
#'
#' @param forestmesh A spforestmesh object
#' @param points If TRUE, add the observed points on the plot
#' @param size Size of the observed points drawn when \code{points = TRUE}
#' @param colorbar If TRUE, add a colorbar to the plot
#' @param theta Angle for visualisation
#' @param phi Angle for visualisation
#' @param zoom Zoom for visualisation
#' @param pos Center position of the colorbar (\code{NULL} for a default position)
#' @param nticks Number of ticks on the colorbar
#' @param lasttick If TRUE, add the last tick on the colorbar
#'
#' @returns A 3D plot, in an RGL window, of the manifold with intensity coloring
#' @export
#'
#' @examplesIf requireNamespace("spatstat.data", quietly = TRUE) && requireNamespace("fields", quietly = TRUE) && requireNamespace("rgl", quietly = TRUE) && requireNamespace("Rvcg", quietly = TRUE) && requireNamespace("RANN", quietly = TRUE)
#' res <- pptomesh(
#'   X = spatstat.data::bei,
#'   elev = spatstat.data::bei.extra$elev
#' )
#' forest <- spforest(X = res)
#' plot_manifold_intensity(log(forest + exp(-8)),
#'   points = TRUE,
#'   colorbar = TRUE,
#'   zoom = 0.65,
#'   nticks = 10,
#'   lasttick = TRUE,
#' )
plot_manifold_intensity <- function(forestmesh,
                                    points = FALSE,
                                    size = 2,
                                    colorbar = FALSE,
                                    theta = 10,
                                    phi = -50,
                                    zoom = 0.8,
                                    pos = NULL,
                                    nticks = 5,
                                    lasttick = TRUE) {
  triangle_density <- forestmesh$tridensity
  mesh <- forestmesh$mesh

  # Normalise the densities between 0 and 1 (guard against constant input)
  drange <- diff(range(triangle_density))
  normalized_density <- if (drange == 0) {
    rep(0.5, length(triangle_density))
  } else {
    (triangle_density - min(triangle_density)) / drange
  }

  # Get the spatstat colour function
  colfun <- spatstat.options("image.colfun")
  # Generate a palette with, say, 100 colours
  spatstat_palette <- colfun(100)
  # Build the colour ramp for continuous interpolation
  col_fun <- colorRamp(spatstat_palette)
  # Apply it to the normalised densities
  rgb_colors <- col_fun(normalized_density) / 255

  # Create a mesh with one colour per face
  colored_mesh <- rgl::tmesh3d(
    vertices = mesh$vb,
    indices = mesh$it,
    homogeneous = TRUE,
    material = list(color = rgb(rgb_colors)),
    meshColor = "faces"
  )

  # Display
  rgl::open3d(windowRect = c(100, 100, 900, 700)) # window position and size
  rgl::shade3d(colored_mesh)

  if (is.null(theta) || is.null(phi)) {
    stop("theta and phi must be provided")
  }
  rgl::view3d(theta = theta, phi = phi, zoom = zoom)

  if (colorbar) {
    vb <- t(colored_mesh$vb[1:3, ])
    center <- if (is.null(pos)) {
      c(max(vb[, 1]) * 1.1, min(vb[, 2]) +
        0.7 * diff(range(vb[, 2])), min(vb[, 3]))
    } else {
      pos
    }
    add_colorbar3d(center,
      length = 3 / 5 * diff(range(vb[, 2])),
      width = 0.05 * diff(range(vb[, 1])),
      theta = theta,
      phi = phi,
      zlim = range(triangle_density),
      title = "",
      nticks = nticks,
      lasttick = lasttick,
      colfun = colfun
    )
  }

  if (points) {
    rgl::points3d(forestmesh$pp, col = "black", size = size, add = TRUE)
  }
}


#' Create colorbar for 3D plot
#'
#' @param center Center position of the colorbar
#' @param length Size of color rectangles
#' @param width Width of the colorbar
#' @param theta Angle for visualisation
#' @param phi Angle for visualisation
#' @param zlim Limits of the colorbar
#' @param ncolors Number of colors in the colorbar
#' @param colfun Color function to generate colors
#' @param nticks Number of ticks on the colorbar
#' @param lasttick If TRUE, add the last tick on the colorbar
#' @param title Title of the colorbar
#' @param cex Character expansion for text
#'
#' @returns A colorbar added to the current RGL 3D plot
#'
#' @examples
#' \dontrun{
#' # Requires a display and the rgl package: open a 3D window first
#' library(rgl)
#' open3d()
#' plot3d(rnorm(100), rnorm(100), rnorm(100), col = "steelblue", size = 3)
#' add_colorbar3d(center = c(0, 0, 0), length = 2, width = 0.1,
#'   zlim = c(-2, 2), nticks = 5, title = "Value")
#' }
#' @export
add_colorbar3d <- function(center,
                           length = 1, width = 0.05,
                           theta = 0, phi = 0,
                           zlim = c(0, 1), ncolors = 100,
                           colfun = colorRampPalette(c("blue", "red")),
                           nticks, lasttick = TRUE,
                           title = NULL, cex = 1) {
  # 3D cross product
  cross <- function(a, b) {
    c(
      a[2] * b[3] - a[3] * b[2],
      a[3] * b[1] - a[1] * b[3],
      a[1] * b[2] - a[2] * b[1]
    )
  }

  # Camera vectors (in space)
  theta <- theta * pi / 180
  phi <- phi * pi / 180

  look <- c(cos(phi) * sin(theta), sin(phi), cos(phi) * cos(theta))
  up0 <- c(0, 1, 0)
  right <- cross(up0, look)
  right <- right / sqrt(sum(right^2))
  up <- cross(look, right)
  up <- up / sqrt(sum(up^2))

  # Colours
  colorscale <- colfun(ncolors)
  z_rel <- seq(-0.5, 0.5, length.out = ncolors + 1)

  # Draw the coloured rectangles
  for (i in seq_len(ncolors)) {
    p1 <- center + z_rel[i] * length * up - (width / 2) * right
    p2 <- center + z_rel[i] * length * up + (width / 2) * right
    p3 <- center + z_rel[i + 1] * length * up + (width / 2) * right
    p4 <- center + z_rel[i + 1] * length * up - (width / 2) * right

    rgl::quads3d(rbind(p1, p2, p3, p4), col = colorscale[i], lit = FALSE)
  }

  # Ticks
  ticks <- pretty(zlim, n = nticks)
  if (lasttick) {
    nn <- length(ticks) + 1
  } else {
    nn <- length(ticks)
  }
  for (tick in ticks[-nn]) {
    zpos <- (tick - mean(zlim)) / diff(zlim) * length
    tpos <- center + zpos * up + 0.6 * width * right
    rgl::text3d(tpos[1], tpos[2], tpos[3],
      texts = format(tick, digits = 3),
      adj = c(0, 0.5), cex = cex
    )
  }

  # Title
  if (!is.null(title)) {
    title_pos <- center + (length / 2 + 0.1 * length) * up
    rgl::text3d(title_pos[1], title_pos[2], title_pos[3],
      texts = title, adj = c(0.5, 0), cex = cex + 0.2
    )
  }
}

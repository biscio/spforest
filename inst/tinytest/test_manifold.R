# Tests for the 3D manifold (mesh) functionality. They need the Suggested
# packages rgl, fields, RANN and Rvcg, and they open rgl windows, so the
# null device is used to run headless (required on CI servers without a
# display).

needed <- c("rgl", "fields", "RANN", "Rvcg")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing) > 0) {
  exit_file(paste("missing package(s):", paste(missing, collapse = ", ")))
}

options(rgl.useNULL = TRUE)

expect_silent(
  res <- pptomesh(
    X = spatstat.data::bei,
    elev = spatstat.data::bei.extra$elev
  )
)

expect_silent(
  forest <- spforest(X = res)
)

expect_silent(
  forest2 <- spforest(X = res)
)

expect_silent(
  log(forest)
)

# close3d() belongs inside the braces: as a second argument of
# expect_silent() it would land in its `quiet` parameter, be evaluated
# BEFORE the plot, and disable output suppression.
expect_silent({
  A <- plot(log(forest + exp(-8)), points = TRUE)
  rgl::close3d()
})

expect_silent({
  B <- plot(log(forest + exp(-8)), points = FALSE)
  rgl::close3d()
})

expect_silent(
  dummypponmesh(n = 100, mesh = res$mesh)
)

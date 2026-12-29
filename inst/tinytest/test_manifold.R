if (!all(vapply(c("spatstat.data", "fields", "rgl", "Rvcg", "RANN"),
  requireNamespace, logical(1), quietly = TRUE))) {
  exit_file("Optional mesh packages are required for these tests")
}

old_rgl <- getOption("rgl.useNULL")
options(rgl.useNULL = TRUE)
set.seed(207)

expect_silent(
  res <- pptomesh(X = spatstat.data::bei,
                  elev = spatstat.data::bei.extra$elev)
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

expect_silent(
  A <- plot(log(forest + exp(-8)), points = TRUE),
  rgl::close3d()
)

expect_silent(
  B <- plot(log(forest + exp(-8)), points = FALSE),
  rgl::close3d()
)

expect_silent(
  dummypponmesh(n = 100, mesh = res$mesh)
)
rgl::close3d()
options(rgl.useNULL = old_rgl)

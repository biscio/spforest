if (!requireNamespace("spatstat.data", quietly = TRUE)) {
  exit_file("spatstat.data is required for these tests")
}

expect_silent(
  convertedim <- imfcttoreal(
    Z = cut(beisoilres[[1]],
      quantile(beisoilres[[1]]),
      include.lowest = TRUE
    ),
    X = spatstat.data::bei
  )
)

expect_true(
  spatstat.geom::is.im(convertedim)
)

expect_true(
  convertedim$type == "real"
)

expect_silent(
  facbei <- lapply(beisoilres, FUN = function(i) {
    W <- spatstat.geom::cut.im(i,
      breaks = quantile(i),
      include.lowest = TRUE
    )

    levels(W) <- letters[1:4]
    return(W)
  })
)

expect_silent(
  foo <- spforest(
    X = spatstat.data::bei,
    listcovariates = facbei,
    Ntree = 2,
    mtry = 10,
    minpts = 400,
    parallel = FALSE
  )
)

Zchar <- spatstat.geom::as.im(
  matrix(factor(letters[1:9]), nrow = 3),
  W = spatstat.geom::square(1)
)
Xchar <- spatstat.geom::ppp(
  c(0.2, 0.8), c(0.2, 0.8),
  window = spatstat.geom::square(1)
)
expect_equal(Zchar$type, "character")
expect_silent(convertedchar <- imfcttoreal(Zchar, Xchar))
expect_equal(convertedchar$type, "real")
expect_true(is.numeric(convertedchar$v))
expect_equal(dim(convertedchar$v), dim(Zchar$v))
expect_true(all(is.finite(convertedchar$v)))

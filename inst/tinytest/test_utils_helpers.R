# Tests for small helper functions in R/utils.R that had no coverage:
# smallest_pixelarea(), gamma_choice(), area_choice(), findparent().

# smallest_pixelarea ------------------------------------------------------

im1 <- spatstat.geom::as.im(
  matrix(1, nrow = 10, ncol = 20),
  xrange = c(0, 1), yrange = c(0, 2)
)
im2 <- spatstat.geom::as.im(
  matrix(1, nrow = 5, ncol = 5),
  xrange = c(0, 1), yrange = c(0, 1)
)

expect_null(smallest_pixelarea(NULL))
expect_equal(smallest_pixelarea(list(im1)), im1$xstep * im1$ystep)
expect_equal(
  smallest_pixelarea(list(im1, im2)),
  min(im1$xstep * im1$ystep, im2$xstep * im2$ystep)
)

# gamma_choice --------------------------------------------------------------

set.seed(1)
X <- spatstat.random::rpoispp(100)
g <- gamma_choice(X)
expect_true(is.numeric(g) && length(g) == 1)
expect_true(g == floor(g)) # integer-valued
expect_true(g >= 1)

# area_choice ---------------------------------------------------------------

a <- area_choice(X)
expect_true(is.numeric(a) && length(a) == 1)
expect_true(a > 0)

# findparent ----------------------------------------------------------------

# heap-style indexing: node i has daughters 2i and 2i+1
idleft <- c(2, 4, 6)
idright <- c(3, 5, 7)
expect_equal(spforest:::findparent(c(2, 3), idleft, idright), c(1L, 1L))
expect_equal(spforest:::findparent(c(6, 7), idleft, idright), c(3L, 3L))
# root has no parent: NA_integer_, result stays an integer vector
fp <- spforest:::findparent(c(1, 6), idleft, idright)
expect_true(is.integer(fp) && length(fp) == 2)
expect_equal(fp, c(NA_integer_, 3L))

# rand_covar ----------------------------------------------------------------

# an empty list of covariates is an error, not an infinite loop
expect_error(rand_covar(list(), mtry = 0.5, randmtry = TRUE))
expect_error(rand_covar(list(), mtry = 1))
# a fractional mtry with randmtry = FALSE is an error
expect_error(rand_covar(list(1, 1, 1), mtry = 1.5))
expect_length(rand_covar(list(1, 1, 1), mtry = 1), 3)

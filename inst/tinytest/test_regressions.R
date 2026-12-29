if (!requireNamespace("spatstat.data", quietly = TRUE)) {
  exit_file("spatstat.data is required for these tests")
}

X <- spatstat.geom::ppp(c(0.25, 0.75), c(0.5, 0.5),
  window = spatstat.geom::owin(c(0, 1), c(0, 1)))
X2 <- spatstat.geom::ppp(c(0.2, 0.8), c(0.5, 0.5),
  window = spatstat.geom::owin(c(0, 1), c(0, 1)))
im1 <- spatstat.geom::as.im(matrix(1, 2, 2), W = X$window)
im2 <- spatstat.geom::as.im(matrix(2, 2, 2), W = X$window)
im3 <- spatstat.geom::as.im(matrix(3, 2, 2), W = X$window)
base <- list(trees = list(), ntrees = 1, pt_intree = list(), X = X,
  listcov = NULL, p = 0, mtry = 1)

x <- base
y <- base
x$imforest <- im1
y$imforest <- im3
y$ntrees <- 3
class(x) <- class(y) <- "spforest"
merged <- merge(x, y)
expect_equal(unique(as.vector(merged$imforest$v)), 2)
expect_equal(merged$ntrees, 4)

y$X <- X2
expect_error(merge(x, y), "identical")

set.seed(202)
Xr <- spatstat.random::rpoispp(20)
f1 <- tessforest(Xr, Ntree = 2, gamma = 5, parallel = FALSE)
f2 <- tessforest(Xr, Ntree = 1, gamma = 5, parallel = FALSE)
merged <- merge(f1, f2)
expect_length(merged$tesselations, 3)
expect_equal(merged$imforest, (f1$imforest + f2$imforest) / 2)
extracted <- extractforest(f1, 1:2)
expect_equal(extracted$imforest, f1$imforest)
expect_length(extracted$tesselations, 2)
expect_null(extracted$trees)

set.seed(203)
Xc <- spatstat.random::rpoispp(20, win = spatstat.geom::disc())
fc <- tessforest(Xc, Ntree = 2, gamma = 5, dimyx = c(20, 20),
  test.connected = TRUE, parallel = FALSE)
extracted <- extractforest(fc, 1:2)
expect_equal(extracted$imforest, fc$imforest)

x <- base
x$trees <- list(list(im = im1), list(im = im2), list(im = im3))
x$pt_intree <- vector("list", 3)
x$ntrees <- 3
x$p <- 0.5
class(x) <- "spforest"
expect_equal(unique(as.vector(extractforest(x, 1:2)$imforest$v)), 3)
expect_error(extractforest(x, c(2, 5)), "whichtrees")
expect_error(extractforest(x, "a"), "whichtrees")

future::plan("sequential")
expect_true(is_valid_future_seed(NULL))
expect_false(is_valid_future_seed(NA))
future::plan("multisession", workers = 2)
out_null <- spforest:::run_forest_trees(1:2, function(i) i^2, parallel = NULL)
expect_equal(out_null, list(1, 4))
seed <- c(10407L, 1:6)
out1 <- spforest:::run_forest_trees(1:2, function(i) stats::runif(1), parallel = seed)
out2 <- spforest:::run_forest_trees(1:2, function(i) stats::runif(1), parallel = seed)
expect_equal(out1, out2)
par_args <- list(X = spatstat.data::bei,
  listcovariates = spatstat.data::bei.extra, Ntree = 1,
  minpts = 500, mtry = 1, parallel = seed)
expect_inherits(do.call(tesscovforest, par_args), "spforest")
par_args$parallel <- NULL
expect_inherits(do.call(tesscovforest, par_args), "spforest")
future::plan("sequential")

set.seed(204)
one <- spforest(X = spatstat.data::bei,
  listcovariates = spatstat.data::bei.extra[1], Ntree = 1,
  minpts = 100, parallel = FALSE)
expect_inherits(one, "spforest")
expect_inherits(tesscovforest(X = spatstat.data::bei,
  listcovariates = spatstat.data::bei.extra[1], Ntree = 1,
  minpts = 100, parallel = FALSE), "spforest")
expect_error(rand_covar(list(1, 2), mtry = 0, randmtry = TRUE))
expect_error(rand_covar(list(1, 2), mtry = 1.5))
expect_error(rand_covar(list(), mtry = 1))
expect_equal(rand_covar(list(1, 2), mtry = 1, randmtry = TRUE), c(1L, 1L))

nd <- list(split_var = 1, scrsplit = 2, scrdcr = 5,
  status = 0, intensity_pred = 1)
f <- list(X = X, listcov = list(Z = im1),
  trees = list(list(tree = list(nd), im = im1)),
  pt_intree = list(1:2), p = 0)
class(f) <- "spforest"
expect_equal(importance(f, 1, 3), 2)
expect_equal(importance(f, 1, 4), 5)
expect_equal(unname(vip(f)), 5)
expect_warning(out <- importance(f, 1, 1), "no out-of-bag")
expect_true(is.na(out))
expect_true(is.na(OOBppmscr(f, list(), parallel = FALSE)))

obj <- spforest:::new_spforestmesh(c(1, 2), NULL, NULL)
expect_equal((-obj)$tridensity, c(-1, -2))
expect_equal(obj > 1, c(FALSE, TRUE))
expect_equal((1 - obj)$tridensity, c(0, -1))
expect_equal(!obj, c(FALSE, FALSE))

vertices <- rbind(c(0, 0, 0), c(1, 0, 0), c(0, 1, 0),
  c(10, 0, 0), c(14, 0, 0), c(10, 3, 0))
faces <- rbind(c(1L, 2L, 3L), c(4L, 5L, 6L))
tricenter <- rbind(c(1/3, 1/3, 0), c(12, 1, 0))
set.seed(205)
pts <- sample_points_manifold(tricenter, vertices, faces, n = 20000,
  triarea = c(0.5, 6))
expect_true(abs(mean(pts[, 1] < 5) - 0.5 / 6.5) < 0.02)

object <- list(X = X)
expect_error(spforest:::as_ppp_newdata(1, object))
expect_error(spforest:::as_ppp_newdata(cbind(1:2, 3:4, 5:6), object))
expect_null(spforest:::as_ppp_newdata(matrix(numeric(), ncol = 2), object))
expect_equal(spforest:::as_ppp_newdata(c(x = 0.25, y = 0.75), object)$n, 1)

Z <- im1
Z$type <- "integer"
expect_identical(imfcttoreal(Z, X), Z)

covs <- spatstat.data::bei.extra
covs[[1]]$v[1:20] <- NA
covs[[2]]$v[21:40] <- NA
vecval <- lapply(covs, function(i) c(spatstat.geom::as.matrix.im(i)))
set.seed(206)
tree <- tesscovtree(X = spatstat.data::bei, vecval = vecval,
  areapixel = covs[[1]]$xstep * covs[[1]]$ystep,
  dimcov = covs[[1]]$dim, covrangex = covs[[1]]$xrange,
  covrangey = covs[[1]]$yrange, listcovariates = covs,
  mtry = 2, minpts = 100)
idx <- which(is.na(covs[[1]][spatstat.data::bei, drop = FALSE]))[1]
expect_length(predicttree(tree, spatstat.data::bei[idx]), 1)
expect_length(predicttree(tree, spatstat.data::bei), spatstat.data::bei$n)
expect_length(predict(tree, spatstat.data::bei), spatstat.data::bei$n)

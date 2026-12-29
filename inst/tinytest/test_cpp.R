# Tests for the C++ tree growth used when cpp = TRUE in tesscovforest() /
# spforest(). All random draws stay in R (same order as the R path), so with
# the same seed the C++ path must give results identical to the R path.

# Skip cleanly when run against an installed spforest that predates the cpp
# argument (e.g. the CRAN release) instead of failing with "unused argument"
if (!"cpp" %in% names(formals(spforest::tesscovforest))) {
  exit_file("installed spforest has no cpp argument")
}

benchbei <- list(
  X = spatstat.data::bei,
  listcovariates = beisoilres,
  Ntree = 5,
  minpts = 50,
  minvol = 1000,
  mtry = 7,
  p = 0,
  score = "lcv",
  parallel = FALSE
)

# parallel with cpp = TRUE: reproducible under a fixed future.seed
future::plan("multisession", workers = 2)
bp <- modifyList(benchbei, list(Ntree = 4, parallel = 298L))
p1 <- do.call(tesscovforest, modifyList(bp, list(cpp = TRUE)))
p2 <- do.call(tesscovforest, modifyList(bp, list(cpp = TRUE)))
future::plan("sequential")
expect_identical(p1$imforest, p2$imforest)
expect_length(p1$trees, 4)

# Deep trees (small minpts/minvol): the whole tree lists (all node fields,
# nodeCov/nodeValpts included) are identical to the R path, node by node
bd <- modifyList(benchbei, list(Ntree = 2, minpts = 20, minvol = 400))
# same snapshot/restore as above: no seed fixed, both paths replay the
# same random draws
rng_state <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
d_r <- do.call(tesscovforest, bd)
assign(".Random.seed", rng_state, envir = .GlobalEnv)
d_c <- do.call(tesscovforest, modifyList(bd, list(cpp = TRUE)))
expect_identical(d_c$imforest, d_r$imforest)
for (t in seq_along(d_r$trees)) {
  expect_identical(d_c$trees[[t]]$tree, d_r$trees[[t]]$tree)
}

# Early-stopped trees (minpts above npoints(X), so the root is never split):
# the whole sptree objects are identical to the R path, same snapshot/restore
# of the RNG state as above
be <- modifyList(benchbei, list(Ntree = 2, minpts = 10000))
rng_state <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
e_r <- do.call(tesscovforest, be)
assign(".Random.seed", rng_state, envir = .GlobalEnv)
e_c <- do.call(tesscovforest, modifyList(be, list(cpp = TRUE)))
expect_identical(e_c$imforest, e_r$imforest)
for (t in seq_along(e_r$trees)) {
  expect_identical(e_c$trees[[t]], e_r$trees[[t]])
}

# # Grid over seeds, mtry, minvol and p: cpp = TRUE must give the same imforest
# # as the R path for every combination (Ntree kept small to bound the runtime)
# grid_seeds <- sample.int(5000, size = 3)
# grid_mtry <- c(1, 7, 15)
# grid_minvol <- c(300, 1000, 10000)
# grid_p <- c(0, 0.5, 0.8)
# for (sd in grid_seeds) {
#   for (mt in grid_mtry) {
#     for (mv in grid_minvol) {
#       for (pp in grid_p) {
#         bg <- modifyList(bench, list(Ntree = 3, minpts = 50, mtry = mt, minvol = mv, p = pp))
#         set.seed(sd)
#         g_r <- do.call(tesscovforest, bg)
#         set.seed(sd)
#         g_c <- do.call(tesscovforest, modifyList(bg, list(cpp = TRUE)))
#         expect_identical(g_c$imforest, g_r$imforest)
#         # full node-by-node tree comparison for one config per seed
#         if (mt == 7 && mv == 300 && pp == 0) {
#           for (t in seq_along(g_r$trees)) {
#             expect_identical(g_c$trees[[t]]$tree, g_r$trees[[t]]$tree)
#           }
#         }
#       }
#     }
#   }
# }


# Check the results are the same between the R code and Rcpp
dummy_cov <- function(n) {

nr <- sample(5:50, size= 1, replace = FALSE)
nc <- sample(5:50, size = 1, replace = FALSE)

x1 <- sample(0:floor(nr/2), size = 1)
x2 <- sample((x1+1):nr, size= 1)   
y1 <- sample(0:floor(nc/2), size = 1)
y2 <- sample((y1+1):nc, size= 1) 
output <- replicate(n, spatstat.random::rnoise(rgen = rnorm, 
                        w = spatstat.geom::owin(c(x1,x2), c(y1, y2)), 
                        mean=2, sd=2),
                        simplify=FALSE)

return(output)

}

# Fresh random state with no seed fixed: with .Random.seed absent, R
# reseeds from the clock/process id, so testcov and X below are a new
# random realisation on every run of the file.
if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
  rm(".Random.seed", envir = .GlobalEnv)
}

testcov <- dummy_cov(n = sample(5:30, size=1))
testarea <- spatstat.geom::area(testcov[[1]])
bench <- list(
  X = spatstat.random::rpoispp(lambda = 100*abs(testcov[[1]]/mean(abs(testcov[[1]])))/testarea),
  listcovariates = testcov,
  Ntree = 5,
  minpts = 1,
  minvol = testarea/10,
  mtry = 7,
  p = 0,
  score = "lcv",
  parallel = FALSE
)

grid_mtry <- ceiling(length(testcov)/c(1,2,5))
grid_minvol <- c(testarea/5, testarea/10, testarea/20)
grid_p <- c(0, 0.5, 0.8)
# No seed is fixed here: testcov, X and all draws below are a fresh random
# realisation on every run of the file. To compare the R and cpp paths on
# the SAME realisation, the RNG state is snapshotted before the R run and
# restored before the cpp run (the R path consumes the stream: bootstrap +
# rand_covar draws), so the cpp run replays identical draws without pinning
# which draws they are. The state lives in .GlobalEnv, hence the explicit
# get/assign: tinytest evaluates this file in a child environment of the
# global env, so a plain `.Random.seed <-` would only create a local copy.
for (mt in grid_mtry) {
  for (mv in grid_minvol) {
    for (pp in grid_p) {
      bg <- modifyList(bench, list(Ntree = 3, mtry = mt, minvol = mv, p = pp))
      rng_state <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      g_r <- do.call(tesscovforest, bg)
      assign(".Random.seed", rng_state, envir = .GlobalEnv)
      g_c <- do.call(tesscovforest, modifyList(bg, list(cpp = TRUE)))
      expect_identical(g_c$imforest, g_r$imforest)
    }
  }
}




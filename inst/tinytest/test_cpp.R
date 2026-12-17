# Tests for the C++ tree growth used when cpp = TRUE in tesscovforest() /
# spforest(). All random draws stay in R (same order as the R path), so with
# the same seed the C++ path must give results identical to the R path.

# Skip cleanly when run against an installed spforest that predates the cpp
# argument (e.g. the CRAN release) instead of failing with "unused argument"
if (!"cpp" %in% names(formals(spforest::tesscovforest))) {
  exit_file("installed spforest has no cpp argument")
}

bench <- list(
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

# Grid over seeds, mtry, minvol and p: cpp = TRUE must give the same imforest
# as the R path for every combination (Ntree kept small to bound the runtime)
grid_seeds <- sample.int(5000, size = 3)
grid_mtry <- c(1, 7, 15)
grid_minvol <- c(300, 1000, 10000)
grid_p <- c(0, 0.5, 0.8)
for (sd in grid_seeds) {
  for (mt in grid_mtry) {
    for (mv in grid_minvol) {
      for (pp in grid_p) {
        bg <- modifyList(bench, list(Ntree = 3, minpts = 50, mtry = mt, minvol = mv, p = pp))
        set.seed(sd)
        g_r <- do.call(tesscovforest, bg)
        set.seed(sd)
        g_c <- do.call(tesscovforest, modifyList(bg, list(cpp = TRUE)))
        expect_identical(g_c$imforest, g_r$imforest)
        # full node-by-node tree comparison for one config per seed
        if (mt == 7 && mv == 300 && pp == 0) {
          for (t in seq_along(g_r$trees)) {
            expect_identical(g_c$trees[[t]]$tree, g_r$trees[[t]]$tree)
          }
        }
      }
    }
  }
}


# parallel with cpp = TRUE: reproducible under a fixed future.seed
future::plan("multisession", workers = 2)
bp <- modifyList(bench, list(Ntree = 4, parallel = 298L))
p1 <- do.call(tesscovforest, modifyList(bp, list(cpp = TRUE)))
p2 <- do.call(tesscovforest, modifyList(bp, list(cpp = TRUE)))
future::plan("sequential")
expect_identical(p1$imforest, p2$imforest)
expect_length(p1$trees, 4)

# Deep trees (small minpts/minvol): the whole tree lists (all node fields,
# nodeCov/nodeValpts included) are identical to the R path, node by node
bd <- modifyList(bench, list(Ntree = 3, minpts = 20, minvol = 300))
set.seed(7)
d_r <- do.call(tesscovforest, bd)
set.seed(7)
d_c <- do.call(tesscovforest, modifyList(bd, list(cpp = TRUE)))
expect_identical(d_c$imforest, d_r$imforest)
for (t in seq_along(d_r$trees)) {
  expect_identical(d_c$trees[[t]]$tree, d_r$trees[[t]]$tree)
}



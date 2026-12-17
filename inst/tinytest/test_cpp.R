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

# cpp = TRUE gives the same forest as the R implementation, same seed
set.seed(2024)
f_r <- do.call(tesscovforest, bench)
set.seed(2024)
f_c <- do.call(tesscovforest, modifyList(bench, list(cpp = TRUE)))
expect_true(inherits(f_c, "spforest"))
expect_identical(f_c$imforest, f_r$imforest)
expect_length(f_c$trees, bench$Ntree)

# default remains the R path
set.seed(2024)
f_d <- do.call(tesscovforest, bench)
expect_identical(f_d$imforest, f_r$imforest)

# thinning path (p > 0)
bt <- modifyList(bench, list(
  p = 1 / 2, randmtry = TRUE, mtry = 1 / 3,
  threshold = spatstat.geom::area(spatstat.data::bei) / 2^4
))
set.seed(99)
g_r <- do.call(tesscovforest, bt)
set.seed(99)
g_c <- do.call(tesscovforest, modifyList(bt, list(cpp = TRUE)))
expect_identical(g_c$imforest, g_r$imforest)

# spforest() passes cpp through to tesscovforest()
set.seed(2024)
s_r <- do.call(spforest, bench)
set.seed(2024)
s_c <- do.call(spforest, modifyList(bench, list(cpp = TRUE)))
expect_identical(s_c$imforest, s_r$imforest)

# parallel with cpp = TRUE: reproducible under a fixed future.seed
future::plan("multisession", workers = 2)
bp <- modifyList(bench, list(Ntree = 4, parallel = 42L))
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

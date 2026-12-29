if (!requireNamespace("spatstat.data", quietly = TRUE)) {
  exit_file("spatstat.data is required for these tests")
}

if (!"cpp" %in% names(formals(spforest::tesscovforest))) {
  exit_file("installed spforest has no cpp argument")
}

compare_forest <- function(args) {
  set.seed(101)
  r <- do.call(tesscovforest, args)
  set.seed(101)
  cpp <- do.call(tesscovforest, c(args, list(cpp = TRUE)))
  expect_identical(cpp$imforest, r$imforest)
  expect_identical(cpp$trees, r$trees)
}

base <- list(
  X = spatstat.data::bei,
  listcovariates = spatstat.data::bei.extra,
  Ntree = 1,
  minpts = 100,
  mtry = 2,
  parallel = FALSE
)

for (score in c("lcv", "lcv2", "ent", "ise", "isecv")) {
  compare_forest(modifyList(base, list(score = score)))
}

compare_forest(modifyList(base, list(minpts = 10000)))

covs <- spatstat.data::bei.extra
covs[[1]]$v[1:20] <- NA
covs[[2]]$v[21:40] <- NA
na_base <- modifyList(base, list(listcovariates = covs))

for (score in c("lcv", "lcv2", "ent", "ise", "isecv")) {
  compare_forest(modifyList(na_base, list(score = score)))
}

for (p in c(0.5, 0.8)) {
  compare_forest(modifyList(na_base, list(p = p)))
}

valpts <- lapply(covs, function(i) i[spatstat.data::bei, drop = FALSE])
expect_equal(unname(lengths(valpts)), rep(spatstat.data::bei$n, 2))
expect_true(anyNA(valpts[[1]]))
expect_true(anyNA(valpts[[2]]))

future::plan("multisession", workers = 2)
par_args <- modifyList(base, list(
  listcovariates = beisoilres,
  Ntree = 2,
  minpts = 50,
  parallel = 298L,
  cpp = TRUE
))
p1 <- do.call(tesscovforest, par_args)
p2 <- do.call(tesscovforest, par_args)
future::plan("sequential")
expect_identical(p1$imforest, p2$imforest)
expect_length(p1$trees, 2)

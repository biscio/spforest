if (!requireNamespace("spatstat.data", quietly = TRUE)) {
  exit_file("spatstat.data is required for these tests")
}

# Tests for spforest:::run_forest_trees(), is_valid_future_seed() and the
# parallel / verbose options of tessforest() and tesscovforest().

X <- spatstat.data::bei
covs <- spatstat.data::bei.extra

# is_valid_future_seed ----------------------------------------------------


expect_true(is_valid_future_seed(NULL))
expect_true(is_valid_future_seed(TRUE))
expect_true(is_valid_future_seed(FALSE))
expect_true(is_valid_future_seed(42L))
expect_true(is_valid_future_seed(c(10407L, 1L, 2L, 3L, 4L, 5L, 6L)))
expect_true(is_valid_future_seed(c(10407, 1, 2, 3, 4, 5, 6)))
expect_false(is_valid_future_seed(c(10407, 1, 2, 3, 4, 5, Inf)))
expect_false(is_valid_future_seed(c(FALSE, TRUE)))
expect_false(is_valid_future_seed(c(10408L, 1L, 2L, 3L, 4L, 5L, 6L)))
expect_false(is_valid_future_seed(c(1L, 2L)))
expect_false(is_valid_future_seed("a"))

# run_forest_trees: sequential --------------------------------------------

future::plan("sequential")

out_seq <- spforest:::run_forest_trees(1:4, tree_fun = function(i) i^2, parallel = FALSE)
expect_equal(out_seq, list(1, 4, 9, 16))

## invalid parallel value errors
expect_error(spforest:::run_forest_trees(1:2, tree_fun = function(i) i, parallel = c(1, 2)))

## parallel requested but no backend registered -> error
expect_error(spforest:::run_forest_trees(1:2, tree_fun = function(i) i, parallel = TRUE),
             pattern = "no parallel backend")

## parallel = FALSE while a backend is active -> message, still sequential
future::plan("multisession", workers = 2)
expect_message(
  out_msg <- spforest:::run_forest_trees(1:3, tree_fun = function(i) i + 1, parallel = FALSE)
)
expect_equal(out_msg, list(2, 3, 4))

# run_forest_trees: parallel with seed ------------------------------------

out_par1 <- spforest:::run_forest_trees(1:4, tree_fun = function(i) stats::runif(1), parallel = 123L)
out_par2 <- spforest:::run_forest_trees(1:4, tree_fun = function(i) stats::runif(1), parallel = 123L)
expect_equal(unlist(out_par1), unlist(out_par2)) # same seed -> same results
expect_length(out_par1, 4)

## verbose = TRUE should not change the result (progressr only in Suggests)
if (requireNamespace("progressr", quietly = TRUE)) {
  out_verb <- spforest:::run_forest_trees(1:3, tree_fun = function(i) i * 10,
                               parallel = 7L, verbose = TRUE)
  expect_equal(out_verb, list(10, 20, 30))
}

future::plan("sequential")

# tessforest --------------------------------------------------------------

tf_seq <- tessforest(X = X, Ntree = 2, gamma = 30, parallel = FALSE)
expect_true(inherits(tf_seq, "spforest"))
expect_length(tf_seq$tesselations, 2)

future::plan("multisession", workers = 2)
tf_par1 <- tessforest(X = X, Ntree = 3, gamma = 30, parallel = 123L)
tf_par2 <- tessforest(X = X, Ntree = 3, gamma = 30, parallel = 123L)
expect_equal(tf_par1$imforest, tf_par2$imforest) # reproducible under a fixed seed
future::plan("sequential")

expect_error(tessforest(X = X, Ntree = 2, gamma = 30, parallel = TRUE),
             pattern = "no parallel backend")

# tesscovforest -----------------------------------------------------------

tcf_seq <- tesscovforest(X = X, listcovariates = covs, Ntree = 2,
                         minpts = 500, mtry = 1, parallel = FALSE)
expect_true(inherits(tcf_seq, "spforest"))
expect_length(tcf_seq$trees, 2)

future::plan("multisession", workers = 2)
tcf_par1 <- tesscovforest(X = X, listcovariates = covs, Ntree = 2,
                          minpts = 500, mtry = 1, parallel = 42L)
tcf_par2 <- tesscovforest(X = X, listcovariates = covs, Ntree = 2,
                          minpts = 500, mtry = 1, parallel = 42L)
expect_equal(tcf_par1$imforest, tcf_par2$imforest)
future::plan("sequential")

expect_error(tesscovforest(X = X, listcovariates = covs, Ntree = 2,
                           minpts = 500, mtry = 1, parallel = TRUE),
             pattern = "no parallel backend")

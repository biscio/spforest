if (!requireNamespace("spatstat.data", quietly = TRUE)) {
  exit_file("spatstat.data is required for these tests")
}

# Tests for spforest:::new_node(), the node constructor used by tesscovtree().

node <- spforest:::new_node(
  nodeID = 7,
  nodeCov = list(a = 1:4),
  nodeValpts = list(1:4),
  nX = 42,
  areaX = 100,
  intensity_pred = 0.42
)

expect_equal(
  names(node),
  c(
    "nodeID", "nodeCov", "nodeValpts", "left_daughter", "right_daughter",
    "nX", "areaX", "split_var", "split_val", "status", "intensity_pred",
    "already_split", "whystop", "scrsplit", "scrdcr"
  )
)

expect_equal(node$nodeID, 7)
expect_equal(node$nX, 42)
expect_equal(node$areaX, 100)
expect_equal(node$intensity_pred, 0.42)
expect_equal(node$nodeCov, list(a = 1:4))
expect_equal(node$nodeValpts, list(1:4))

# defaults of a fresh node
expect_true(is.na(node$left_daughter))
expect_true(is.na(node$right_daughter))
expect_true(is.na(node$split_var))
expect_true(is.na(node$split_val))
expect_equal(node$status, 1)
expect_false(node$already_split)
expect_null(node$whystop)
expect_true(is.na(node$scrsplit))
expect_true(is.na(node$scrdcr))

# every node of a real tree has the same fields (guard against field drift)
vecval0 <- lapply(spatstat.data::bei.extra, FUN = function(i) {
  c(spatstat.geom::as.matrix.im(i))
})
arbre <- tesscovtree(
  X = spatstat.data::bei,
  vecval = vecval0,
  areapixel = beisoilres[[1]]$xstep * beisoilres[[1]]$ystep,
  dimcov = beisoilres[[1]]$dim,
  covrangex = beisoilres[[1]]$xrange,
  covrangey = beisoilres[[1]]$yrange,
  listcovariates = spatstat.data::bei.extra,
  mtry = 1,
  minpts = 500
)
field_sets <- lapply(arbre$tree, function(nd) sort(names(nd)))
expect_length(unique(field_sets), 1)

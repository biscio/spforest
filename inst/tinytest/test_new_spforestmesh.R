# Tests for spforest:::new_spforestmesh(), the internal constructor shared by
# Math.spforestmesh() and Ops.spforestmesh().

mesh <- list(vb = matrix(0, nrow = 4, ncol = 3), it = matrix(1:3, nrow = 3, ncol = 1))
pp <- matrix(1:6, ncol = 3)
tridensity <- c(0.1, 0.2, 0.3)

obj <- spforest:::new_spforestmesh(tridensity, mesh, pp)
expect_equal(class(obj), "spforestmesh")
expect_equal(obj$tridensity, tridensity)
expect_identical(obj$mesh, mesh)
expect_identical(obj$pp, pp)

# the Math and Ops methods build their result through this constructor:
# log() and + transform tridensity and keep the class/mesh/pp
log_obj <- log(obj)
expect_equal(class(log_obj), "spforestmesh")
expect_equal(log_obj$tridensity, log(tridensity))
expect_identical(log_obj$mesh, mesh)
expect_identical(log_obj$pp, pp)

plus_obj <- obj + 1
expect_equal(class(plus_obj), "spforestmesh")
expect_equal(plus_obj$tridensity, tridensity + 1)

# Ops with another spforestmesh operates element-wise on tridensity
obj2 <- spforest:::new_spforestmesh(c(1, 1, 1), mesh, pp)
expect_equal((obj + obj2)$tridensity, tridensity + 1)

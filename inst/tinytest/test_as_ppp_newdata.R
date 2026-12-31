# Tests for spforest:::as_ppp_newdata(), the internal helper shared by
# predict.spforest(), predict.sptree() and predicttree(). It coerces
# newdata (NULL / length-2 vector / 2-col matrix / ppp) into a ppp on the
# window of object$X.

# No set.seed: assertions use fixed coordinates inside X's window and
# compare against object$X itself, so they hold for any random pattern.
X <- spatstat.random::rpoispp(20, win = spatstat.geom::owin(c(0, 10), c(0, 10)))
object <- list(X = X)

# NULL falls back to the original point pattern
expect_identical(spforest:::as_ppp_newdata(NULL, object), X)

# a ppp is returned as-is
p <- spatstat.random::rpoispp(5, win = X$window)
expect_identical(spforest:::as_ppp_newdata(p, object), p)

# an empty ppp yields NULL
p0 <- spatstat.geom::ppp(numeric(0), numeric(0), window = X$window)
expect_null(spforest:::as_ppp_newdata(p0, object))

# a length-2 vector c(x, y) becomes a single-point ppp
out_vec <- spforest:::as_ppp_newdata(c(1, 2), object)
expect_true(spatstat.geom::is.ppp(out_vec))
expect_equal(out_vec$n, 1)
expect_equal(out_vec$x, 1)
expect_equal(out_vec$y, 2)
expect_equal(out_vec$window, X$window)

# a two-column matrix becomes a multi-point ppp
m <- cbind(c(1, 2, 3), c(4, 5, 6))
out_mat <- spforest:::as_ppp_newdata(m, object)
expect_true(spatstat.geom::is.ppp(out_mat))
expect_equal(out_mat$n, 3)
expect_equal(out_mat$x, c(1, 2, 3))
expect_equal(out_mat$y, c(4, 5, 6))

# vectors that are not of length 2 are an error (a length-1 vector used to
# silently produce an empty pattern)
expect_error(spforest:::as_ppp_newdata(c(1), object))
expect_error(spforest:::as_ppp_newdata(c(1, 2, 3), object))

# matrices without exactly two columns are an error
expect_error(spforest:::as_ppp_newdata(cbind(c(1, 2)), object))
expect_error(spforest:::as_ppp_newdata(cbind(c(1, 2), c(3, 4), c(5, 6)), object))

# anything else is an error
expect_error(spforest:::as_ppp_newdata(list(a = 1), object))

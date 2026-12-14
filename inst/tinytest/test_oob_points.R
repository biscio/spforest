# Tests for spforest:::oob_points(), the internal helper shared by
# OOBscr(), OOBppmscr() and importance(). It returns the indices (in
# seq_len(forest$X$n)) of the out-of-bag points for tree i.

X <- spatstat.random::rpoispp(50)
n <- X$n # rpoispp(50) gives a Poisson count, not exactly 50 points

# --- bootstrap case (p = 0): pt_intree[[i]] holds sampled indices ---
inbag <- sample.int(n, size = n, replace = TRUE)
forest_boot <- list(X = X, p = 0, pt_intree = list(inbag))
expect_equal(
  spforest:::oob_points(forest_boot, 1),
  setdiff(seq_len(n), unique(inbag))
)

# all points drawn in the bootstrap -> integer(0)
forest_allboot <- list(X = X, p = 0, pt_intree = list(seq_len(n)))
expect_equal(spforest:::oob_points(forest_allboot, 1), integer(0))

# --- thinning case (p > 0): pt_intree[[i]] is a 0/1 vector ---
keep <- stats::rbinom(n, size = 1, prob = 0.5)
forest_thin <- list(X = X, p = 0.5, pt_intree = list(keep))
expect_equal(spforest:::oob_points(forest_thin, 1), which(keep != 1))

# all points kept -> integer(0)
forest_allkeep <- list(X = X, p = 0.5, pt_intree = list(rep(1, n)))
expect_equal(spforest:::oob_points(forest_allkeep, 1), integer(0))

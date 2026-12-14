# Tests for spforest:::sample_faces_barycentric(), the internal helper shared
# by dummypponmesh() and sample_points_manifold(). It samples n faces
# (optionally with probabilities prob) and draws one uniform point per face
# via random barycentric coordinates, returning an n x 3 matrix.

# a single planar triangle
vertices <- rbind(c(0, 0, 0), c(1, 0, 0), c(0, 1, 0))
faces <- matrix(c(1L, 2L, 3L), nrow = 1)

pts <- spforest:::sample_faces_barycentric(vertices, faces, n = 500)
expect_equal(dim(pts), c(500, 3))
expect_true(all(pts[, 3] == 0))                    # planar triangle
expect_true(all(pts[, 1] >= 0 & pts[, 2] >= 0))    # barycentric >= 0
expect_true(all(pts[, 1] + pts[, 2] <= 1 + 1e-12)) # inside the triangle

# n = 1 still returns a 1 x 3 matrix (vapply keeps the matrix shape)
expect_equal(
  dim(spforest:::sample_faces_barycentric(vertices, faces, n = 1)),
  c(1, 3)
)

# prob selects the faces: two triangles, face 1 in the z = 0 plane,
# face 2 using vertex (2, 2, 2) so its points have z > 0 almost surely
vertices2 <- rbind(c(0, 0, 0), c(1, 0, 0), c(0, 1, 0), c(2, 2, 2))
faces2 <- rbind(c(1L, 2L, 3L), c(1L, 2L, 4L))

pts_face1 <- spforest:::sample_faces_barycentric(vertices2, faces2, n = 200, prob = c(1, 0))
expect_true(all(pts_face1[, 3] == 0))

pts_face2 <- spforest:::sample_faces_barycentric(vertices2, faces2, n = 200, prob = c(0, 1))
expect_true(all(pts_face2[, 3] >= 0))
expect_true(mean(pts_face2[, 3]) > 0)

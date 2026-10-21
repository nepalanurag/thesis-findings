test_that("define_groups returns a valid partition", {
  X <- sim_blocks(60, 40, 4, 0.6, seed = 1)
  g <- define_groups(X)
  expect_length(g, ncol(X))
  expect_named(g, colnames(X))
  # every feature assigned exactly once, groups are 1..k with no gaps
  expect_true(all(sort(unique(g)) == seq_len(max(g))))
  expect_true(all(table(g) > 0))
})

test_that("consensus_groups is reproducible and a valid partition", {
  X <- sim_blocks(60, 40, 4, 0.6, seed = 1)
  g1 <- consensus_groups(X, B = 3, seed = 7)
  g2 <- consensus_groups(X, B = 3, seed = 7)
  expect_identical(g1, g2)
  expect_length(g1, ncol(X))
  expect_named(g1, colnames(X))
  expect_true(all(sort(unique(g1)) == seq_len(max(g1))))
})

test_that("group_pen_from_z returns mean-1 positive multipliers per group", {
  X <- sim_blocks(60, 40, 4, 0.6, seed = 1)
  y <- rbinom(60, 1, 0.5)
  g <- define_groups(X)
  w <- group_pen_from_z(setNames(rnorm(40), colnames(X)), g)
  expect_true(all(w > 0))
  expect_equal(mean(w), 1, tolerance = 1e-8)
  expect_named(w, as.character(sort(unique(g))))
  # adaptive versions agree in structure
  w1 <- valid_adaptive_pen(X, y, g)
  w2 <- shrunk_adaptive_pen(X, y, g)
  expect_equal(length(w1), length(unique(g)))
  expect_equal(length(w2), length(unique(g)))
  expect_true(all(w1 > 0) && all(w2 > 0))
})

test_that("perm_select on independent noise selects nothing", {
  # Independent null features: the decoy filter should kill everything.
  set.seed(11)
  X <- matrix(rnorm(80 * 40), 80, 40)
  colnames(X) <- paste0("G", 1:40)
  y <- rbinom(80, 1, 0.5)
  g <- define_groups(X)
  w <- valid_adaptive_pen(X, y, g)
  r <- perm_select(X, y, n_perm = 10, groups = g, gpen = w,
                   q = 0.10, cutoff = 0.5, tag = "test")
  expect_length(r$sel, 0)
  expect_named(r$freq, colnames(X))
  expect_true(all(r$freq >= 0 & r$freq <= 1))
})

test_that("perm_select recovers strong planted signals", {
  X <- sim_blocks(120, 80, 4, 0.7, seed = 42)
  eta <- X[, 1:6] %*% rep(1.2, 6)
  y <- rbinom(120, 1, 1 / (1 + exp(-eta)))
  g <- define_groups(X)
  w <- valid_adaptive_pen(X, y, g)
  r <- perm_select(X, y, n_perm = 10, groups = g, gpen = w,
                   q = 0.10, cutoff = 0.5, tag = "test")
  true <- paste0("G", 1:6)
  expect_gte(mean(true %in% r$sel), 2 / 3)
})

test_that("stab_select runs and recovers strong planted signals", {
  X <- sim_blocks(150, 60, 4, 0.7, seed = 5)
  eta <- X[, 1:6] %*% rep(2.0, 6)
  y <- rbinom(150, 1, 1 / (1 + exp(-eta)))
  g <- consensus_groups(X, B = 5, seed = 5)
  w <- shrunk_adaptive_pen(X, y, g)
  r <- stab_select(X, y, g, w, B = 6, inner_perm = 10,
                   inner_cut = 0.4, pi_thr = 0.5, seed = 5)
  expect_true(all(r$sel %in% colnames(X)))
  expect_named(r$freq, colnames(X))
  expect_gte(mean(paste0("G", 1:6) %in% r$sel), 2 / 3)
})

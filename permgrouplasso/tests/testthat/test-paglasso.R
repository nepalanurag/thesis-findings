test_that("paglasso fast recovers planted block signals", {
  X <- sim_blocks(120, 80, 4, 0.7, seed = 42)
  eta <- X[, 1:6] %*% rep(1.2, 6)
  y <- rbinom(120, 1, 1 / (1 + exp(-eta)))
  r <- paglasso(X, y, method = "fast", n_perm = 10, seed = 42)
  true <- paste0("G", 1:6)
  expect_gte(mean(true %in% r$selected), 2 / 3)
  expect_equal(r$method, "fast")
  expect_named(r$groups, colnames(X))
  expect_true(mean(r$weights) - 1 < 1e-8)
  expect_named(r$freq, colnames(X))
})

test_that("jaccard and pairwise_jaccard behave", {
  expect_equal(jaccard(c("a", "b"), c("b", "c")), 1 / 3)
  expect_equal(jaccard(character(0), character(0)), 1)
  expect_equal(jaccard("a", "a"), 1)
  expect_equal(
    pairwise_jaccard(list(c("a", "b"), c("b", "c"), c("a", "b"))),
    mean(c(1 / 3, 1, 1 / 3))
  )
})

test_that("enrichment finds an over-represented set", {
  universe <- paste0("G", 1:200)
  sigs <- list(
    SetA = paste0("G", 1:20),
    SetB = paste0("G", 101:120)
  )
  sel <- paste0("G", 1:15)  # 15 of 20 from SetA
  e <- enrichment(sel, universe, signatures = sigs)
  expect_equal(nrow(e), 2)
  expect_true(e$p[e$signature == "SetA"] < e$p[e$signature == "SetB"])
  expect_equal(e$overlap[e$signature == "SetA"], 15)
})

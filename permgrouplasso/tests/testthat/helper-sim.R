# Shared synthetic data generator for the tests: correlated blocks.
# Each block has within-block correlation ~rho.
sim_blocks <- function(n, p, nblocks, rho, seed) {
  set.seed(seed)
  bs <- p / nblocks
  X <- matrix(rnorm(n * p), n, p)
  for (b in seq_len(nblocks)) {
    idx <- ((b - 1) * bs + 1):(b * bs)
    shared <- rnorm(n)
    X[, idx] <- sqrt(rho) * shared + sqrt(1 - rho) * X[, idx]
  }
  colnames(X) <- paste0("G", seq_len(p))
  X
}

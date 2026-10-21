# Internal helpers shared across the package.

# Coerce to a numeric matrix and guarantee syntactically usable column names,
# which the grouping and selection code relies on (groups are named vectors).
check_X <- function(X) {
  X <- as.matrix(X)
  if (is.null(colnames(X)))
    colnames(X) <- paste0("V", seq_len(ncol(X)))
  storage.mode(X) <- "numeric"
  X
}

# Binary 0/1 response. Accepts numeric 0/1 or a two-level factor
# (second level is treated as the event).
check_y <- function(y) {
  if (is.factor(y)) {
    if (nlevels(y) != 2L) stop("y must be binary (two levels)")
    y <- as.integer(y) - 1L
  }
  y <- as.integer(y)
  if (!all(y %in% c(0L, 1L)) || anyNA(y))
    stop("y must contain only 0/1 values")
  y
}

#' Correlation-based feature groups
#'
#' Partition features into groups by hierarchical clustering (Ward.D2) of a
#' Spearman-correlation distance matrix, `1 - |rho|`. Co-expressed features
#' (e.g. genes in a pathway) land in the same group so the group lasso can
#' select them as a unit. The number of groups is `max(1, round(p / 8))`.
#'
#' @param X Numeric feature matrix with observations in rows and features in
#'   columns.
#' @return Named integer vector of group labels, one per column of `X`.
#' @export
define_groups <- function(X) {
  X <- check_X(X)
  cm <- suppressWarnings(stats::cor(X, method = "spearman"))
  cm[is.na(cm)] <- 0
  dm <- stats::as.dist(1 - abs(cm))
  hc <- stats::hclust(dm, method = "ward.D2")
  k <- max(1L, round(ncol(X) / 8))
  stats::cutree(hc, k = k)
}

#' Consensus groups across bootstrap clusterings (S1)
#'
#' Stabilize the group structure by averaging the absolute Spearman
#' correlation matrix over `B` bootstrap resamples of the observations and
#' clustering once. No labels are used: group structure is treated as a
#' property of the feature space, not of any particular split. The resulting
#' groups are fixed for every downstream run and permutation.
#'
#' @param X Numeric feature matrix, observations in rows.
#' @param B Number of bootstrap resamples. Default 10.
#' @param seed Random seed for reproducibility.
#' @return Named integer vector of group labels, one per column of `X`.
#' @export
consensus_groups <- function(X, B = 10, seed = 1) {
  X <- check_X(X)
  set.seed(seed)
  n <- nrow(X); p <- ncol(X)
  cm_sum <- matrix(0, p, p)
  for (b in seq_len(B)) {
    bi <- sample(n, n, replace = TRUE)
    cm_sum <- cm_sum + abs(suppressWarnings(
      stats::cor(X[bi, , drop = FALSE], method = "spearman")))
  }
  cm_sum[is.na(cm_sum)] <- 0
  dm <- stats::as.dist(1 - cm_sum / B)
  k <- max(1L, round(p / 8))
  stats::cutree(stats::hclust(dm, method = "ward.D2"), k = k)
}

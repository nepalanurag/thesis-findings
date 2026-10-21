# Univariate logistic Wald z per feature. Failures (separation, constant
# features) map to 0, i.e. "no univariate signal".
univariate_wald_z <- function(X, y) {
  z <- apply(X, 2, function(xj) {
    f <- suppressWarnings(stats::glm(y ~ xj, family = stats::binomial()))
    s <- suppressWarnings(summary(f)$coefficients)
    if (nrow(s) < 2 || is.na(s[2, 3])) return(0)
    unname(s[2, 3])
  })
  names(z) <- colnames(X)
  z
}

#' Group penalties from univariate signal strength
#'
#' Convert per-feature univariate statistics into a group penalty multiplier:
#' `w_g = sqrt(|g|) / (1 + RMS(z_g))`, normalized to mean 1 across groups.
#' Groups carrying strong univariate signal get smaller penalties, so the
#' group lasso is steered toward outcome-relevant blocks instead of
#' penalizing purely by group size.
#'
#' @param z Named numeric vector of per-feature statistics (e.g. Wald z),
#'   names must match the feature names used in `groups`.
#' @param groups Named integer vector of group labels, as returned by
#'   [define_groups()] or [consensus_groups()].
#' @return Named numeric vector of penalty multipliers, one per group,
#'   with mean 1.
#' @export
group_pen_from_z <- function(z, groups) {
  ug <- sort(unique(groups))
  rms <- vapply(ug, function(g) {
    zj <- z[names(groups)[groups == g]]
    sqrt(mean(zj^2, na.rm = TRUE))
  }, numeric(1))
  gs <- vapply(ug, function(g) sum(groups == g), numeric(1))
  rp <- sqrt(gs) / (1 + rms)
  rp <- rp / mean(rp)
  stats::setNames(rp, ug)
}

#' Outcome-informed adaptive group penalties
#'
#' Fit a univariate logistic regression per feature, take the Wald z
#' statistic, and aggregate to group penalties via [group_pen_from_z()].
#'
#' @param X Numeric feature matrix, observations in rows.
#' @param y Binary 0/1 response vector.
#' @param groups Named integer group labels, as returned by
#'   [define_groups()] or [consensus_groups()].
#' @return Named numeric vector of penalty multipliers, one per group.
#' @export
valid_adaptive_pen <- function(X, y, groups) {
  X <- check_X(X); y <- check_y(y)
  z <- univariate_wald_z(X, y)
  group_pen_from_z(z, groups)
}

#' Shrunk adaptive group penalties (S2)
#'
#' As [valid_adaptive_pen()], but univariate z statistics are soft-thresholded
#' at `|z| = thr` before RMS aggregation, so weak-signal jitter stops shaking
#' the group penalties from run to run.
#'
#' @param X Numeric feature matrix, observations in rows.
#' @param y Binary 0/1 response vector.
#' @param groups Named integer group labels, as returned by
#'   [define_groups()] or [consensus_groups()].
#' @param thr Soft-threshold applied to `|z|`. Default 1.0.
#' @return Named numeric vector of penalty multipliers, one per group.
#' @export
shrunk_adaptive_pen <- function(X, y, groups, thr = 1.0) {
  X <- check_X(X); y <- check_y(y)
  z <- univariate_wald_z(X, y)
  zs <- sign(z) * pmax(0, abs(z) - thr)
  group_pen_from_z(zs, groups)
}

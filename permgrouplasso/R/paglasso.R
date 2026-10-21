#' Permutation-assisted group lasso: full pipeline
#'
#' Run the complete selection pipeline in one call:
#'
#' * `"full"`: [consensus_groups()] (S1) + [shrunk_adaptive_pen()] (S2) +
#'   [stab_select()] (S3). The stabilized pipeline used for the final analysis.
#' * `"fast"`: [define_groups()] + [valid_adaptive_pen()] + [perm_select()].
#'   A single-pass version for exploration and large screens.
#'
#' @param X Numeric feature matrix, observations in rows.
#' @param y Binary 0/1 response vector (or two-level factor).
#' @param method `"full"` (default) or `"fast"`.
#' @param n_perm Permutations for [perm_select()] (`"fast"` only).
#'   Default 25.
#' @param q FDR target for the permutation lambda rule. Default 0.10.
#' @param cutoff Keep features selected in at least this fraction of
#'   permutations (`"fast"` only). Default 0.5.
#' @param B Subsamples for [stab_select()] (`"full"` only). Default 30.
#' @param inner_perm Permutations per inner [perm_select()] call
#'   (`"full"` only). Default 15.
#' @param inner_cut Inner cutoff (`"full"` only). Default 0.4.
#' @param pi_thr Stability threshold (`"full"` only). Default 0.6.
#' @param groups Optional precomputed group labels; computed from `X` when
#'   `NULL`.
#' @param seed Random seed.
#' @return A list with `selected` (feature names), `freq` (selection
#'   frequencies), `groups` (group labels used), `weights` (group penalties
#'   used) and `method`.
#' @export
paglasso <- function(X, y, method = c("full", "fast"),
                     n_perm = 25, q = 0.10, cutoff = 0.5,
                     B = 30, inner_perm = 15, inner_cut = 0.4, pi_thr = 0.6,
                     groups = NULL, seed = 1) {
  method <- match.arg(method)
  X <- check_X(X); y <- check_y(y)
  if (method == "full") {
    if (is.null(groups)) groups <- consensus_groups(X, B = 10, seed = seed)
    gpen <- shrunk_adaptive_pen(X, y, groups)
    res <- stab_select(X, y, groups, gpen, B = B, inner_perm = inner_perm,
                       inner_cut = inner_cut, pi_thr = pi_thr, q = q,
                       seed = seed, tag = "paglasso")
  } else {
    if (is.null(groups)) groups <- define_groups(X)
    gpen <- valid_adaptive_pen(X, y, groups)
    res <- perm_select(X, y, n_perm = n_perm, groups = groups, gpen = gpen,
                       q = q, cutoff = cutoff, tag = "paglasso")
  }
  list(selected = res$sel, freq = res$freq, groups = groups,
       weights = gpen, method = method)
}

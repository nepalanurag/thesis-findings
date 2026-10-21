#' Permutation-assisted group-lasso selection
#'
#' Select features with a group lasso calibrated by permutation-decoy
#' controls. Each feature is augmented with a row-permuted copy ("control")
#' that preserves its marginal distribution while breaking the link to the
#' outcome. For each permutation, the regularization path is scanned and the
#' lambda maximizing the number of original discoveries is kept, subject to a
#' knockoff-plus style empirical FDR bound `(1 + #controls) / max(1,
#' #originals) <= q`. Features selected in at least `cutoff` of the
#' permutations are retained.
#'
#' The decoys are a heuristic, not model-X knockoffs: report empirical
#' selection frequencies and stability, not formal FDR guarantees. On pure
#' noise with strong correlation blocks, a null block can occasionally pass
#' the decoy filter, so judge selections on stability and external validation
#' (see [enrichment()]), not on selection alone.
#'
#' @param X Numeric feature matrix, observations in rows.
#' @param y Binary 0/1 response vector.
#' @param n_perm Number of permutations. Default 25.
#' @param groups Named integer group labels, as returned by
#'   [define_groups()] or [consensus_groups()].
#' @param gpen Named numeric group penalty multipliers, as returned by
#'   [group_pen_from_z()], [valid_adaptive_pen()] or [shrunk_adaptive_pen()].
#' @param q FDR target for the per-permutation lambda rule. Default 0.10.
#' @param cutoff Keep features selected in at least this fraction of
#'   permutations. Default 0.5.
#' @param tag Label used in the progress message. Default "perm".
#' @param logmsg Optional logging function like `function(fmt, ...)`.
#' @return A list with `sel` (selected feature names) and `freq` (named
#'   numeric vector of selection frequencies over the permutations).
#' @export
perm_select <- function(X, y, n_perm = 25, groups, gpen, q = 0.10,
                        cutoff = 0.5, tag = "perm", logmsg = NULL) {
  X <- check_X(X); y <- check_y(y)
  p <- ncol(X); fn <- colnames(X)
  kg <- groups + max(groups)
  fp <- c(gpen, gpen)
  hits <- c(); nperm_used <- 0
  for (k in seq_len(n_perm)) {
    Xk <- X[sample(nrow(X)), , drop = FALSE]
    fit <- suppressWarnings(grpreg::grpreg(cbind(X, Xk), y,
      group = c(groups, kg), penalty = "grLasso", family = "binomial",
      group.multiplier = fp, nlambda = 50, lambda.min = 0.05))
    b <- as.matrix(fit$beta[-1, , drop = FALSE])
    n_o <- colSums(abs(b[1:p, , drop = FALSE]) > 0)
    n_c <- colSums(abs(b[(p + 1):(2 * p), , drop = FALSE]) > 0)
    fdr_hat <- (1 + n_c) / pmax(1, n_o)
    ok <- which(fdr_hat <= q & n_o > 0)
    if (!length(ok)) next
    nperm_used <- nperm_used + 1
    j <- ok[which.max(n_o[ok])]
    si <- which(abs(b[1:p, j]) > 0)
    if (length(si)) hits <- c(hits, rownames(b)[si])
  }
  fc <- stats::setNames(rep(0, p), fn)
  ct <- table(hits)
  fc[names(ct)] <- ct
  fr <- fc / n_perm
  if (!is.null(logmsg)) logmsg("[%s] perms voting: %d/%d", tag, nperm_used, n_perm)
  list(sel = names(fr)[fr >= cutoff], freq = fr)
}

#' Stability selection wrapper (S3)
#'
#' Run [perm_select()] on complementary pairs of half-subsamples (B/2 random
#' splits, both halves used) with fixed groups and penalties, and keep
#' features selected in at least `pi_thr` of the B subsamples. Subsampling
#' turns sampling variation into the selection criterion, which is what
#' stabilizes the final set across data splits.
#'
#' @param X Numeric feature matrix, observations in rows.
#' @param y Binary 0/1 response vector.
#' @param groups Named integer group labels (fixed, e.g. from
#'   [consensus_groups()]).
#' @param gpen Named numeric group penalty multipliers (fixed, e.g. from
#'   [shrunk_adaptive_pen()]).
#' @param B Number of subsamples (must be even). Default 30.
#' @param inner_perm Permutations per [perm_select()] call. Default 15.
#' @param inner_cut Cutoff passed to the inner [perm_select()] calls.
#'   Default 0.4.
#' @param pi_thr Keep features selected in at least this fraction of the B
#'   subsamples. Default 0.6.
#' @param q FDR target passed to the inner [perm_select()] calls.
#'   Default 0.10.
#' @param seed Random seed.
#' @param tag Label for progress messages. Default "S3".
#' @return A list with `sel` (selected feature names) and `freq` (named
#'   numeric vector of selection frequencies over the B subsamples).
#' @export
stab_select <- function(X, y, groups, gpen, B = 30, inner_perm = 15,
                        inner_cut = 0.4, pi_thr = 0.6, q = 0.10,
                        seed = 1, tag = "S3") {
  X <- check_X(X); y <- check_y(y)
  set.seed(seed)
  n <- nrow(X); p <- ncol(X); fn <- colnames(X)
  votes <- stats::setNames(rep(0, p), fn)
  half <- floor(n / 2)
  for (b in seq_len(B / 2)) {
    prm <- sample(n)
    for (s in list(prm[1:half], prm[(half + 1):n])) {
      sel <- perm_select(X[s, , drop = FALSE], y[s], inner_perm, groups, gpen,
                         q, inner_cut, paste0(tag, "-sub"))$sel
      votes[sel] <- votes[sel] + 1
    }
  }
  list(sel = names(votes)[votes / B >= pi_thr], freq = votes / B)
}

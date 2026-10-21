# Built-in biological yardsticks (breast cancer). `enrichment()` accepts any
# named list of gene sets instead.
BUILTIN_SIGS <- list(
  PAM50 = c("ACTR3B","ANLN","BAG1","BCL2","BIRC5","BLVRA","CCNB1","CCNE1",
    "CDC20","CDC6","CDH3","CENPF","CEP55","CXXC5","EGFR","ERBB2","ESR1","EXO1",
    "FGFR4","FOXA1","FOXC1","GPR160","GRB7","KIF2C","KRT14","KRT17","KRT5",
    "MAPT","MDM2","MELK","MIA","MKI67","MLPH","MMP11","MYBL2","MYC","NAT1",
    "NDC80","NUF2","ORC6","PGR","PHGDH","PTTG1","RRM2","SFRP1","SLC39A6",
    "TMEM45B","TYMS","UBE2C","UBE2T"),
  OncotypeDX = c("MKI67","AURKA","BIRC5","CCNB1","MYBL2","ERBB2","GRB7","ESR1",
    "PGR","BCL2","SCUBE2","MMP9","MMP11","CTSV","GSTM1","CD68","BAG1","ACTB",
    "GAPDH","RPLP0","GUSB","TFRC")
)

strip_prefix <- function(x) sub("^METH_", "", x)

#' Jaccard similarity of two selected sets
#'
#' @param a,b Character vectors of selected feature names.
#' @return |a cap b| / |a cup b|; 1 if both are empty.
#' @export
jaccard <- function(a, b) {
  u <- length(union(a, b))
  if (!u) return(1)
  length(intersect(a, b)) / u
}

#' Mean pairwise Jaccard over a list of selected sets
#'
#' The stability metric: run the selector on several data splits and average
#' the Jaccard similarity over all pairs of selected sets.
#'
#' @param sel_list List of character vectors of selected feature names.
#' @return Mean pairwise Jaccard similarity.
#' @export
pairwise_jaccard <- function(sel_list) {
  cmb <- utils::combn(length(sel_list), 2)
  mean(apply(cmb, 2, function(ii) jaccard(sel_list[[ii[1]]], sel_list[[ii[2]]])))
}

#' Hypergeometric signature enrichment
#'
#' Test each gene set for over-representation in the selected features with a
#' one-sided hypergeometric test. Feature names are matched after stripping a
#' leading `"METH_"` prefix, so methylation probes mapped to genes compare
#' correctly; the background is the tested universe.
#'
#' @param sel Character vector of selected feature names.
#' @param universe Character vector of all tested feature names (background).
#' @param signatures Named list of character vectors (gene sets). Defaults to
#'   the built-in PAM50 and Oncotype DX breast-cancer signatures.
#' @return A data.frame with one row per signature: `signature`, `overlap`,
#'   `sig_in_universe`, `selected`, and hypergeometric `p`.
#' @export
enrichment <- function(sel, universe, signatures = NULL) {
  if (is.null(signatures)) signatures <- BUILTIN_SIGS
  sl <- unique(strip_prefix(intersect(sel, universe)))
  do.call(rbind, lapply(names(signatures), function(sg_) {
    sg <- intersect(signatures[[sg_]], universe)
    qq <- length(intersect(sl, sg))
    data.frame(signature = sg_, overlap = qq, sig_in_universe = length(sg),
      selected = length(sl),
      p = signif(stats::phyper(qq - 1, length(sg), length(universe) - length(sg),
        length(sl), lower.tail = FALSE), 3),
      stringsAsFactors = FALSE)
  }))
}

# permgrouplasso

Permutation-assisted group lasso for stable feature selection from
multi-modal data. Companion software for the paper "Stable Multi-Omic
Feature Selection via Permutation-Assisted Group Lasso" (Nepal and He).

The method: group features by correlation structure, adapt group penalties
from univariate signal strength, and calibrate selection with
permutation-decoy controls under a decoy-rate heuristic for choosing
lambda (no false discovery rate is claimed). A
three-stage stabilization (consensus groups, shrunk weights, stability
selection) makes the selections reproducible across data splits.

## Install

```r
# install.packages("remotes")
remotes::install_github("nepalanurag/thesis-findings", subdir = "permgrouplasso")
```

Requires R >= 4.0 and the `grpreg` package (installed automatically).

## Quickstart

```r
library(permgrouplasso)
set.seed(1)
X <- matrix(rnorm(150 * 80), 150, 80)   # n x p feature matrix
colnames(X) <- paste0("G", 1:80)
y <- rbinom(150, 1, 0.5)                # binary 0/1 outcome
fit <- paglasso(X, y, method = "fast") # full pipeline, one call
fit$selected                            # selected feature names
fit$freq                                # selection frequency per feature
```

Use `method = "full"` for the stabilized S1-S3 pipeline (recommended for
final analyses; costs more compute).

## Functions

- `define_groups()` / `consensus_groups()` — correlation-based grouping (S1)
- `valid_adaptive_pen()` / `shrunk_adaptive_pen()` — Wald-z weights (S2)
- `perm_select()` — permutation-decoy selection with a decoy-rate heuristic
- `stab_select()` — stability selection wrapper (S3)
- `enrichment()` — hypergeometric signature enrichment
- `jaccard()` / `pairwise_jaccard()` — stability metrics
- `paglasso()` — full pipeline in one call

See `vignette("introduction", package = "permgrouplasso")` for a worked
synthetic example.

## Note on scope

The permutation decoys are a heuristic, not model-X knockoffs. Report
selection frequencies and stability, not formal FDR guarantees.

## License

MIT. See LICENSE.

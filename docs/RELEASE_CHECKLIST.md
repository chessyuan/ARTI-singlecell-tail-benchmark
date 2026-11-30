# Release and acceptance checklist

## Data provenance
- [x] 36 source files pinned by URL, byte size and SHA-256.
- [x] All 36 source files verified before each expanded execution.
- [x] Raw expression data excluded from Git.
- [x] Convenience-slice and non-probability-sampling limitations disclosed.

## Analysis design
- [x] Treatment groups matched on cell line, drug, concentration and unit in Tahoe.
- [x] SciPlex2 treatment groups matched on exact drug and concentration.
- [x] PCA feature selection and fitting use designated vehicle-reference wells only.
- [x] Treatment and baseline measurements come from distinct source wells.
- [x] Equal cell-count subsampling is deterministic and not treated as biological replication.
- [x] 40-cell primary and 60-cell sensitivity roles are frozen; no replacement wells are selected after seeing outcomes.
- [x] Vehicle null diagnostics use real vehicle wells.
- [x] SciPlex2 finite-sample cutoff correctly reported as unavailable with four strata.
- [x] DTP and non-replicated Aissa data excluded from confirmatory inference.

## Computational acceptance
- [x] Eight deterministic unit tests pass.
- [x] All analysis and validation modules compile.
- [x] Independent validator reconstructs 24 summary statistics from well-level exports.
- [x] Source-linked well roles, no overlapping baseline/test wells, exact dose matching, null cutoffs and grouped out-of-fold predictions checked.
- [x] Two complete expanded runs produced 17/17 byte-identical CSV/JSON artifacts.
- [x] Four figures regenerated from frozen result tables.

## Scientific interpretation
- [x] Tail95 not described as superior or clinically validated.
- [x] Negative findings and weak reproducibility reported.
- [x] Cluster-level uncertainty and limited independent datasets disclosed.
- [x] No publication, DOI, clinical efficacy, survival or causal claims invented.

## Remaining limitations (not release blockers for a clearly labeled exploratory code benchmark)
- The Tahoe slice is not a probability sample of the full dataset.
- SciPlex2 is one A549 experiment with four drug strata.
- No prospectively designed, multi-laboratory biological replication is available.
- Tail95 did not improve grouped out-of-fold prediction.
- This is not independent peer review or a peer-reviewed publication.

## v2.0.0 — Reproducibility and negative-control benchmark

This release replaces the earlier ARTI prototype with a source-pinned, sample-aware benchmark. The former DTP, survival and causal claims are explicitly retired; a concise forensic audit is retained under legacy_audit/.

### What is included
- 27 Tahoe-100M Parquet shards and the original SciPlex2 GEO count matrix, pinned by SHA-256.
- Raw-source reconstruction and deterministic equal-cell-count analysis.
- Exact drug/dose matching across Tahoe plates and SciPlex2 well sets.
- Real vehicle-well diagnostics, cluster-aware agreement estimates and grouped out-of-fold prediction.
- 40-cell primary analysis and 60-cell sensitivity analysis.
- Independent table-level validation, eight unit tests, four figures and GitHub Actions checks.

### Main result
Tail95 did not show useful cross-plate reproducibility in the expanded Tahoe slice (2,021 matched groups; Pearson r=0.051; cell-line cluster-bootstrap 95% interval -0.113 to 0.207; ICC(2,1)=0.050). Adding Tail95 did not improve grouped out-of-fold prediction. In SciPlex2, simpler mean-radius and pseudobulk metrics were more reproducible.

This is a retrospective exploratory benchmark, not a validated biomarker, clinical prediction method or peer-reviewed paper. The Tahoe slice is a convenience sample, not a probability sample of the full atlas.

### Reproducibility
The 36 source files were checksum-verified. Two independent expanded runs produced 17/17 byte-identical CSV/JSON artifacts. Local and GitHub Actions validation passed. See README.md and docs/RESULTS.md.

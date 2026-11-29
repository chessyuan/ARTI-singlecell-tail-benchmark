"""Audit released GSE275199 inputs without inventing treatment labels."""
from pathlib import Path
import gzip, json
import numpy as np
import pandas as pd
import scanpy as sc

ROOT = Path(__file__).resolve().parents[2]
src = ROOT / "data_raw" / "external_dtp" / "gse275199"
features_file = next(src.glob("*features.tsv.gz"))
features = pd.read_csv(features_file, sep="\t", header=None)
a = sc.read_10x_mtx(src, prefix="GSE275199_", var_names="gene_symbols", cache=False)
a.var_names_make_unique()
counts = np.asarray(a.X.sum(axis=1)).ravel()
genes = np.asarray(a.X.getnnz(axis=1)).ravel()
mt = np.asarray(a.var_names.str.upper().str.startswith("MT-"))
mito = np.asarray(a.X[:, mt].sum(axis=1)).ravel()
pct_mito = np.divide(100.0 * mito, counts, out=np.zeros_like(counts, dtype=float), where=counts > 0)
qc = (pct_mito < 15) & (counts >= 1000) & (genes >= 500)
report = {
    "accession": "GSE275199",
    "cells": int(a.n_obs),
    "features": int(a.n_vars),
    "feature_types": {str(k): int(v) for k, v in features.iloc[:, 2].value_counts().items()},
    "qc_thresholds": {"mitochondrial_percent_lt": 15, "counts_ge": 1000, "genes_ge": 500},
    "qc_pass_cells": int(qc.sum()),
    "per_cell_treatment_labels_verified": False,
    "status": "BLOCKED_UNVERIFIED_SAMPLE_ASSIGNMENTS",
    "reason": "The released gene-expression matrix and pooled barcode list do not establish per-cell hashtag assignments. Expression clusters cannot substitute for experimental sample labels.",
}
out = ROOT / "audit" / "dtp_input_audit.json"
out.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
print(json.dumps(report, indent=2))

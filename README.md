# Acute Response Tail Index (ARTI)

**PRIVATE — scientific release on hold (2026-11-29).**

ARTI explores the distribution of transcriptional responses to perturbations, rather than relying only on mean expression. Raw-data recalculation exposed substantial limitations in the previous analyses. The legacy estimates and claims in this repository are retained for forensic comparison; they are not validated results.

## Current audit

- [Full recalculation report](audit/RECALCULATION_REPORT.md)
- [Release gate](audit/RELEASE_GATE.json)
- [All 21 historical estimates](audit/ledger_recalculation.csv)
- [All 40 historical tables](audit/legacy_table_inventory.csv)
- [Rebuilt exploratory results](audit/independent_rebuild/summary.json)
- [Data-source checksums](audit/input_download_report.json)

## Reproduce the private audit

Use Python 3.13 with numpy, scipy, pandas, anndata, scanpy, scikit-learn, statsmodels, pyarrow, requests and matplotlib. The source download is substantial; raw data and local intermediate matrices are excluded from version control.

```sh
python reproduce_all.py --fetch --prepare --legacy
```

For an existing prepared clone, omit the download and preparation flags. The legacy forensic workflow requires a fresh local workspace; move an existing audit/raw_recalculation directory aside before rerunning it. The old DTP processing and major downstream inference entrypoints are blocked because authentic per-cell sample labels are unavailable.

```sh
python reproduce_all.py --check-release
```

The release check deliberately returns nonzero while the project is blocked. A successful computation does not automatically authorize public release.

## Status

The revised percentile-based ARTI is exploratory and must not be presented as an established biomarker or survival state. The repository is not ready for public release.

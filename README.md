# Single-cell response dispersion: a reproducibility and negative-control benchmark

**Status: retrospective, exploratory research-code release. Not a validated biomarker or clinical prediction method.**

This repository tests whether a candidate single-cell response-tail statistic is reproducible across recorded experimental sets, behaves sensibly under vehicle controls, and adds predictive information beyond simpler response summaries.

This release replaces an earlier ARTI prototype. The earlier DTP, survival and causal interpretations were not supported and are not carried forward. A short forensic record of the superseded prototype is retained in [legacy_audit/](legacy_audit/README.md).

The central result is negative: in the expanded Tahoe slice, the Q95 tail statistic showed little cross-plate agreement and did not improve grouped out-of-fold prediction. In SciPlex2, it was less reproducible than simpler dispersion and pseudobulk metrics. We report these findings without converting them into a positive claim.

## Research question

Does the upper tail of a single-cell transcriptional response distribution provide reproducible information beyond mean response, ordinary dispersion and distribution-distance summaries?

We call the candidate statistic **Tail95**, not a validated ARTI biomarker:

`Tail95 = log[Q95(r_treated) / Q95(r_vehicle)]`

Here, `r` is the Euclidean distance from each cell to its group-wise coordinate-wise median in a shared five-component PCA space. The PCA and 1,000-gene feature set are fitted on designated vehicle-reference wells only. Each comparison uses equal numbers of cells from distinct source wells.

## Main findings

- **Tahoe, 40 cells per well:** 2,021 exactly matched treatment groups across 26 cell lines. Tail95 Pearson agreement across plate6 and plate14 was 0.051 (cell-line cluster-bootstrap 95% interval -0.113 to 0.207; ICC(2,1) 0.050). Pseudobulk L2 agreement was 0.802 (interval 0.718 to 0.849; ICC 0.740).
- **Incremental prediction:** grouped five-fold cross-validation holds out entire cell lines. Adding Tail95 did not improve the baseline. At 40 cells, out-of-fold RMSE changed from 0.12645 to 0.12862; at 60 cells, from 0.07585 to 0.07609.
- **SciPlex2:** one A549 experiment, four drug strata. Tail95 agreement was weaker than mean-radius and pseudobulk L2 agreement. Leave-one-drug-out ranges are reported instead of population confidence intervals.
- **Negative controls:** empirical 95% cutoffs were estimable for Tahoe under the specified leave-one-stratum-out procedure, but not SciPlex2 (only four drug strata). The procedure is diagnostic, not a formal guarantee of exchangeability or error control.

See the [figure gallery and complete results](docs/RESULTS.md), [locked retrospective protocol](docs/PROTOCOL.md), [protocol amendment](docs/PROTOCOL_AMENDMENT.md), [data provenance](docs/DATA_PROVENANCE.md) and [release checklist](docs/RELEASE_CHECKLIST.md).

## Figures

![Cross-set reproducibility](results/figures/figure_1_cross_set_agreement.png)

![Incremental prediction](results/figures/figure_2_incremental_prediction.png)

## Data

No raw expression data are committed. The source manifest pins 36 public input files (27 Tahoe shards, four Tahoe metadata files, and five SciPlex2 GEO files) to exact SHA-256 checksums. Tahoe is a preselected convenience slice, not a probability sample of the full atlas. The 27 shards cover three plate4 reference shards and twelve shards each from plate6 and plate14.

- Tahoe-100M: [Hugging Face dataset](https://huggingface.co/datasets/tahoebio/Tahoe-100M)
- SciPlex2: [GEO GSM4150377](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4150377)

The source manifests and their checksums are in sources.json and sources_pilot.json. The expanded slice includes all nine shards from the pilot plus 18 additional shards. The download/rebuild code refuses mismatched inputs and does not silently replace a corrupt local file.

## Reproduce

Python 3.13 is used for the verified environment.

```powershell
python -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python reproduce.py --fetch
```

For a full fresh analysis, this verifies/downloads the pinned sources, runs the expanded benchmark, and writes `results/expanded/`. Expect approximately 3 GB of source data plus temporary memory-mapped feature storage.

To validate the generated tables and summaries:

```powershell
python -m unittest discover -s tests -v
python validate.py results\expanded
```

To independently rerun the complete analysis and compare all output artifacts:

```powershell
python reproduce.py --out results\expanded_rerun
python validate.py results\expanded --rerun results\expanded_rerun
```

The verified run produced 17 result artifacts that were byte-identical across two independent executions. Independent validation reconstructs the pair tables, Pearson/Spearman correlations, ICC(2,1), null cutoffs and grouped out-of-fold metrics from the exported well-level data.

The nine-shard pilot is preserved under `results/pilot/`; reproduce it with:

```powershell
python reproduce.py --pilot --out results\pilot_rerun
python validate.py results\pilot_rerun
```

Figures can be regenerated with `python make_figures.py`.

## Repository structure

- `src/`: source readers, QC, PCA reference fitting, scoring, pairing and diagnostics
- `tests/`: deterministic unit tests for core invariants
- `docs/PROTOCOL.md`: retrospective analysis protocol
- `docs/PROTOCOL_AMENDMENT.md`: fixed expansion of the source slice
- `docs/RESULTS.md`: results, interpretation and limitations
- `docs/DATA_PROVENANCE.md`: source pins and input handling
- `docs/RELEASE_CHECKLIST.md`: acceptance record
- `results/expanded/`: primary expanded-slice outputs
- `results/pilot/`: preserved nine-shard pilot outputs
- `sources.json`: pinned expanded source manifest
- `validate.py`: independent table/summary integrity checks

## Interpretation and scope

This is a retrospective benchmark on two public single-cell perturbation datasets, not an independently replicated multi-laboratory study. It does not establish cell death, survival, drug tolerance, clinical response, causal mechanism or a generalizable decision threshold. GSE275199 was excluded from new inference because authenticated per-cell treatment assignments were not available in the files verified for the earlier audit. Aissa et al. data were excluded from confirmatory validation because the released data do not provide independent biological replicates per treatment.

A negative result is an acceptable scientific result. The candidate Tail95 statistic should not be described as superior, independently validated or clinically useful.

## Citation

No journal publication or DOI is claimed. See [CITATION.cff](CITATION.cff) for repository citation metadata. The source dataset authors and accessions should also be cited when reusing the data.

## License

MIT. See [LICENSE](LICENSE).

Maintained by [ChessYuan](https://chessyuan.com/).

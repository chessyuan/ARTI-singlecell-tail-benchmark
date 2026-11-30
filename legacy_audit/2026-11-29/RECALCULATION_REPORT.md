# Raw-data recalculation and release audit — 2026-11-29

**Release decision: BLOCKED. Repository must remain private.** This audit distinguishes numerical reproducibility, data provenance, and scientific validity. An execution exit code or agreement with an archived estimate is not a validation of the associated claim.

## Provenance and scope

- 24 public input files downloaded. The 14 historical Tahoe input records were matched against the pinned upstream revision and verified using file size and SHA-256. Four historical GSE275199 raw files also matched their recorded hashes. The Aissa file matched the upstream MD5. The five SciPlex2 source files have newly recorded SHA-256 hashes, not historical checksum matches.
- Tahoe: nine raw expression shards (254,021 cells across the entire shard slice); historical six-treatment-drug plus DMSO subset independently reconstructed as 26,078 cells, including 18,364 treated and 7,714 control cells. 25,092 passed QC. All 759 historical treatment-group counts and 265 historical ASTR-group raw counts match. Old statements that the selected cohort comprises 26,078 QC-passing cells, ten raw shards or seven treatment drugs are incorrect.
- SciPlex2: original GEO UMI matrix rebuilt (24,262 cells; 60,135,001 nonzero entries); 23,733 historical QC cells, 23,640 with verified plate/hash metadata. 93 E09 labels were ambiguous and are excluded from the revised analysis.
- GSE275199: 8,748 cells, 36,601 gene-expression features, 8,534 QC-pass cells. Actual per-cell treatment assignments cannot be established from the released GEX-only feature matrix and pooled barcodes.
- Aissa: 119,071 original cells, 6,847 QC-pass cells; 72 h PC9 xenograft; one source sample per treatment and one control sample. Random partitions are not independent biological replicates.

## Historical computation audit

19/19 eligible legacy modules executed from reconstructed matrices after repairing a cell-ID index/column mismatch in the program-concordance stage. Historical cell-cycle labels were unavailable and marker-derived labels were reconstructed. Original result tables were not fed into the isolated legacy run. The archived results and scripts remain historical evidence, not validated conclusions.

Of 21 ledger estimates, 17 agree within the audit's numerical tolerance (absolute 0.0001, relative 0.001), one differs, and three are unsupported or blocked. Of 40 archived CSV tables, 28 were independently regenerated: 21 match exactly as parsed data frames and seven differ in values or order. Twelve were not regenerated: seven DTP-dependent tables and five additional derived summary tables. The audit does not claim complete reproduction of these tables.

See:
- [Ledger audit](ledger_recalculation.csv)
- [Table inventory](legacy_table_inventory.csv)
- [Legacy rerun artifacts](legacy_regenerated/)
- [Execution log index](legacy_raw_recalculation.json)
- [Source download evidence](input_download_report.json)

## Release blockers

1. **Experimental identity and DTP reference.** Legacy code used five expression-derived K-means clusters to assign experimental treatment groups by hand. These are not measured hashtag assignments. The resulting DTP reference, DE and projections cannot be treated as ground truth, including the claimed negative longitudinal result. The original DTP builder and main downstream analysis entrypoints are disabled pending authenticated sample assignments. Raw QC was reproduced, but not treatment-specific inference. Source: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE275199
2. **Dose/plate confounding.** 72/79 of the original plate4/plate14 pairs match drug and cell line but not actual dose; only seven are dose-matched. The original metric's r=0.4173 is numerically reproduced; the same-dose seven-pair r=0.4458 is imprecise. Plate6/plate14 has 47 same-dose pairs but legacy r=0.00417. No eligible within-plate dose contrasts remain in the revised Tahoe dataset. The legacy 133-pair dose test cannot isolate dose from plate. See [pair audit](legacy_plate_pair_dose_audit.csv).
3. **Negative-control calibration.** Legacy DMSO permutation p99=1.7457; the operational delta-dispersion >0.5 threshold yields 25% false positives (G5A fails). SciPlex2 legacy vehicle false-positive fraction is 50% at ARTI>0.05. The legacy P12 summary contains inconsistent hardcoded false-positive descriptions. Do not use these thresholds as validated decision rules.
4. **Circular interpretation and multiplicity.** Selecting a distance-defined tail and subsequently testing the same distance is circular, even after cell-cycle or stress matching. For MT2A the raw p=0.004433781, but independently corrected BH FDR=0.4069463 (994 valid p values of 1,000); zero genes pass FDR<0.05 or <0.10. The expression contrast is a difference of mean log-normalized expression, not a validated log2 fold change. No true cell survival labels are available.
5. **Pseudoreplication and overinterpretation.** Aissa partitions the same source sample into random cell subsets. Its 15 partitions are not independent samples. A low association with pseudobulk expression or high in-sample residual variance does not establish independent biology. Legacy SciPlex2 ARTI correlates with simple dispersion at r=0.9929; all-comparator in-sample residual variance is only 1.06%.
6. **Incomplete outputs and historical metadata discrepancies.** Twelve archived tables not regenerated, seven differ, original dose/condition metadata and historical phase labels not fully supported. No figure-level or manuscript-wide independent certification has been completed.

## Independent exploratory method revision

The revised ARTI uses relative excess in the 95th percentile of radial distances from each group's median, in a common five-PC space fitted only on matched vehicle controls after library normalization. This is a new exploratory definition, not a numerical replication of the legacy mean-dispersion score. Drug, line, dose, plate and sample labels are respected. Small groups are excluded. Comparator analysis includes grouped holdout evaluation where available.

| Dataset | Result | Interpretation |
| --- | --- | --- |
| Tahoe | 253 eligible conditions, 12,472 treated cells, five drugs, 41 cell lines | Revised metric median -0.005785 |
| Tahoe plate14/plate6 | 40 same-dose pairs; r=-0.0612; ICC=-0.0586; clustered 95% r CI [-0.4344, 0.3825] | No demonstrated reproducibility in this comparison |
| Tahoe plate14/plate4 | Seven same-dose pairs, r=-0.0208 | Too few for a strong conclusion |
| Tahoe | No eligible within-plate dose pairs | Dose effects not separately identifiable |
| SciPlex2 | 153 treated wells; 26 paired conditions; r=0.6136; ICC=0.5580 | Partial exploratory external support, not universal validation |
| Aissa | Three treatment samples | Descriptive only, no biological replication |

Full machine-readable [independent analysis](independent_rebuild/summary.json). No validated new clinical or mechanistic claim is made. The exploratory metric has not passed a pre-specified independent calibration and validation protocol.

## Release gate

A future release requires either authenticated GSE275199 sample assignments and a valid independent DTP analysis, or removal of every DTP-specific claim; genuine matched replicate and dose designs; independently calibrated error rates; correctly adjusted multiplicity and noncircular hypotheses; and a complete traceable table/figure and manuscript audit. No automatic transition to public visibility is authorized by this report.

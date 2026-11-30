# Results and interpretation

## Figures

![Cross-set reproducibility](../results/figures/figure_1_cross_set_agreement.png)

![Incremental prediction](../results/figures/figure_2_incremental_prediction.png)

![Matched-dose paired metrics](../results/figures/figure_3_tahoe_pair_scatter.png)

![Vehicle diagnostics](../results/figures/figure_4_vehicle_diagnostics.png)

## Analysis population

| Dataset | Source cells | QC-passing cells | Analysis |
|---|---:|---:|---|
| Tahoe selected slice | 762,063 | 735,958 | 656,887 QC-passing cells in plate6/plate14 test shards; 2,118 plate4 vehicle cells for reference fitting |
| SciPlex2 GSM4150377 | 24,262 | 23,640 | Exact valid label and known A/B well set; 93 ambiguous-well cells excluded |

The Tahoe source slice contains 27 pinned shards: three plate4 reference shards, twelve plate6 shards and twelve plate14 shards. It is a convenience slice selected before this expanded analysis, not a random sample of Tahoe-100M. It covers 94 distinct single-compound treatment labels in the test plates. All source file hashes are recorded in `sources.json`.

SciPlex2 contains 60,135,001 nonzero UMI triplets. A further 622 cells have invalid or unknown labels or fail the analysis QC; the 93 E09 cells are not assigned to either A or B. This is one experiment in one cell line (A549), with four drug strata, not independent external replication across laboratories.

## Primary metric and design

Tail95 is the log ratio of the 95th percentile of radial distances in a treated well and its designated vehicle baseline well. The PCA reference is fitted on separate vehicle wells. Each comparison uses 16 deterministic, equal-cell-count subsamples (40 or 60 cells), and the reported score is their mean. These subsamples reduce sensitivity to arbitrary cell selection; they are not treated as independent biological replicates.

Tahoe pairs are matched on cell line, drug, dose and dose unit across plate6 and plate14. SciPlex2 pairs are matched on drug and dose across A and B. Wells, not individual cells, are the source experimental units. Results are aggregated at the matched-group level.

## Cross-set agreement

### Tahoe: 40 cells per well

| Metric | Matched groups | Pearson r | Cluster-bootstrap 95% interval | ICC(2,1) |
|---|---:|---:|---:|---:|
| Tail95 | 2,021 | 0.051 | -0.113 to 0.207 | 0.050 |
| Tail90 | 2,021 | -0.075 | -0.188 to 0.063 | -0.075 |
| Mean radius | 2,021 | 0.028 | -0.108 to 0.160 | 0.028 |
| Median radius | 2,021 | 0.153 | -0.002 to 0.291 | 0.150 |
| Pseudobulk L2 | 2,021 | 0.802 | 0.718 to 0.849 | 0.740 |
| Energy distance | 2,021 | 0.663 | 0.460 to 0.772 | 0.598 |

The 2,021 pairs are nested within 26 cell lines. Confidence intervals resample whole cell-line clusters (1,000 draws); they do not treat each drug/condition pair as independent.

### Tahoe: 60 cells per well

There were 452 matched groups across six cell lines. Tail95 Pearson r was 0.273 (cluster-bootstrap 95% interval 0.013 to 0.397; ICC 0.244), while pseudobulk L2 r was 0.821 (interval 0.671 to 0.894; ICC 0.766). The much smaller number of eligible cell lines means this is a sensitivity analysis, not a stronger confirmatory result.

### SciPlex2

| Cells per well | Metric | Pairs | Pearson r | ICC(2,1) |
|---:|---|---:|---:|---:|
| 40 | Tail95 | 25 | 0.590 | 0.324 |
| 40 | Mean radius | 25 | 0.861 | 0.721 |
| 40 | Pseudobulk L2 | 25 | 0.973 | 0.960 |
| 60 | Tail95 | 24 | 0.691 | 0.413 |
| 60 | Mean radius | 24 | 0.772 | 0.638 |
| 60 | Pseudobulk L2 | 24 | 0.978 | 0.962 |

There are only four drug strata. Leave-one-drug-out Pearson ranges for Tail95 were 0.033–0.697 at 40 cells and 0.105–0.800 at 60 cells. These ranges are descriptive sensitivity summaries, not confidence intervals.

## Incremental prediction

Grouped five-fold cross-validation holds out entire cell lines. The baseline model uses plate6 mean radius, median radius, pseudobulk L2 and energy distance to predict the plate14 Tail95 score. The augmented model adds plate6 Tail95.

| Cells per well | Matched groups | Held-out cell lines | Baseline RMSE | With Tail95 RMSE | Baseline OOF R² | With Tail95 OOF R² |
|---:|---:|---:|---:|---:|---:|---:|
| 40 | 2,021 | 26 | 0.12645 | 0.12862 | -0.0187 | -0.0539 |
| 60 | 452 | 6 | 0.07585 | 0.07609 | 0.1421 | 0.1367 |

Adding Tail95 did not improve held-out prediction in either cell-count setting. The six-cell-line sensitivity result is especially uncertain.

## Negative-control diagnostics

Real vehicle wells are compared with separate vehicle baseline wells using the same equal-cell-count sampling. Tahoe leave-one-cell-line-out 95% empirical cutoffs were estimable: the held-out plate14 vehicle maxima did not exceed the cutoff for Tail95 at either cell count (0/14 at 40 cells; 0/6 at 60 cells). This indicates conservative behavior in this particular slice, not a universal false-positive guarantee.

SciPlex2 has only four drug strata. After leaving out the test drug, there are too few independent calibration strata for a finite-sample 95% cutoff; no such cutoff is reported. A fixed absolute log-ratio threshold of 0.1 is shown only descriptively and is not a significance rule.

## Conclusion

In this retrospective slice, Tail95 showed weak agreement across Tahoe plates and did not improve grouped out-of-fold prediction beyond simpler metrics. SciPlex2 showed moderate Tail95 agreement, but mean-radius and pseudobulk metrics were more reproducible. The evidence does not support Tail95 as a superior or independently validated metric.

The defensible contribution is a transparent, source-pinned, sample-aware benchmark that documents when a tail statistic fails to add value. Further work would require prospectively designed biological replicates, additional independent datasets, pre-specified controls and external confirmation.

## Limitations

1. The Tahoe slice is not a probability sample of the full atlas; selected source shards and plates limit generalization.
2. Tail95 is a sample-size-sensitive extreme quantile. Repeated subsampling does not create biological replication.
3. The shared PCA space is fitted on designated vehicle reference cells; its five components explain only 7.87% of variance in the Tahoe reference and 12.49% in SciPlex2.
4. Cross-plate comparisons may still contain plate-specific technical variation. Exact dose matching removes one important confounder but not every plate effect.
5. The 40-cell primary analysis has 26 Tahoe cell-line clusters; the 60-cell sensitivity has six. Cluster-level uncertainty remains material.
6. SciPlex2 is a single A549 experiment with four drug strata, so it is not broad independent validation.
7. The empirical null calibration is diagnostic and based on few real vehicle wells. It should not be interpreted as a calibrated clinical or biological decision threshold.
8. No inference about cell viability, death, drug tolerance, persistence, clinical response or causal mechanism is supported by these analyses.
9. GSE275199 and Aissa et al. are not used for confirmatory inference: the former lacks authenticated per-cell treatment labels in the verified files, and the latter lacks independent biological replicates per treatment.

## Reproducibility

The expanded analysis was run twice from the same 36 checksum-pinned inputs. All 17 generated CSV/JSON artifacts were byte-identical. Independent validation reconstructed the pair tables, Pearson/Spearman correlations, ICC(2,1), null cutoffs and grouped out-of-fold metrics from the exported well-level data. Eight unit tests cover the key mathematical and data-integrity invariants.

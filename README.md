# Acute Response Tail Index (ARTI)

**A single-cell metric for heterogeneity in acute drug-perturbation responses**

ARTI is an exploratory, distribution-level metric designed to quantify excess within-condition dispersion in single-cell transcriptional responses relative to matched vehicle controls. It is intended to complement population-average response metrics, not replace them.

This repository contains the analysis code, selected result tables, provenance records, and figure-generation scripts for the ARTI research project.

## Research question

Population-average expression shifts can hide heterogeneous responses within a treated cell population. This project asks whether the distributional tail of an acute single-cell response can be measured reproducibly, and whether that information adds something different from conventional summary metrics.

## Study design

| Dataset | Role | Scope |
|---|---|---|
| Tahoe-100M | Primary discovery and internal validation | 263 conditions, 42 cell lines, 7 drugs |
| SciPlex2 (GSM4150377) | Independent acute-perturbation validation | 188 paired conditions |
| GEO GSE275199 | Long-term drug-tolerant persister (DTP) reference | 8,748 single cells |
| Aissa et al. 2021 | External combination-therapy analysis | Acute single-cell perturbation data |

~~~mermaid
flowchart LR
    A["Tahoe-100M"] --> B["ARTI definition and QC"]
    B --> C["Comparator benchmark"]
    B --> D["Replicate and dose analyses"]
    E["SciPlex2"] --> F["External acute validation"]
    G["GSE275199"] --> H["Blinded long-term DTP test"]
    I["Aissa et al."] --> J["Combination-therapy analysis"]
    C --> K["Interpretation and limits"]
    D --> K
    F --> K
    H --> K
    J --> K
~~~

## Main results

| Analysis | Result | Interpretation |
|---|---:|---|
| Association with pseudobulk L2 distance | Pearson \(r=-0.0753\) | Little linear association in the evaluated conditions |
| Association with energy distance | Pearson \(r=-0.1573\) | Not interchangeable with this distribution-distance comparator |
| Multivariable comparator model | \(R^2=0.1516\) | 84.84% residual variance remains; this is **not** proof of independent biological information |
| Tahoe cross-plate reproducibility | ICC \(=0.3938\) | Moderate reproducibility |
| SciPlex2 external reproducibility | ICC \(=0.7155\) | Stronger agreement in the external dataset |
| Two-dose comparison | 0.061 to 0.340; \(p=7.18\times10^{-7}\) | Higher ARTI at 5.0 μM than 0.05 μM; only two dose levels were tested |
| Acute-tail to long-term DTP projection | \(\Delta\rho=-0.0242\); \(p=0.8354\) | No aggregate predictive association in the tested setting |

The DTP analysis is an important negative boundary: the acute response-tail measure did not generally predict the evaluated long-term persister transcriptional program. The result should not be generalized beyond the datasets and conditions tested.

## Interpretation boundaries

- ARTI describes a feature of the **single-cell expression distribution**. It is not a direct measure of cell viability, cell death, cytotoxicity, drug resistance, or clinical response.
- The 84.84% residual from the comparator model is a statistical residual, not evidence of a new biological mechanism or causal independence.
- Internal Tahoe reproducibility is moderate, and the external validation result should be interpreted in the context of its dataset and design.
- The dose analysis compares two concentrations; it is not a densely sampled dose-response curve.
- The negative DTP result argues against a broad predictive claim. It does not rule out context-specific associations in other systems.

## Reproducibility

### Environment

~~~bash
conda env create -f environment.yml
conda activate arti_benchmark
~~~

### Prepare the data

Large raw expression matrices and processed AnnData files are **not distributed in this repository**. The analysis scripts expect local inputs under <code>data_raw/</code> and <code>data_processed/</code>, including the prepared Tahoe, SciPlex2, Aissa et al., and GSE275199 files referenced by the scripts.

Source records include:

- Tahoe-100M: Hugging Face dataset <code>tahoebio/Tahoe-100M</code>
- SciPlex2: GEO sample GSM4150377
- Long-term DTP reference: NCBI GEO GSE275199
- Aissa et al. 2021: external single-cell perturbation dataset

<code>DATA_MANIFEST.csv</code> records provenance and SHA-256 checksums for the files listed there. It is a provenance manifest, not an automatic data downloader, and it does not enumerate every external file referenced by every analysis script.

### Run the configured analysis stages

After the required local inputs have been prepared:

~~~bash
python reproduce_all.py
~~~

To skip figure generation:

~~~bash
python reproduce_all.py --skip-figures
~~~

The runner executes the configured analysis stages against prepared inputs. It does **not** download all raw datasets or rebuild every processed matrix from source.

Additional checks:

~~~bash
# Recompute primary statistics after the required source data have been generated
python code/audit/recompute_primary_statistics.py

# Check manuscript/result-ledger consistency
python code/manuscript/verify_m1_m4_consistency.py

# Scan for unsupported causal or biological claims
python code/manuscript/check_forbidden_claims.py
~~~

## Repository layout

- <code>code/rare_state/</code>: response-tail definition, QC, and null calibration
- <code>code/benchmark/</code>: comparator, reproducibility, dose, and variance analyses
- <code>code/external_validation/</code>: independent acute-perturbation validation
- <code>code/external_dtp/</code>: long-term DTP reference and blinded projection analyses
- <code>code/audit/</code>: independent statistical checks
- <code>code/manuscript/</code>: consistency and claim-boundary checks
- <code>tables/</code>: selected analysis outputs
- <code>RESULTS_LEDGER.csv</code>: indexed record of the reported analyses
- <code>DATA_MANIFEST.csv</code>: provenance and checksums for listed inputs

Some legacy output files retain the earlier <code>AST</code> or <code>ASTR</code> naming. Consult the associated script and result-ledger entry when interpreting those fields.

## Project status and citation

This repository is presented as a research-code and analysis-artifact project. It does not claim a peer-reviewed publication, journal acceptance, or a registered article DOI. Publication metadata will be added when a verifiable public record is available.

If you use this code or its outputs, cite the repository URL and the specific commit you used. The project is licensed under the MIT License; see [LICENSE](LICENSE).

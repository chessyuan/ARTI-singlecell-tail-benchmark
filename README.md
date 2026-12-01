# Single-cell response dispersion

Does the upper tail of a drug response reproduce across plates? This retrospective benchmark compares Tail95 with simpler measures of dispersion and pseudobulk response in Tahoe-100M and SciPlex2.

**Result.** In the selected Tahoe slice (40 cells per well, 2,021 matched groups across 26 cell lines), cross-plate Pearson correlation was 0.051 for Tail95 and 0.802 for pseudobulk L2. Adding Tail95 increased held-out RMSE from 0.12645 to 0.12862 when entire cell lines were held out. In the single A549 SciPlex2 experiment, simpler measures also agreed more closely across experimental sets. Clinical use remains unvalidated. [Results, uncertainty and figures](docs/RESULTS.md)

## Reproduce

Use Python 3.13 in a fresh environment and allow about 3 GB for inputs, plus temporary storage.

```sh
python -m pip install -r requirements.txt
python reproduce.py --fetch
python -m unittest discover -s tests -v
python validate.py results/expanded
```

The [source manifest](sources.json) pins the input files. The [protocol](docs/PROTOCOL.md) and [amendment](docs/PROTOCOL_AMENDMENT.md) describe sampling, vehicle controls and grouped prediction. The [legacy audit](legacy_audit/README.md) records why the earlier ARTI interpretation was withdrawn.

[Data provenance](docs/DATA_PROVENANCE.md) · [Release checks](docs/RELEASE_CHECKLIST.md) · [Citation](CITATION.cff) · [MIT license](LICENSE)

# Data provenance

## Pinned source set

The expanded analysis uses 36 files, each pinned to a SHA-256 digest in `sources.json`:

- 27 Tahoe-100M Parquet shards: three plate4 reference shards, twelve plate6 test shards, twelve plate14 test shards.
- Four Tahoe metadata files: cell-line, drug, gene and sample metadata.
- Five original SciPlex2 GEO files: UMI triplets, cell annotations, gene annotations, pData and hash sample sheet.

The Tahoe dataset revision used for the shard URLs is `349e2a55f5538a3e73b32a06c6bdd8e9e87011e8`. The nine-shard pilot source manifest is retained separately in `sources_pilot.json`.

## Source handling

1. Inputs are downloaded only from the source URLs recorded in the manifest.
2. A file is accepted only if both byte size and SHA-256 match the pinned manifest.
3. A mismatching existing local file is preserved and rejected; it is never silently deleted or overwritten.
4. Raw expression data and temporary feature matrices remain local and are excluded from Git.
5. The SciPlex2 source files were hashed at retrieval time; their hashes are new provenance records, not historical hashes from the earlier project.
6. No raw data are redistributed by this repository. Users retrieve source files from the original providers and remain subject to their data terms.

## Selection limitations

The 27 Tahoe shards are a fixed, retrospective convenience slice. The expansion from nine to 27 shards was documented in `PROTOCOL_AMENDMENT.md` before expanded outcomes were inspected. It does not constitute probability sampling of the 3,388-shard Tahoe-100M dataset and should not be used to estimate atlas-wide prevalence or generalization.

## Source references

- Tahoe-100M: https://huggingface.co/datasets/tahoebio/Tahoe-100M
- SciPlex2 GSM4150377: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4150377

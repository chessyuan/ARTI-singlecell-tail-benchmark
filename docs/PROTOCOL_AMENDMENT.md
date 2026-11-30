# Protocol amendment: expand coverage (before expanded outcomes)

The fixed 9-shard pilot was run without modification. It supplied only 3 paired cell-line strata at n=40, and no eligible plate6 vehicle-well contrast. These are sample-availability findings, not grounds to select an improved effect or metric.

To improve coverage, the expanded primary slice retains the original plate4 reference shards (00000, 00035 and 00039) and uses these fixed source ranges (12 shards per test plate):

- plate6: train-00620 through train-00631 inclusive.
- plate14: train-02593 through train-02595, train-02700 through train-02702, train-02740 through train-02742, train-02747 through train-02749 inclusive.

Keep all original shards. Pin each additional file by the official Tahoe dataset revision and LFS SHA-256; verify actual plate metadata before analysis. No additional files will be chosen based on effects or significance. This remains a convenience slice, not a probability sample or full atlas. All QC, scoring, control-role, grouping, model, cutoff, and sensitivity rules in PROTOCOL.md remain unchanged. If coverage is still inadequate, report that limitation and do not claim threshold validation. Report the original pilot and expanded analysis separately.

Acceptance concerns computational reproducibility, provenance, grouping integrity and faithful reporting, not a positive scientific finding or independent peer review. A research-code release must be explicitly labeled retrospective and exploratory. The legacy invalid DTP and Aissa inferential claims remain private.

Source-label correction before expanded scoring: the released Selinexor label in sample metadata has trailing whitespace. Strip only surrounding whitespace consistently in both source labels; all substantive mismatches still fail closed. No dose or experimental identities were changed.

# Reference benchmark v1

Run `python remod_cli.py study benchmark reference-v1` from a REMOD environment. For a machine-readable report, add `--format json --output result.json`. The report identifies the reference SHA-256, runtime, matched outcomes and differences down to the cell, step and measurement. An expected failure matches when the same cell fails at the same step for the same reason. A disagreement returns exit status 1.

The frozen reference combines three independent inputs collected before the benchmark command existed. Archived per-cell statistics supply the six historical endpoints. An earlier run of REMOD revision `e2d9784` supplies per-cell measurements and successful-step selections. Independent reductions of those runs supply paired cohort changes. Input digests for these records and the pinned edit and measurement schemas are in the fixture. The December 2026 reference runtime used Python 3.14.9 and NumPy 2.5.1. [Frozen reference](reference-v1.json)

| Evidence | Comparison |
| --- | --- |
| 25 CA3 cells, 26 BLA cells | Original and distributed source hashes, roster, archived per-cell before/after values and cohort means |
| Six printed changes | Agreement with independently recovered archive values and within 0.05 percentage points of published rounding |
| 26 archived BLA edited SWCs | File hashes, remeasured cable lengths and distinct fork counts |
| 231 cell and recipe combinations | Seeds 0, 1 and 2 for the published CA3 and both BLA recipes. Checks input hash, each step seed, recorded selected IDs, paired measurements, failed step and reason, eligible denominators and percent change |

The reference records selection IDs for successful steps. At a failed step the original baseline records the seed and error. The current runner additionally records the selected segment and failed growth geometry. Fork counts and identifiers use exact comparison. Continuous measurements use relative tolerance `1e-12` or absolute tolerance `1e-8` in the reported unit. The published percentage rounding allowance applies only to the six printed effects.

The CA3 double-pruning script was recovered after the reference was frozen. Its modern rerun is a separate historical hypothesis. Likewise, per-cell seed repeats measure sensitivity to editing choices. They add no biological replicates. The benchmark does not establish agreement with experimental stress biology or electrophysiology. [Reconstruction provenance and archival conventions](../examples/SOURCES.md)

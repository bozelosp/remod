"""Score the input-resistance contrast against changes on numerical refinement."""
import json
import sys
from statistics import median

request = json.load(sys.stdin)
coarse, refined = request["candidate"], request["held_out"]
if coarse["cells"].keys() != refined.keys() or not refined:
    raise ValueError("the two mesh runs must cover the same cells")
a, b = coarse["arms"]
records, differences, resolved = [], [], 0
for cell, (first, second) in sorted(coarse["cells"].items()):
    fine_a, fine_b = refined[cell][a], refined[cell][b]
    r1, r2 = first["input_dc_mohm"], second["input_dc_mohm"]
    difference = r1 - r2
    drift = abs(r1 - fine_a) + abs(r2 - fine_b)
    if abs(first["length_um"] - second["length_um"]) > 1e-8:
        raise ValueError("paired arms differ in supplied dendritic length")
    resolved += abs(difference) > drift and difference * (fine_a - fine_b) > 0
    differences.append(difference)
    records.append([cell, first["length_um"], second["length_um"], r1, r2, fine_a, fine_b])
metrics = {"resolved_cells": resolved, "median_difference_mohm": round(median(differences), 9),
           "max_length_mismatch_um": round(max(abs(r[1] - r[2]) for r in records), 9)}
print(json.dumps({"metrics": {k: dict.fromkeys(("lower", "value", "upper"), v) for k, v in metrics.items()},
                  "raw": records}))

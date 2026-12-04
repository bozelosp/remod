"""Independently verify per-cell mesh perturbations and the median signed change."""
import json
import sys
from decimal import Decimal
from statistics import median

rows = json.load(sys.stdin)["raw"]
if not rows or len({r[0] for r in rows}) != len(rows):
    raise ValueError("empty or duplicated cell roster")
count = 0
deltas = []
mismatches = []
for cell, *values in rows:
    length_a, length_b, a, b, x, y = map(lambda v: Decimal(str(v)), values)
    if abs(length_a - length_b) > Decimal("1e-8"):
        raise ValueError("unequal paired dendritic lengths")
    mismatches.append(abs(length_a - length_b))
    delta = a - b
    if (delta > 0 and x > y) or (delta < 0 and x < y):
        count += abs(delta) > abs(x - a) + abs(y - b)
    deltas.append(delta)
metrics = {"resolved_cells": count, "median_difference_mohm": float(round(median(deltas), 9)),
           "max_length_mismatch_um": float(round(max(mismatches), 9))}
print(json.dumps({"metrics": {k: dict.fromkeys(("lower", "value", "upper"), v) for k, v in metrics.items()}}))

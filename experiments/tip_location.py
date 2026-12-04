"""Estimate the position of a hidden tip from the last visible dendritic tangent."""

import hashlib
import json
from collections import defaultdict
from math import dist
from pathlib import Path
from statistics import mean

import numpy as np

from remod import parse_swc
from .common import cells, run
from .growth import P, eligible


HERE = Path(__file__).parent
HIDDEN_LENGTH = P["step_um"] * P["hidden_steps"]


def tangent(prefix):
    vector = prefix[1] - prefix[0]
    return vector / np.linalg.norm(vector)


def projected_advance(path):
    return float((path.points[-1] - path.points[1]) @ tangent(path.points[:2]))


def fit_distance(cell_projections):
    """Fit the forward displacement with equal weight for each reconstruction."""
    distance = mean(mean(projections) for projections in cell_projections)
    return min(HIDDEN_LENGTH, max(0.0, distance))


def forecast(prefix, advance):
    return prefix[1] + advance * tangent(prefix)


def errors(path, advance):
    prefix, end = path.points[:2], path.points[-1]
    return {"straight_um": dist(forecast(prefix, HIDDEN_LENGTH), end),
            "learned_um": dist(forecast(prefix, advance), end)}


def summarize(rows):
    # Aggregate a reference only if every cell has an estimate for every tip.
    metrics = [k for k in ("straight_um", "learned_um", "fixed_um") if all(k in row for row in rows)]
    return {"cells": len(rows), "tips": sum(row["tips"] for row in rows),
            "mean_cell_error_um": {k: mean(row[k] for row in rows) for k in metrics},
            "cells_improved": {k: sum(row["learned_um"] < row[k] for row in rows)
                               for k in metrics if k != "learned_um"}}


def main():
    """Compare point forecasts on the archived hidden-tip roster and across training archives."""
    growth_file = HERE / "results/growth.json"
    previous = json.loads(growth_file.read_text())
    training = previous["training_cells"]
    held = previous["evaluation_cells"]
    fixed = defaultdict(dict)
    for row in previous["attempts"]:
        seeds = fixed[row["cell"], row["branch"]]
        seed = row["seed"]
        if seed in seeds:
            raise ValueError("duplicate fixed-model attempt")
        seeds[seed] = row["fixed"]

    paths = {}
    for study in ("ca3", "bla"):
        for cell, record, source in cells(study):
            if cell not in training and cell not in held:
                continue
            roster = training[cell] if cell in training else held[cell]
            if (record["control_file"]["sha256"] != roster["source_sha256"]
                    or record["archive"] != roster["archive"] or cell in paths):
                raise ValueError(f"{cell}: reconstruction differs from the original growth roster")
            paths[cell] = eligible(parse_swc(source))
    if training.keys() & held.keys() or paths.keys() != training.keys() | held.keys():
        raise ValueError("training and evaluation require separate, complete cell rosters")

    projections = {c: [projected_advance(p) for p in paths[c].values()] for c in training}
    advance = fit_distance(projections.values())
    by_archive = {}
    for archive in sorted({record["archive"] for record in training.values()}):
        testing = [c for c in training if training[c]["archive"] == archive]
        fitted = fit_distance(projections[c] for c in training if training[c]["archive"] != archive)
        rows = []
        for c in testing:
            scores = [errors(p, fitted) for p in paths[c].values()]
            rows.append({"cell": c, "tips": len(scores),
                         **{k: mean(s[k] for s in scores) for k in scores[0]}})
        by_archive[archive] = {"training_advance_um": fitted, **summarize(rows), "by_cell": rows}

    held_rows = defaultdict(list)
    tip_results = []
    for c, record in held.items():
        scores = []
        for branch in record["sampled_tips"]:
            attempts = fixed[c, branch]
            if set(attempts) != set(P["seeds"]):
                raise ValueError(f"{c}, branch {branch}: incomplete baseline seed roster")
            complete = [a["tip_error_um"] for a in attempts.values() if a["complete"]]
            s = errors(paths[c][branch], advance)
            if complete:
                s["fixed_um"] = mean(complete)
            tip_results.append({"cell": c, "branch": branch, "fixed_completions": len(complete), **s})
            scores.append(s)
        row = {"cell": c, "tips": len(scores),
               **{k: mean(s[k] for s in scores) for k in ("straight_um", "learned_um")}}
        if all("fixed_um" in s for s in scores):
            row["fixed_um"] = mean(s["fixed_um"] for s in scores)
        held_rows[record["archive"]].append(row)
    held_summary = {name: {**summarize(rows), "by_cell": rows} for name, rows in held_rows.items()}

    return {"numpy_version": np.__version__, "hidden_cable_um": HIDDEN_LENGTH, "learned_advance_um": advance,
            "training_cells": len(training), "training_tips": sum(map(len, projections.values())),
            "held_archives": held_summary, "leave_one_training_archive_out": by_archive,
            "held_tips": tip_results,
            "growth_results_sha256": hashlib.sha256(growth_file.read_bytes()).hexdigest(),
            "sampling_code_sha256": hashlib.sha256((HERE / "growth.py").read_bytes()).hexdigest(),
            "tip_protocol_sha256": hashlib.sha256((HERE / "tip_location_protocol.md").read_bytes()).hexdigest()}


if __name__ == "__main__":
    run(main)

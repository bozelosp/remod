"""Test fixed and empirical growth cones on additional original reconstructions."""

from statistics import mean

import numpy as np

from experiments import growth as g
from experiments.common import fingerprint
from .inputs import PLAN, command, extra_cells

P = PLAN["growth"]


def ensemble(path, soma, plane, pooled, name, branch, model):
    draws, failures = [], []
    for seed in range(P["first_seed"], P["first_seed"] + P["draws"]):
        prediction = g.predict("conditional" if model == "pooled" else "fixed",
                               path.points[:2], path.radii[1], soma, plane, {}, pooled,
                               name, branch, seed)
        if prediction["complete"]:
            draws.append(prediction["points"][-1])
        else:
            failures.append(seed)
            draws.append(path.points[1])
    endpoints = np.asarray(draws)
    endpoint_error = np.linalg.norm(endpoints - path.points[-1], axis=1).mean()
    distances = np.linalg.norm(endpoints[:, None] - endpoints[None, :], axis=2)
    half_spread = distances.sum() / (2 * len(draws) * (len(draws) - 1))
    return {"mean_distance_um": float(endpoint_error), "half_spread_um": float(half_spread),
            "energy_um": float(endpoint_error - half_spread), "failed_seeds": failures}


def summary(rows, complete_only):
    by_cell = []
    for row in rows:
        cases = [b for b in row["branches"] if not complete_only or
                 all(not b[m]["failed_seeds"] for m in P["models"])]
        if not cases:
            continue
        averages = {m: {k: mean(b[m][k] for b in cases) for k in ("energy_um", "mean_distance_um")}
                    for m in P["models"]}
        by_cell.append({"cell": row["cell"], "branches": len(cases), **averages})
    return {"cells": len(by_cell), "branches": sum(r["branches"] for r in by_cell),
            "cell_means": {m: {k: mean(r[m][k] for r in by_cell) if by_cell else None
                               for k in ("energy_um", "mean_distance_um")} for m in P["models"]},
            "pooled_lower_energy_cells": sum(r["pooled"]["energy_um"] < r["fixed"]["energy_um"] for r in by_cell),
            "by_cell": by_cell}


def measure(archive):
    """Score 32 forecasts per model on four masked tips per newly selected cell."""
    _, pooled, training = g.fit()
    screened, rows = [], []
    for tree, rec in extra_cells(archive, screened):
        if tree.root.kind != 1:
            rec["excluded"] = "soma root required"
            continue
        paths = g.eligible(tree)
        if len(paths) < P["tips"]:
            rec["excluded"] = "fewer than four eligible terminal paths"
            continue
        cell = rec["cell"]
        branches = []
        for branch in sorted(paths, key=lambda b: fingerprint(cell, b))[:P["tips"]]:
            path = paths[branch]
            plane = g.observed_plane(tree, path)
            forecasts = {m: ensemble(path, tree.root.point, plane, pooled, cell, branch, m) for m in P["models"]}
            branches.append({"id": branch, "planar_at_cut": plane is not None, **forecasts})
        rows.append({"cell": cell, "raw_sha256": rec["raw_sha256"], "eligible_tips": len(paths), "branches": branches})
        if len(rows) == P["cells"]:
            break
    counts = {m: sum(len(b[m]["failed_seeds"]) for r in rows for b in r["branches"]) for m in P["models"]}
    return {"training_cells": sorted(training), "training_steps": len(pooled), "numpy": np.__version__,
            "screened": screened, "tries_per_model": sum(len(r["branches"]) for r in rows) * P["draws"],
            "failed_draws": counts, "all": summary(rows, False),
            "complete_ensembles": summary(rows, True), "cells": rows}


if __name__ == "__main__":
    command(measure, ("experiments/cycle2/transfer.py", "experiments/common.py", "experiments/growth.py",
                      "experiments/protocol.json", "remodeling_actions.py", "swc_parser.py"))

"""Fit terminal-path geometry on CA3 archives and score two held-out archives."""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from math import acos, degrees, dist, exp, log
from statistics import mean
from typing import NamedTuple

import numpy as np

from remod import parse_swc
from remod.model import proximal_cable_radius
from remodeling_actions import GrowthError, create_points
from swc_parser import spatial_dimension_from_points
from .common import PROTOCOL, cells, fingerprint, run, stream

P = PROTOCOL["growth"]
METRICS = ("tip_error_um", "mean_turn_error_deg", "end_radius_error_um", "radial_error_um")
MODELS = ("fixed", "conditional")


def turn(a, b, c):
    u, v = b - a, c - b
    cosine = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v))
    return degrees(acos(float(np.clip(cosine, -1.0, 1.0))))


class TipPath(NamedTuple):
    points: list[np.ndarray]
    radii: list[float]
    replaced_ids: frozenset[int]


def samples(tree, branch):
    """Interpolate the final 20 µm of a terminal branch at common arc distances."""
    nodes = [tree.node(branch.proximal), *(tree.node(i) for i in branch.node_ids)]
    radius = [n.radius for n in nodes]
    radius[0] = proximal_cable_radius(nodes[0].kind, nodes[1].kind, radius[0], radius[1])
    arc = [0.0]
    for a, b in zip(nodes, nodes[1:]):
        arc.append(arc[-1] + dist(a.point, b.point))
    total = arc[-1]
    step = P["step_um"]
    intervals = P["hidden_steps"] + 1
    if total < step * intervals:
        return None
    points, radii = [], []
    for i in range(intervals, -1, -1):
        x = total - i * step
        hi = bisect_left(arc, x)
        if arc[hi] == x:
            p, r = nodes[hi].point, radius[hi]
        else:
            lo = hi - 1
            fraction = (x - arc[lo]) / (arc[hi] - arc[lo])
            p = [a + fraction * (b - a) for a, b in zip(nodes[lo].point, nodes[hi].point)]
            r = radius[lo] + fraction * (radius[hi] - radius[lo])
        points.append(np.asarray(p, dtype=float))
        radii.append(r)
    if min(radii) <= 0 or any(np.array_equal(a, b) for a, b in zip(points, points[1:])):
        return None
    # Replace the trace at and beyond the cut with its single observed endpoint.
    cut = total - P["hidden_steps"] * step
    replaced = frozenset(n.id for n in nodes[bisect_left(arc, cut):])
    return TipPath(points, radii, replaced)


def observed_plane(tree, path):
    visible = [node.point for node in tree.nodes if node.id not in path.replaced_ids]
    visible.append(path.points[1])
    return spatial_dimension_from_points(visible, tree.root.point)[2]


def eligible(tree):
    paths = {}
    for b in tree.branches:
        if tree.children(b.node_ids[-1]) or any(tree.node(i).kind not in (3, 4) for i in b.node_ids):
            continue
        path = samples(tree, b)
        if path is not None:
            paths[b.id] = path
    return paths


def radial_bin(point, soma):
    return bisect_right(P["radial_bin_edges_um"], dist(point, soma))


def fit():
    bins = defaultdict(list)
    roster = {}
    for name, metadata, source in cells("ca3"):
        if metadata["archive"] == "Claiborne" or "Dendrites Complete" not in (metadata["integrity"] or ""):
            continue
        tree = parse_swc(source)
        paths = eligible(tree)
        roster[name] = {"archive": metadata["archive"], "source_sha256": metadata["control_file"]["sha256"],
                        "eligible_tips": len(paths)}
        for path in paths.values():
            points, radii = path.points, path.radii
            for i in range(1, len(points) - 1):
                group = radial_bin(points[i], tree.root.point)
                bins[group].append((turn(*points[i-1:i+2]), log(radii[i+1] / radii[i])))
    pooled = [v for group in sorted(bins) for v in bins[group]]
    if not pooled:
        raise ValueError("the training cohort has no eligible terminal paths")
    return bins, pooled, roster


def predict(model, prefix, radius, soma, plane, bins, pooled, name, branch, seed):
    generated = list(prefix)
    directions = stream(name, branch, seed, "direction")
    geometry = stream(name, branch, seed, "angle-and-taper")
    for i in range(1, P["hidden_steps"] + 1):
        angle, taper = 5.0, 0.0
        if model == "conditional":
            group = radial_bin(generated[-1], soma)
            angle, taper = geometry.choice(bins.get(group) or pooled)
        try:
            new = create_points(P["step_um"], angle, generated[-2], generated[-1], soma,
                                1, directions, plane_normal=plane)[0]
        except GrowthError as error:
            return {"complete": False, "failed_step": i, "reason": str(error)}
        generated.append(np.asarray(new))
        radius *= exp(taper)
    return {"complete": True, "points": generated, "end_radius": radius}


def score(forecast, path, soma):
    if not forecast["complete"]:
        return forecast
    generated, obs = forecast["points"], path.points
    angles = [abs(turn(*generated[k:k+3]) - turn(*obs[k:k+3])) for k in range(len(obs) - 2)]
    return {"complete": True, "tip_error_um": dist(generated[-1], obs[-1]),
            "mean_turn_error_deg": mean(angles), "end_radius_error_um": abs(forecast["end_radius"] - path.radii[-1]),
            "radial_error_um": abs(dist(generated[-1], soma) - dist(obs[-1], soma))}


def summarize(rows):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["cell"]].append(row)
    out = {"cells": len(grouped), "attempts_per_model": len(rows),
           "joint_completions": sum(all(r[m]["complete"] for m in MODELS) for r in rows),
           "observed_inward_paths": len({(r["cell"], r["branch"]) for r in rows if r["observed_inward"]}),
           "unique_paths": len({(r["cell"], r["branch"]) for r in rows})}
    for model in MODELS:
        rates = []
        errors = defaultdict(list)
        for attempts in grouped.values():
            rates.append(mean(r[model]["complete"] for r in attempts))
            pairs = [r for r in attempts if all(r[m]["complete"] for m in MODELS)]
            if pairs:
                for metric in METRICS:
                    errors[metric].append(mean(r[model][metric] for r in pairs))
        out[model] = {"completed": sum(r[model]["complete"] for r in rows),
                      "mean_cell_completion": mean(rates), "cells_with_joint_completion": len(errors[METRICS[0]]),
                      "joint_cell_means": {k: mean(v) for k, v in errors.items()}}
    return out


def main():
    """Score the fixed and distance-conditioned continuations on the same hidden paths."""
    bins, pooled, train = fit()
    attempts, test = [], {}
    summaries = {}
    for study, archive in (("ca3", "Claiborne"), ("bla", "Lee")):
        block = []
        for name, metadata, source in cells(study):
            if metadata["archive"] != archive:
                continue
            tree = parse_swc(source)
            paths = eligible(tree)
            selected = sorted(paths, key=lambda b: fingerprint(name, b))[:P["tips_per_cell"]]
            planar_tips = []
            test[name] = {"archive": archive, "source_sha256": metadata["control_file"]["sha256"],
                          "eligible_tips": len(paths), "sampled_tips": selected, "planar_at_cut": planar_tips}
            for branch in selected:
                path = paths[branch]
                plane = observed_plane(tree, path)
                if plane is not None:
                    planar_tips.append(branch)
                radial = [dist(p, tree.root.point) for p in path.points[1:]]
                for seed in P["seeds"]:
                    row = {"cell": name, "branch": branch, "seed": seed,
                           "observed_inward": any(b < a for a, b in zip(radial, radial[1:]))}
                    for model in MODELS:
                        forecast = predict(model, path.points[:2], path.radii[1], tree.root.point, plane,
                                           bins, pooled, name, branch, seed)
                        row[model] = score(forecast, path, tree.root.point)
                    block.append(row)
        summaries[archive] = summarize(block)
        attempts.extend(block)
    return {"numpy_version": np.__version__, "training_cells": train, "training_steps_by_radial_bin":
            [len(bins.get(i, [])) for i in range(len(P["radial_bin_edges_um"]) + 1)],
            "evaluation_cells": test, "archives": summaries, "attempts": attempts}


if __name__ == "__main__":
    run(main)

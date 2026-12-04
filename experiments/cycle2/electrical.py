"""Compare terminal pruning and shortening after matching both cable length and area."""

import json
from math import dist, fsum, hypot, pi
from statistics import median

import neuron
from neuron import h

from remod import parse_swc, scale_radii
from remod.model import proximal_cable_radius
from experiments import passive
from experiments.common import cells
from .inputs import PLAN, ROOT, command, extra_cells

P = PLAN["electric"]
ARMS = ("terminal_pruning", "uniform_shortening")


def apical_frusta(tree):
    terms = []
    for node in tree.nodes:
        if node.kind != 4:
            continue
        parent = tree.node(node.parent)
        r0 = proximal_cable_radius(parent.kind, node.kind, parent.radius, node.radius)
        terms.append((dist(parent.point, node.point), pi * (r0 + node.radius), node.radius - r0))
    return terms


def area(terms, scale=1.0):
    return fsum(scale * circumference * hypot(length, scale * taper)
                for length, circumference, taper in terms)


def match_area(tree, target, terms):
    lo, hi = 0.0, max(1.0, 2 * target / area(terms))
    for _ in range(60):
        middle = (lo + hi) / 2
        if area(terms, middle) < target:
            lo = middle
        else:
            hi = middle
    factor = (lo + hi) / 2
    return scale_radii(tree, {n.id: factor for n in tree.nodes if n.kind == 4}), factor


def landmarks(tree):
    _, paths = passive.geometry(tree)
    basal = {b.id: (paths[b.proximal] + paths[b.node_ids[-1]]) / 2 for b in tree.branches
             if tree.node(b.id).kind == 3 and paths[b.node_ids[-1]] > paths[b.proximal]}
    selected = {}
    for goal in P["basal_path_targets_um"]:
        branch = min(basal, key=lambda b: (abs(basal[b] - goal), b))
        selected[str(goal)] = {"branch": branch, "path_um": basal.pop(branch)}
    return selected


def eligibility(tree):
    if sum(n.kind == 1 for n in tree.nodes) != 1 or {n.kind for n in tree.nodes} != {1, 3, 4}:
        return "requires single soma and only basal and apical dendrites"
    if any(n.parent != -1 and tree.node(n.parent).kind not in (1, n.kind) for n in tree.nodes):
        return "dendrite changes regional type"
    edges, _ = passive.geometry(tree)
    basal = [b for b in tree.branches if tree.node(b.id).kind == 3 and sum(edges[i] for i in b.node_ids) > 0]
    apical = [b for b in tree.branches if tree.node(b.id).kind == 4]
    tips = [b for b in apical if not tree.children(b.node_ids[-1]) and sum(edges[i] for i in b.node_ids) > 0]
    if len(basal) < len(P["basal_path_targets_um"]) or len(tips) < passive.P["growth_tips"]:
        return "insufficient basal landmarks or apical terminals"
    if not any(len(tree.children(b.node_ids[-1])) >= 2 for b in apical):
        return "no fork-bearing apical subtree"
    return None


def measure_cell(tree, name, sha, cohort):
    variants, edit = passive.interventions(tree, name)
    sites = landmarks(tree)
    terms = {arm: apical_frusta(variants[arm]) for arm in ARMS}
    target = sum(area(x) for x in terms.values()) / 2
    result = {}
    for arm in ARMS:
        original = variants[arm]
        corrected, scale = match_area(original, target, terms[arm])
        for condition, morph, factor in (("length_only", original, 1.0), ("length_and_area", corrected, scale)):
            outcomes = result.setdefault(condition, {})
            by_site = {}
            for label, site in sites.items():
                by_site[label] = {mesh: passive.simulate(morph, site["branch"], passive.P[mesh])
                                  for mesh in ("mesh", "refined_mesh")}
            outcomes[arm] = {"radius_scale": factor, "morphology_sha256": morph.digest,
                             "length_um": fsum(passive.geometry(morph)[0].values()),
                             "apical_area_um2": area(apical_frusta(morph)), "sites": by_site}
    return {"cell": name, "cohort": cohort, "source_sha256": sha, "sites": sites,
            "intervention": edit, "target_apical_area_um2": target, "arms": result}


def summarize(rows, cohort):
    chosen = [r for r in rows if r["cohort"] == cohort and "arms" in r]
    out = {}
    for condition in ("length_only", "length_and_area"):
        by_site = {}
        for label in map(str, P["basal_path_targets_um"]):
            scores = {}
            for metric in passive.ELECTRICAL:
                deltas, resolved = [], 0
                for row in chosen:
                    first, second = [row["arms"][condition][arm]["sites"][label] for arm in ARMS]
                    a, b = first["mesh"][metric], second["mesh"][metric]
                    x, y = first["refined_mesh"][metric], second["refined_mesh"][metric]
                    delta = a-b
                    deltas.append(delta)
                    resolved += delta * (x-y) > 0 and abs(delta) > abs(a-x) + abs(b-y)
                scores[metric] = {"median_difference": median(deltas) if deltas else None,
                                  "positive": sum(v > 0 for v in deltas), "numerically_resolved": resolved}
            by_site[label] = scores
        out[condition] = by_site
    return {"completed_cells": len(chosen), "contrasts": out}


def measure(archive):
    """Run the original and new-cell panels at three homologous basal input sites."""
    h.load_file("stdrun.hoc")
    h.cvode_active(0)
    names = {r["cell"] for r in json.loads((ROOT / "experiments/results/passive.json").read_text())["cells"]}
    selected = [(parse_swc(src), n, m["control_file"]["sha256"], "original")
                for n, m, src in cells("ca3") if n in names]
    screened = []
    for tree, rec in extra_cells(archive, screened):
        reason = eligibility(tree)
        if reason:
            rec["excluded"] = reason
            continue
        selected.append((tree, rec["cell"], rec["raw_sha256"], "additional"))
        if len(selected) == len(names) + P["extra_cells"]:
            break
    rows = []
    for tree, name, sha, cohort in selected:
        try:
            rows.append(measure_cell(tree, name, sha, cohort))
        except ValueError as exc:
            rows.append({"cell": name, "cohort": cohort, "source_sha256": sha, "failed": str(exc)})
    return {"neuron_version": neuron.__version__, "screened_additional": screened,
            "cohorts": {c: summarize(rows, c) for c in ("original", "additional")}, "cells": rows}


if __name__ == "__main__":
    command(measure, ("experiments/cycle2/electrical.py", "experiments/passive.py", "experiments/common.py",
                      "experiments/protocol.json", "remod/transforms.py", "remod/metrics.py", "study_runner.py"))

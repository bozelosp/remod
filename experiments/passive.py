"""Run length-matched apical interventions on single-soma CA3 reconstructions."""

from math import ceil, cosh, dist, fsum, isclose, pi, sqrt, tanh
from statistics import median

import neuron
from neuron import h

from remod import graft, parse_swc, prune, scale_edges, trim_terminal
from remod.model import proximal_cable_radius
from .common import PROTOCOL, cells, run, stream

P = PROTOCOL["passive"]
ELECTRICAL = ("input_dc_mohm", "transfer_dc_mohm", "transfer_50hz_mohm",
              "single_epsp_mv", "paired_over_single")
CONTRASTS = (("terminal_pruning", "uniform_shortening"),
             ("subtree_removal", "uniform_shortening"),
             ("targeted_growth", "random_growth"))


def geometry(tree):
    edges = {}
    paths = {tree.root.id: 0.0}
    for node in tree.nodes[1:]:
        edges[node.id] = dist(node.point, tree.node(node.parent).point)
        paths[node.id] = paths[node.parent] + edges[node.id]
    return edges, paths


def extend(tree, tips, amount):
    for branch in tips:
        tip = tree.node(branch.node_ids[-1])
        points = [branch.proximal, *branch.node_ids[:-1]]
        prev = next(tree.node(i) for i in reversed(points) if tree.node(i).point != tip.point)
        norm = dist(tip.point, prev.point)
        offset = tuple((v - u) * (amount / len(tips)) / norm for u, v in zip(prev.point, tip.point))
        tree = graft(tree, tip.id, [(tip.kind, offset, tip.radius)])
    return tree


def interventions(tree, cell):
    edges, paths = geometry(tree)
    total = fsum(edges.values())
    branches = tree.branches
    basal = [b for b in branches if tree.node(b.id).kind == 3 and paths[b.node_ids[-1]] > paths[b.proximal]]
    def midpoint(branch):
        return (paths[branch.proximal] + paths[branch.node_ids[-1]]) / 2
    landmark = min(basal, key=lambda b: (abs(midpoint(b) - P["landmark_path_um"]), b.id))
    apical = [b for b in branches if tree.node(b.id).kind == 4]
    terminals = [b for b in apical if not tree.children(b.node_ids[-1]) and paths[b.node_ids[-1]] > paths[b.proximal]]
    subtree = dict(edges)
    for node in reversed(tree.nodes[1:]):
        if node.parent in subtree:
            subtree[node.parent] += subtree[node.id]
    target = total * P["subtree_target_fraction"]
    roots = [b.id for b in apical if len(tree.children(b.node_ids[-1])) >= 2]
    root = min(roots, key=lambda i: (abs(subtree[i] - target), i))
    loss = subtree[root]
    apical_length = fsum(edges[n.id] for n in tree.nodes if n.kind == 4)
    scale = 1 - loss / apical_length
    ordered = list(terminals)
    stream(P["random_seed"], cell, "prune").shuffle(ordered)
    remaining = loss
    removed = []
    partial = None
    tips_pruned = tree
    for b in ordered:
        length = fsum(edges[i] for i in b.node_ids)
        if remaining < length:
            partial = {"branch": b.id, "trim_um": remaining}
            tips_pruned = trim_terminal(tree, b.id, length=remaining)
            remaining = 0.0
            break
        removed.append(b.id)
        remaining -= length
        if remaining == 0:
            break
    if remaining:
        raise ValueError(f"{cell} has insufficient terminal cable for its matched loss")
    n_tips = P["growth_tips"]
    distal = sorted(terminals, key=lambda b: (-paths[b.node_ids[-1]], b.id))[:n_tips]
    random_tips = stream(P["random_seed"], cell, "extend").sample(terminals, n_tips)
    variants = {
        "control": tree,
        "terminal_pruning": prune(tips_pruned, removed),
        "uniform_shortening": scale_edges(tree, {n.id: scale for n in tree.nodes if n.kind == 4}),
        "subtree_removal": prune(tree, [root]),
        "targeted_growth": extend(tree, distal, loss),
        "random_growth": extend(tree, random_tips, loss),
    }
    receipt = {"baseline_um": total, "change_um": loss, "apical_scale": scale,
               "landmark_branch": landmark.id, "landmark_path_um": midpoint(landmark),
               "subtree_root": root, "whole_terminal_branches": removed,
               "partial_terminal": partial, "targeted_tips": [b.node_ids[-1] for b in distal],
               "random_tips": [b.node_ids[-1] for b in random_tips]}
    return variants, receipt


def simulate(tree, landmark, mesh):
    """Build one tapered pt3d section per branch and stimulate the preserved basal site."""
    soma = h.Section(name="soma")
    sections = [soma]
    try:
        soma.L = soma.diam = 2 * tree.root.radius
        by_branch = {}
        ends = {tree.root.id: soma(0.5)}
        by_first = {b.id: b for b in tree.branches}
        for node in tree.nodes:
            if node.id not in by_first:
                continue
            branch = by_first[node.id]
            start = tree.node(branch.proximal)
            nodes = [tree.node(i) for i in branch.node_ids]
            if all(n.point == start.point for n in nodes):
                ends[nodes[-1].id] = ends[start.id]
                continue
            sec = h.Section(name=f"branch_{node.id}")
            sections.append(sec)
            sec.connect(ends[start.id])
            r0 = proximal_cable_radius(start.kind, node.kind, start.radius, node.radius)
            h.pt3dadd(*start.point, 2 * r0, sec=sec)
            for n in nodes:
                h.pt3dadd(*n.point, 2 * n.radius, sec=sec)
            minimum = max(1, ceil(sec.L / mesh["max_segment_um"]))
            sec.nseg = minimum if minimum % 2 else minimum + 1
            ends[nodes[-1].id] = sec(1.0)
            by_branch[node.id] = sec
        for sec in sections:
            sec.Ra, sec.cm = P["ra_ohm_cm"], P["cm_uf_cm2"]
            sec.insert("pas")
            for segment in sec:
                segment.pas.g = 1 / P["rm_ohm_cm2"]
                segment.pas.e = P["rest_mv"]
        site = by_branch[landmark]
        h.dt = mesh["dt_ms"]
        h.steps_per_ms = 1 / h.dt
        h.celsius = P["temperature_c"]
        h.finitialize(P["rest_mv"])
        z = h.Impedance()
        z.loc(0.5, sec=soma)
        z.compute(0)
        out = {"input_dc_mohm": z.input(0.5, sec=soma), "transfer_dc_mohm": z.transfer(0.5, sec=site)}
        z.compute(P["frequency_hz"])
        out["transfer_50hz_mohm"] = z.transfer(0.5, sec=site)
        syn = P["synapse"]
        synapse = h.Exp2Syn(site(0.5))
        synapse.tau1, synapse.tau2, synapse.e = syn["rise_ms"], syn["decay_ms"], syn["reversal_mv"]
        event = h.NetCon(None, synapse)
        event.weight[0] = syn["peak_us"]
        voltage = h.Vector().record(soma(0.5)._ref_v)
        peaks = []
        for count in (1, 2):
            h.finitialize(P["rest_mv"])
            for i in range(count):
                event.event(syn["first_ms"] + i * syn["interval_ms"])
            h.continuerun(syn["stop_ms"])
            peaks.append(max(voltage) - P["rest_mv"])
        out.update(single_epsp_mv=peaks[0], paired_over_single=peaks[1] / peaks[0],
                   area_um2=fsum(seg.area() for sec in sections for seg in sec),
                   neuron_dendritic_um=fsum(sec.L for sec in sections[1:]),
                   compartments=sum(sec.nseg for sec in sections))
        return out
    finally:
        for sec in reversed(sections):
            h.delete_section(sec=sec)


def cylinder_check():
    """Compare DC impedances to the sealed passive cable with an isopotential soma."""
    model = parse_swc("1 1 0 0 0 10 -1\n2 3 200 0 0 1 1\n")
    radius, length, soma_radius = 1e-4, 200e-4, 10e-4  # cm
    space = sqrt(radius * P["rm_ohm_cm2"] / (2 * P["ra_ohm_cm"]))
    soma_g = 4 * pi * soma_radius**2 / P["rm_ohm_cm2"]
    cable_g = pi * radius**2 / (P["ra_ohm_cm"] * space) * tanh(length / space)
    rin = 1e-6 / (soma_g + cable_g)
    expected = {"input_dc_mohm": rin, "transfer_dc_mohm": rin * cosh(0.5 * length / space) / cosh(length / space)}
    measured = simulate(model, 2, P["refined_mesh"])
    return {"analytic": expected, "simulated": {k: measured[k] for k in expected}}


def main():
    """Compare equal amounts of apical gain or loss in passive CA3 cable models."""
    h.load_file("stdrun.hoc")
    h.cvode_active(0)
    rows = []
    checked = 0
    for name, metadata, source in cells("ca3"):
        tree = parse_swc(source)
        checked += 1
        if (metadata["source_condition"] != "Control" or sum(n.kind == 1 for n in tree.nodes) != 1
                or {n.kind for n in tree.nodes} != {1, 3, 4}):
            continue
        variants, receipt = interventions(tree, name)
        outcomes = {}
        for arm, variant in variants.items():
            length = fsum(geometry(variant)[0].values())
            sign = 0 if arm == "control" else (1 if arm.endswith("growth") else -1)
            target = receipt["baseline_um"] + sign * receipt["change_um"]
            if not isclose(length, target, rel_tol=1e-12):
                raise ValueError(f"unmatched dendritic length in {name} {arm}")
            measurements = {mesh: simulate(variant, receipt["landmark_branch"], P[mesh])
                            for mesh in ("mesh", "refined_mesh")}
            forks = sum(len(variant.children(n.id)) >= 2 for n in variant.nodes if n.kind == 4)
            outcomes[arm] = {"morphology_sha256": variant.digest, "length_um": length, "apical_forks": forks,
                             "length_error_um": length - target, **measurements}
        rows.append({"cell": name, "archive": metadata["archive"], "source_sha256": metadata["control_file"]["sha256"],
                     "intervention": receipt, "outcomes": outcomes})
    summary = {}
    for a, b in CONTRASTS:
        summary[f"{a}_minus_{b}"] = {metric: median(r["outcomes"][a]["mesh"][metric] -
            r["outcomes"][b]["mesh"][metric] for r in rows) for metric in ELECTRICAL}
    changes = {metric: max(abs(out["mesh"][metric] / out["refined_mesh"][metric] - 1)
                           for row in rows for out in row["outcomes"].values()) for metric in ELECTRICAL}
    return {"neuron_version": neuron.__version__, "screened_cells": checked, "included_cells": len(rows),
            "sealed_cylinder_dc": cylinder_check(),
            "median_paired_differences": summary, "max_refinement_relative_change": changes, "cells": rows}


if __name__ == "__main__":
    run(main)

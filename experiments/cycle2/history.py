"""Reconstruct the archived plotting summaries and read extension directly from SWC geometry."""

import hashlib
import re
from collections import defaultdict
from math import dist, floor, fsum
from statistics import median

import numpy as np

from remod import parse_swc
from study_runner import load_study, reference_swc
from .inputs import command, sha

NUMBER = re.compile(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?")
TOL = 0.0100001  # Two stages reported at 0.01 can differ by one last digit at a tie.


def numbers(line):
    return [float(v) for v in NUMBER.findall(line)]


def rounded(x):
    return floor(x / 0.01 + 0.5) * 0.01


def reduce_pair(mu, sd, quartiles):
    pair = (rounded(mu), rounded(sd))
    if quartiles:
        return [rounded(v) for v in np.percentile(pair, [50, 25, 75])]
    return [rounded(float(np.mean(pair))), rounded(float(np.std(pair)))]


def profile(archive, study, metric, quartiles=False):
    names = sorted(load_study(study)["cells"])
    table_name = "average_sholl_" + ("median_" if quartiles else "") + metric + ".txt"
    table = archive / (study + "_cells_remodeled") / "paper_data" / table_name
    bounds = [numbers(line) for line in table.read_text().splitlines() if line.strip()]
    width = 4 if quartiles else 3
    records, hashes = {}, {}
    for pos, condition in enumerate(("control", "edited")):
        folder = archive / (study + "_cells")
        if condition == "edited":
            folder = folder / "copy"
        shell_values = defaultdict(list)
        digest = hashlib.sha256()
        for name in names:
            path = folder / "downloads/statistics" / (name + "_sholl_" + ("median_" if quartiles else "") + metric + ".txt")
            digest.update((path.name + " " + sha(path) + "\n").encode())
            for line in path.read_text().splitlines():
                if line.strip():
                    shell, val = numbers(line)
                    shell_values[shell].append(val)
        hashes[condition] = digest.hexdigest()
        rows = []
        for both in bounds:
            if len(both) != 2 * width:
                raise ValueError(f"{table.name}: malformed plotting row")
            shell, *saved = both[pos*width:(pos+1)*width]
            values = shell_values.get(shell, [])
            if not values:
                rows.append({"upper_um": shell, "contributors": 0, "plot": saved})
                continue
            mu, sd = float(np.mean(values)), float(np.std(values))
            if quartiles:
                direct = [float(v) for v in np.percentile(values, [50, 25, 75])]
            else:
                direct = [mu, sd]
            second = reduce_pair(mu, sd, quartiles)
            rows.append({"upper_um": shell, "contributors": len(values), "plot": saved,
                         "single": direct, "two_pass": second,
                         "single_max_error": max(abs(a-b) for a,b in zip(saved,direct)),
                         "two_pass_max_error": max(abs(a-b) for a,b in zip(saved,second))})
            if len(values) < len(names):
                # Exploratory check of how treating an absent cell's shell as zero affects the comparison.
                padded = values + [0.0] * (len(names) - len(values))
                alternative = reduce_pair(np.mean(padded), np.std(padded), quartiles)
                rows[-1]["zero_filled_two_pass"] = alternative
        records[condition] = rows
    measured = [r for phase in records.values() for r in phase if r["contributors"]]
    return {"study": study, "table": table_name, "plot_sha256": sha(table), "source_list_sha256": hashes,
            "rounding_tolerance": TOL, "compared": len(measured),
            "unequal_shell_labels": [[row[0], row[width]] for row in bounds if row[0] != row[width]],
            "matched_once": sum(r["single_max_error"] <= TOL for r in measured),
            "matched_twice": sum(r["two_pass_max_error"] <= TOL for r in measured),
            "rows": records}


def key(node):
    # The historical writer stored xyz in hundredths of a micrometre.
    return (node.kind, *(round(x * 100) for x in node.point))


def correspond(before, after):
    matched = {}
    if key(before.root) != key(after.root):
        return matched
    stack = [(before.root, after.root)]
    while stack:
        orig, edited = stack.pop()
        matched[orig.id] = edited.id
        left, right = defaultdict(list), defaultdict(list)
        for n in before.children(orig.id):
            left[key(n)].append(n)
        for n in after.children(edited.id):
            right[key(n)].append(n)
        for k, old in left.items():
            if len(old) == len(right[k]) == 1:
                stack.append((old[0], right[k][0]))
    return matched


def extensions():
    study = load_study("bla")
    rows = []
    for name in sorted(study["cells"]):
        # Neither the matching nor the measurement uses comments, edit headers or selected IDs.
        original, edited = [parse_swc("\n".join(line for line in reference_swc(study, name, role).splitlines()
                            if not line.lstrip().startswith("#"))) for role in ("control", "archived")]
        mapping = correspond(original, edited)
        retained = set(mapping.values())
        measured = []
        forked = 0
        for branch in original.branches:
            tip = original.node(branch.node_ids[-1])
            if original.children(tip.id) or tip.kind not in (3, 4) or tip.id not in mapping:
                continue
            end = edited.node(mapping[tip.id])
            children = edited.children(end.id)
            if len(children) > 1:
                forked += 1
            if len(children) != 1:
                continue
            steps = []
            while len(children) == 1 and children[0].id not in retained:
                child = children[0]
                steps.append(dist(end.point, child.point))
                end = child
                children = edited.children(end.id)
            if children or not steps:
                continue
            edges = [original.node(i) for i in (branch.proximal, *branch.node_ids)]
            length = fsum(dist(a.point,b.point) for a,b in zip(edges,edges[1:]))
            if length:
                added = fsum(steps)
                measured.append({"original_tip": tip.id, "edited_tip": end.id, "original_path_um": length,
                                 "added_um": added, "extension_pct": 100 * added / length})
        rows.append({"cell": name, "original_samples": len(original.nodes), "matched_samples": len(mapping),
                     "new_forks_at_original_tips": forked, "single_continuations": measured})
    percents = [r["extension_pct"] for cell in rows for r in cell["single_continuations"]]
    return {"cells": rows, "observed_continuations": len(percents), "median_pct": median(percents),
            "range_pct": [min(percents), max(percents)],
            "closer_to_77": sum(abs(x-77) < abs(x-70) for x in percents)}


def measure(archive):
    """Audit the original radial summaries and infer BLA extension on unbranched added paths."""
    panels = [profile(archive, "ca3", m) for m in ("apical_length", "basal_length", "apical_bp", "basal_bp")]
    panels += [profile(archive, "bla", "basal_length"), profile(archive, "bla", "basal_bp"),
               profile(archive, "bla", "basal_length", quartiles=True)]
    return {"radial": panels, "bla_geometry": extensions(), "numpy": np.__version__}


if __name__ == "__main__":
    command(measure, ("experiments/cycle2/history.py", "study_runner.py"))

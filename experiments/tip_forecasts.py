"""Replay the endpoint distribution, transfer and radial-constraint experiments."""
import argparse
import csv
import hashlib
import math
from pathlib import Path
from statistics import median

import numpy as np

from . import growth as g


ROOT = Path(__file__).resolve().parents[1]
FIELDS = ("experiment", "archive", "cell", "swc_sha256", "branch", "seed_start", "visible_inward",
          "hidden_inward", "model", "failed_draws", "mean_draw_distance_um", "energy_um")
# The first four eligible tips in each cell were used for the original growth pilot.
PANELS = (
    ("distribution", 4, 8, 7600, ("straight", "fixed", "conditional")),
    ("angle_ablation", 8, 12, 7800, ("fixed", "conditional", "pooled", "median")),
    ("direction", 12, 16, 8200, ("outward", "free", "rescue")),
    ("targeted_rescue", 16, None, 8300, ("outward", "free", "rescue", "targeted")),
)
SMITH_PANELS = (
    ("transfer", 0, None, 8000, ("fixed", "conditional", "pooled")),
    ("direction", 0, None, 8200, ("outward", "free", "rescue")),
)


def reconstructions():
    for study, archive in (("ca3", "Claiborne"), ("bla", "Lee")):
        for name, metadata, source in g.cells(study):
            if metadata["archive"] == archive:
                yield archive, name, metadata["control_file"]["sha256"], source, PANELS
    for name, filename in (("NMO_01999", "0-2.CNG.swc"), ("NMO_02000", "0-2a.CNG.swc")):
        raw = (ROOT / "swc_files" / filename).read_bytes()
        yield "Smith", name, hashlib.sha256(raw).hexdigest(), raw.decode(), SMITH_PANELS


def unconstrained(prefix, plane, pooled, name, branch, seed):
    direction = g.stream(name, branch, seed, "direction")
    geometry = g.stream(name, branch, seed, "angle-and-taper")
    start, stop = prefix
    for _ in range(g.P["hidden_steps"]):
        angle, _ = geometry.choice(pooled)
        try:
            point = g.create_points(g.P["step_um"], angle, start, stop, None, 1, direction, plane_normal=plane)[0]
        except g.GrowthError:
            return False, prefix[1]
        start, stop = stop, point
    return True, stop


def branch_rows(archive, name, sha, tree, branch, path, experiment, seed_start, models, groups):
    soma = tree.root.point
    radii = [math.dist(p, soma) for p in path.points]
    inward = radii[1] < radii[0]
    hidden_inward = any(b < a for a, b in zip(radii[1:-1], radii[2:]))
    plane = g.observed_plane(tree, path)
    start, stop = path.points[:2]
    ends = {m: [] for m in models}
    failures = dict.fromkeys(models, 0)
    for seed in range(seed_start, seed_start + 32):
        draws = {}
        for model in models:
            if model == "free":
                draw = unconstrained((start, stop), plane, groups["pooled"][2], name, branch, seed)
            elif model == "rescue":
                draw = draws["outward"] if draws["outward"][0] else draws["free"]
            elif model == "targeted":
                draw = draws["rescue" if inward else "outward"]
            elif model == "straight":
                if seed != seed_start:
                    continue
                draw = True, stop + 15 * (stop - start) / np.linalg.norm(stop - start)
            else:
                mode, bins, training = groups[model]
                prediction = g.predict(mode, (start, stop), path.radii[1], soma, plane,
                                       bins, training, name, branch, seed)
                ok = prediction["complete"]
                draw = ok, prediction["points"][-1] if ok else stop
            draws[model] = draw
            ends[model].append(draw[1])
            failures[model] += int(not draw[0])
    for model, points in ends.items():
        array = np.asarray(points)
        distance = np.linalg.norm(array - path.points[-1], axis=1).mean()
        size = len(array)
        spread = (np.linalg.norm(array[:, None] - array[None, :], axis=2).sum()
                  / (2 * size * (size - 1))) if size > 1 else 0
        yield (experiment, archive, name, sha, branch, seed_start, int(inward), int(hidden_inward),
               model, failures[model], format(distance, ".15g"), format(distance - spread, ".15g"))


def run(output):
    bins, training, roster = g.fit()
    median_turn = median(angle for angle, _ in training)
    groups = {"fixed": ("fixed", {}, []), "pooled": ("conditional", {}, training),
              "outward": ("conditional", {}, training), "conditional": ("conditional", bins, training),
              "median": ("conditional", {}, [(median_turn, 0)])}
    with output.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(FIELDS)
        for archive, name, sha, source, panels in reconstructions():
            assert name not in roster
            tree = g.parse_swc(source)
            eligible = g.eligible(tree)
            ordered = sorted(eligible, key=lambda b: g.fingerprint(name, b))
            for experiment, first, last, seed, models in panels:
                for branch in ordered[first:last]:
                    writer.writerows(branch_rows(archive, name, sha, tree, branch, eligible[branch],
                                                 experiment, seed, models, groups))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    run(parser.parse_args().output)

"""Prepare the two-mesh AuRA comparison from measured, area-matched NEURON arms."""

import argparse
import json
from pathlib import Path

from experiments.aura.prepare import build


def prepare(source, destination):
    measurements = json.loads(source.read_text())
    cells = []
    for cell in measurements["cells"]:
        if "failed" in cell:
            continue
        arms = cell["arms"]["length_and_area"]
        outcomes = {name: {"length_um": arm["length_um"], **arm["sites"]["100"]}
                    for name, arm in arms.items()}
        cells.append({"cell": cell["cell"], "outcomes": outcomes})
    if not cells:
        raise ValueError("no completed area-matched cells")
    build({"cells": cells}, destination)
    manifest = destination / "project.yaml"
    project = json.loads(manifest.read_text())
    project.update(id="remod-passive-area-matched",
                   objective="Do pruning and shortening differ in somatic DC input resistance after matching dendritic length and apical area?",
                   scope=f"The {len(cells)} reconstructions, fixed passive parameters and two numerical meshes in the supplied NEURON measurements.",
                   description="Recompute the signed paired contrasts and their mesh sensitivity from completed simulations. Area matching is checked in the source measurements.",
                   writing_target="REMOD follow-up on area- and length-matched passive dendrites.")
    manifest.write_text(json.dumps(project, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("measurements", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    prepare(args.measurements, args.destination)

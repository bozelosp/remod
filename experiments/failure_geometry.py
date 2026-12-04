"""Determine whether any azimuth could have satisfied a rejected BLA growth step."""

import json
from math import cos, dist, radians, sin, sqrt

from remod import parse_swc
from study_runner import load_study, normalized_steps, reference_swc, run_cell
from .common import PROTOCOL_PATH, run


def main():
    """Revisit the failures already present in the frozen BLA benchmark."""
    baseline = json.loads((PROTOCOL_PATH.parent.parent / "benchmarks/reference-v1.json").read_text())
    schedules = baseline["studies"]["bla"]["recipes"]["published"]["schedules"]
    study = load_study("bla")
    steps = normalized_steps(study["recipes"]["published"]["steps"])
    rows = []
    for seed, schedule in schedules.items():
        for cell, expected in schedule["cells"].items():
            if expected["status"] != "failed":
                continue
            source = reference_swc(study, cell)
            replay = run_cell(study, cell, source, steps, int(seed), False, False)
            receipt = replay["steps"][-1]
            g = receipt["failed_growth"]
            soma = parse_swc(source).root.point
            r = [x - y for x, y in zip(g["tip"], soma)]
            axis = g["unit_direction"]
            dot = sum(x*y for x, y in zip(r, axis))
            theta = radians(g["cone_angle_deg"])
            projection = cos(theta) * dot
            if g["daughters"] == 1:
                perpendicular = dist(r, [dot*u for u in axis])
                projection += sin(theta) * perpendicular
            # Opposed daughters have opposite transverse projections. In free
            # 3D their best common minimum occurs when both projections vanish.
            length = g["step_length"]
            radial_change_squared = 2 * length * projection + length**2
            radius = g["soma_distance"]
            margin = radial_change_squared / (sqrt(radius**2 + radial_change_squared) + radius)
            rows.append({"cell": cell, "seed": int(seed), "step": receipt["step"],
                         "segment": receipt["failed_segment_id"], "diagnostic": g,
                         "soma": soma, "best_worst_daughter_radial_change_um": margin,
                         "outward_impossible_even_in_3d": margin < 0})
    return {"benchmark": baseline["benchmark"], "failures": rows}


if __name__ == "__main__":
    run(main)

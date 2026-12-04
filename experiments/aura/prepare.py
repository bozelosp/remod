"""Create a portable AuRA replication project from the passive pilot measurements."""
import argparse
import hashlib
import json
import shutil
from pathlib import Path


def build(measurements, dest):
    dest.mkdir(parents=True, exist_ok=False)

    def ref(name):
        return {"path": name, "sha256": hashlib.sha256((dest / name).read_bytes()).hexdigest()}

    def write(name, value):
        (dest / name).write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
        return ref(name)

    coarse, fine = {}, {}
    for row in measurements["cells"]:
        name, arms = row["cell"], row["outcomes"]
        if name in coarse:
            raise ValueError("repeated cell")
        coarse[name] = {arm: {"length_um": out["length_um"], "input_dc_mohm": out["mesh"]["input_dc_mohm"]}
                        for arm, out in arms.items()}
        fine[name] = {arm: out["refined_mesh"]["input_dc_mohm"] for arm, out in arms.items()}
    n = len(coarse)
    adapters = {}
    for role in ("produce", "evaluate", "verify"):
        filename = role + ".py"
        shutil.copyfile(Path(__file__).with_name(filename), dest / filename)
        adapters[role] = ref(filename)
    checks = []
    for values, resolved, delta in (([100, 100, 12, 10, 12.1, 10.1], 1, 2),
                                    ([100, 100, 10.1, 10, 9.8, 10], 0, 0.1)):
        scores = {"resolved_cells": resolved, "median_difference_mohm": delta, "max_length_mismatch_um": 0}
        checks.append({"raw": [["example", *values]],
                       "expected": {k: dict.fromkeys(("lower", "value", "upper"), v) for k, v in scores.items()}})
    methods = {"self": {"description": "Compare the uniform-shortening arm with itself.",
                        "parameters": {"first": "uniform_shortening", "second": "uniform_shortening"}},
               "paired": {"description": "Compare terminal pruning and uniform shortening in each cell.",
                          "parameters": {"first": "terminal_pruning", "second": "uniform_shortening"}}}
    hypotheses = {"all": "The paired resistance difference clears refinement drift in every cell.",
                  "some": "At least one cell has a difference within numerical refinement drift."}
    project = {
        "version": 1, "id": "remod-passive-length-matched", "question_kind": "comparison",
        "description": "Independent numerical reanalysis of completed passive cable simulations.",
        "objective": "Does the pattern of apical cable loss alter passive somatic input resistance at matched total length?",
        "scope": f"The {n} eligible CA3 reconstructions and the specified passive biophysics.",
        "hypotheses": hypotheses, "metrics": {"resolved_cells": "target", "median_difference_mohm": "diagnostic",
                                            "max_length_mismatch_um": "diagnostic"},
        "measured_noise": 0.0, "interval_rule": "Exact descriptive statistics of these cells. Compare absolute differences with the sum of each arm's mesh refinements and require consistent sign.",
        "methods": methods, "adapters": adapters,
        "cohorts": {"ca3": {"public": write("coarse.json", coarse), "held_out": write("refined.json", fine)}},
        "verifier_checks": write("checks.json", checks),
        "claim": {"method": "paired", "text": hypotheses["all"], "primary":
                  {"metric": "resolved_cells", "direction": "at_least", "threshold": n},
                  "usefulness": [{"metric": "max_length_mismatch_um", "direction": "at_most", "threshold": 1e-8}],
                  "evidence_rung": "Paired deterministic cable simulations, two discretizations."},
        "compute": {"backend": "docker", "job_seconds": 50, "max_cycles": 2, "concurrency": 1},
        "prior_art": ["Bozelos et al., doi:10.3389/fnana.2015.00156.", "NEURON Impedance class and Exp2Syn."],
        "writing_target": "REMOD morphology-to-function pilot."
    }
    write("project.yaml", project)
    predictions = [{"hypothesis": key, "metric": "resolved_cells", "lower": lo, "upper": hi,
                    "explanation": hypotheses[key]} for key, lo, hi in (("all", n, n), ("some", 0, n-1))]
    write("protocol.json", [{"method": method, "cohort": "ca3", "predictions": predictions} for method in methods])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("measurements", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    build(json.loads(args.measurements.read_text()), args.destination)

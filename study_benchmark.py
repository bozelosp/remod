"""Score a fixed set of published measurements and seeded computational outcomes."""

from __future__ import annotations

import json
import math
import platform
from pathlib import Path

import numpy

from remod.cli import _read_text
from study_runner import digest, load_study, reference, reference_swc, run_study, scalar_metrics
from swc_parser import parse_swc_text


BENCHMARK = Path(__file__).with_name("benchmarks") / "reference-v1.json"


def cell_differences(row, expected, source, close):
    differences = []
    for key in ("status", "failed_step", "error"):
        if row.get(key) != expected.get(key):
            differences.append(key)
    if row.get("input_sha256") != source["input_sha256"]:
        differences.append("input_sha256")
    for side, baseline in (("before", source["before"]), ("after", expected.get("after", {}))):
        for metric, value in baseline.items():
            actual = row.get(side, {}).get(metric)
            same = actual == value if metric.endswith("_forks") else close(actual, value)
            if not same:
                differences.append(f"{side}.{metric}")
    if len(row["steps"]) != len(expected["steps"]):
        differences.append("step count")
    for index, (step, saved) in enumerate(zip(row["steps"], expected["steps"]), 1):
        for field in saved:
            if step.get(field) != saved[field]:
                differences.append(f"step {index} {field}")
    return differences


def score_benchmark():
    baseline = json.loads(_read_text(BENCHMARK, label="benchmark"))
    tolerance = baseline["tolerance"]

    def close(actual, expected):
        return isinstance(actual, (float, int)) and math.isclose(
            actual, expected, abs_tol=tolerance["length_absolute_um"], rel_tol=tolerance["numeric_relative"]
        )

    issues = []
    historical = []
    schedules = []
    archives = 0
    for name, spec in baseline["studies"].items():
        study = reference(load_study(name))
        roster = spec["sources"]
        if set(study["cells"]) != set(roster):
            issues.append(f"{name}: source roster differs")
        for metric, saved in spec["historical"].items():
            pair = study["reference_table"][metric]
            printed = study["endpoints"][metric]["printed_change_pct"]
            error = abs(pair["change_pct"] - saved["published_change_pct"])
            matched = (pair["n"] == saved["pairs"] and printed == saved["published_change_pct"]
                       and close(pair["before"]["mean"], saved["before_mean"])
                       and close(pair["after"]["mean"], saved["after_mean"])
                       and close(pair["change_pct"], saved["archived_change_pct"])
                       and error <= tolerance["published_percentage_points"])
            historical.append({"study": name, "metric": metric, "pairs": pair["n"],
                               "recovered_pct": pair["change_pct"], "published_pct": printed,
                               "absolute_error_pp": error, "matched": matched})
            if not matched:
                issues.append(f"{name}/{metric}: historical reference differs")
        for cell, src in roster.items():
            current = study["cells"].get(cell, {})
            if current.get("control_file", {}).get("original_sha256") != src["original_sha256"]:
                issues.append(f"{name}/{cell}: original input checksum differs")
            if current.get("archived_measurements") != src["archived_measurements"]:
                issues.append(f"{name}/{cell}: archived per-cell measurements differ")
            if "archived_sha256" in src:
                try:
                    swc = reference_swc(study, cell, "archived")
                    measured = scalar_metrics(parse_swc_text(swc), src["archived_after"])
                    if (digest(swc) != src["archived_sha256"]
                        or current["archived_file"]["original_sha256"] != src["archived_original_sha256"]
                        or any(not close(measured[k], v) for k, v in src["archived_after"].items())):
                        raise ValueError("archived geometry differs")
                    archives += 1
                except (OSError, ValueError, KeyError) as exc:
                    issues.append(f"{name}/{cell}: {exc}")
        for recipe, experiment in spec["recipes"].items():
            for seed in baseline["seeds"]:
                saved = experiment["schedules"][str(seed)]
                report = run_study(study, recipe=recipe, seed=seed)
                prefix = f"{name}/{recipe}/seed{seed}"
                if (report["steps"] != experiment["steps"] or report["edit_schema"] != baseline["edit_schema"]
                    or report["measurement_schema"] != baseline["measurement_schema"]):
                    issues.append(f"{prefix}: recipe or measurement definition differs")
                if report["completed"] != saved["completed"]:
                    issues.append(f"{prefix}: completed count differs")
                for metric, pct in saved["paired_change_pct"].items():
                    pair = report["paired"].get(metric, {})
                    if pair.get("n") != saved["completed"] or not close(pair.get("change_pct"), pct):
                        issues.append(f"{prefix}/{metric}: paired estimate or denominator differs")
                actual = {row["cell"]: row for row in report["cells"]}
                matches = 0
                for cell, expected in saved["cells"].items():
                    mismatch = (cell_differences(actual[cell], expected, roster[cell], close)
                                if cell in actual else ["missing cell"])
                    if mismatch:
                        issues.append(f"{prefix}/{cell}: " + ", ".join(mismatch))
                    else:
                        matches += 1
                if set(actual) - saved["cells"].keys():
                    issues.append(f"{prefix}: unexpected cells were scored")
                schedules.append({"study": name, "recipe": recipe, "seed": seed, "matched": matches,
                                  "expected": len(saved["cells"]), "completed": report["completed"],
                                  "failed": report["failed"]})
    return {"benchmark": baseline["benchmark"], "baseline_sha256": digest(_read_text(BENCHMARK)),
            "runtime": {"python": platform.python_version(), "numpy": numpy.__version__},
            "historical": historical, "verified_archived_swcs": archives, "replays": schedules,
            "matched": not issues, "differences": issues}


def format_benchmark(report):
    historical = report["historical"]
    lines = [report["benchmark"], f"Historical endpoints: {sum(item['matched'] for item in historical)}/{len(historical)}",
             f"Archived edited SWCs: {report['verified_archived_swcs']}",
             "Study    Recipe      Seed    Completed    Failed    Matched baseline"]
    for row in report["replays"]:
        lines.append(f"{row['study']:<8} {row['recipe']:<10} {row['seed']:>4} {row['completed']:>12}"
                     f" {row['failed']:>9} {row['matched']:>9}/{row['expected']}")
    lines.append("All reference comparisons matched." if report["matched"] else "Differences:")
    lines.extend(report["differences"])
    return "\n".join(lines) + "\n"

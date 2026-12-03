"""Reproduce the published tables and apply ordered edits to paired SWC cohorts."""

from __future__ import annotations

import csv
import hashlib
import io
import json
import math
from decimal import Decimal
from functools import lru_cache
from pathlib import Path
from statistics import mean, median, quantiles

from json_stats import MEASUREMENT_SCHEMA
from morphology_statistics import radial_profiles, sholl_branch_points, total_length
from remod.cli import _read_text
from remod.metrics import RadialCapacityError
from remodeling_actions import GrowthError
from remod_engine import EDIT_RECIPE, RemodelRequest, remodel_text, validate_file_name, validate_remodel_request
from swc_parser import parse_swc_text

EXAMPLES = Path(__file__).resolve().parent / "examples"
STUDIES = ("ca3", "bla")
STUDY_SCHEMA = "remod.paired-study.v1"
SEED_NAMESPACE = "remod-20261203"  # Same schedules used in the original AuRA comparison.
REGIONS = {"apical": ({4}, "apical", "apical_branch_points"),
           "basal": ({3}, "basal", "basal_branch_points"),
           "all": ({3, 4}, "dendrite_roots", "branch_points")}


def digest(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


@lru_cache(maxsize=2)
def load_study(name):
    if name not in STUDIES:
        raise ValueError(f"unknown reference study: {name}")
    return json.loads(_read_text(EXAMPLES / name / "study.json", label="study manifest"))


def reference_swc(study, cell, kind="control"):
    if cell not in study["cells"] or kind not in {"control", "archived"}:
        raise ValueError("unknown reference cell or file role")
    entry = study["cells"][cell].get(kind + "_file")
    if entry is None:
        raise ValueError("this cell has archived measurements only")
    folder = "cells" if kind == "control" else "archived"
    text = _read_text(EXAMPLES / study["id"] / folder / (cell + ".swc"))
    if digest(text) != entry["sha256"]:
        raise ValueError(f"{cell}: {kind} SWC differs from the reference manifest")
    return text


def distribution(values):
    if not values:
        return None
    q1, _, q3 = quantiles(values, n=4, method="inclusive") if len(values) > 1 else values * 3
    return {"mean": mean(values), "median": median(values), "q1": q1, "q3": q3}


def paired_metric(pairs):
    if not pairs:
        return {"n": 0, "before": None, "after": None, "delta": None, "change_pct": None}
    before = distribution([a for a, _ in pairs])
    after = distribution([b for _, b in pairs])
    base = before["mean"]
    return {"n": len(pairs), "before": before, "after": after,
            "delta": distribution([b-a for a, b in pairs]),
            "change_pct": ((after["mean"] - base) / base) * 100 if base else None}


def reference(study):
    """A portable, per-cell reduction of the historical metrics plus the paper targets."""
    result = dict(study)
    result["reference_table"] = {
        key: paired_metric([cell["archived_measurements"][key] for cell in study["cells"].values()])
        for key in study["endpoint_order"]
    }
    if study["id"] == "ca3":
        topology = [cell["apical_topology"] for cell in study["cells"].values()]
        forks = sum(entry["forks"] for entry in topology)
        selected = sum(math.floor(entry["tips"] * 0.17 + 0.5) for entry in topology)
        result["apical_fork_loss_bound"] = {"selected_tips": selected, "forks": forks,
                                            "max_loss_pct": 100 * selected / forks}
        # If losing a selected tip exposes a new tip, the net loss is smaller.
        # x + round(.19 * (n-x)) is nondecreasing in the first-pass net loss x.
        counts = [cell["archived_terminal_counts"]["apical"] for cell in study["cells"].values()]
        single = [(17 * before + 50) // 100 for before, _ in counts]
        double = [n + (19 * (before - n) + 50) // 100 for (before, _), n in zip(counts, single)]
        result["archived_apical_tips"] = {
            "before": sum(before for before, _ in counts), "after": sum(after for _, after in counts),
            "single_pass_bound": sum(single), "two_pass_bound": sum(double),
            "cells_exceeding_single_pass": sum(before - after > n for (before, after), n in zip(counts, single)),
            "cells_exceeding_two_pass": sum(before - after > n for (before, after), n in zip(counts, double)),
        }
    return result


def normalized_steps(steps):
    if not isinstance(steps, list) or not steps:
        raise ValueError("a recipe needs a nonempty ordered list of steps")
    allowed = {"who", "action", "random_ratio", "manual_segments", "amount", "extent_unit", "radius_change", "radius_unit"}
    result = []
    for index, step in enumerate(steps, 1):
        try:
            if not isinstance(step, dict) or set(step) - allowed or not {"who", "action"} <= step.keys():
                raise ValueError("expected who, action and supported edit parameters")
            item = dict(step)
            for key, value in item.items():
                if key in {"amount", "random_ratio", "radius_change"}:
                    if isinstance(value, bool) or not isinstance(value, (int, float, Decimal)) or not math.isfinite(value):
                        raise ValueError(f"{key} must be a finite number")
                    if isinstance(value, Decimal):
                        item[key] = float(value)
                elif not isinstance(value, str):
                    raise ValueError(f"{key} must be text")
            validate_remodel_request(RemodelRequest(file_name="cell.swc", **item))
            result.append(item)
        except (ValueError, OverflowError) as exc:
            raise ValueError(f"recipe step {index}: {exc}") from exc
    return result


def scalar_metrics(tree, keys, *, observed_dendrites=False):
    result = {}
    for key in keys:
        region, kind = key.split("_")
        _, roots, forks = REGIONS[region]
        if not tree.dendrite_roots and not observed_dendrites:
            value = None
        elif kind == "length":
            value = total_length(getattr(tree, roots), tree.lengths)
        else:
            value = len(getattr(tree, forks))
        result[key] = value
    return result


def deltas(before, after):
    return {key: after[key] - x if x is not None and after[key] is not None else None
            for key, x in before.items()}


def profiles(tree, study, *, observed_dendrites=False):
    if not tree.root_is_soma or not (tree.dendrite_roots or observed_dendrites):
        return None, "Soma-centered dendritic profiles are unavailable."
    result = {}
    step = study["shell_width"]
    for region in dict.fromkeys(k.split("_")[0] for k in study["endpoint_order"]):
        kinds, _, forks = REGIONS[region]
        try:
            stats = radial_profiles(tree.samples, tree.parents, tree.soma_samples, step, kinds)
            points = sholl_branch_points(getattr(tree, forks), tree.samples, tree.soma_samples, step)
        except (RadialCapacityError, ValueError) as exc:
            return None, str(exc)
        result[region + "_length"] = stats["length"]
        result[region + "_forks"] = {r: points.get(r, 0) for r in stats["length"].keys() | points.keys()}
    return result, None


def step_seed(study_id, cell, seed, index):
    key = f"{SEED_NAMESPACE}/{study_id}/{cell}/{seed}/{index}".encode()
    return int.from_bytes(hashlib.sha256(key).digest()[:6], "big")


def run_cell(study, cell, source, steps, seed, include_swc, radial):
    result = {"cell": cell, "status": "failed", "steps": [], "input_sha256": digest(source)}
    geometry = {}
    if include_swc:
        result["swc"] = geometry
        geometry["before"] = source
    try:
        tree = parse_swc_text(source)
    except ValueError as exc:
        result["error"] = str(exc)
        return result

    current = source
    keys = study["endpoint_order"]
    observed_dendrites = bool(tree.dendrite_roots)
    before = scalar_metrics(tree, keys)
    result["before"] = before
    if radial:
        before_profile, issue = profiles(tree, study)
        result["profiles"] = {"before": before_profile, "before_issue": issue}

    previous = before
    input_digest = result["input_sha256"]
    for number, parameters in enumerate(steps, 1):
        edit_seed = step_seed(study["id"], cell, seed, number)
        receipt = {"step": number, "parameters": parameters, "seed": edit_seed,
                   "input_sha256": input_digest, "status": "failed"}
        result["steps"].append(receipt)

        def selected(targets, eligible):
            receipt["eligible"] = len(eligible)
            receipt["eligible_ids"] = list(eligible)
            receipt["selected_ids"] = list(targets)

        request = RemodelRequest(file_name=cell + ".swc", seed=edit_seed, **parameters)
        try:
            edit = remodel_text(current, request, parsed=tree, on_selection=selected)
        except ValueError as exc:
            result["error"] = receipt["error"] = str(exc)
            result["failed_step"] = number
            if isinstance(exc, GrowthError):
                receipt["failed_segment_id"] = exc.segment_id
                if exc.geometry is not None:
                    receipt["failed_growth"] = exc.geometry
            if include_swc:
                geometry["failed_step_input"] = current
            return result
        current, tree = edit.content, edit.parsed
        after = scalar_metrics(tree, keys, observed_dendrites=observed_dendrites)
        input_digest = digest(current)
        receipt.update(status="complete", output_sha256=input_digest, delta=deltas(previous, after))
        previous = after

    result.update(status="complete", output_sha256=input_digest, after=previous, delta=deltas(before, previous))
    if include_swc:
        geometry["after"] = current
    if radial:
        after_profile, issue = profiles(tree, study, observed_dendrites=observed_dendrites)
        result["profiles"].update(after=after_profile, after_issue=issue)
    return result


def radial_summary(complete, keys):
    valid = [item["profiles"] for item in complete
             if item["profiles"]["before"] is not None and item["profiles"]["after"] is not None]
    result = {}
    for key in keys:
        radii = sorted({r for pair in valid for side in ("before", "after") for r in pair[side][key]})
        result[key] = {r: paired_metric([(p["before"][key].get(r, 0), p["after"][key].get(r, 0))
                                         for p in valid]) for r in radii}
    return {"eligible_pairs": len(valid), "shells": result}


def run_study(study, *, recipe="published", custom_steps=None, seed=0, cells=None,
              inputs=None, include_swc=False, radial=False):
    """Run on a reference roster or on caller-supplied {cell_id: source or Path} inputs."""
    if type(seed) is not int or abs(seed) > 2**53 - 1:
        raise ValueError("study seed must be an exactly representable integer")
    if type(include_swc) is not bool or type(radial) is not bool:
        raise ValueError("include_swc and radial must be booleans")
    if custom_steps is None:
        if not isinstance(recipe, str) or recipe not in study["recipes"]:
            raise ValueError("unknown recipe for this study")
        steps = normalized_steps(study["recipes"][recipe]["steps"])
    else:
        recipe, steps = "custom", normalized_steps(custom_steps)
    roster = study["cells"] if inputs is None else inputs
    chosen = list(roster) if cells is None else cells
    if not isinstance(chosen, (list, tuple)) or not chosen or any(not isinstance(c, str) for c in chosen):
        raise ValueError("select at least one named cell")
    if len({c.casefold() for c in chosen}) != len(chosen) or any(c not in roster for c in chosen):
        raise ValueError("unknown or duplicate cell in the requested roster")
    rows = []
    for cell in sorted(chosen):
        validate_file_name(cell + ".swc")
        try:
            if inputs is None:
                source = reference_swc(study, cell)
            else:
                value = inputs[cell]
                source = _read_text(value) if isinstance(value, Path) else value
                if not isinstance(source, str):
                    raise ValueError("SWC content must be text")
            row = run_cell(study, cell, source, steps, seed, include_swc, radial)
        except (ValueError, OSError) as exc:
            row = {"cell": cell, "status": "failed", "steps": [], "error": str(exc)}
        rows.append(row)
    complete = [row for row in rows if row["status"] == "complete"]
    keys = study["endpoint_order"]
    summary = {k: paired_metric([(r["before"][k], r["after"][k]) for r in complete
                                 if r["before"][k] is not None and r["after"][k] is not None]) for k in keys}
    report = {"schema": STUDY_SCHEMA, "edit_schema": EDIT_RECIPE, "measurement_schema": MEASUREMENT_SCHEMA,
              "study": study["id"], "recipe": recipe, "steps": steps, "seed": seed, "seed_namespace": SEED_NAMESPACE,
              "source": "reference" if inputs is None else "user",
              "unit": study["unit"] if inputs is None else "native units", "attempted": len(rows),
              "completed": len(complete), "failed": len(rows)-len(complete), "paired": summary, "cells": rows}
    if radial:
        report["radial"] = {"shell_width": study["shell_width"], "origin": "soma", **radial_summary(complete, keys)}
    return report


def _csv_text(value):
    if isinstance(value, str) and (value.startswith(("\t", "\r", "\n")) or value.lstrip().startswith(("=", "+", "-", "@"))):
        return "'" + value
    return value


def paired_csv(report):
    output = io.StringIO(newline="")
    writer = csv.writer(output)
    writer.writerow(["cell", "status", "metric", "unit", "before", "after", "delta", "failed_step", "error"])
    for row in report["cells"]:
        for key in report["paired"]:
            writer.writerow([_csv_text(row["cell"]), row["status"], key, "count" if key.endswith("_forks") else report["unit"],
                             row.get("before", {}).get(key), row.get("after", {}).get(key), row.get("delta", {}).get(key),
                             row.get("failed_step"), _csv_text(row.get("error"))])
    return output.getvalue()

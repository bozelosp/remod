"""Inputs and provenance for the second morphology research cycle."""

import argparse
import hashlib
import json
import platform
import struct
from pathlib import Path

from remod import parse_swc
from experiments.common import cells, fingerprint

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PLAN = json.loads((HERE / "protocol.json").read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def geometry_key(tree):
    """Identify a traced tree by its typed spatial edges, independently of IDs, radii and comments."""
    records = []
    for node in tree.nodes:
        parent = node if node.parent == -1 else tree.node(node.parent)
        coordinates = tuple(v if v else 0.0 for v in (*parent.point, *node.point))
        records.append(struct.pack(">ii6d", parent.kind, node.kind, *coordinates))
    return hashlib.sha256(b"".join(sorted(records))).hexdigest()


def extra_cells(archive, screened):
    names, geometry = set(), set()
    for study in ("ca3", "bla"):
        for name, _, source in cells(study):
            names.add(name)
            geometry.add(geometry_key(parse_swc(source)))
    for path in sorted((ROOT / "swc_files").glob("*.CNG.swc")):
        names.add(path.stem)
        geometry.add(geometry_key(parse_swc(path.read_text())))
    paths = sorted((archive / "ca3_cells").glob("*.swc"), key=lambda p: fingerprint("remod-cycle2", p.stem))
    if not paths:
        raise ValueError("the archive must contain ca3_cells/*.swc")
    for path in paths:
        if path.stem in names:
            continue
        rec = {"cell": path.stem, "raw_sha256": sha(path)}
        screened.append(rec)
        try:
            numeric = "\n".join(line for line in path.read_text().splitlines() if not line.lstrip().startswith("#"))
            tree = parse_swc(numeric)
        except (ValueError, UnicodeError) as error:
            rec["excluded"] = str(error)
            continue
        key = geometry_key(tree)
        if key in geometry:
            rec["excluded"] = "previously represented spatial edges"
            continue
        geometry.add(key)
        rec["geometry_sha256"] = key
        yield tree, rec


def command(function, sources):
    parser = argparse.ArgumentParser(description=function.__doc__)
    parser.add_argument("archive", type=Path, help="directory containing ca3_cells and bla_cells")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = function(args.archive)
    report["protocol_sha256"] = sha(HERE / "protocol.json")
    report["code_sha256"] = {name: sha(ROOT / name) for name in sorted({
        "experiments/cycle2/inputs.py", "remod/model.py", *sources})}
    report["reference_revision"] = PLAN["reference"]
    report["python"] = platform.python_version()
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")

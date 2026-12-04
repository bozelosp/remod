"""Inputs and reporting shared by the two optional research experiments."""

import argparse
import hashlib
import inspect
import json
import platform
import random
from pathlib import Path

from study_runner import load_study, reference_swc

PROTOCOL_PATH = Path(__file__).with_name("protocol.json")
PROTOCOL = json.loads(PROTOCOL_PATH.read_text())


def cells(study):
    manifest = load_study(study)
    for cell, record in sorted(manifest["cells"].items()):
        yield cell, record, reference_swc(manifest, cell)


def fingerprint(*parts):
    return hashlib.sha256("|".join(map(str, parts)).encode()).hexdigest()


def stream(*parts):
    return random.Random(int(fingerprint(*parts), 16))


def run(main):
    parser = argparse.ArgumentParser(description=main.__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = main()
    repo = PROTOCOL_PATH.parent.parent
    sources = [Path(__file__), Path(inspect.getfile(main))]
    sources.extend(repo / name for name in (
        "remod/model.py", "remod/metrics.py", "remod/transforms.py", "study_runner.py", "remod_engine.py",
        "remodeling_actions.py", "swc_parser.py", "core_utils.py", "length_distribution.txt"))
    result.update(protocol=PROTOCOL["version"], reference_revision=PROTOCOL["source_revision"],
                  code_sha256={p.relative_to(repo).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
                  protocol_sha256=hashlib.sha256(PROTOCOL_PATH.read_bytes()).hexdigest(),
                  python=platform.python_version())
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")

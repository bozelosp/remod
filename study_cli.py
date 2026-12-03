"""CLI for the REMOD reference studies and paired recipe runner."""

import argparse
import json
from pathlib import Path
import sys

from file_io import json_text
from remod.cli import _read_text, _write_new
from study_runner import STUDIES, load_study, paired_csv, reference, run_study


def study_main(argv):
    parser = argparse.ArgumentParser(prog="remod_cli.py study")
    commands = parser.add_subparsers(dest="command", required=True)
    ref = commands.add_parser("reference", help="Recover the historical tables and show their source records")
    ref.add_argument("--format", choices=("table", "json"), default="table", help="Readable table or complete machine-readable manifest")
    ref.add_argument("study", nargs="?", choices=[*STUDIES, "all"], default="all")
    benchmark = commands.add_parser("benchmark", help="Check all published endpoints and frozen per-cell replays")
    benchmark.add_argument("version", nargs="?", choices=("reference-v1",), default="reference-v1")
    benchmark.add_argument("--format", choices=("table", "json"), default="table")
    run = commands.add_parser("run", help="Apply a reproducible ordered recipe to paired cells")
    run.add_argument("study", choices=STUDIES)
    recipe = run.add_mutually_exclusive_group()
    recipe.add_argument("--recipe", default="published", help="Named study recipe")
    recipe.add_argument("--recipe-file", type=Path, help="Local JSON array of ordered REMOD edit parameters")
    run.add_argument("--seed", type=int, default=0, help="Study seed shared across the roster")
    run.add_argument("--cell", action="append", help="Cell ID (file stem). Repeat to select a subset.")
    run.add_argument("--input-dir", type=Path, help="Use your own directory of SWCs in native units")
    run.add_argument("--include-swc", action="store_true", help="Embed the exact before, after or failed-step input SWC")
    run.add_argument("--profiles", action="store_true", help="Include paired soma-centered radial measurements")
    run.add_argument("--format", choices=("json", "csv"), default="json")
    for action in (ref, run, benchmark):
        action.add_argument("--output", type=Path, help="Write to a new file (default: standard output)")
    args = parser.parse_args(argv)
    status = 0
    if args.command == "benchmark":
        from study_benchmark import format_benchmark, score_benchmark
        report = score_benchmark()
        output = json_text(report) if args.format == "json" else format_benchmark(report)
        status = int(not report["matched"])
    elif args.command == "reference":
        names = STUDIES if args.study == "all" else (args.study,)
        studies = {name: reference(load_study(name)) for name in names}
        if args.format == "json":
            output = json_text(studies)
        else:
            lines = []
            for study in studies.values():
                lines.extend([study["title"], "Outcome                         Vyas   REMOD paper   Archived   Pairs"])
                for key in study["endpoint_order"]:
                    target = study["endpoints"][key]
                    pair = study["reference_table"][key]
                    lines.append(f"{target['label']:<27} {target['experimental_change_pct']:+7.1f}% "
                                 f"{target['printed_change_pct']:+10.2f}% {pair['change_pct']:+9.3f}% {pair['n']:>6}")
                lines.extend([study["archived_measurement"], "Cells: " + ", ".join(sorted(study["cells"])), ""])
            output = "\n".join(lines) + "\n"
    else:
        if args.format == "csv" and (args.include_swc or args.profiles):
            parser.error("--include-swc and --profiles require JSON output")
        inputs = None
        if args.input_dir is not None:
            paths = [p for p in args.input_dir.iterdir() if p.suffix.lower() == ".swc"]
            if len({p.stem.casefold() for p in paths}) != len(paths):
                raise ValueError("duplicate cell identity in input directory")
            inputs = {p.stem: p for p in paths}
        steps = None
        if args.recipe_file:
            steps = json.loads(_read_text(args.recipe_file, label="recipe"))
            if not isinstance(steps, list):
                raise ValueError("the recipe file must contain an ordered JSON array")
        report = run_study(load_study(args.study), recipe=args.recipe, custom_steps=steps, seed=args.seed, cells=args.cell,
                           inputs=inputs, include_swc=args.include_swc, radial=args.profiles)
        output = paired_csv(report) if args.format == "csv" else json_text(report)
        status = int(report["failed"] > 0)
    if args.output:
        _write_new(args.output, output)
        print(args.output)
    else:
        sys.stdout.write(output)
    return status

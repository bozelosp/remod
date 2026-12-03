#!/usr/bin/env python3
"""Command-line analysis and remodeling for validated SWC morphologies."""

from __future__ import annotations

import sys
from pathlib import Path

from core_utils import parse_analyze_args, parse_edit_args
from cohort_reports import publish_reports
from file_io import write_swc
from remod.cli import _read_text
from json_stats import compute_statistics, summarize_statistics
from remod_engine import RemodelRequest, remodel_text, validate_file_name


def _file_names(value: str) -> list[str]:
    """Return unique, sorted file names from a comma-separated argument."""

    names = {name.strip() for name in value.split(",") if name.strip()}
    if not names:
        raise ValueError("at least one SWC file name is required")
    for name in names:
        validate_file_name(name)
    invalid = sorted(
        name
        for name in names
        if Path(name).name != name or Path(name).suffix.lower() != ".swc"
    )
    if invalid:
        raise ValueError(f"expected relative SWC file name(s), got: {invalid}")
    return sorted(names)


def analyze_main(argv: list[str] | None = None) -> int:
    """Compute fresh morphometrics for one or more SWC files."""

    options = parse_analyze_args(argv)
    directory = Path(options.directory)
    names = _file_names(options.files)
    results = {
        name: compute_statistics(directory / name, options.sholl_step) for name in names
    }

    statistics_dir = directory / "downloads" / "statistics"
    snapshot = publish_reports(statistics_dir, results, summarize_statistics(results))

    print(f"Analyzed {len(results)} SWC file(s).")
    print(snapshot / "results.json")
    print(snapshot / "summary.json")
    return 0


def edit_main(argv: list[str] | None = None) -> int:
    """Apply the same remodeling recipe independently to each source."""

    options = parse_edit_args(argv)
    if options.file_name is not None:
        validate_file_name(options.file_name)
        _edit_file(options, options.file_name)
        return 0

    names = _file_names(options.files)
    if len({Path(name).stem for name in names}) != len(names):
        raise ValueError("cohort input names resolve to the same output stem")
    failed = 0
    for name in names:
        try:
            _edit_file(options, name)
        except (ValueError, OSError) as exc:
            print(f"error editing {name}: {exc}", file=sys.stderr)
            failed += 1
    print(f"Edited {len(names) - failed} of {len(names)} SWC files.")
    return int(failed != 0)


def _edit_file(options, name: str) -> None:
    directory = Path(options.directory)
    source_path = directory / name
    if options.output is None:
        output_path = (
            directory
            / "downloads"
            / "files"
            / f"{source_path.stem}_new.swc"
        )
    else:
        output_path = Path(options.output)
    if output_path.resolve() == source_path.resolve() or (
        output_path.exists() and source_path.samefile(output_path)
    ):
        raise ValueError("input and output paths must differ")
    if output_path.exists() and not options.force:
        raise FileExistsError(
            f"{output_path} already exists; pass --force to replace it"
        )

    request = RemodelRequest(
        file_name=name,
        who=options.who,
        action=options.action,
        random_ratio=options.random_ratio,
        manual_segments=options.manual_segments,
        amount=options.amount,
        extent_unit=options.extent_unit,
        radius_change=options.radius_change,
        radius_unit=options.radius_unit,
        seed=options.seed,
    )
    result = remodel_text(_read_text(source_path), request)
    output_path = write_swc(
        output_path,
        result.lines,
        comment=result.comment,
        overwrite=options.force,
    )

    print(f"Edited {name}: {list(result.targets)}")
    print(output_path)


def main(argv: list[str] | None = None) -> int:
    """Dispatch the analysis, edit and study commands."""

    arguments = list(sys.argv[1:] if argv is None else argv)
    if not arguments or arguments[0] in {"-h", "--help"}:
        print("Usage: remod_cli.py <analyze|edit|study> [options]")
        print(
            "\nCommands:\n"
            "  analyze  Compute morphometric statistics\n"
            "  edit     Edit an SWC morphology\n"
            "  study    Recover reference tables or run a paired recipe"
        )
        return 0

    command, *subcommand_args = arguments
    try:
        if command == "analyze":
            return analyze_main(subcommand_args)
        if command == "edit":
            return edit_main(subcommand_args)
        if command == "study":
            from study_cli import study_main
            return study_main(subcommand_args)
        print(f"error: unknown command: {command}", file=sys.stderr)
        return 2
    except (OSError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())

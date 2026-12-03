"""Publish a cohort's two JSON reports as one immutable filesystem snapshot."""

import fcntl
from hashlib import sha256
import os
from pathlib import Path
import re
import secrets
import stat
from tempfile import TemporaryDirectory

from file_io import json_text
from remod.cli import _open_output_directory, _read_text, _write_new

MAX_REPORT_BYTES = 256 * 1024 * 1024
_CURRENT = ".remod-current"
_REPORTS = ("results.json", "summary.json")


def read_report(path: Path) -> str:
    return _read_text(path, max_bytes=MAX_REPORT_BYTES, label="statistics report")


def report_snapshot(directory: Path) -> Path:
    """Pin one generation for the reader, including previously exported directories."""
    pointer = directory / _CURRENT
    try:
        target = os.readlink(pointer)
    except FileNotFoundError:
        return directory
    if not re.fullmatch(r"run-[0-9a-f]{64}", target):
        raise ValueError("invalid cohort snapshot pointer")
    snapshot = directory / target
    if not stat.S_ISDIR(snapshot.lstat().st_mode):
        raise ValueError("cohort snapshot must be a directory")
    return snapshot


def _save_snapshot(directory: Path, reports: dict[str, str]) -> Path:
    digest = sha256()
    for name, content in reports.items():
        encoded = content.encode("utf-8")
        if len(encoded) > MAX_REPORT_BYTES:
            raise ValueError(f"{name} exceeds {MAX_REPORT_BYTES} bytes")
        digest.update(name.encode("ascii") + b"\0")
        digest.update(encoded)
    destination = directory / ("run-" + digest.hexdigest())
    if destination.exists():
        if not stat.S_ISDIR(destination.lstat().st_mode):
            raise ValueError("cohort snapshot must be a directory")
        # A saved export can be edited externally. Never silently reuse changed bytes.
        if any(read_report(destination / name) != content for name, content in reports.items()):
            raise ValueError("existing cohort snapshot has changed")
        return destination
    with TemporaryDirectory(prefix=".remod-stage-", dir=directory) as stage:
        for name, content in reports.items():
            _write_new(Path(stage) / name, content)
        os.rename(stage, destination)
    return destination


def _point_to(path: Path, target: str) -> None:
    temporary = path.with_name(".remod-link-" + secrets.token_hex(16))
    os.symlink(target, temporary)
    try:
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def publish_reports(directory: Path, results, summary) -> Path:
    """Return the pinned pair and atomically make it the latest completed run."""
    reports = {"results.json": json_text(results), "summary.json": json_text(summary)}
    directory.mkdir(parents=True, exist_ok=True)
    fd = _open_output_directory(directory)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        current = report_snapshot(directory)
        previous = {}
        for name in _REPORTS:
            path = directory / name
            try:
                info = path.lstat()
            except FileNotFoundError:
                continue
            # A first publication can stop after creating an alias and before
            # installing the current pointer. The exact managed alias is reusable.
            if stat.S_ISLNK(info.st_mode) and os.readlink(path) == f"{_CURRENT}/{name}":
                continue
            if not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
                raise ValueError(f"cannot replace unmanaged report link or special file: {name}")
            previous[name] = read_report(path)

        snapshot = _save_snapshot(directory, reports)
        # When upgrading old regular files, each new alias must first reveal its
        # original bytes. Only the final pointer switch exposes the new pair.
        if previous and current == directory:
            legacy = _save_snapshot(directory, previous)
            _point_to(directory / _CURRENT, legacy.name)
            os.fsync(fd)
        elif previous and any(read_report(current / name) != data for name, data in previous.items()):
            raise ValueError("report files disagree with the current cohort snapshot")
        for name in _REPORTS:
            path = directory / name
            if not path.is_symlink():
                _point_to(path, f"{_CURRENT}/{name}")
        os.fsync(fd)
        _point_to(directory / _CURRENT, snapshot.name)
        os.fsync(fd)
        return snapshot
    finally:
        os.close(fd)

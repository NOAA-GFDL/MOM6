#!/usr/bin/env python3
# This file is part of MOM6, the Modular Ocean Model version 6.
# See the LICENSE file for licensing information.
# SPDX-License-Identifier: Apache-2.0

"""Restrict gcov counts to the original coverage builds' executable source lines.

Debug flags add implicit initializations and bounds checks on lines that the
standalone and unit-test coverage builds do not count as executable. Exclude
those lines, their hits, and their branch/call records from verification reports.
Keep verification hits on reference executable lines without changing the builds.
"""

import argparse
import os
from pathlib import Path
from typing import Iterable, Optional


def source_row(line: str) -> Optional[tuple[str, int, str]]:
    """Return a gcov source row's count, line number, and text, or None for non-row records."""
    fields = line.split(":", 2)
    if len(fields) == 3 and fields[1].strip().isdigit():
        return fields[0].strip(), int(fields[1]), fields[2]
    return None


def read_report(path: Path) -> tuple[str, list[str]]:
    """Read a gcov report, returning its normalized source path and original lines.

    Raise ValueError if the report has no Source header. Preserve line endings
    so reports can be rewritten without changing retained source text.
    """
    lines = path.read_text().splitlines(keepends=True)
    for line in lines:
        row = source_row(line)
        if row and row[1] == 0 and row[2].startswith("Source:"):
            return os.path.normpath(row[2][len("Source:"):].strip()), lines
    raise ValueError(f"{path}: missing gcov Source header")


def normalize_coverage(directory: Path, references: Iterable[Path]) -> int:
    """Rewrite non-reference gcov reports in directory using reference line maps.

    Union the executable line numbers for each source across references, which
    contain standalone and unit-test coverage reports. Mark excluded source
    rows non-executable and remove their branch/call records; preserve counts
    on retained lines and leave reference reports unchanged.

    Return the number of tracked line entries excluded across all reports,
    not the number of distinct source lines. Raise ValueError for a missing
    report directory, empty reference directories, malformed reports, or
    sources without a reference map.
    """
    if not directory.is_dir():
        raise ValueError(f"{directory}: coverage report directory does not exist")
    executable: dict[str, set[int]] = {}
    reference_paths: set[Path] = set()
    for directory_ref in references:
        reports = list(directory_ref.rglob("*.gcov"))
        if not reports:
            raise ValueError(f"{directory_ref}: no reference gcov reports found")
        for path in reports:
            reference_paths.add(path.resolve())
            source, lines = read_report(path)
            tracked = executable.setdefault(source, set())
            for line in lines:
                row = source_row(line)
                if row and row[1] > 0 and row[0] != "-":
                    tracked.add(row[1])

    removed = 0
    for path in directory.rglob("*.gcov"):
        if path.resolve() in reference_paths:
            continue
        source, lines = read_report(path)
        if source not in executable:
            raise ValueError(f"{path}: no reference executable-line map for {source}")
        output: list[str] = []
        excluded = False
        for line in lines:
            row = source_row(line)
            if row:
                excluded = row[1] > 0 and row[1] not in executable[source]
                if excluded and row[0] != "-":
                    line = f"        -:{line.split(':', 1)[1]}"
                    removed += 1
            elif excluded and line.startswith(("branch ", "call ")):
                continue
            output.append(line)
        path.write_text("".join(output))
    return removed


def main() -> None:
    """Parse report directories, normalize coverage, and print the excluded-entry count."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, action="append", required=True,
                        help="Directory of gcov reports defining executable lines; may be repeated")
    parser.add_argument("directory", type=Path, help="Directory containing reports to normalize")
    args = parser.parse_args()
    try:
        removed = normalize_coverage(args.directory, args.reference)
    except ValueError as error:
        parser.error(str(error))
    print(f"Excluded {removed} compiler-specific line entries from verification coverage reports")


if __name__ == "__main__":
    main()

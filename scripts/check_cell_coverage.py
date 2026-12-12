"""Fail if any Kaggle cell script is under-tested or has no tests at all.

A project-wide coverage number hides a new, untested file behind the average
of the tested ones. This check looks at each ``scripts/kaggle/cell*.py``
on its own: every one must appear in the coverage report and reach the floor.

Usage: ``python scripts/check_cell_coverage.py coverage.json [floor]``
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

DEFAULT_FLOOR = 80.0
ARGS_WITH_FLOOR = 3
CELL_GLOB = "scripts/kaggle/cell*.py"


def check(report: dict[str, object], cells: list[str], floor: float) -> list[str]:
    """Return one message per cell that is missing from the report or below the floor."""
    files = report.get("files", {})
    if not isinstance(files, dict):
        return ["the coverage report has no per-file section"]
    problems: list[str] = []
    for cell in cells:
        entry = files.get(cell)
        if entry is None:
            problems.append(f"{cell}: not in the coverage report, so no test runs it")
            continue
        percent = float(entry["summary"]["percent_covered"])
        if percent < floor:
            problems.append(f"{cell}: {percent:.0f}% covered, below the {floor:.0f}% floor")
    return problems


def main(argv: list[str]) -> int:
    """Read the report, check every cell, print the table, return 0 or 1."""
    report_path = Path(argv[1])
    floor = float(argv[2]) if len(argv) >= ARGS_WITH_FLOOR else DEFAULT_FLOOR
    report = json.loads(report_path.read_text(encoding="utf-8"))
    cells = sorted(path.as_posix() for path in Path().glob(CELL_GLOB))
    if not cells:
        print(f"No files match {CELL_GLOB}; run this from the repository root.")
        return 1
    files = report.get("files", {})
    for cell in cells:
        entry = files.get(cell)
        shown = f"{entry['summary']['percent_covered']:.0f}%" if entry else "absent"
        print(f"  {cell:<46}{shown:>8}")
    problems = check(report, cells, floor)
    for problem in problems:
        print("FAIL", problem)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

"""The per-cell coverage check fails for a thin cell and for a cell nobody tests."""

import importlib.util
import json
import pathlib
from typing import Any

ROOT = pathlib.Path(__file__).resolve().parents[2]


def _module() -> Any:
    spec = importlib.util.spec_from_file_location(
        "check_cell_coverage", ROOT / "scripts" / "check_cell_coverage.py"
    )
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _report(**percent: float) -> dict[str, Any]:
    return {
        "files": {name: {"summary": {"percent_covered": value}} for name, value in percent.items()}
    }


def test_a_cell_at_or_above_the_floor_passes() -> None:
    assert _module().check(_report(a=80.0, b=95.0), ["a", "b"], 80.0) == []


def test_a_cell_below_the_floor_is_named_with_its_percentage() -> None:
    problems = _module().check(_report(a=79.0, b=95.0), ["a", "b"], 80.0)
    assert len(problems) == 1
    assert "a: 79% covered" in problems[0]


def test_a_cell_missing_from_the_report_fails_even_though_nothing_ran_it() -> None:
    problems = _module().check(_report(a=99.0), ["a", "new_cell"], 80.0)
    assert problems == ["new_cell: not in the coverage report, so no test runs it"]


def test_main_reads_the_report_and_every_real_cell_must_be_listed(
    tmp_path: pathlib.Path, monkeypatch: Any
) -> None:
    monkeypatch.chdir(ROOT)
    cells = sorted(p.as_posix() for p in pathlib.Path("scripts/kaggle").glob("cell*.py"))
    assert cells
    good = tmp_path / "good.json"
    good.write_text(json.dumps(_report(**dict.fromkeys(cells, 90.0))))
    assert _module().main(["x", str(good)]) == 0
    partial = tmp_path / "partial.json"
    partial.write_text(json.dumps(_report(**dict.fromkeys(cells[1:], 90.0))))
    assert _module().main(["x", str(partial)]) == 1

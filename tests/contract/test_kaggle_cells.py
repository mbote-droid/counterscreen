"""The Day-1 notebook cells are real Python, checkable like everything else.

They were first written as `CELL_n = r\"\"\"...\"\"\"` string constants inside a
module. That made them uncopyable -- pasting a cell into Kaggle assigned a
string and ran nothing -- and invisible to ruff, mypy and the compiler, which
is how one of them shipped as invalid Python (`BUILD_JOURNAL.md` ISSUE-029).

Each cell is now a file that compiles, imports nothing that is missing, and
uses no notebook-only syntax, so pasting it into a cell runs it.
"""

import ast
import importlib.util
import pathlib
import sys
import types

import pytest

KAGGLE = pathlib.Path(__file__).resolve().parents[2] / "scripts" / "kaggle"
CELLS = sorted(KAGGLE.glob("cell*.py"))

#: Jupyter line and cell magics. Valid in a notebook, a syntax error anywhere
#: else, which is exactly the trap: a cell carrying one cannot be checked.
MAGIC_PREFIXES = ("!", "%", "%%")


def test_there_are_cells_to_check() -> None:
    assert len(CELLS) >= 4, [path.name for path in CELLS]


@pytest.mark.parametrize("path", CELLS, ids=lambda p: p.name)
def test_each_cell_is_valid_python(path: pathlib.Path) -> None:
    """The failure that shipped: a cell that was never compiled by anything."""
    ast.parse(path.read_text(encoding="utf-8"), filename=str(path))


@pytest.mark.parametrize("path", CELLS, ids=lambda p: p.name)
def test_no_cell_uses_notebook_only_syntax(path: pathlib.Path) -> None:
    """`!pip install` runs in Kaggle and nowhere else, so it cannot be tested."""
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        stripped = line.strip()
        if stripped.startswith(MAGIC_PREFIXES):
            pytest.fail(f"{path.name}:{number} uses notebook-only syntax: {stripped!r}")


@pytest.mark.parametrize("path", CELLS, ids=lambda p: p.name)
def test_each_cell_runs_as_a_script_and_as_a_paste(path: pathlib.Path) -> None:
    """Both entry points must exist: `main()` and the `__main__` guard.

    Pasting the file into a cell executes the module body, so without the
    guard the cell would define a function and do nothing -- the same silent
    no-op as the string-constant form.
    """
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    functions = {node.name for node in tree.body if isinstance(node, ast.FunctionDef)}
    assert "main" in functions, f"{path.name} has no main()"

    guarded = [
        node
        for node in tree.body
        if isinstance(node, ast.If) and ast.unparse(node.test) == "__name__ == '__main__'"
    ]
    assert guarded, f"{path.name} has no `if __name__ == '__main__'` guard"


@pytest.mark.parametrize("path", CELLS, ids=lambda p: p.name)
def test_each_cell_says_what_it_answers(path: pathlib.Path) -> None:
    """An operator-facing cell with no docstring is a cell nobody can order."""
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    docstring = ast.get_docstring(tree)
    assert docstring, f"{path.name} has no module docstring"
    assert len(docstring.splitlines()) > 1, f"{path.name} documents only a title"


def _load_cell3() -> types.ModuleType:
    spec = importlib.util.spec_from_file_location("cell3_metrics", KAGGLE / "cell3_metrics.py")
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_cell3_stops_when_the_environment_is_present_but_not_executable(
    tmp_path: pathlib.Path,
    capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """ISSUE-031: a present interpreter that cannot run must not be probed."""
    cell3 = _load_cell3()
    python = tmp_path / "python"
    python.write_text("#!/bin/sh\n")
    python.chmod(0o644)
    monkeypatch.setattr(cell3, "VENV_PYTHON", python)
    assert cell3.main() == cell3.UNUSABLE_ENVIRONMENT
    assert "run cell 2 again" in capsys.readouterr().out.lower()


def test_cell3_stops_on_a_broken_symlink(
    tmp_path: pathlib.Path,
    capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A dangling link is present, not absent, and must not fall back."""
    cell3 = _load_cell3()
    link = tmp_path / "python"
    link.symlink_to(tmp_path / "missing-interpreter")
    monkeypatch.setattr(cell3, "VENV_PYTHON", link)
    assert cell3.main() == cell3.UNUSABLE_ENVIRONMENT
    assert "cannot run" in capsys.readouterr().out


def test_cell3_reports_a_working_interpreter_as_usable() -> None:
    cell3 = _load_cell3()
    assert cell3.unusable_reason(pathlib.Path(sys.executable)) is None

"""Cells 8 and 9: the ESMFold2 install and probe, with the outside world replaced.

Cell 9's child script is run for real, against small stand-ins for `torch` and
`esm`, so its stages, its summary file and its failure reporting are exercised
without a GPU or the 6B-parameter model. What the real model emits is shown
only by running cell 9 on Kaggle.
"""

import importlib.util
import json
import pathlib
import subprocess
import sys
import textwrap
from typing import Any

import pytest

KAGGLE = pathlib.Path(__file__).resolve().parents[2] / "scripts" / "kaggle"


def load(name: str) -> Any:
    spec = importlib.util.spec_from_file_location(name, KAGGLE / f"{name}.py")
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# --- cell 8 ----------------------------------------------------------------------


class Recorder:
    def __init__(self, statuses: list[int]) -> None:
        """Hold the scripted statuses."""
        self.statuses = statuses
        self.commands: list[list[str]] = []

    def __call__(self, command: list[str], _log: object, _start: float) -> int:
        self.commands.append(command)
        return self.statuses.pop(0)


@pytest.fixture
def cell8(monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path) -> Any:
    cell = load("cell8_esmfold2_install")
    monkeypatch.setattr(cell, "LOG", tmp_path / "esm_install.log")
    monkeypatch.setattr(cell, "VENV", tmp_path / "esm-venv")
    monkeypatch.setattr(cell.shutil, "which", lambda _name: "/usr/bin/uv")
    return cell


def test_cell8_creates_a_separate_environment_and_installs_esm(
    cell8: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    recorder = Recorder([0, 0])
    monkeypatch.setattr(cell8, "stream", recorder)
    assert cell8.main() == 0
    create, install = recorder.commands
    assert create[:3] == ["uv", "venv", "--clear"]
    assert str(cell8.VENV) in create
    assert install[-1] == "esm"
    assert "Cell 9" in capsys.readouterr().out


def test_cell8_stops_when_the_environment_cannot_be_created(
    cell8: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(cell8, "stream", Recorder([3]))
    assert cell8.main() == 3
    assert "Could not create" in capsys.readouterr().out


def test_cell8_installs_uv_first_when_it_is_missing(
    cell8: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(cell8.shutil, "which", lambda _name: None)
    recorder = Recorder([0, 0, 0])
    monkeypatch.setattr(cell8, "stream", recorder)
    assert cell8.main() == 0
    assert recorder.commands[0][1:4] == ["-m", "pip", "install"]


def test_cell8_reports_a_failed_install(
    cell8: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(cell8, "stream", Recorder([0, 1]))
    assert cell8.main() == 1
    assert "gpu_benchmark.md" in capsys.readouterr().out


def test_cell8_stream_returns_the_exit_code_and_kills_a_stalled_command(
    cell8: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
) -> None:
    with (tmp_path / "log").open("w") as log:
        assert cell8.stream([sys.executable, "-c", "print('hi')"], log, 0.0) == 0
        monkeypatch.setattr(cell8, "KILL_AFTER_SECONDS", -1)
        code = "import time\nprint('x', flush=True)\ntime.sleep(30)"
        assert cell8.stream([sys.executable, "-c", code], log, 0.0) == 2


# --- cell 9 ----------------------------------------------------------------------

FAKE_TORCH = """
__version__ = "2.11.0"
class _Props:
    name = "Fake T4"
    total_memory = 15 * 2**30
class cuda:
    @staticmethod
    def is_available(): return True
    @staticmethod
    def get_device_properties(_i): return _Props()
    @staticmethod
    def is_bf16_supported(): return False
    @staticmethod
    def max_memory_allocated(): return 3 * 2**30
    @staticmethod
    def reset_peak_memory_stats(): return None
"""

FAKE_ESM = """
import numpy as np

class T:
    def __init__(self, a): self.a = np.asarray(a, dtype=float); self.shape = self.a.shape
    def float(self): return self
    def numpy(self): return self.a
    def tolist(self): return self.a.tolist()

class _Complex:
    def to_mmcif(self): return "data_x"

class _Result:
    def __init__(self, with_pae):
        n = 6
        self.ptm, self.iptm = 0.8, 0.5
        self.pae = T(np.arange(n * n).reshape(n, n) % 7) if with_pae else None
        self.pair_chains_iptm = T([[0.9, 0.5], [0.5, 0.9]])
        self.residue_index = T(np.arange(n))
        self.entity_id = T(np.zeros(n))
        self.plddt = T(np.ones(n))
        self.complex = _Complex()

class EsmFold2Model:
    @classmethod
    def from_pretrained(cls, model_id, device):
        MODE = __import__("os").environ.get("FAKE_MODE", "ok")
        if MODE == "load_fails":
            raise RuntimeError("CUDA out of memory")
        return cls()
    def eval(self): return self

class ProteinInput:
    def __init__(self, id, sequence): self.id, self.sequence = id, sequence

class StructurePredictionInput:
    def __init__(self, sequences): self.sequences = sequences

class ESMFold2InputBuilder:
    def fold(self, model, spi, **kw):
        MODE = __import__("os").environ.get("FAKE_MODE", "ok")
        if MODE == "fold_fails":
            raise RuntimeError("boom")
        return _Result(with_pae=(MODE != "no_pae"))
"""


@pytest.fixture
def cell9(monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path) -> Any:
    cell = load("cell9_esmfold2_probe")
    monkeypatch.setattr(cell, "WORK", tmp_path / "work")
    monkeypatch.setattr(cell, "SCRIPT", tmp_path / "work" / "probe_run.py")
    monkeypatch.setattr(cell, "SUMMARY", tmp_path / "work" / "esm_probe.json")
    monkeypatch.setattr(cell, "VENV_PYTHON", pathlib.Path(sys.executable))
    stubs = tmp_path / "stubs"
    (stubs / "esm" / "models" / "esmfold2").mkdir(parents=True)
    (stubs / "torch.py").write_text(textwrap.dedent(FAKE_TORCH))
    for pkg in (stubs / "esm", stubs / "esm" / "models"):
        (pkg / "__init__.py").write_text("")
    (stubs / "esm" / "models" / "esmfold2" / "__init__.py").write_text(FAKE_ESM)
    monkeypatch.setenv("PYTHONPATH", str(stubs))
    return cell


def test_cell9_reports_every_field_the_result_holds(
    cell9: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    assert cell9.main() == 0
    out = capsys.readouterr().out
    assert "load: ok" in out
    assert "fold: ok" in out
    assert "ptm 0.8, iptm 0.5" in out
    assert "PAE [6, 6]" in out
    assert "same seed, second fold: largest PAE gap 0.000000" in out
    assert "orientation" in out
    assert (cell9.WORK / "esm_probe_pae.npz").exists()
    assert (cell9.WORK / "esm_probe.cif").read_text() == "data_x"


def test_cell9_says_so_when_the_result_has_no_pae(
    cell9: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "no_pae")
    assert cell9.main() == cell9.NO_PAE
    assert "no PAE matrix" in capsys.readouterr().out


def test_cell9_reports_a_model_that_cannot_load(
    cell9: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "load_fails")
    assert cell9.main() == cell9.PROBE_FAILED
    out = capsys.readouterr().out
    assert "load: FAILED RuntimeError: CUDA out of memory" in out
    assert "still unrecorded" in out


def test_cell9_reports_a_fold_that_fails_after_loading(
    cell9: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "fold_fails")
    assert cell9.main() == cell9.PROBE_FAILED
    out = capsys.readouterr().out
    assert "load: ok" in out
    assert "fold: FAILED RuntimeError: boom" in out


def test_cell9_needs_the_environment_from_cell_8(
    cell9: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: pathlib.Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    monkeypatch.setattr(cell9, "VENV_PYTHON", tmp_path / "absent" / "python")
    assert cell9.main() == cell9.NO_ENVIRONMENT
    assert "Cell 8" in capsys.readouterr().out


def test_cell9_reports_a_child_that_wrote_nothing(
    cell9: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(
        cell9.subprocess, "run", lambda *_a, **_k: subprocess.CompletedProcess([], 1)
    )
    assert cell9.main() == cell9.PROBE_FAILED
    assert "wrote no summary" in capsys.readouterr().out


def test_cell9_stops_a_fold_that_runs_too_long(
    cell9: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def hang(*_a: Any, **_k: Any) -> Any:
        command = "x"
        raise subprocess.TimeoutExpired(command, 1)

    monkeypatch.setattr(cell9.subprocess, "run", hang)
    assert cell9.main() == cell9.PROBE_FAILED
    assert "was stopped" in capsys.readouterr().out


def test_cell9_reports_no_gpu(
    cell9: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def child(*_a: Any, **_k: Any) -> Any:
        cell9.WORK.mkdir(parents=True, exist_ok=True)
        cell9.SUMMARY.write_text(json.dumps({"cuda": False, "stages": {}}))
        return subprocess.CompletedProcess([], 0)

    monkeypatch.setattr(cell9.subprocess, "run", child)
    assert cell9.main() == cell9.NO_GPU
    assert "No GPU" in capsys.readouterr().out

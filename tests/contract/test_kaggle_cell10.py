"""Cell 10: the ESMFold2 reproducibility arms, with the model replaced.

The child script runs for real against small stand-ins for `torch` and `esm`.
The stand-in model drifts between repeats only when asked to, so the tests can
check that the arms, the summary and the printed comparisons add up. What the
real model does is shown only by running cell 10 on Kaggle.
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


FAKE_TORCH = """
__version__ = "2.16.0"
class _Props:
    name = "Fake T4"
    total_memory = 15 * 2**30
class cuda:
    @staticmethod
    def is_available(): return True
    @staticmethod
    def get_device_properties(_i): return _Props()
DETERMINISTIC_CALLS = []
def use_deterministic_algorithms(flag, warn_only=False):
    import warnings
    DETERMINISTIC_CALLS.append(flag)
    if flag:
        warnings.warn("a deterministic implementation is not available")
"""

FAKE_ESM = """
import os
import numpy as np

class T:
    def __init__(self, a):
        self.a = np.asarray(a, dtype=float)
        self.shape = self.a.shape
    def float(self): return self
    def numpy(self): return self.a

class _Result:
    def __init__(self, pae, ptm, iptm): self.pae, self.ptm, self.iptm = T(pae), ptm, iptm

class EsmFold2Model:
    @classmethod
    def from_pretrained(cls, model_id, device):
        if os.environ.get("FAKE_MODE") == "load_fails":
            raise RuntimeError("out of memory")
        return cls()
    def eval(self): return self

class ProteinInput:
    def __init__(self, id, sequence): self.id, self.sequence = id, sequence

class StructurePredictionInput:
    def __init__(self, sequences): self.sequences = sequences

class ESMFold2InputBuilder:
    calls = 0
    def prepare_input(self, spi, seed=None, device=None):
        mode = os.environ.get("FAKE_MODE")
        if mode == "prep_fails":
            raise RuntimeError("no conformer")
        ESMFold2InputBuilder.calls += 1
        jitter = ESMFold2InputBuilder.calls if mode == "prep_differs" else 0
        return {"coords": T([1.0, 2.0 + jitter]), "note": "text"}, []
    def fold(self, model, spi, **kw):
        mode = os.environ.get("FAKE_MODE")
        if mode == "fold_fails" and kw["num_sampling_steps"] == 200:
            raise RuntimeError("boom")
        ESMFold2InputBuilder.calls += 1
        drift = 0.2 * (ESMFold2InputBuilder.calls % 3) if mode == "drift" else 0.0
        if kw.get("lm_dropout") == 0.0:
            drift = 0.0
        base = np.arange(36).reshape(6, 6) % 7
        pae = base + 0.5 * kw["seed"] % 3 + drift
        return _Result(pae, 0.8 + 0.001 * kw["seed"] + drift / 10, 0.5 + drift / 10)
"""


@pytest.fixture
def cell10(monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path) -> Any:
    cell = load("cell10_esmfold2_repro")
    monkeypatch.setattr(cell, "WORK", tmp_path / "work")
    monkeypatch.setattr(cell, "SCRIPT", tmp_path / "work" / "repro_run.py")
    monkeypatch.setattr(cell, "SUMMARY", tmp_path / "work" / "esm_repro.json")
    monkeypatch.setattr(cell, "VENV_PYTHON", pathlib.Path(sys.executable))
    stubs = tmp_path / "stubs"
    (stubs / "esm" / "models" / "esmfold2").mkdir(parents=True)
    (stubs / "torch.py").write_text(textwrap.dedent(FAKE_TORCH))
    for pkg in (stubs / "esm", stubs / "esm" / "models"):
        (pkg / "__init__.py").write_text("")
    (stubs / "esm" / "models" / "esmfold2" / "__init__.py").write_text(FAKE_ESM)
    monkeypatch.setenv("PYTHONPATH", str(stubs))
    return cell


def summary_of(cell: Any) -> dict[str, Any]:
    summary: dict[str, Any] = json.loads(cell.SUMMARY.read_text())
    return summary


def test_cell10_runs_every_arm_and_saves_every_pae(
    cell10: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    assert cell10.main() == 0
    out = capsys.readouterr().out
    for name, label in cell10.ARMS.items():
        assert f"{name}  {label}" in out
    assert "prepared input tensors built twice with one seed: identical" in out
    summary = summary_of(cell10)
    assert [summary["arms"][a]["n"] for a in "ABCEDF"] == [5, 5, 3, 3, 3, 1]
    assert summary["arms"]["A"]["seeds"] == [101] * 5
    assert summary["arms"]["B"]["seeds"] == [102, 103, 104, 105, 106]
    assert len(__import__("numpy").load(cell10.WORK / "esm_repro_pae.npz").files) == 20


def test_cell10_reports_no_drift_for_a_model_that_reproduces(
    cell10: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    cell10.main()
    arms = summary_of(cell10)["arms"]
    assert arms["A"]["pairwise_mean_pae_gap"] == 0.0
    assert all(g["max"] == 0.0 for g in arms["A"]["vs_first"])
    assert "same-seed drift 0.0000 A is 0% of the seed-to-seed spread" in capsys.readouterr().out


def test_cell10_reports_drift_as_a_share_of_the_seed_spread(
    cell10: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "drift")
    cell10.main()
    arms = summary_of(cell10)["arms"]
    assert arms["A"]["pairwise_mean_pae_gap"] > 0
    assert arms["C"]["pairwise_mean_pae_gap"] == 0.0  # dropout off removes the stand-in drift
    out = capsys.readouterr().out
    assert "default: same-seed drift" in out
    assert "dropout off: same-seed drift 0.0000 A" in out
    assert "deterministic mode: same-seed drift" in out
    assert "mean |dPAE|" in out


def test_cell10_records_the_warnings_deterministic_mode_raises(
    cell10: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    cell10.main()
    assert "a deterministic implementation is not available" in capsys.readouterr().out


def test_cell10_names_input_tensors_that_differ_between_builds(
    cell10: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "prep_differs")
    cell10.main()
    assert "differ in ['coords']" in capsys.readouterr().out


def test_cell10_reports_a_failed_input_check_without_stopping(
    cell10: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "prep_fails")
    assert cell10.main() == 0
    assert "input preparation check FAILED RuntimeError: no conformer" in capsys.readouterr().out


def test_cell10_reports_one_failed_arm_and_keeps_the_rest(
    cell10: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "fold_fails")
    assert cell10.main() == 0
    out = capsys.readouterr().out
    assert "F  one fold at 200 sampling steps: FAILED RuntimeError: boom" in out
    assert summary_of(cell10)["arms"]["A"]["ok"] is True


def test_cell10_reports_a_model_that_cannot_load(
    cell10: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "load_fails")
    assert cell10.main() == cell10.RUN_FAILED
    assert "Model did not load: RuntimeError: out of memory" in capsys.readouterr().out


def test_cell10_needs_the_environment_from_cell_8(
    cell10: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: pathlib.Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    monkeypatch.setattr(cell10, "VENV_PYTHON", tmp_path / "absent" / "python")
    assert cell10.main() == cell10.NO_ENVIRONMENT
    assert "Cell 8" in capsys.readouterr().out


def test_cell10_reports_a_child_that_wrote_nothing(
    cell10: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(
        cell10.subprocess, "run", lambda *_a, **_k: subprocess.CompletedProcess([], 1)
    )
    assert cell10.main() == cell10.RUN_FAILED
    assert "wrote no summary" in capsys.readouterr().out


def test_cell10_stops_a_run_that_takes_too_long(
    cell10: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def hang(*_a: Any, **_k: Any) -> Any:
        command = "x"
        raise subprocess.TimeoutExpired(command, 1)

    monkeypatch.setattr(cell10.subprocess, "run", hang)
    assert cell10.main() == cell10.RUN_FAILED
    assert "was stopped" in capsys.readouterr().out


def test_cell10_reports_no_gpu(
    cell10: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def child(*_a: Any, **_k: Any) -> Any:
        cell10.WORK.mkdir(parents=True, exist_ok=True)
        cell10.SUMMARY.write_text(json.dumps({"cuda": False}))
        return subprocess.CompletedProcess([], 0)

    monkeypatch.setattr(cell10.subprocess, "run", child)
    assert cell10.main() == cell10.NO_GPU
    assert "No GPU" in capsys.readouterr().out


def test_cell10_verdict_handles_a_zero_seed_spread_and_missing_arms() -> None:
    cell = load("cell10_esmfold2_repro")
    arm = {
        "ok": True,
        "n": 2,
        "vs_first": [{"mean": 0.0, "max": 0.0, "dptm": 0.0, "diptm": 0.0}],
        "pairwise_mean_pae_gap": 0.0,
        "ptm_sd": 0.0,
        "iptm_sd": 0.0,
        "seconds": [1.0, 1.0],
    }
    status, lines = cell.verdict({"cuda": True, "arms": {"A": arm, "B": arm}})
    assert status == 0
    assert any("seed spread is zero" in line for line in lines)
    assert any("not reached" in line for line in lines)
    assert cell.verdict({"cuda": True, "arms": {}})[0] == cell.RUN_FAILED

"""The orchestration of cells 0 to 6, with every call to the outside world replaced.

Nothing here runs Boltz or needs a GPU. Each test replaces the subprocess,
GPU and filesystem calls a cell makes and checks what the cell then decides,
prints and returns. Parts that only a real run can show (what Boltz writes,
how long it takes) stay covered by the runs on Kaggle, not by these tests.
"""

import importlib.metadata
import importlib.util
import json
import pathlib
import subprocess
import sys
import types
from typing import Any

import numpy as np
import pytest

KAGGLE = pathlib.Path(__file__).resolve().parents[2] / "scripts" / "kaggle"


def load(name: str) -> Any:
    spec = importlib.util.spec_from_file_location(name, KAGGLE / f"{name}.py")
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def completed(returncode: int = 0, stdout: str = "") -> subprocess.CompletedProcess[str]:
    return subprocess.CompletedProcess([], returncode, stdout, "")


# --- cell 0 ----------------------------------------------------------------------


def test_cell0_reports_a_gpu_and_the_packages_it_finds(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    cell = load("cell0_environment")
    monkeypatch.setattr(
        cell.subprocess, "run", lambda *_a, **_k: completed(0, "Tesla T4, 550, 15360 MiB")
    )
    monkeypatch.setattr(cell.md, "version", lambda _name: "1.2.3")
    assert cell.main() == 0
    out = capsys.readouterr().out
    assert "Tesla T4" in out
    assert "numpy" in out
    assert "1.2.3" in out


def test_cell0_says_so_when_there_is_no_gpu_and_a_package_is_absent(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    cell = load("cell0_environment")

    def no_nvidia_smi(*_a: Any, **_k: Any) -> Any:
        raise FileNotFoundError

    def absent(_name: str) -> str:
        raise importlib.metadata.PackageNotFoundError

    monkeypatch.setattr(cell.subprocess, "run", no_nvidia_smi)
    monkeypatch.setattr(cell.md, "version", absent)
    assert cell.main() == 0
    out = capsys.readouterr().out
    assert "no GPU (FileNotFoundError)" in out
    assert "absent" in out


def test_cell0_warns_against_installing_boltz_into_python_313(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    cell = load("cell0_environment")
    monkeypatch.setattr(cell.subprocess, "run", lambda *_a, **_k: completed(0, ""))
    monkeypatch.setattr(cell.sys, "version_info", (3, 13, 0, "final", 0))
    cell.main()
    assert "Python 3.13" in capsys.readouterr().out


# --- cell 2 ----------------------------------------------------------------------


class Recorder:
    """Stands in for cell 2's ``stream``: records commands, returns scripted statuses."""

    def __init__(self, statuses: list[int]) -> None:
        """Hold the statuses to return, in order."""
        self.statuses = statuses
        self.commands: list[list[str]] = []

    def __call__(self, command: list[str], _log: object, _start: float) -> int:
        self.commands.append(command)
        return self.statuses.pop(0)


@pytest.fixture
def cell2(monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path) -> Any:
    cell = load("cell2_install")
    monkeypatch.setattr(cell, "LOG", tmp_path / "install.log")
    monkeypatch.setattr(cell, "VENV", tmp_path / "boltz-venv")
    monkeypatch.setattr(cell.shutil, "which", lambda _name: "/usr/bin/uv")
    return cell


def test_cell2_creates_the_environment_then_installs_boltz_into_it(
    cell2: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    recorder = Recorder([0, 0])
    monkeypatch.setattr(cell2, "stream", recorder)
    assert cell2.main() == 0
    create, install = recorder.commands
    assert create[:3] == ["uv", "venv", "--clear"]
    assert "3.12" in create
    assert install[:3] == ["uv", "pip", "install"]
    assert str(cell2.venv_python()) in install
    assert install[-1] == "boltz"


def test_cell2_stops_before_installing_when_the_environment_cannot_be_created(
    cell2: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    recorder = Recorder([5])
    monkeypatch.setattr(cell2, "stream", recorder)
    assert cell2.main() == 5
    assert len(recorder.commands) == 1
    assert "Could not create" in capsys.readouterr().out


def test_cell2_installs_uv_first_when_it_is_missing(
    cell2: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(cell2.shutil, "which", lambda _name: None)
    recorder = Recorder([0, 0, 0])
    monkeypatch.setattr(cell2, "stream", recorder)
    assert cell2.main() == 0
    assert recorder.commands[0][-1] == "uv"
    assert len(recorder.commands) == 3


def test_cell2_reports_a_failed_boltz_install_with_its_status(
    cell2: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(cell2, "stream", Recorder([0, 1]))
    assert cell2.main() == 1
    assert "exit code 1" in capsys.readouterr().out


def test_cell2_stream_prefixes_output_and_returns_the_exit_code(
    cell2: Any, tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]
) -> None:
    with (tmp_path / "log").open("w") as log:
        status = cell2.stream([sys.executable, "-c", "print('hello')"], log, 0.0)
    assert status == 0
    assert "hello" in capsys.readouterr().out
    assert "hello" in (tmp_path / "log").read_text()


def test_cell2_stream_kills_a_command_that_runs_past_the_limit(
    cell2: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: pathlib.Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    monkeypatch.setattr(cell2, "KILL_AFTER_SECONDS", -1)
    code = "import time\nprint('x', flush=True)\ntime.sleep(30)"
    with (tmp_path / "log").open("w") as log:
        assert cell2.stream([sys.executable, "-c", code], log, 0.0) == 2
    assert "KILLED" in capsys.readouterr().out


# --- cell 3 ----------------------------------------------------------------------


@pytest.fixture
def cell3(monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path) -> Any:
    cell = load("cell3_metrics")
    monkeypatch.setattr(cell, "VENV_PYTHON", tmp_path / "absent" / "python")
    return cell


def _fake_probe(monkeypatch: pytest.MonkeyPatch, cell: Any, returncode: int) -> list[list[str]]:
    seen: list[list[str]] = []

    def run(command: list[str], **_k: Any) -> Any:
        seen.append(command)
        return completed(returncode)

    monkeypatch.setattr(cell.subprocess, "run", run)
    return seen


def test_cell3_inspects_the_current_interpreter_when_there_is_no_environment(
    cell3: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    seen = _fake_probe(monkeypatch, cell3, 0)
    assert cell3.main() == 0
    assert seen[0][0] == sys.executable
    out = capsys.readouterr().out
    assert "No Boltz environment found" in out
    assert "Record in benchmarks" in out


def test_cell3_reports_a_model_that_cannot_be_imported_as_the_answer(
    cell3: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    _fake_probe(monkeypatch, cell3, cell3.NOT_IMPORTABLE)
    assert cell3.main() == 1
    assert "Day-1 answer" in capsys.readouterr().out


def test_cell3_passes_through_any_other_failure_status(
    cell3: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    _fake_probe(monkeypatch, cell3, 9)
    assert cell3.main() == 9


def test_cell3_uses_the_environment_interpreter_when_it_works(
    cell3: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
) -> None:
    python = tmp_path / "boltz-venv" / "python"
    python.parent.mkdir()
    python.write_text("#!/bin/sh\n")
    python.chmod(0o755)
    monkeypatch.setattr(cell3, "VENV_PYTHON", python)
    seen = _fake_probe(monkeypatch, cell3, 0)
    assert cell3.main() == 0
    assert seen[-1][0] == str(python)


def test_cell3_says_why_an_interpreter_that_will_not_start_is_unusable(
    cell3: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
) -> None:
    python = tmp_path / "python"
    python.write_text("x")
    python.chmod(0o755)

    def refuses(*_a: Any, **_k: Any) -> Any:
        message = "exec format error"
        raise OSError(message)

    monkeypatch.setattr(cell3.subprocess, "run", refuses)
    assert "could not be started" in cell3.unusable_reason(python)
    monkeypatch.setattr(cell3.subprocess, "run", lambda *_a, **_k: completed(3))
    assert "status 3" in cell3.unusable_reason(python)


# --- cell 4 ----------------------------------------------------------------------


@pytest.fixture
def cell4(monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path) -> Any:
    cell = load("cell4_smoke_prediction")
    monkeypatch.setattr(cell, "WORK", tmp_path / "smoke")
    monkeypatch.setattr(cell, "INPUT", tmp_path / "smoke" / "smoke.yaml")
    monkeypatch.setattr(cell, "VENV_BIN", tmp_path / "bin")
    return cell


def test_cell4_stops_when_the_environment_cannot_run(
    cell4: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(cell4, "venv_ready", lambda: False)
    assert cell4.main() == cell4.UNUSABLE_ENVIRONMENT


def test_cell4_stops_when_no_gpu_is_visible(cell4: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(cell4, "venv_ready", lambda: True)
    monkeypatch.setattr(cell4, "gpu_name", lambda: None)
    assert cell4.main() == cell4.NO_GPU


def test_cell4_reports_a_failed_first_prediction_as_a_result(
    cell4: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(cell4, "venv_ready", lambda: True)
    monkeypatch.setattr(cell4, "gpu_name", lambda: "Tesla T4")
    monkeypatch.setattr(cell4, "energy_in_source", lambda: None)
    monkeypatch.setattr(cell4, "predict", lambda _out: (1, 3.0, 0))
    assert cell4.main() == cell4.PREDICTION_FAILED
    assert "Record it as a result" in capsys.readouterr().out


def test_cell4_times_the_second_run_and_not_the_first(
    cell4: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    results = iter([(0, 500.0, 0), (0, 22.0, 2725)])
    monkeypatch.setattr(cell4, "venv_ready", lambda: True)
    monkeypatch.setattr(cell4, "gpu_name", lambda: "Tesla T4")
    monkeypatch.setattr(cell4, "energy_in_source", lambda: None)
    monkeypatch.setattr(cell4, "predict", lambda _out: next(results))
    monkeypatch.setattr(cell4.subprocess, "run", lambda *_a, **_k: completed(0))
    assert cell4.main() == 0
    out = capsys.readouterr().out
    assert "TIMED RUN: 22 s" in out
    assert "2725 MiB" in out
    assert "500" not in out


def test_cell4_reads_the_gpu_name_and_handles_a_missing_nvidia_smi(
    cell4: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(cell4.shutil, "which", lambda _n: None)
    assert cell4.gpu_name() is None
    monkeypatch.setattr(cell4.shutil, "which", lambda _n: "/usr/bin/nvidia-smi")
    monkeypatch.setattr(
        cell4.subprocess, "run", lambda *_a, **_k: completed(0, "Tesla T4, 15360 MiB\n")
    )
    assert cell4.gpu_name() == "Tesla T4, 15360 MiB"
    monkeypatch.setattr(cell4.subprocess, "run", lambda *_a, **_k: completed(1, "junk"))
    assert cell4.gpu_name() is None


def test_cell4_memory_sampler_keeps_the_highest_reading(
    cell4: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(cell4.subprocess, "run", lambda *_a, **_k: completed(0, "100\n2725\n300\n"))
    sampler = cell4.MemorySampler()
    sampler.start()
    assert sampler.finish() == 2725


def test_cell4_passes_the_flags_the_study_needs_to_boltz(
    cell4: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
) -> None:
    seen: list[list[str]] = []

    def run(command: list[str], **_k: Any) -> Any:
        seen.append(command)
        return completed(0)

    monkeypatch.setattr(cell4.subprocess, "run", run)
    monkeypatch.setattr(
        cell4, "MemorySampler", lambda: types.SimpleNamespace(start=lambda: None, finish=lambda: 0)
    )
    status, _seconds, _peak = cell4.predict(tmp_path / "out")
    assert status == 0
    assert "--write_full_pae" in seen[0]
    assert "--accelerator" in seen[0]


# --- cell 5 ----------------------------------------------------------------------


@pytest.fixture
def cell5(monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path) -> Any:
    cell = load("cell5_ptmenergy")
    monkeypatch.setattr(cell, "WORK", tmp_path / "smoke")
    monkeypatch.setattr(cell, "INPUT", tmp_path / "smoke" / "smoke.yaml")
    monkeypatch.setattr(cell, "WRAPPER_PATH", tmp_path / "smoke" / "boltz_with_logits.py")
    monkeypatch.setattr(cell, "OUT_DIR", tmp_path / "smoke" / "with_logits")
    monkeypatch.setattr(cell, "VENV_BIN", tmp_path / "bin")
    return cell


def test_cell5_stops_without_an_environment_or_a_gpu(
    cell5: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(cell5, "venv_ready", lambda: False)
    assert cell5.main() == cell5.UNUSABLE_ENVIRONMENT
    monkeypatch.setattr(cell5, "venv_ready", lambda: True)
    monkeypatch.setattr(cell5, "gpu_visible", lambda: False)
    assert cell5.main() == cell5.NO_GPU


def test_cell5_writes_the_wrapper_and_the_input_then_runs_boltz_through_the_wrapper(
    cell5: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(cell5, "venv_ready", lambda: True)
    monkeypatch.setattr(cell5, "gpu_visible", lambda: True)
    monkeypatch.setattr(cell5, "run_boltz", lambda: (1, 9.0))
    assert cell5.main() == cell5.RUN_FAILED
    assert cell5.WRAPPER_PATH.read_text() == cell5.WRAPPER
    assert cell5.INPUT.read_text() == cell5.YAML
    assert "Record it as a result" in capsys.readouterr().out


def test_cell5_reports_when_boltz_wrote_no_predictions_folder(
    cell5: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(cell5, "venv_ready", lambda: True)
    monkeypatch.setattr(cell5, "gpu_visible", lambda: True)
    monkeypatch.setattr(cell5, "run_boltz", lambda: (0, 9.0))
    assert cell5.main() == cell5.RUN_FAILED
    assert "No predictions folder" in capsys.readouterr().out


def test_cell5_hands_the_predictions_folder_to_the_checks(
    cell5: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    folder = cell5.OUT_DIR / "boltz_results_smoke" / "predictions" / "smoke"
    folder.mkdir(parents=True)
    monkeypatch.setattr(cell5, "venv_ready", lambda: True)
    monkeypatch.setattr(cell5, "gpu_visible", lambda: True)
    monkeypatch.setattr(cell5, "run_boltz", lambda: (0, 9.0))
    seen: list[pathlib.Path] = []

    def check_outputs(checked: pathlib.Path) -> int:
        seen.append(checked)
        return 0

    monkeypatch.setattr(cell5, "check_outputs", check_outputs)
    assert cell5.main() == 0
    assert seen == [folder]


def test_cell5_chain_runs_and_softmax_behave(cell5: Any) -> None:
    assert cell5.chain_runs(np.array([0, 0, 1, 1, 1, 0])) == [(0, 2), (1, 3), (0, 1)]
    probabilities = cell5.softmax(np.array([[0.0, 0.0], [1000.0, 0.0]]))
    np.testing.assert_allclose(probabilities.sum(axis=-1), 1.0)
    assert np.isfinite(probabilities).all()  # large logits do not overflow


def test_cell5_run_boltz_goes_through_the_wrapper_with_the_pae_flag(
    cell5: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    seen: list[list[str]] = []

    def run(command: list[str], **_k: Any) -> Any:
        seen.append(command)
        return completed(0)

    monkeypatch.setattr(cell5.subprocess, "run", run)
    status, _seconds = cell5.run_boltz()
    assert status == 0
    assert str(cell5.WRAPPER_PATH) in seen[0]
    assert "--write_full_pae" in seen[0]


# --- cell 6 ----------------------------------------------------------------------


@pytest.fixture
def cell6(monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path) -> Any:
    cell = load("cell6_noise_floor")
    work = tmp_path / "smoke"
    work.mkdir()
    (work / "smoke.yaml").write_text("x")
    (work / "boltz_with_logits.py").write_text("x")
    monkeypatch.setattr(cell, "WORK", work)
    monkeypatch.setattr(cell, "INPUT", work / "smoke.yaml")
    monkeypatch.setattr(cell, "WRAPPER_PATH", work / "boltz_with_logits.py")
    monkeypatch.setattr(cell, "SUMMARY", work / "noise_floor.json")
    monkeypatch.setattr(cell, "OUT_ROOT", work / "noise")
    monkeypatch.setattr(cell, "venv_ready", lambda: True)
    monkeypatch.setattr(cell, "gpu_visible", lambda: True)
    return cell


def test_cell6_stops_without_an_environment_or_a_gpu(
    cell6: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(cell6, "gpu_visible", lambda: False)
    assert cell6.main() == cell6.NO_GPU
    monkeypatch.setattr(cell6, "venv_ready", lambda: False)
    assert cell6.main() == cell6.UNUSABLE_ENVIRONMENT


def test_cell6_stops_if_any_run_fails(cell6: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(cell6, "fold", lambda _seed, _label: (None, 1.0))
    assert cell6.main() == cell6.RUN_FAILED


def test_cell6_reports_spread_across_seeds_and_the_repeat_gap(
    cell6: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    by_seed = {101: 0.50, 102: 0.60, 103: 0.70, 104: 0.40, 105: 0.55}
    labels: list[str] = []

    def fold(seed: int, label: str) -> tuple[pathlib.Path, float]:
        labels.append(label)
        return pathlib.Path(f"{seed}"), 60.0

    def read_run(folder: pathlib.Path) -> dict[str, float]:
        seed = int(folder.name)
        again = labels[-1].endswith("_again")
        return {"iptm": by_seed[seed] + (0.25 if again else 0.0)}

    monkeypatch.setattr(cell6, "fold", fold)
    monkeypatch.setattr(cell6, "read_run", read_run)
    assert cell6.main() == 0
    assert labels[-1] == "seed101_again"
    saved = json.loads(cell6.SUMMARY.read_text())
    assert saved["seeds"] == [101, 102, 103, 104, 105]
    assert saved["summary"]["iptm"]["mean"] == pytest.approx(0.55)
    assert saved["repeat_gap"]["iptm"] == pytest.approx(0.25)  # the repeat is reported, not hidden
    assert "Same seed (101)" in capsys.readouterr().out


def test_cell6_fold_returns_none_when_boltz_exits_nonzero(
    cell6: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(cell6.subprocess, "run", lambda *_a, **_k: completed(1, "boom"))
    folder, _seconds = cell6.fold(101, "seed101")
    assert folder is None
    assert "exited with status 1" in capsys.readouterr().out


def test_cell6_fold_finds_the_predictions_folder_after_a_good_run(
    cell6: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    folder = cell6.OUT_ROOT / "seed101" / "boltz_results_smoke" / "predictions" / "smoke"
    folder.mkdir(parents=True)
    monkeypatch.setattr(cell6.subprocess, "run", lambda *_a, **_k: completed(0))
    found, _seconds = cell6.fold(101, "seed101")
    assert found == folder


# --- cell 1 ----------------------------------------------------------------------


@pytest.fixture
def cell1(monkeypatch: pytest.MonkeyPatch) -> Any:
    cell = load("cell1_resolve")
    monkeypatch.setattr(cell.importlib.util, "find_spec", lambda _name: object())  # pip present
    return cell


def test_cell1_does_not_blame_boltz_when_pip_itself_is_missing(
    cell1: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(cell1.importlib.util, "find_spec", lambda _name: None)
    assert cell1.main() == 3
    assert "says nothing about whether boltz resolves" in capsys.readouterr().out


def test_cell1_points_to_cell_2_when_the_resolver_times_out(
    cell1: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def times_out(*_a: Any, **_k: Any) -> Any:
        command = "pip"
        raise subprocess.TimeoutExpired(command, 1)

    monkeypatch.setattr(cell1.subprocess, "run", times_out)
    assert cell1.main() == 2
    assert "Run cell 2" in capsys.readouterr().out


def test_cell1_flags_source_builds_and_passes_the_exit_code_through(
    cell1: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    log = "Downloading numpy-1.26.4.tar.gz\nPreparing metadata (pyproject.toml)\n"
    monkeypatch.setattr(cell1.subprocess, "run", lambda *_a, **_k: completed(1, log))
    assert cell1.main() == 1
    out = capsys.readouterr().out
    assert "SOURCE BUILDS" in out
    assert "numpy-1.26.4.tar.gz" in out
    assert "pip exited 1" in out


def test_cell1_reports_a_clean_resolution_as_exit_0(
    cell1: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(
        cell1.subprocess, "run", lambda *_a, **_k: completed(0, "Would install boltz-2.2.1")
    )
    assert cell1.main() == 0
    out = capsys.readouterr().out
    assert "SOURCE BUILDS" not in out
    assert "exit code 0" in out


# --- cell 1b ---------------------------------------------------------------------


@pytest.fixture
def cell1b() -> Any:
    return load("cell1b_nodeps_probe")


def test_cell1b_holds_back_numpy_and_scipy_and_skips_optional_extras(
    cell1b: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    requires = [
        "numpy<2.0,>=1.26",
        "scipy==1.13",
        "torch>=2.2",
        "pytest; extra == 'dev'",
        "rdkit>=2024; python_version >= '3.9'",
    ]
    fake = types.SimpleNamespace(requires=requires)
    monkeypatch.setattr(cell1b.md, "distribution", lambda _name: fake)
    assert cell1b.requirements() == ["torch>=2.2", "rdkit>=2024"]
    assert "holding back numpy" in capsys.readouterr().out


def test_cell1b_stops_if_the_image_does_not_supply_numpy_or_scipy(
    cell1b: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    def absent(_name: str) -> str:
        raise importlib.metadata.PackageNotFoundError

    monkeypatch.setattr(cell1b.md, "version", absent)
    assert cell1b.main() == 2


def test_cell1b_reports_when_boltz_will_not_install_even_without_dependencies(
    cell1b: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(cell1b.md, "version", lambda _name: "1.0")
    monkeypatch.setattr(cell1b, "pip", lambda *_a: 1)
    assert cell1b.main() == 1


def test_cell1b_reports_a_dependency_that_fails_to_install(
    cell1b: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    results = iter([0, 1])
    monkeypatch.setattr(cell1b.md, "version", lambda _name: "1.0")
    monkeypatch.setattr(cell1b, "pip", lambda *_a: next(results))
    monkeypatch.setattr(cell1b, "requirements", lambda: ["torch"])
    assert cell1b.main() == 1


def test_cell1b_treats_a_failed_import_as_the_answer(
    cell1b: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(cell1b.md, "version", lambda _name: "1.0")
    monkeypatch.setattr(cell1b, "pip", lambda *_a: 0)
    monkeypatch.setattr(cell1b, "requirements", list)
    monkeypatch.setitem(sys.modules, "boltz", None)  # makes `import boltz` raise ImportError
    assert cell1b.main() == 1
    assert "The pin is real" in capsys.readouterr().out


def test_cell1b_reports_success_when_boltz_imports(
    cell1b: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(cell1b.md, "version", lambda _name: "2.1.0")
    monkeypatch.setattr(cell1b, "pip", lambda *_a: 0)
    monkeypatch.setattr(cell1b, "requirements", list)
    monkeypatch.setitem(sys.modules, "boltz", types.SimpleNamespace(__version__="2.2.1"))
    assert cell1b.main() == 0
    assert "import boltz OK, version 2.2.1" in capsys.readouterr().out


def test_cell1b_pip_helper_uses_the_current_interpreter(
    cell1b: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    seen: list[list[str]] = []

    def run(command: list[str], **_k: Any) -> Any:
        seen.append(command)
        return completed(0)

    monkeypatch.setattr(cell1b.subprocess, "run", run)
    assert cell1b.pip("--no-deps", "boltz") == 0
    assert seen[0][:3] == [sys.executable, "-m", "pip"]

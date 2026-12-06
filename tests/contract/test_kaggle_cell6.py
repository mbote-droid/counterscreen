"""Cell 6 measures the noise floor; its arithmetic and its plumbing are checked here."""

import importlib.util
import json
import pathlib
from typing import Any

import numpy as np
import pytest

from counterscreen.score.ptm_energy import ptm_energy as repo_ptm_energy

KAGGLE = pathlib.Path(__file__).resolve().parents[2] / "scripts" / "kaggle"


@pytest.fixture
def cell6() -> Any:
    spec = importlib.util.spec_from_file_location(
        "cell6_noise_floor", KAGGLE / "cell6_noise_floor.py"
    )
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_cells_ptm_energy_equals_the_packages(cell6: Any) -> None:
    rng = np.random.default_rng(5)
    logits = rng.normal(size=(30, 30, 64))
    asym = np.array([0] * 22 + [1] * 8)
    assert cell6.ptm_energy(logits, asym) == pytest.approx(repo_ptm_energy(logits, asym))


def test_every_run_fixes_its_seed_on_the_command_line(cell6: Any, tmp_path: pathlib.Path) -> None:
    command = cell6.command_for(103, tmp_path)
    assert command[command.index("--seed") + 1] == "103"
    assert str(cell6.WRAPPER_PATH) in command


def test_the_five_seeds_are_distinct_and_the_repeat_is_one_of_them(cell6: Any) -> None:
    assert len(set(cell6.SEEDS)) == len(cell6.SEEDS) == 5
    assert cell6.REPEAT_SEED in cell6.SEEDS


def test_summary_uses_the_sample_standard_deviation(cell6: Any) -> None:
    runs = [{"iptm": 0.5}, {"iptm": 0.7}, {"iptm": 0.9}]
    stats = cell6.summarise(runs)["iptm"]
    assert stats["mean"] == pytest.approx(0.7)
    assert stats["sd"] == pytest.approx(0.2)  # n - 1 in the denominator, not n
    assert stats["min"] == 0.5
    assert stats["max"] == 0.9


def test_read_run_combines_boltzs_json_with_ptm_energy_from_the_logits(
    cell6: Any, tmp_path: pathlib.Path
) -> None:
    folder = tmp_path / "smoke"
    folder.mkdir()
    rng = np.random.default_rng(6)
    logits = rng.normal(size=(20, 20, 64))
    asym = np.array([0] * 15 + [1] * 5)
    np.savez(folder / "pae_logits_smoke_model_0.npz", logits=logits, asym_id=asym)
    confidence = dict.fromkeys(cell6.BOLTZ_METRICS, 0.5)
    (folder / "confidence_smoke_model_0.json").write_text(json.dumps(confidence))
    values = cell6.read_run(folder)
    assert set(values) == {*cell6.BOLTZ_METRICS, "ptm_energy"}
    assert values["ptm_energy"] == pytest.approx(repo_ptm_energy(logits, asym))


def test_it_says_to_run_cell_5_when_the_wrapper_is_missing(
    cell6: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: pathlib.Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    monkeypatch.setattr(cell6, "venv_ready", lambda: True)
    monkeypatch.setattr(cell6, "gpu_visible", lambda: True)
    monkeypatch.setattr(cell6, "WRAPPER_PATH", tmp_path / "missing.py")
    assert cell6.main() == cell6.NO_WRAPPER
    assert "Run cell 5 first" in capsys.readouterr().out

"""Cell 5 saves Boltz's PAE logits by wrapping two Boltz methods.

Nothing here needs Boltz or a GPU: the wrapper is run against stand-ins that
have the same shape as the two Boltz methods it wraps, and the checks are run
on files built to be right and files built to be wrong.
"""

import importlib.util
import json
import pathlib
import sys
import types
from typing import Any

import numpy as np
import pytest

from counterscreen.score.ptm_energy import ptm_energy as repo_ptm_energy

KAGGLE = pathlib.Path(__file__).resolve().parents[2] / "scripts" / "kaggle"


def _load(path: pathlib.Path, name: str) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def cell5() -> Any:
    return _load(KAGGLE / "cell5_ptmenergy.py", "cell5_ptmenergy")


@pytest.fixture
def wrapper(cell5: Any, tmp_path: pathlib.Path) -> Any:
    path = tmp_path / "boltz_with_logits.py"
    path.write_text(cell5.WRAPPER, encoding="utf-8")
    return _load(path, "boltz_with_logits")


class FakeTensor:
    """The few tensor methods the wrapper uses."""

    def __init__(self, array: Any) -> None:
        """Hold an array."""
        self.array = np.asarray(array)

    def detach(self) -> "FakeTensor":
        return self

    def float(self) -> "FakeTensor":
        return self

    def cpu(self) -> "FakeTensor":
        return self

    def numpy(self) -> Any:
        return self.array


def test_the_wrapper_is_valid_python_and_imports_no_boltz_at_the_top(cell5: Any) -> None:
    compile(cell5.WRAPPER, "wrapper", "exec")
    top_level = [
        line for line in cell5.WRAPPER.splitlines() if line.startswith(("import ", "from "))
    ]
    assert not any("boltz" in line for line in top_level), top_level


def test_ranks_follow_confidence_with_the_best_model_first(wrapper: Any) -> None:
    assert wrapper.rank_of(np.array([0.3, 0.9, 0.5])) == {1: 0, 2: 1, 0: 2}


def test_padding_tokens_are_dropped_from_logits_and_chains(wrapper: Any) -> None:
    logits = np.arange(4 * 4 * 2, dtype=float).reshape(4, 4, 2)
    asym = np.array([0, 0, 1, 0])
    part, chains = wrapper.valid_part(logits, asym, np.array([1, 1, 1, 0]))
    assert part.shape == (3, 3, 2)
    assert chains.tolist() == [0, 0, 1]
    np.testing.assert_array_equal(part, logits[:3, :3])


def _install_fakes(monkeypatch: pytest.MonkeyPatch, logits: np.ndarray, record_id: str) -> Any:
    class Boltz2:
        def forward(self, _feats: Any, *_args: Any, **_kwargs: Any) -> dict[str, Any]:
            return {"pae_logits": FakeTensor(logits), "other": 1}

    class BoltzWriter:
        def __init__(self, output_dir: pathlib.Path) -> None:
            self.output_dir = output_dir
            self.called = False

        def write_on_batch_end(self, *_args: Any) -> None:
            self.called = True

    model_module = types.ModuleType("boltz.model.models.boltz2")
    model_module.Boltz2 = Boltz2  # type: ignore[attr-defined]
    writer_module = types.ModuleType("boltz.data.write.writer")
    writer_module.BoltzWriter = BoltzWriter  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "boltz.model.models.boltz2", model_module)
    monkeypatch.setitem(sys.modules, "boltz.data.write.writer", writer_module)
    return types.SimpleNamespace(Boltz2=Boltz2, BoltzWriter=BoltzWriter, record_id=record_id)


def test_the_wrapped_methods_save_logits_beside_the_normal_outputs(
    wrapper: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
) -> None:
    rng = np.random.default_rng(0)
    # two models, 5 tokens of which the last is padding, 4 bins
    logits = rng.normal(size=(2, 5, 5, 4))
    fakes = _install_fakes(monkeypatch, logits, "smoke")
    wrapper.install()

    feats = {
        "asym_id": FakeTensor(np.array([[0, 0, 1, 1, 0]])),
        "token_pad_mask": FakeTensor(np.array([[1, 1, 1, 1, 0]])),
    }
    out = fakes.Boltz2().forward(feats)
    assert out["other"] == 1  # Boltz's own output is returned untouched

    writer = fakes.BoltzWriter(tmp_path)
    (tmp_path / "smoke").mkdir()
    prediction = {"exception": False, "confidence_score": FakeTensor(np.array([0.3, 0.9]))}
    batch = {"record": [types.SimpleNamespace(id="smoke")]}
    writer.write_on_batch_end(None, None, prediction, [0], batch, 0, 0)

    assert writer.called  # Boltz's own writer ran first
    best = np.load(tmp_path / "smoke" / "pae_logits_smoke_model_0.npz")
    other = np.load(tmp_path / "smoke" / "pae_logits_smoke_model_1.npz")
    np.testing.assert_array_equal(best["logits"], logits[1][:4, :4])  # model 1 scored higher
    np.testing.assert_array_equal(other["logits"], logits[0][:4, :4])
    assert best["asym_id"].tolist() == [0, 0, 1, 1]


def test_a_failed_batch_saves_nothing(
    wrapper: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
) -> None:
    fakes = _install_fakes(monkeypatch, np.zeros((1, 3, 3, 2)), "x")
    wrapper.install()
    out_dir = tmp_path / "out"
    out_dir.mkdir()
    writer = fakes.BoltzWriter(out_dir)
    writer.write_on_batch_end(None, None, {"exception": True}, [0], {"record": []}, 0, 0)
    assert list(out_dir.iterdir()) == []


def test_an_unsupported_boltz_version_is_refused(
    wrapper: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setattr(wrapper.importlib.metadata, "version", lambda _name: "9.9.9")
    assert wrapper.main() == 2
    assert "Not running" in capsys.readouterr().out


def test_the_cells_ptm_energy_equals_the_packages(cell5: Any) -> None:
    rng = np.random.default_rng(3)
    logits = rng.normal(size=(30, 30, 64))
    asym = np.array([0] * 22 + [1] * 8)
    assert cell5.ptm_energy(logits, asym) == pytest.approx(repo_ptm_energy(logits, asym))


def _fake_outputs(cell5: Any, folder: pathlib.Path, *, tamper: bool) -> None:
    n = len(cell5.KRAS_G12D) + len(cell5.PEPTIDE)
    rng = np.random.default_rng(4)
    logits = rng.normal(size=(n, n, 64))
    asym = np.array([0] * len(cell5.KRAS_G12D) + [1] * len(cell5.PEPTIDE))
    folder.mkdir(parents=True)
    np.savez(folder / "pae_logits_smoke_model_0.npz", logits=logits, asym_id=asym)
    pae = cell5.expected_pae(logits) + (5.0 if tamper else 0.0)
    np.savez(folder / "pae_smoke_model_0.npz", pae=pae)
    iptm = cell5.iptm_from_logits(logits, asym)
    (folder / "confidence_smoke_model_0.json").write_text(json.dumps({"iptm": iptm}))


def test_check_passes_when_the_logits_reproduce_boltzs_own_numbers(
    cell5: Any, tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]
) -> None:
    folder = tmp_path / "smoke"
    _fake_outputs(cell5, folder, tamper=False)
    assert cell5.check_outputs(folder) == 0
    out = capsys.readouterr().out
    assert "FAIL" not in out
    assert "pTMEnergy =" in out


def test_check_fails_and_prints_no_energy_when_the_logits_do_not_match(
    cell5: Any, tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]
) -> None:
    folder = tmp_path / "smoke"
    _fake_outputs(cell5, folder, tamper=True)
    assert cell5.check_outputs(folder) == cell5.CHECK_FAILED
    out = capsys.readouterr().out
    assert "FAIL" in out
    assert "pTMEnergy =" not in out


def test_check_says_so_when_no_logits_file_was_written(
    cell5: Any, tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]
) -> None:
    folder = tmp_path / "smoke"
    folder.mkdir()
    assert cell5.check_outputs(folder) == cell5.CHECK_FAILED
    assert "did not take effect" in capsys.readouterr().out

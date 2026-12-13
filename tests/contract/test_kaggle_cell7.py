"""Cell 7 compares our ipSAE with the author's script; its own logic is checked here."""

import importlib.util
import pathlib
from typing import Any

import numpy as np
import pytest

from counterscreen.score.ipsae import ipsae_directional as repo_ipsae

KAGGLE = pathlib.Path(__file__).resolve().parents[2] / "scripts" / "kaggle"

N_A, N_B = 30, 8
SAMPLE_TABLE = """\
Chn1 Chn2  PAE Dist  Type   ipSAE    ipSAE_d0chn ipSAE_d0dom  ipTM_af  Model
A    B      10   10  asym   0.250000 0.100000    0.120000     0.80     smoke
B    A      10   10  asym   0.400000 0.150000    0.180000     0.80     smoke
A    B      10   10  max    0.400000 0.150000    0.180000     0.80     smoke
"""


def _load() -> Any:
    spec = importlib.util.spec_from_file_location(
        "cell7_ipsae_check", KAGGLE / "cell7_ipsae_check.py"
    )
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def cell7() -> Any:
    return _load()


def _write_run(folder: pathlib.Path, stem: str = "smoke", *, n_chain_b: int = N_B) -> np.ndarray:
    folder.mkdir(parents=True)
    n = N_A + n_chain_b
    pae = np.random.default_rng(0).uniform(0, 30, size=(n, n))
    np.savez(folder / f"pae_{stem}_model_0.npz", pae=pae)
    np.savez(folder / f"pae_logits_{stem}_model_0.npz", logits=np.zeros((2, 2, 4)))
    lines = [
        f"ATOM  {i + 1:5d}  CA  ALA {'A' if i < N_A else 'B'}{i + 1:4d}    "
        f"{float(i):8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00           C"
        for i in range(n)
    ]
    (folder / f"{stem}_model_0.pdb").write_text("\n".join(lines))
    return pae


def test_the_cells_ipsae_equals_the_packages(cell7: Any) -> None:
    rng = np.random.default_rng(1)
    pae = rng.uniform(0, 31, size=(N_A + N_B, N_A + N_B))
    letters = np.array(["A"] * N_A + ["B"] * N_B)
    numbers = np.array([0] * N_A + [1] * N_B)
    for cutoff in (5.0, 10.0, 15.0):
        for source, target in (("A", "B"), ("B", "A")):
            ours = cell7.ipsae_directional(pae, letters, source, target, cutoff)
            expected = repo_ipsae(pae, numbers, int(source == "B"), int(target == "B"), cutoff)
            assert ours == pytest.approx(expected, rel=1e-12)


def test_the_reference_table_is_read_by_column_name(cell7: Any) -> None:
    table = cell7.parse_reference(SAMPLE_TABLE)
    assert table[("A", "B", "asym")] == 0.25
    assert table[("B", "A", "asym")] == 0.4
    assert table[("A", "B", "max")] == 0.4  # ipSAE, not ipSAE_d0chn
    assert cell7.parse_reference("nothing useful here") == {}


def test_find_runs_skips_the_logits_file_and_needs_a_structure(
    cell7: Any, tmp_path: pathlib.Path
) -> None:
    _write_run(tmp_path / "a" / "predictions" / "smoke")
    orphan = tmp_path / "b" / "predictions" / "other"
    orphan.mkdir(parents=True)
    np.savez(orphan / "pae_other_model_0.npz", pae=np.zeros((2, 2)))
    runs = cell7.find_runs(tmp_path)
    assert [pae.name for pae, _ in runs] == ["pae_smoke_model_0.npz"]
    assert runs[0][1].name == "smoke_model_0.pdb"


def test_chains_come_from_the_ca_records(cell7: Any, tmp_path: pathlib.Path) -> None:
    _write_run(tmp_path / "p")
    chains = cell7.chains_from_pdb(tmp_path / "p" / "smoke_model_0.pdb")
    assert list(chains[:2]) == ["A", "A"]
    assert (chains == "A").sum() == N_A
    assert (chains == "B").sum() == N_B


@pytest.mark.parametrize(
    ("ours", "expected"),
    [((0.25, 0.4), "agree"), ((0.4, 0.25), "swapped"), ((0.3, 0.4), "differ")],
)
def test_the_verdicts(ours: tuple[float, float], expected: str) -> None:
    module = _load()
    verdict, _ = module.compare(ours, module.parse_reference(SAMPLE_TABLE), ("A", "B"))
    assert verdict == expected


def test_a_missing_reference_row_is_missing_not_agreement(cell7: Any) -> None:
    verdict, gap = cell7.compare((0.25, 0.4), {}, ("A", "B"))
    assert verdict == "missing"
    assert np.isnan(gap)


def _point_at(cell7: Any, monkeypatch: pytest.MonkeyPatch, root: pathlib.Path) -> None:
    monkeypatch.setattr(cell7, "WORK", root)
    monkeypatch.setattr(cell7, "REFERENCE_DIR", root / "ref")


def test_no_saved_predictions_is_reported(
    cell7: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: pathlib.Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    _point_at(cell7, monkeypatch, tmp_path)
    assert cell7.main() == cell7.NO_FILES
    assert "Run cells 4, 5 and 6" in capsys.readouterr().out


def test_without_the_reference_our_values_still_print(
    cell7: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: pathlib.Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    _point_at(cell7, monkeypatch, tmp_path)
    _write_run(tmp_path / "boltz_results_smoke" / "predictions" / "smoke")
    monkeypatch.setattr(cell7, "fetch_reference", lambda: None)
    assert cell7.main() == cell7.NO_REFERENCE
    out = capsys.readouterr().out
    assert "(no reference)" in out
    assert "could not be made" in out


def _reference_returning(
    cell7: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path, *, ours_match: bool
) -> None:
    pae = _write_run(tmp_path / "boltz_results_smoke" / "predictions" / "smoke")
    letters = np.array(["A"] * N_A + ["B"] * N_B)
    forward = cell7.ipsae_directional(pae, letters, "A", "B", 10.0)
    backward = cell7.ipsae_directional(pae, letters, "B", "A", 10.0)
    shift = 0.0 if ours_match else 0.05
    table = {
        ("A", "B", "asym"): forward + shift,
        ("B", "A", "asym"): backward,
        ("A", "B", "max"): max(forward + shift, backward),
    }
    monkeypatch.setattr(cell7, "fetch_reference", lambda: pathlib.Path("ipsae.py"))
    monkeypatch.setattr(cell7, "run_reference", lambda *_a: table)


def test_agreement_returns_zero(
    cell7: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: pathlib.Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    _point_at(cell7, monkeypatch, tmp_path)
    _reference_returning(cell7, monkeypatch, tmp_path, ours_match=True)
    assert cell7.main() == 0
    assert "1 of 1 predictions agree" in capsys.readouterr().out


def test_a_gap_is_reported_and_fails(
    cell7: Any,
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: pathlib.Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    _point_at(cell7, monkeypatch, tmp_path)
    _reference_returning(cell7, monkeypatch, tmp_path, ours_match=False)
    assert cell7.main() == cell7.DISAGREE
    assert "differ" in capsys.readouterr().out


def test_a_structure_that_does_not_match_the_pae_is_refused(
    cell7: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
) -> None:
    _point_at(cell7, monkeypatch, tmp_path)
    folder = tmp_path / "boltz_results_smoke" / "predictions" / "smoke"
    _write_run(folder)
    np.savez(folder / "pae_smoke_model_0.npz", pae=np.zeros((5, 5)))
    monkeypatch.setattr(cell7, "fetch_reference", lambda: pathlib.Path("ipsae.py"))
    assert cell7.main() == cell7.UNUSABLE_ENVIRONMENT

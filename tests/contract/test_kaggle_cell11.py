"""Cell 11: the PAE orientation test, with the model replaced.

The maths (frames, aligned error, correlations, decision rule) is tested directly
on arrays whose answer is known. The child process runs for real against small
stand-ins for `torch` and `esm`. The stand-in model writes a prediction from the
crystal and a PAE that equals the true aligned error, its transpose, or noise,
so the three calls can each be produced and checked. What the real model does is
shown only by running cell 11 on Kaggle.
"""

import importlib.util
import json
import pathlib
import subprocess
import sys
import textwrap
import urllib.error
from typing import Any

import numpy as np
import pytest

KAGGLE = pathlib.Path(__file__).resolve().parents[2] / "scripts" / "kaggle"
PLATFORM = 14
PEPTIDE = "VVVGAGGVGK"
THREE = {"V": "VAL", "G": "GLY", "K": "LYS", "A": "ALA", "L": "LEU", "S": "SER"}
PLATFORM_SEQUENCE = "GSHSMRYFYTAMSL"


def load(name: str) -> Any:
    spec = importlib.util.spec_from_file_location(name, KAGGLE / f"{name}.py")
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


CIF_WRITER = '''
def write_cif(rows, with_extras=False):
    """rows: list of (chain, number, one_letter, [N, CA, C] xyz)."""
    names = {"V": "VAL", "G": "GLY", "K": "LYS", "A": "ALA", "L": "LEU", "S": "SER",
             "H": "HIS", "M": "MET", "R": "ARG", "Y": "TYR", "F": "PHE", "T": "THR"}
    lines = ["data_x", "loop_"]
    for col in ("group_PDB", "id", "label_atom_id", "label_alt_id", "label_comp_id",
                "label_asym_id", "auth_asym_id", "auth_seq_id", "pdbx_PDB_ins_code",
                "Cartn_x", "Cartn_y", "Cartn_z", "pdbx_PDB_model_num"):
        lines.append("_atom_site." + col)
    count = 0
    for chain, number, letter, xyz in rows:
        for atom, p in zip(("N", "CA", "C"), xyz):
            count += 1
            lines.append(
                f"ATOM {count} {atom} . {names[letter]} {chain} {chain} {number} ? "
                f"{p[0]:.3f} {p[1]:.3f} {p[2]:.3f} 1"
            )
    if with_extras:
        lines.append("HETATM 900 ZN . ZN Z Z 1 ? 0.0 0.0 0.0 1")
        lines.append("ATOM 901 CA B GLY A A 99 ? 1.0 1.0 1.0 2")
    lines.append("#")
    return "\\n".join(lines) + "\\n"
'''

writer: dict[str, Any] = {}
exec(CIF_WRITER, writer)  # noqa: S102


def twist(frames: np.ndarray, indices: Any, angle: float = 0.9) -> np.ndarray:
    """Turn the N and C atoms of some residues about their CA: a local frame error."""
    out = frames.copy()
    turn = np.array(
        [[np.cos(angle), -np.sin(angle), 0], [np.sin(angle), np.cos(angle), 0], [0, 0, 1]]
    )
    for i in indices:
        ca = out[i, 1]
        out[i, 0] = ca + turn @ (out[i, 0] - ca)
        out[i, 2] = ca + turn @ (out[i, 2] - ca)
    return out


def crystal_rows(seed: int = 0, gap: tuple[int, ...] = ()) -> list[tuple[Any, ...]]:
    rng = np.random.default_rng(seed)
    rows = []
    position = np.zeros(3)
    for number, letter in enumerate(PLATFORM_SEQUENCE, start=1):
        position = position + rng.normal(size=3) * 1.5 + np.array([3.0, 0.0, 0.0])
        if number in gap:
            continue
        rows.append(("A", number, letter, position + rng.normal(size=(3, 3)) * 0.8))
    for number, letter in enumerate(PEPTIDE, start=1):
        position = position + rng.normal(size=3) * 1.5
        rows.append(("C", number, letter, position + rng.normal(size=(3, 3)) * 0.8))
    return rows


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
def use_deterministic_algorithms(flag, warn_only=False): pass
"""

FAKE_ESM = (
    CIF_WRITER
    + """
import os
import sys
import numpy as np

sys.path.insert(0, os.environ["FAKE_KAGGLE"])
import cell11_esmfold2_orientation as cell


class T:
    def __init__(self, a):
        self.a = np.asarray(a, dtype=float)
    def float(self): return self
    def numpy(self): return self.a


class _Complex:
    def __init__(self, text): self.text = text
    def to_mmcif(self): return self.text


class _Result:
    def __init__(self, pae, text):
        self.pae, self.ptm, self.iptm, self.complex = T(pae), 0.9, 0.5, _Complex(text)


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
    def fold(self, model, spi, **kw):
        mode = os.environ.get("FAKE_MODE")
        if mode == "fail_102" and kw["seed"] == 102:
            raise RuntimeError("boom")
        text = open(os.environ["FAKE_CRYSTAL"]).read()
        residues = cell.parse_residues(text)
        rows = []
        for i, r in enumerate(residues):
            xyz = np.array([r["atoms"][a] for a in ("N", "CA", "C")])
            if i % 3 == 0:
                angle = 0.6 + 0.1 * (kw["seed"] % 5)
                turn = np.array(
                    [[np.cos(angle), -np.sin(angle), 0], [np.sin(angle), np.cos(angle), 0],
                     [0, 0, 1]]
                )
                xyz = np.array([xyz[1] + turn @ (xyz[0] - xyz[1]), xyz[1],
                                xyz[1] + turn @ (xyz[2] - xyz[1])])
                xyz = xyz[[0, 1, 2]]
            rows.append(("A" if r["chain"] == "A" else "B", r["number"], cell.one_letter([r]), xyz))
        true_frames = cell.backbone(residues)
        pred_frames = np.array([row[3] for row in rows])
        error = cell.aligned_error(pred_frames, true_frames)
        rng = np.random.default_rng(kw["seed"])
        if mode == "columns":
            pae = error.T
        elif mode == "flat":
            pae = rng.uniform(1, 30, size=error.shape)
        else:
            pae = error + rng.normal(size=error.shape) * 0.05
        if mode == "short":
            rows = rows[:-1]
        if mode == "wrong_sequence":
            rows[0] = (rows[0][0], rows[0][1], "K", rows[0][3])
        return _Result(pae, write_cif(rows))
"""
)


@pytest.fixture
def cell11(monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path) -> Any:
    cell = load("cell11_esmfold2_orientation")
    work = tmp_path / "work"
    work.mkdir()
    monkeypatch.setattr(cell, "WORK", work)
    monkeypatch.setattr(cell, "SCRIPT", work / "orientation_run.py")
    monkeypatch.setattr(cell, "CRYSTAL", work / "7OW5.cif")
    monkeypatch.setattr(cell, "SUMMARY", work / "esm_orientation.json")
    monkeypatch.setattr(cell, "ARRAYS", work / "esm_orientation_arrays.npz")
    monkeypatch.setattr(cell, "FOLD_SUMMARY", work / "esm_orientation_fold.json")
    monkeypatch.setattr(cell, "FOLD_PAE", work / "esm_orientation_pae.npz")
    monkeypatch.setattr(cell, "VENV_PYTHON", pathlib.Path(sys.executable))
    monkeypatch.setattr(cell, "LAST_RESIDUE", PLATFORM)
    monkeypatch.setattr(cell, "BOOTSTRAPS", 60)
    (work / "7OW5.cif").write_text(writer["write_cif"](crystal_rows(), with_extras=True))
    stubs = tmp_path / "stubs"
    (stubs / "esm" / "models" / "esmfold2").mkdir(parents=True)
    (stubs / "torch.py").write_text(textwrap.dedent(FAKE_TORCH))
    for pkg in (stubs / "esm", stubs / "esm" / "models"):
        (pkg / "__init__.py").write_text("")
    (stubs / "esm" / "models" / "esmfold2" / "__init__.py").write_text(FAKE_ESM)
    monkeypatch.setenv("PYTHONPATH", str(stubs))
    monkeypatch.setenv("FAKE_KAGGLE", str(KAGGLE))
    monkeypatch.setenv("FAKE_CRYSTAL", str(work / "7OW5.cif"))
    monkeypatch.delenv("FAKE_MODE", raising=False)
    return cell


def summary_of(cell: Any) -> dict[str, Any]:
    summary: dict[str, Any] = json.loads(cell.SUMMARY.read_text())
    return summary


# ------------------------------------------------------------------ the maths


def test_kabsch_recovers_a_rigid_motion() -> None:
    cell = load("cell11_esmfold2_orientation")
    rng = np.random.default_rng(3)
    points = rng.normal(size=(3, 3))
    angle = 0.9
    turn = np.array(
        [[np.cos(angle), -np.sin(angle), 0], [np.sin(angle), np.cos(angle), 0], [0, 0, 1]]
    )
    moved = points @ turn.T + np.array([1.0, -2.0, 3.0])
    rotation, shift = cell.kabsch(points, moved)
    assert np.allclose(points @ rotation.T + shift, moved)
    assert np.linalg.det(rotation) == pytest.approx(1.0)


def test_kabsch_never_returns_a_mirror_image() -> None:
    cell = load("cell11_esmfold2_orientation")
    points = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]])
    rotation, _shift = cell.kabsch(points, points * np.array([1, 1, -1]))
    assert np.linalg.det(rotation) == pytest.approx(1.0)


def test_aligned_error_is_zero_for_a_rigid_copy_and_asymmetric_otherwise() -> None:
    cell = load("cell11_esmfold2_orientation")
    rng = np.random.default_rng(4)
    true = rng.normal(size=(12, 3, 3)) * 4
    assert np.abs(cell.aligned_error(true + 7.0, true)).max() < 1e-9
    error = cell.aligned_error(twist(true, [0]), true)
    assert np.allclose(np.diag(error), 0.0, atol=1e-9)
    assert not np.allclose(error, error.T)
    assert error[0, 8] > 1.0  # aligned on the turned residue, the rest look wrong
    assert error[8, 0] < 1e-9  # aligned on a good residue, the turned one sits right


def test_ranks_average_ties_and_spearman_is_one_for_a_monotonic_pair() -> None:
    cell = load("cell11_esmfold2_orientation")
    assert list(cell.ranks(np.array([5.0, 1.0, 1.0, 9.0]))) == [3.0, 1.5, 1.5, 4.0]
    values = np.arange(20.0)
    assert cell.spearman(values, values**3) == pytest.approx(1.0)
    assert cell.spearman(values, -values) == pytest.approx(-1.0)
    assert cell.spearman(values, np.ones(20)) == 0.0


@pytest.mark.parametrize(
    ("diff", "low", "high", "call"),
    [
        (0.20, 0.10, 0.30, "rows"),
        (0.20, -0.01, 0.30, "unresolved"),
        (0.04, 0.01, 0.07, "unresolved"),
        (-0.20, -0.30, -0.10, "columns"),
        (-0.20, -0.30, 0.01, "unresolved"),
        (0.0, -0.1, 0.1, "unresolved"),
    ],
)
def test_orientation_call_follows_the_stated_rule(
    diff: float, low: float, high: float, call: str
) -> None:
    assert load("cell11_esmfold2_orientation").orientation_call(diff, low, high) == call


def test_overall_call_needs_every_seed_to_agree() -> None:
    cell = load("cell11_esmfold2_orientation")
    assert cell.overall_call(["rows", "rows", "rows"]) == "rows"
    assert cell.overall_call(["rows", "unresolved", "rows"]) == "unresolved"
    assert cell.overall_call(["rows", "columns"]) == "unresolved"
    assert cell.overall_call([]) == "unresolved"


def test_orientation_stats_tell_a_matrix_from_its_transpose() -> None:
    cell = load("cell11_esmfold2_orientation")
    rng = np.random.default_rng(5)
    true = rng.normal(size=(40, 3, 3)) * 5
    error = cell.aligned_error(twist(true, range(0, 40, 3)), true)
    rows = cell.orientation_stats(error, error, bootstraps=80)
    cols = cell.orientation_stats(error.T, error, bootstraps=80)
    assert rows["call"] == "rows"
    assert cols["call"] == "columns"
    assert rows["rho_rows_aligned"] == pytest.approx(1.0)
    assert rows["mean_abs_gap_pae"] == pytest.approx(0.0)
    assert rows["interval"][0] <= rows["difference"] <= rows["interval"][1] + 1e-9


def test_a_symmetric_matrix_cannot_decide() -> None:
    cell = load("cell11_esmfold2_orientation")
    rng = np.random.default_rng(6)
    true = rng.normal(size=(30, 3, 3)) * 5
    error = cell.aligned_error(true + rng.normal(size=true.shape), true)
    symmetric = (error + error.T) / 2
    assert cell.orientation_stats(symmetric, error, bootstraps=60)["call"] == "unresolved"


def test_ipsae_matches_a_value_worked_by_hand() -> None:
    cell = load("cell11_esmfold2_orientation")
    chains = np.array([0, 0, 1, 1])
    pae = np.full((4, 4), 20.0)
    pae[0, 2] = 2.0
    pae[0, 3] = 4.0
    score, below = cell.ipsae_directional(pae, chains, 0, 1)
    d0 = max(1.0, 1.24 * (26 - 15) ** (1 / 3) - 1.8)
    assert score == pytest.approx(np.mean([1 / (1 + (2 / d0) ** 2), 1 / (1 + (4 / d0) ** 2)]))
    assert below == 2
    assert cell.ipsae_directional(pae, chains, 1, 0) == (0.0, 0)


# ----------------------------------------------------------------- structures


def test_parse_residues_reads_only_atoms_of_the_first_model() -> None:
    cell = load("cell11_esmfold2_orientation")
    text = writer["write_cif"](crystal_rows(), with_extras=True)
    residues = cell.parse_residues(text)
    assert len(residues) == PLATFORM + len(PEPTIDE)  # the second model is ignored
    assert residues[0]["atoms"].keys() == {"N", "CA", "C"}
    assert all(r["name"] != "ZN" for r in residues)
    assert cell.one_letter(residues[PLATFORM : PLATFORM + 10]) == PEPTIDE


def test_parse_residues_keeps_one_alternate_location() -> None:
    cell = load("cell11_esmfold2_orientation")
    text = "\n".join(
        [
            "loop_",
            "_atom_site.group_PDB",
            "_atom_site.label_atom_id",
            "_atom_site.label_alt_id",
            "_atom_site.label_comp_id",
            "_atom_site.auth_asym_id",
            "_atom_site.auth_seq_id",
            "_atom_site.Cartn_x",
            "_atom_site.Cartn_y",
            "_atom_site.Cartn_z",
            "ATOM CA A GLY A 1 1.0 0.0 0.0",
            "ATOM CA B GLY A 1 9.0 0.0 0.0",
            "#",
        ]
    )
    (residue,) = cell.parse_residues(text)
    assert residue["atoms"]["CA"][0] == 1.0


def test_build_construct_accepts_the_crystal_and_reports_gaps() -> None:
    cell = load("cell11_esmfold2_orientation")
    cell.LAST_RESIDUE = PLATFORM
    heavy, peptide, gaps = cell.build_construct(
        cell.parse_residues(writer["write_cif"](crystal_rows()))
    )
    assert (len(heavy), len(peptide), gaps) == (PLATFORM, 10, [])
    _h, _p, gaps = cell.build_construct(
        cell.parse_residues(writer["write_cif"](crystal_rows(gap=(5,))))
    )
    assert gaps == [5]


@pytest.mark.parametrize(
    ("edit", "message"),
    [
        ("no_peptide", "not both found"),
        ("wrong_peptide", "expected VVVGAGGVGK"),
        ("many_gaps", "not observed"),
    ],
)
def test_build_construct_refuses_a_crystal_that_is_not_what_it_says(
    edit: str, message: str
) -> None:
    cell = load("cell11_esmfold2_orientation")
    cell.LAST_RESIDUE = PLATFORM
    rows = crystal_rows(gap=(2, 3, 4, 5) if edit == "many_gaps" else ())
    if edit == "no_peptide":
        rows = [r for r in rows if r[0] == "A"]
    if edit == "wrong_peptide":
        rows = [r if r[0] == "A" else (r[0], r[1], "L", r[3]) for r in rows]
    with pytest.raises(cell.StructureError, match=message):
        cell.build_construct(cell.parse_residues(writer["write_cif"](rows)))


def test_build_construct_refuses_a_residue_without_backbone_atoms() -> None:
    cell = load("cell11_esmfold2_orientation")
    cell.LAST_RESIDUE = PLATFORM
    text = writer["write_cif"](crystal_rows())
    lines = [ln for ln in text.splitlines() if not (" C A A 3 " in ln or " C A A 3 ?" in ln)]
    without_c = "\n".join(ln for ln in lines if not ln.startswith("ATOM") or " CA A A 3 " not in ln)
    residues = cell.parse_residues(without_c)
    residues[2]["atoms"].pop("C")
    with pytest.raises(cell.StructureError, match="lacks backbone atoms"):
        cell.build_construct(residues)


def test_platform_rmsds_are_zero_for_the_crystal_itself() -> None:
    cell = load("cell11_esmfold2_orientation")
    frames = cell.backbone(cell.parse_residues(writer["write_cif"](crystal_rows())))
    result = cell.platform_rmsds(frames, frames, PLATFORM)
    assert result["platform_ca_rmsd"] == pytest.approx(0.0, abs=1e-9)
    assert result["peptide_ca_rmsd"] == pytest.approx(0.0, abs=1e-9)


# -------------------------------------------------------------------- the cell


def test_fetch_crystal_downloads_once_and_reports_a_failure(
    cell11: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    assert "ATOM" in cell11.fetch_crystal()
    cell11.CRYSTAL.unlink()

    class Reply:
        def __enter__(self) -> "Reply":
            return self

        def __exit__(self, *_a: object) -> None:
            return None

        def read(self) -> bytes:
            return b"ATOM downloaded"

    monkeypatch.setattr(cell11.urllib.request, "urlopen", lambda *_a, **_k: Reply())
    assert cell11.fetch_crystal() == "ATOM downloaded"

    def refuse(*_a: object, **_k: object) -> None:
        reason = "blocked"
        raise urllib.error.URLError(reason)

    cell11.CRYSTAL.unlink()
    monkeypatch.setattr(cell11.urllib.request, "urlopen", refuse)
    assert cell11.fetch_crystal() is None
    assert "Could not download" in capsys.readouterr().out


def test_cell11_calls_rows_when_the_pae_is_the_true_aligned_error(
    cell11: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    assert cell11.main() == 0
    out = capsys.readouterr().out
    assert "Overall: rows." in out
    summary = summary_of(cell11)
    assert summary["seeds"] == [101, 102, 103]
    assert summary["construct"] == "14 platform residues + 10 peptide residues"
    assert all(f["orientation"]["call"] == "rows" for f in summary["folds"])
    assert len(np.load(cell11.ARRAYS).files) == 6


def test_cell11_calls_columns_when_the_pae_is_transposed(
    cell11: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "columns")
    assert cell11.main() == 0
    out = capsys.readouterr().out
    assert "Overall: columns." in out
    assert "source reading is wrong" in out


def test_cell11_does_not_decide_on_noise(
    cell11: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "flat")
    assert cell11.main() == 0
    assert "Overall: unresolved." in capsys.readouterr().out


def test_cell11_carries_on_when_one_seed_fails(
    cell11: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "fail_102")
    assert cell11.main() == 0
    out = capsys.readouterr().out
    assert "seed 102: fold failed: RuntimeError: boom" in out
    assert summary_of(cell11)["seeds"] == [101, 103]


def stops_on_mismatch(
    cell11: Any,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    fake_mode: str,
) -> None:
    monkeypatch.setenv("FAKE_MODE", fake_mode)
    assert cell11.main() == cell11.MISMATCH
    assert "Prediction not comparable" in capsys.readouterr().out


def test_cell11_stops_when_the_prediction_is_missing_a_residue(
    cell11: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    stops_on_mismatch(cell11, monkeypatch, capsys, "short")


def test_cell11_stops_when_the_prediction_has_another_sequence(
    cell11: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    stops_on_mismatch(cell11, monkeypatch, capsys, "wrong_sequence")


def test_cell11_stops_when_the_model_does_not_load(
    cell11: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "load_fails")
    assert cell11.main() == cell11.RUN_FAILED
    assert "The model did not load" in capsys.readouterr().out


def test_cell11_stops_without_the_environment(
    cell11: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
) -> None:
    monkeypatch.setattr(cell11, "VENV_PYTHON", tmp_path / "missing" / "python")
    assert cell11.main() == cell11.NO_ENVIRONMENT


def test_cell11_stops_without_a_crystal(cell11: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    cell11.CRYSTAL.unlink()
    monkeypatch.setattr(cell11, "fetch_crystal", lambda: None)
    assert cell11.main() == cell11.NO_CRYSTAL


def test_cell11_stops_on_a_crystal_that_is_not_usable(
    cell11: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    cell11.CRYSTAL.write_text(writer["write_cif"](crystal_rows(gap=(2, 3, 4, 5))))
    assert cell11.main() == cell11.MISMATCH
    assert "Crystal not usable" in capsys.readouterr().out


def test_cell11_reports_a_timeout_and_a_silent_child(
    cell11: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def too_slow(*_a: object, **_k: object) -> None:
        command = "x"
        raise subprocess.TimeoutExpired(command, 1)

    monkeypatch.setattr(cell11.subprocess, "run", too_slow)
    assert cell11.main() == cell11.RUN_FAILED
    assert "went past" in capsys.readouterr().out
    monkeypatch.setattr(cell11.subprocess, "run", lambda *_a, **_k: None)
    assert cell11.main() == cell11.RUN_FAILED
    assert "wrote no summary" in capsys.readouterr().out


def test_cell11_reports_no_gpu(
    cell11: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def no_gpu(*_a: object, **_k: object) -> None:
        cell11.FOLD_SUMMARY.write_text(json.dumps({"cuda": False}))

    monkeypatch.setattr(cell11.subprocess, "run", no_gpu)
    assert cell11.main() == cell11.NO_GPU
    assert "No GPU" in capsys.readouterr().out


def test_cell11_stops_when_no_fold_finished(
    cell11: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def all_fail(*_a: object, **_k: object) -> None:
        cell11.FOLD_SUMMARY.write_text(json.dumps({"cuda": True, "folds": {}}))

    monkeypatch.setattr(cell11.subprocess, "run", all_fail)
    assert cell11.main() == cell11.RUN_FAILED
    assert "No fold could be compared" in capsys.readouterr().out

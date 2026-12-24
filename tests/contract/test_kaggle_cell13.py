"""Cell 13: the beta-2 microglobulin comparison, with the model replaced.

The child process runs for real against small stand-ins for `torch` and `esm`.
The stand-in model returns the crystal with some residue frames turned and a PAE
equal to the true aligned error (or its transpose, or noise), and can run out of
memory above a size. What the real model does is shown only by running cell 13
on Kaggle.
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
PLATFORM_LAST = 12
CHAIN_LENGTHS = {"A": 20, "B": 6, "C": 10, "D": 7, "E": 8}
SEQUENCES = {
    "A": "GSHSMRYFYTAMSLGSHSMR",
    "B": "MIQRTP",
    "C": "VVVGADGVGK",
    "D": "GSHSMRY",
    "E": "FYTAMSLG"[:8],
}


def load(name: str) -> Any:
    spec = importlib.util.spec_from_file_location(name, KAGGLE / f"{name}.py")
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


CIF_WRITER = '''
NAMES = {"V": "VAL", "G": "GLY", "K": "LYS", "A": "ALA", "L": "LEU", "S": "SER",
         "H": "HIS", "M": "MET", "R": "ARG", "Y": "TYR", "F": "PHE", "T": "THR",
         "I": "ILE", "Q": "GLN", "P": "PRO", "D": "ASP"}

def write_cif(rows):
    """rows: list of (chain, number, one_letter, [N, CA, C] xyz)."""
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
                f"ATOM {count} {atom} . {NAMES[letter]} {chain} {chain} {number} ? "
                f"{p[0]:.3f} {p[1]:.3f} {p[2]:.3f} 1"
            )
    lines.append("#")
    return "\\n".join(lines) + "\\n"
'''

writer: dict[str, Any] = {}
exec(CIF_WRITER, writer)  # noqa: S102


def crystal_rows(skip: tuple[tuple[str, int], ...] = (), peptide: str | None = None) -> list[Any]:
    rng = np.random.default_rng(0)
    rows = []
    position = np.zeros(3)
    for chain, length in CHAIN_LENGTHS.items():
        sequence = peptide if (chain == "C" and peptide) else SEQUENCES[chain]
        for number in range(1, length + 1):
            position = position + rng.normal(size=3) * 1.5 + np.array([3.0, 0.0, 0.0])
            if (chain, number) in skip:
                continue
            xyz = position + rng.normal(size=(3, 3)) * 0.8
            rows.append((chain, number, sequence[number - 1], xyz))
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
    @staticmethod
    def empty_cache(): pass
    @staticmethod
    def reset_peak_memory_stats(): pass
    @staticmethod
    def max_memory_allocated(): return 3 * 2**30
def use_deterministic_algorithms(flag, warn_only=False): pass
"""

FAKE_ESM = (
    CIF_WRITER
    + """
import os
import sys
import numpy as np

sys.path.insert(0, os.environ["FAKE_KAGGLE"])
import cell13_esmfold2_beta2m as cell


class T:
    def __init__(self, a):
        self.a = np.asarray(a, dtype=float)
    def float(self): return self
    def numpy(self): return self.a
    def tolist(self): return self.a.tolist()


class _Complex:
    def __init__(self, text): self.text = text
    def to_mmcif(self): return self.text


class _Result:
    def __init__(self, pae, text, n_chains):
        self.pae, self.ptm, self.iptm, self.complex = T(pae), 0.9, 0.5, _Complex(text)
        self.pair_chains_iptm = T(np.full((n_chains, n_chains), 0.5))


class EsmFold2Model:
    @classmethod
    def from_pretrained(cls, model_id, device):
        if os.environ.get("FAKE_MODE") == "load_fails":
            raise RuntimeError("no weights")
        return cls()
    def eval(self): return self


class ProteinInput:
    def __init__(self, id, sequence): self.id, self.sequence = id, sequence


class StructurePredictionInput:
    def __init__(self, sequences): self.sequences = sequences


class ESMFold2InputBuilder:
    def fold(self, model, spi, **kw):
        mode = os.environ.get("FAKE_MODE")
        total = sum(len(s.sequence) for s in spi.sequences)
        if mode == "fail_r5" and len(spi.sequences) == 3:
            raise ValueError("bad input")
        residues = cell.parse_residues(open(os.environ["FAKE_CRYSTAL"]).read())
        has_b2m = any(e.id == "B" for e in spi.sequences)
        shift_peptide = not has_b2m and (
            mode == "b2m_helps" or (mode == "mixed" and kw["seed"] != 102)
        )
        rows = []
        for entry in spi.sequences:
            chain = [r for r in residues if r["chain"] == entry.id][: len(entry.sequence)]
            for i, r in enumerate(chain):
                xyz = np.array([r["atoms"][a] for a in ("N", "CA", "C")])
                if i % 3 == 0:
                    turn = np.array([[0.8, -0.6, 0], [0.6, 0.8, 0], [0, 0, 1]])
                    xyz = np.array([xyz[1] + turn @ (xyz[0] - xyz[1]), xyz[1],
                                    xyz[1] + turn @ (xyz[2] - xyz[1])])
                if shift_peptide and entry.id == "C":
                    xyz = xyz + np.array([2.0, 0.0, 0.0])
                rows.append((entry.id, r["number"], cell.one_letter([r]), xyz))
        true = cell.backbone([r for e in spi.sequences for r in
                              [x for x in residues if x["chain"] == e.id][: len(e.sequence)]])
        error = cell.aligned_error(np.array([row[3] for row in rows]), true)
        rng = np.random.default_rng(1)
        pae = error + rng.normal(size=error.shape) * 0.05
        if mode == "short":
            rows = rows[:-1]
        return _Result(pae, write_cif(rows), len(spi.sequences))
"""
)


@pytest.fixture
def cell13(monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path) -> Any:
    cell = load("cell13_esmfold2_beta2m")
    work = tmp_path / "work"
    work.mkdir()
    for name, filename in {
        "WORK": "",
        "SCRIPT": "construct_run.py",
        "CRYSTAL": "7OW6.cif",
        "RUNGS_FILE": "esm_construct_rungs.json",
        "SUMMARY": "esm_construct.json",
        "ARRAYS": "esm_construct_arrays.npz",
        "FOLD_SUMMARY": "esm_construct_fold.json",
        "FOLD_PAE": "esm_construct_pae.npz",
    }.items():
        monkeypatch.setattr(cell, name, work / filename if filename else work)
    monkeypatch.setattr(cell, "VENV_PYTHON", pathlib.Path(sys.executable))
    monkeypatch.setattr(cell, "PLATFORM_LAST", PLATFORM_LAST)
    (work / "7OW6.cif").write_text(writer["write_cif"](crystal_rows()))
    stubs = tmp_path / "stubs"
    (stubs / "esm" / "models" / "esmfold2").mkdir(parents=True)
    (stubs / "torch.py").write_text(textwrap.dedent(FAKE_TORCH))
    for pkg in (stubs / "esm", stubs / "esm" / "models"):
        (pkg / "__init__.py").write_text("")
    (stubs / "esm" / "models" / "esmfold2" / "__init__.py").write_text(FAKE_ESM)
    monkeypatch.setenv("PYTHONPATH", str(stubs))
    monkeypatch.setenv("FAKE_KAGGLE", str(KAGGLE))
    monkeypatch.setenv("FAKE_CRYSTAL", str(work / "7OW6.cif"))
    monkeypatch.delenv("FAKE_MODE", raising=False)
    monkeypatch.delenv("FAKE_MAX_RESIDUES", raising=False)
    return cell


def summary_of(cell: Any) -> dict[str, Any]:
    summary: dict[str, Any] = json.loads(cell.SUMMARY.read_text())
    return summary


def residues_of(cell: Any, rows: list[Any]) -> list[dict[str, Any]]:
    return list(cell.parse_residues(writer["write_cif"](rows)))


def test_fitted_deviations_give_one_distance_per_residue() -> None:
    cell = load("cell13_esmfold2_beta2m")
    rng = np.random.default_rng(2)
    true = rng.normal(size=(12, 3)) * 5
    fit = np.arange(12) < 8
    rest = ~fit
    moved = true.copy()
    moved[9] += np.array([3.0, 0.0, 0.0])
    deviations = cell.fitted_deviations(moved, true, fit, rest)
    assert deviations.shape == (4,)
    assert list(np.round(deviations, 6)) == [0.0, 3.0, 0.0, 0.0]
    assert cell.fitted_rmsd(moved, true, fit, rest) == pytest.approx(1.5)


# ------------------------------------------------------------------ the rule


def row(name: str, seed: int, peptide: float, status: str = "ok") -> dict[str, Any]:
    return {"name": name, "seed": seed, "status": status, "peptide_ca_rmsd": peptide}


@pytest.mark.parametrize(
    ("r1", "r5", "call"),
    [
        ([2.0, 2.1, 1.9], [0.3, 0.4, 0.3], "matters"),
        ([0.5, 0.6, 0.4], [0.4, 0.5, 0.4], "does not matter"),
        ([2.0, 0.5, 1.9], [0.3, 0.4, 0.3], "unresolved"),
        ([0.9, 0.9, 0.9], [0.4, 0.4, 0.4], "matters"),
    ],
)
def test_beta2m_call_follows_the_stated_rule(r1: list[float], r5: list[float], call: str) -> None:
    cell = load("cell13_esmfold2_beta2m")
    rows = [row("R1", s, v) for s, v in zip(cell.SEEDS, r1, strict=True)]
    rows += [row("R5", s, v) for s, v in zip(cell.SEEDS, r5, strict=True)]
    assert cell.beta2m_call(rows)[0] == call


def test_beta2m_call_needs_every_seed_paired() -> None:
    cell = load("cell13_esmfold2_beta2m")
    rows = [row("R1", 101, 2.0), row("R5", 101, 0.3), row("R1", 102, 2.0)]
    call, gains = cell.beta2m_call(rows)
    assert call == "unresolved"
    assert gains == [pytest.approx(1.7)]


# -------------------------------------------------------------- the constructs


def test_build_rungs_makes_the_two_constructs(cell13: Any) -> None:
    rungs = cell13.build_rungs(list(cell13.parse_residues(writer["write_cif"](crystal_rows()))))
    assert [r["name"] for r in rungs] == ["R1", "R5"]
    assert [c["id"] for c in rungs[1]["chain_data"]] == ["A", "B", "C"]
    assert sum(len(c["residues"]) for c in rungs[1]["chain_data"]) == 12 + 6 + 10


def test_build_rungs_refuses_a_wrong_peptide_and_a_missing_chain(cell13: Any) -> None:
    with pytest.raises(cell13.StructureError, match="expected VVVGADGVGK"):
        cell13.build_rungs(
            list(cell13.parse_residues(writer["write_cif"](crystal_rows(peptide="VVVGAGGVGK"))))
        )
    without_b = [r for r in crystal_rows() if r[0] != "B"]
    with pytest.raises(cell13.StructureError, match="chain 'B' not found"):
        cell13.build_rungs(list(cell13.parse_residues(writer["write_cif"](without_b))))


# -------------------------------------------------------------------- the cell


def test_fetch_crystal_reads_downloads_and_reports_a_failure(
    cell13: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    assert "ATOM" in cell13.fetch_crystal()
    cell13.CRYSTAL.unlink()

    class Reply:
        def __enter__(self) -> "Reply":
            return self

        def __exit__(self, *_a: object) -> None:
            return None

        def read(self) -> bytes:
            return b"ATOM downloaded"

    monkeypatch.setattr(cell13.urllib.request, "urlopen", lambda *_a, **_k: Reply())
    assert cell13.fetch_crystal() == "ATOM downloaded"

    def refuse(*_a: object, **_k: object) -> None:
        reason = "blocked"
        raise urllib.error.URLError(reason)

    cell13.CRYSTAL.unlink()
    monkeypatch.setattr(cell13.urllib.request, "urlopen", refuse)
    assert cell13.fetch_crystal() is None
    assert "Could not download" in capsys.readouterr().out


def test_cell13_folds_both_constructs_for_every_seed(
    cell13: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "b2m_helps")
    assert cell13.main() == 0
    out = capsys.readouterr().out
    assert "Overall: matters." in out
    summary = summary_of(cell13)
    assert [(f["name"], f["seed"]) for f in summary["folds"]] == [
        (n, s) for s in (101, 102, 103) for n in ("R1", "R5")
    ]
    assert all(f["status"] == "ok" for f in summary["folds"])
    assert all(len(f["peptide_deviation"]) == 10 for f in summary["folds"])
    assert "peptide CA deviation per residue, first to last (A):" in out
    assert summary["gains"] == [pytest.approx(2.0, abs=0.05)] * 3
    assert len(np.load(cell13.ARRAYS).files) == 6


def test_cell13_does_not_call_a_difference_when_there_is_none(cell13: Any) -> None:
    assert cell13.main() == 0
    assert summary_of(cell13)["beta2m"] == "does not matter"


def test_cell13_leaves_a_mixed_result_unresolved(
    cell13: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("FAKE_MODE", "mixed")
    assert cell13.main() == 0
    assert summary_of(cell13)["beta2m"] == "unresolved"


def test_cell13_goes_on_after_a_failed_fold(
    cell13: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "fail_r5")
    assert cell13.main() == 0
    out = capsys.readouterr().out
    assert "failed: ValueError: bad input" in out
    assert summary_of(cell13)["beta2m"] == "unresolved"


def test_cell13_stops_when_a_prediction_does_not_match(
    cell13: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "short")
    assert cell13.main() == cell13.MISMATCH
    assert "Prediction not comparable" in capsys.readouterr().out


def test_cell13_stops_when_the_model_does_not_load(
    cell13: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "load_fails")
    assert cell13.main() == cell13.RUN_FAILED
    assert "The model did not load" in capsys.readouterr().out


def test_cell13_stops_without_the_environment_or_the_crystal(
    cell13: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
) -> None:
    monkeypatch.setattr(cell13, "fetch_crystal", lambda: None)
    assert cell13.main() == cell13.NO_CRYSTAL
    monkeypatch.setattr(cell13, "VENV_PYTHON", tmp_path / "missing" / "python")
    assert cell13.main() == cell13.NO_ENVIRONMENT


def test_cell13_stops_on_a_crystal_that_is_not_usable(
    cell13: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    cell13.CRYSTAL.write_text(writer["write_cif"](crystal_rows(peptide="VVVGAGGVGK")))
    assert cell13.main() == cell13.MISMATCH
    assert "Crystal not usable" in capsys.readouterr().out


def test_cell13_reports_a_timeout_a_silent_child_and_no_gpu(
    cell13: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def too_slow(*_a: object, **_k: object) -> None:
        command = "x"
        raise subprocess.TimeoutExpired(command, 1)

    monkeypatch.setattr(cell13.subprocess, "run", too_slow)
    assert cell13.main() == cell13.RUN_FAILED
    assert "went past" in capsys.readouterr().out
    monkeypatch.setattr(cell13.subprocess, "run", lambda *_a, **_k: None)
    assert cell13.main() == cell13.RUN_FAILED
    assert "wrote no summary" in capsys.readouterr().out

    def no_gpu(*_a: object, **_k: object) -> None:
        cell13.FOLD_SUMMARY.write_text(json.dumps({"cuda": False}))

    monkeypatch.setattr(cell13.subprocess, "run", no_gpu)
    assert cell13.main() == cell13.NO_GPU


def test_cell13_stops_when_no_fold_finished(
    cell13: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def none_done(*_a: object, **_k: object) -> None:
        cell13.FOLD_SUMMARY.write_text(json.dumps({"cuda": True, "rungs": {}}))

    monkeypatch.setattr(cell13.subprocess, "run", none_done)
    assert cell13.main() == cell13.RUN_FAILED
    assert "No fold finished" in capsys.readouterr().out

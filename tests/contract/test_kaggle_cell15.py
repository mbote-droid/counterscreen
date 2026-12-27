"""Cell 15: the comparison with free pMHC crystals, with the model replaced.

The child process runs for real against small stand-ins for `torch` and `esm`.
The stand-in model returns the peptide and platform of one crystal copy, moved
rigidly and with peptide residues 5 to 7 displaced in a chosen number of folds.
What the real model does is shown only by running cell 15 on Kaggle.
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
HEAVY = ["A", "D", "G", "J"]
PEPTIDE = ["C", "F", "I", "L"]
BETA = ["B", "E", "H", "K"]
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


def free_rows(
    peptide: str,
    copies: int = 4,
    spread: float = 0.0,
    heavy_offset: int = 0,
    long_heavy: bool = True,
) -> list[Any]:
    """Free pMHC copies: heavy chain, beta-2 microglobulin and peptide per copy.

    Copy 3 has peptide residues 5 to 7 moved by `spread` A. Each copy is turned and
    shifted as a rigid body.
    """
    rng = np.random.default_rng(5)
    heavy = rng.normal(size=(20, 3)) * 3 + np.arange(20)[:, None] * np.array([3.0, 0.0, 0.0])
    pep = heavy[5:15] + np.array([0.0, 4.0, 0.0])
    rows: list[Any] = []
    for k in range(copies):
        angle = np.radians(40.0 * k)
        rot = np.array(
            [[np.cos(angle), -np.sin(angle), 0], [np.sin(angle), np.cos(angle), 0], [0, 0, 1]]
        )
        shift = np.array([300.0 * k, 0.0, 0.0])
        pk = pep.copy()
        if k == 3:
            pk[4:7] += np.array([spread, 0.0, 0.0])

        def triplet(p: Any, rot: Any = rot, shift: Any = shift) -> Any:
            ca = rot @ p + shift
            return np.array([ca + np.array([-1.0, 0.3, 0.2]), ca, ca + np.array([1.0, 0.3, -0.2])])

        count = 20 if long_heavy else 5
        rows.extend(
            (HEAVY[k], n + heavy_offset, SEQUENCES["A"][n - 1], triplet(heavy[n - 1]))
            for n in range(1, count + 1)
        )
        rows.extend(
            (BETA[k], n, SEQUENCES["B"][n - 1], triplet(heavy[n - 1] + 50.0)) for n in range(1, 7)
        )
        rows.extend((PEPTIDE[k], n, peptide[n - 1], triplet(pk[n - 1])) for n in range(1, 11))
    return rows


FAKE_ESM = (
    CIF_WRITER
    + """
import os
import sys
import numpy as np

sys.path.insert(0, os.environ["FAKE_KAGGLE"])
import cell15_esmfold2_free_pmhc as cell


class T:
    def __init__(self, a):
        self.a = np.asarray(a, dtype=float)
    def float(self): return self
    def numpy(self): return self.a


class _Complex:
    def __init__(self, text): self.text = text
    def to_mmcif(self): return self.text


class _Result:
    def __init__(self, text):
        self.pae, self.ptm, self.iptm, self.complex = T([[0.0]]), 0.9, 0.5, _Complex(text)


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


HEAVY = ["A", "D", "G", "J"]
PEPTIDE = ["C", "F", "I", "L"]


class ESMFold2InputBuilder:
    def fold(self, model, spi, **kw):
        mode = os.environ.get("FAKE_MODE")
        seed = kw["seed"]
        peptide = spi.sequences[-1].sequence
        is_target = peptide[5] == "D"
        if mode == "fail_decoy_103" and seed == 103 and not is_target:
            raise ValueError("bad input")
        index = (seed - 101) * 2 + (0 if is_target else 1)
        displaced = index < int(os.environ.get("FAKE_DISPLACED", "0"))
        k = int(os.environ.get("FAKE_COPY", "0"))
        path = os.environ["FAKE_FREE_T" if is_target else "FAKE_FREE_D"]
        residues = cell.parse_residues(open(path).read())
        angle = 0.45
        c, s = np.cos(angle), np.sin(angle)
        rot = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        shift = np.array([10.0, -5.0, 3.0])
        rows = []
        for entry in spi.sequences:
            chain_id = HEAVY[k] if entry.id == "A" else PEPTIDE[k]
            chain = [r for r in residues if r["chain"] == chain_id][: len(entry.sequence)]
            for i, r in enumerate(chain):
                xyz = np.array([r["atoms"][a] for a in ("N", "CA", "C")])
                if displaced and entry.id == "C" and 4 <= i <= 6:
                    xyz = xyz + np.array([3.0, 0.0, 0.0])
                rows.append((entry.id, i + 1, cell.one_letter([r]), xyz @ rot.T + shift))
        if mode == "short":
            rows = rows[:-1]
        return _Result(write_cif(rows))
"""
)


@pytest.fixture
def cell15(monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path) -> Any:
    cell = load("cell15_esmfold2_free_pmhc")
    work = tmp_path / "work"
    work.mkdir()
    for name, filename in {
        "WORK": "",
        "SCRIPT": "free_run.py",
        "RUNGS_FILE": "esm_free_rungs.json",
        "SUMMARY": "esm_free.json",
        "FOLD_SUMMARY": "esm_free_fold.json",
    }.items():
        monkeypatch.setattr(cell, name, work / filename if filename else work)
    monkeypatch.setattr(cell, "VENV_PYTHON", pathlib.Path(sys.executable))
    monkeypatch.setattr(cell, "PLATFORM_LAST", PLATFORM_LAST)
    monkeypatch.setattr(cell, "MIN_HEAVY", 15)
    write = writer["write_cif"]
    (work / "7OW6.cif").write_text(write(crystal_rows()))
    (work / "7OW5.cif").write_text(write(crystal_rows(peptide="VVVGAGGVGK")))
    (work / "7OW4.cif").write_text(write(free_rows("VVVGADGVGK")))
    (work / "7OW3.cif").write_text(write(free_rows("VVVGAGGVGK")))
    stubs = tmp_path / "stubs"
    (stubs / "esm" / "models" / "esmfold2").mkdir(parents=True)
    (stubs / "torch.py").write_text(textwrap.dedent(FAKE_TORCH))
    for pkg in (stubs / "esm", stubs / "esm" / "models"):
        (pkg / "__init__.py").write_text("")
    (stubs / "esm" / "models" / "esmfold2" / "__init__.py").write_text(FAKE_ESM)
    monkeypatch.setenv("PYTHONPATH", str(stubs))
    monkeypatch.setenv("FAKE_KAGGLE", str(KAGGLE))
    monkeypatch.setenv("FAKE_FREE_T", str(work / "7OW4.cif"))
    monkeypatch.setenv("FAKE_FREE_D", str(work / "7OW3.cif"))
    for var in ("FAKE_MODE", "FAKE_DISPLACED", "FAKE_COPY"):
        monkeypatch.delenv(var, raising=False)
    return cell


def summary_of(cell: Any) -> dict[str, Any]:
    return dict(json.loads(cell.SUMMARY.read_text()))


def free_residues(cell: Any, **kw: Any) -> list[dict[str, Any]]:
    peptide = kw.pop("peptide", "VVVGADGVGK")
    return list(cell.parse_residues(writer["write_cif"](free_rows(peptide, **kw))))


# --------------------------------------------------------------- the free copies


def test_find_copies_pairs_each_peptide_with_its_own_heavy_chain(cell15: Any) -> None:
    copies, notes = cell15.find_copies(free_residues(cell15), "T")
    assert [(c["heavy_chain"], c["peptide_chain"]) for c in copies] == list(
        zip(HEAVY, PEPTIDE, strict=True)
    )
    assert notes == []
    assert len(copies[0]["heavy"]) == PLATFORM_LAST
    assert copies[0]["peptide"].shape == (10, 3)


def test_find_copies_reports_missing_chains(cell15: Any) -> None:
    with pytest.raises(cell15.StructureError, match="reads VVVGAGGVGK"):
        cell15.find_copies(free_residues(cell15), "D")
    with pytest.raises(cell15.StructureError, match="residues or more"):
        cell15.find_copies(free_residues(cell15, long_heavy=False), "T")


def test_find_copies_skips_a_peptide_without_ca_and_refuses_a_shared_heavy_chain(
    cell15: Any,
) -> None:
    residues = free_residues(cell15)
    next(r for r in residues if r["chain"] == "F")["atoms"].pop("CA")
    copies, notes = cell15.find_copies(residues, "T")
    assert len(copies) == 3
    assert "peptide chain F" in notes[0]
    moved = free_residues(cell15)
    heavy_a = next(r for r in moved if r["chain"] == "A" and r["number"] == 10)["atoms"]["CA"]
    for r in moved:
        if r["chain"] == "F":
            for atom in r["atoms"]:
                r["atoms"][atom] = heavy_a + np.array([0.0, 4.0, 0.0])
    with pytest.raises(cell15.StructureError, match="claimed by peptide chains"):
        cell15.find_copies(moved, "T")


def test_find_copies_refuses_a_peptide_that_touches_no_heavy_chain(cell15: Any) -> None:
    residues = free_residues(cell15)
    for r in residues:
        if r["chain"] == "C":
            for atom in r["atoms"]:
                r["atoms"][atom] = r["atoms"][atom] + 5000.0
    with pytest.raises(cell15.StructureError, match="touches no heavy chain"):
        cell15.find_copies(residues, "T")


def construct_of(cell: Any) -> dict[str, Any]:
    text = writer["write_cif"](crystal_rows())
    return dict(cell.build_construct(cell.parse_residues(text), "T"))


def test_copy_deviation_is_zero_for_the_same_shape_and_shows_a_displacement(cell15: Any) -> None:
    cell15.PLATFORM_LAST = PLATFORM_LAST
    copies, _ = cell15.find_copies(free_residues(cell15, spread=3.0), "T")
    construct = construct_of(cell15)
    platform = np.array([copies[0]["heavy"][n][1] for n in range(1, PLATFORM_LAST + 1)])
    same = np.vstack([platform, copies[0]["peptide"]])
    assert cell15.copy_deviation(construct, same, copies[0]).max() == pytest.approx(0.0, abs=0.01)
    moved = same.copy()
    moved[PLATFORM_LAST + 5] += np.array([3.0, 0.0, 0.0])
    deviation = cell15.copy_deviation(construct, moved, copies[0])
    assert deviation[5] > 2.0
    assert deviation[0] == pytest.approx(0.0, abs=0.5)


def test_copy_deviation_needs_shared_platform_residues(cell15: Any) -> None:
    copies, _ = cell15.find_copies(free_residues(cell15, heavy_offset=100), "T")
    construct = construct_of(cell15)
    with pytest.raises(cell15.StructureError, match="shares 0 of"):
        cell15.copy_deviation(construct, np.zeros((22, 3)), copies[0])


def test_copy_spread_follows_the_displaced_copy(cell15: Any) -> None:
    flat, _ = cell15.find_copies(free_residues(cell15), "T")
    assert cell15.copy_spread(flat, "T") == pytest.approx(0.0, abs=0.01)
    moved, _ = cell15.find_copies(free_residues(cell15, spread=3.0), "T")
    assert cell15.copy_spread(moved, "T") == pytest.approx(3.0, abs=0.2)


def test_copy_spread_needs_two_copies_with_shared_residues(cell15: Any) -> None:
    one, _ = cell15.find_copies(free_residues(cell15), "T")
    with pytest.raises(cell15.StructureError, match="usable copies"):
        cell15.copy_spread(one[:1], "T")
    other = {**one[1], "heavy": {n + 100: v for n, v in one[1]["heavy"].items()}}
    with pytest.raises(cell15.StructureError, match="share only 0 residues"):
        cell15.copy_spread([one[0], other], "T")


def test_analyse_fold_refuses_a_prediction_that_does_not_match_the_construct(cell15: Any) -> None:
    copies, _ = cell15.find_copies(free_residues(cell15), "T")
    construct = construct_of(cell15)
    short = writer["write_cif"]([r for r in crystal_rows() if r[0] == "A"])
    with pytest.raises(cell15.StructureError, match="prediction has"):
        cell15.analyse_fold(construct, short, copies)
    wrong = [
        (c, n, "V" if (c, n) == ("A", 1) else s, xyz)
        for c, n, s, xyz in crystal_rows()
        if c in ("A", "C") and (c == "C" or n <= PLATFORM_LAST)
    ]
    with pytest.raises(cell15.StructureError, match="do not follow"):
        cell15.analyse_fold(construct, writer["write_cif"](wrong), copies)


# ---------------------------------------------------------------------- the rule


def fold_row(name: str, seed: int, displaced: bool, ok: bool = True) -> dict[str, Any]:
    return {"name": name, "seed": seed, "displaced": displaced, "status": "ok" if ok else "failed"}


def rows_with(n: int) -> list[dict[str, Any]]:
    order = [(s, w) for s in (101, 102, 103, 104, 105) for w in "TD"]
    return [fold_row(w, s, i < n) for i, (s, w) in enumerate(order)]


@pytest.mark.parametrize(
    ("n", "case"),
    [(0, 1), (1, 1), (2, 1), (3, 3), (5, 3), (7, 3), (8, 2), (10, 2)],
)
def test_construct_call_follows_the_stated_thresholds(n: int, case: int) -> None:
    cell = load("cell15_esmfold2_free_pmhc")
    assert cell.construct_call(rows_with(n), 0.5)["case"] == case


def test_construct_call_is_unresolved_for_unfinished_folds_and_a_large_spread() -> None:
    cell = load("cell15_esmfold2_free_pmhc")
    rows = rows_with(0)
    rows[3]["status"] = "failed"
    unfinished = cell.construct_call(rows, 0.5)
    assert unfinished["case"] == 3
    assert "not every fold finished" in unfinished["reason"]
    wide = cell.construct_call(rows_with(0), 2.5)
    assert wide["case"] == 3
    assert "copy spread" in wide["reason"]
    assert cell.construct_call(rows_with(0), 2.0)["case"] == 1


def test_displaced_counts_split_target_decoy_and_total() -> None:
    cell = load("cell15_esmfold2_free_pmhc")
    assert cell.displaced_counts(rows_with(3)) == {"T": (2, 5), "D": (1, 5), "all": (3, 10)}


# ---------------------------------------------------------------------- the cell


def test_fetch_crystal_reads_downloads_and_reports_a_failure(
    cell15: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    assert "ATOM" in cell15.fetch_crystal("7OW4")
    (cell15.WORK / "7OW4.cif").unlink()

    class Reply:
        def __enter__(self) -> "Reply":
            return self

        def __exit__(self, *_a: object) -> None:
            return None

        def read(self) -> bytes:
            return b"ATOM downloaded"

    monkeypatch.setattr(cell15.urllib.request, "urlopen", lambda *_a, **_k: Reply())
    assert cell15.fetch_crystal("7OW4") == "ATOM downloaded"

    def refuse(*_a: object, **_k: object) -> None:
        reason = "blocked"
        raise urllib.error.URLError(reason)

    (cell15.WORK / "7OW4.cif").unlink()
    monkeypatch.setattr(cell15.urllib.request, "urlopen", refuse)
    assert cell15.fetch_crystal("7OW4") is None
    assert "Could not download" in capsys.readouterr().out


def test_cell15_finds_case_one_when_the_folds_match_the_free_crystals(
    cell15: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    assert cell15.main() == 0
    out = capsys.readouterr().out
    assert "Displaced folds: 0 of 10 (target 0 of 5, decoy 0 of 5)" in out
    assert "Overall: case 1" in out
    assert "4 copies (heavy/peptide chains A/C, D/F, G/I, J/L)" in out
    summary = summary_of(cell15)
    assert summary["call"]["case"] == 1
    assert len(summary["folds"]) == 10
    assert all(f["closest_copy"] in HEAVY and not f["displaced"] for f in summary["folds"])
    assert all(max(f["peptide_deviation"]) < 0.5 for f in summary["folds"])


def test_cell15_finds_case_two_when_every_fold_is_displaced(
    cell15: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_DISPLACED", "10")
    assert cell15.main() == 0
    assert "Overall: case 2" in capsys.readouterr().out
    folds = summary_of(cell15)["folds"]
    assert all(f["displaced"] and f["peptide_deviation"][5] > 2.0 for f in folds)


def test_cell15_applies_the_thresholds_on_counts(
    cell15: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    for displaced, case in (("2", 1), ("3", 3), ("7", 3), ("8", 2)):
        monkeypatch.setenv("FAKE_DISPLACED", displaced)
        assert cell15.main() == 0
        assert summary_of(cell15)["call"]["case"] == case


def test_cell15_is_unresolved_when_the_copies_differ_too_much(
    cell15: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    wide = free_rows("VVVGADGVGK", spread=3.0)
    (cell15.WORK / "7OW4.cif").write_text(writer["write_cif"](wide))
    assert cell15.main() == 0
    out = capsys.readouterr().out
    assert "Overall: case 3 (the copy spread" in out
    assert summary_of(cell15)["spread"] == pytest.approx(3.0, abs=0.2)


def test_cell15_uses_the_closest_copy(cell15: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    (cell15.WORK / "7OW4.cif").write_text(writer["write_cif"](free_rows("VVVGADGVGK", spread=3.0)))
    monkeypatch.setenv("FAKE_COPY", "3")
    assert cell15.main() == 0
    target = [f for f in summary_of(cell15)["folds"] if f["name"] == "T"]
    assert all(f["closest_copy"] == "J" and not f["displaced"] for f in target)
    assert target[0]["segment_max_per_copy"]["A"] > 2.0


def test_cell15_goes_on_after_a_failed_fold(
    cell15: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "fail_decoy_103")
    assert cell15.main() == 0
    assert "failed: ValueError: bad input" in capsys.readouterr().out
    assert summary_of(cell15)["call"]["case"] == 3


def test_cell15_stops_when_a_prediction_does_not_match(
    cell15: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "short")
    assert cell15.main() == cell15.MISMATCH
    assert "Prediction not comparable" in capsys.readouterr().out


def test_cell15_stops_when_the_free_crystal_numbering_does_not_fit_the_construct(
    cell15: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    shifted = free_rows("VVVGADGVGK", heavy_offset=5)
    (cell15.WORK / "7OW4.cif").write_text(writer["write_cif"](shifted))
    assert cell15.main() == cell15.MISMATCH
    assert "Prediction not comparable" in capsys.readouterr().out
    unrelated = free_rows("VVVGADGVGK", heavy_offset=100)
    (cell15.WORK / "7OW4.cif").write_text(writer["write_cif"](unrelated))
    assert cell15.main() == cell15.MISMATCH
    assert "Crystal not usable" in capsys.readouterr().out


def test_cell15_stops_when_the_model_does_not_load(
    cell15: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "load_fails")
    assert cell15.main() == cell15.RUN_FAILED
    assert "The model did not load" in capsys.readouterr().out


def test_cell15_stops_without_the_environment_or_a_crystal(
    cell15: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
) -> None:
    monkeypatch.setattr(cell15, "fetch_crystal", lambda _pdb: None)
    assert cell15.main() == cell15.NO_CRYSTAL
    monkeypatch.setattr(cell15, "VENV_PYTHON", tmp_path / "missing" / "python")
    assert cell15.main() == cell15.NO_ENVIRONMENT


def test_cell15_stops_on_a_crystal_that_is_not_usable(
    cell15: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    (cell15.WORK / "7OW5.cif").write_text(writer["write_cif"](crystal_rows()))
    assert cell15.main() == cell15.MISMATCH
    assert "Crystal not usable" in capsys.readouterr().out


def test_cell15_stops_on_a_free_crystal_with_the_wrong_peptide_or_too_few_copies(
    cell15: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    (cell15.WORK / "7OW4.cif").write_text(writer["write_cif"](free_rows("VVVGAGGVGK")))
    assert cell15.main() == cell15.MISMATCH
    assert "no chain of 7OW4 reads VVVGADGVGK" in capsys.readouterr().out
    (cell15.WORK / "7OW4.cif").write_text(writer["write_cif"](free_rows("VVVGADGVGK", copies=1)))
    assert cell15.main() == cell15.MISMATCH
    assert "usable copies" in capsys.readouterr().out


def test_cell15_reports_a_timeout_a_silent_child_and_no_gpu(
    cell15: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def too_slow(*_a: object, **_k: object) -> None:
        command = "x"
        raise subprocess.TimeoutExpired(command, 1)

    monkeypatch.setattr(cell15.subprocess, "run", too_slow)
    assert cell15.main() == cell15.RUN_FAILED
    assert "went past" in capsys.readouterr().out
    monkeypatch.setattr(cell15.subprocess, "run", lambda *_a, **_k: None)
    assert cell15.main() == cell15.RUN_FAILED
    assert "wrote no summary" in capsys.readouterr().out

    def no_gpu(*_a: object, **_k: object) -> None:
        cell15.FOLD_SUMMARY.write_text(json.dumps({"cuda": False}))

    monkeypatch.setattr(cell15.subprocess, "run", no_gpu)
    assert cell15.main() == cell15.NO_GPU


def test_cell15_stops_when_no_fold_finished(
    cell15: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def none_done(*_a: object, **_k: object) -> None:
        cell15.FOLD_SUMMARY.write_text(json.dumps({"cuda": True, "rungs": {}}))

    monkeypatch.setattr(cell15.subprocess, "run", none_done)
    assert cell15.main() == cell15.RUN_FAILED
    assert "No fold finished" in capsys.readouterr().out

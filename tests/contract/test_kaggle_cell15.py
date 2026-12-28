"""Cell 15: the comparison with free pMHC crystals, with the model replaced.

The child process runs for real against small stand-ins for `torch` and `esm`.
The stand-in model returns the peptide and platform of one full crystal copy, moved
rigidly, with peptide residues 5 to 7 displaced in a chosen number of folds.
What the real model does is shown only by running cell 15 on Kaggle.
"""

import importlib.util
import json
import pathlib
import subprocess
import sys
import textwrap
import types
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
                "Cartn_x", "Cartn_y", "Cartn_z", "B_iso_or_equiv", "occupancy",
                "pdbx_PDB_model_num"):
        lines.append("_atom_site." + col)
    count = 0
    for chain, number, letter, xyz in rows:
        for atom, p in zip(("N", "CA", "C"), xyz):
            count += 1
            lines.append(
                f"ATOM {count} {atom} . {NAMES[letter]} {chain} {chain} {number} ? "
                f"{p[0]:.3f} {p[1]:.3f} {p[2]:.3f} {20.0 + number:.2f} 1.00 1"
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
    return agree_with_free_copy(rows)


def agree_with_free_copy(rows: list[Any]) -> list[Any]:
    """Give the platform and peptide of the construct crystal the coordinates of free copy 0.

    The real TCR-bound and free crystals of one peptide agree; the stand-ins must too,
    or the audit control would (rightly) fail.
    """
    free = {(c, n): xyz for c, n, _s, xyz in free_rows("V" * 10, copies=1)}
    out = []
    for chain, number, letter, xyz in rows:
        key = {"A": HEAVY[0], "C": PEPTIDE[0]}.get(chain)
        out.append((chain, number, letter, free.get((key, number), xyz)))
    return out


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
    *,
    copies: int = 4,
    spread: float = 0.0,
    heavy_offset: int = 0,
    long_heavy: bool = True,
    missing: tuple[tuple[int, ...], ...] = ((), (), (), ()),
) -> list[Any]:
    """Free pMHC copies: heavy chain, beta-2 microglobulin and peptide per copy.

    Copy 3 has peptide residues 5 to 7 moved by `spread` A. Each copy is turned and
    shifted as a rigid body. `missing[k]` lists the peptide residue numbers that copy
    k does not record.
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
        rows.extend(
            (PEPTIDE[k], n, peptide[n - 1], triplet(pk[n - 1]))
            for n in range(1, 11)
            if n not in missing[k]
        )
    return rows


G12D_MISSING = ((5, 6), (5, 6), (5, 6), (5, 6))
WT_MISSING = ((), (5, 6, 7), (4, 5, 6, 7), ())
WT_ONE_USABLE = ((), (5, 6, 7), (4, 5, 6, 7), (6,))
ALL_MISSING = ((5, 6, 7),) * 4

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
        if mode == "fail_target_103" and seed == 103 and is_target:
            raise ValueError("bad input")
        count = int(os.environ.get("FAKE_T" if is_target else "FAKE_D", "0"))
        displaced = (seed - 101) < count
        k = int(os.environ.get("FAKE_COPY", "0"))
        path = os.environ["FAKE_FULL_T" if is_target else "FAKE_FULL_D"]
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

VARIANTS = {"8K4T": "G12A", "8K4V": "G12S", "8K50": "G12R", "9WVE": "G12C"}


def write_free(work: pathlib.Path, wt_missing: Any = WT_MISSING, **kw: Any) -> None:
    write = writer["write_cif"]
    (work / "7OW4.cif").write_text(write(free_rows("VVVGADGVGK", missing=G12D_MISSING, **kw)))
    (work / "7OW3.cif").write_text(write(free_rows("VVVGAGGVGK", missing=wt_missing)))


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
    monkeypatch.setattr(cell, "SUPPLEMENTARY", VARIANTS)

    def offline(*_a: object, **_k: object) -> None:
        reason = "offline"
        raise urllib.error.URLError(reason)

    monkeypatch.setattr(cell.urllib.request, "urlopen", offline)
    write = writer["write_cif"]
    (work / "7OW6.cif").write_text(write(crystal_rows()))
    (work / "7OW5.cif").write_text(write(crystal_rows(peptide="VVVGAGGVGK")))
    write_free(work)
    (work / "full_T.cif").write_text(write(free_rows("VVVGADGVGK")))
    (work / "full_D.cif").write_text(write(free_rows("VVVGAGGVGK")))
    (work / "8K4T.cif").write_text(write(free_rows("VVVGAAGVGK")))
    (work / "8K4V.cif").write_text(write(free_rows("VVVGASGVGK", missing=ALL_MISSING)))
    (work / "9WVE.cif").write_text(write(free_rows("GGGGGGGGGG")))
    stubs = tmp_path / "stubs"
    (stubs / "esm" / "models" / "esmfold2").mkdir(parents=True)
    (stubs / "torch.py").write_text(textwrap.dedent(FAKE_TORCH))
    for pkg in (stubs / "esm", stubs / "esm" / "models"):
        (pkg / "__init__.py").write_text("")
    (stubs / "esm" / "models" / "esmfold2" / "__init__.py").write_text(FAKE_ESM)
    monkeypatch.setenv("PYTHONPATH", str(stubs))
    monkeypatch.setenv("FAKE_KAGGLE", str(KAGGLE))
    monkeypatch.setenv("FAKE_FULL_T", str(work / "full_T.cif"))
    monkeypatch.setenv("FAKE_FULL_D", str(work / "full_D.cif"))
    for var in ("FAKE_MODE", "FAKE_D", "FAKE_T", "FAKE_COPY"):
        monkeypatch.delenv(var, raising=False)
    return cell


def summary_of(cell: Any) -> dict[str, Any]:
    return dict(json.loads(cell.SUMMARY.read_text()))


def residues_of(cell: Any, peptide: str, **kw: Any) -> list[dict[str, Any]]:
    return list(cell.parse_residues(writer["write_cif"](free_rows(peptide, **kw))))


def wild_type(cell: Any, **kw: Any) -> list[dict[str, Any]]:
    kw.setdefault("missing", WT_MISSING)
    return residues_of(cell, "VVVGAGGVGK", **kw)


def construct_of(cell: Any) -> dict[str, Any]:
    text = writer["write_cif"](crystal_rows())
    return dict(cell.build_construct(cell.parse_residues(text), "T"))


# --------------------------------------------------------------- the free copies


def test_recorded_text_gives_ranges() -> None:
    cell = load("cell15_esmfold2_free_pmhc")
    assert cell.recorded_text([1, 2, 3, 4, 7, 8, 9, 10]) == "1-4, 7-10"
    assert cell.recorded_text([5]) == "5"
    assert cell.recorded_text([]) == "none"


def test_is_peptide_chain_checks_numbers_letters_and_length(cell15: Any) -> None:
    def chain(letters: str, numbers: list[int]) -> list[dict[str, Any]]:
        names = {v: k for k, v in cell15.THREE_TO_ONE.items()}
        return [{"number": n, "name": names[a]} for a, n in zip(letters, numbers, strict=True)]

    expected = "VVVGAGGVGK"
    assert cell15.is_peptide_chain(chain("VVVGAGGVGK", list(range(1, 11))), expected, ())
    assert cell15.is_peptide_chain(chain("VVVGVGK", [1, 2, 3, 4, 8, 9, 10]), expected, ())
    assert not cell15.is_peptide_chain(chain("VV", [1, 2]), expected, ())
    assert not cell15.is_peptide_chain(chain("VVVGAGGVGK", list(range(2, 12))), expected, ())
    assert not cell15.is_peptide_chain(chain("VVVGADGVGK", list(range(1, 11))), expected, ())
    assert cell15.is_peptide_chain(chain("VVVGADGVGK", list(range(1, 11))), expected, (6,))


def test_find_copies_marks_which_copies_record_residues_five_to_seven(cell15: Any) -> None:
    copies, notes = cell15.find_copies(wild_type(cell15), "7OW3", "VVVGAGGVGK")
    assert [(c["heavy_chain"], c["peptide_chain"]) for c in copies] == list(
        zip(HEAVY, PEPTIDE, strict=True)
    )
    assert [c["usable"] for c in copies] == [True, False, False, True]
    assert copies[1]["recorded"] == [1, 2, 3, 4, 8, 9, 10]
    assert copies[2]["recorded"] == [1, 2, 3, 8, 9, 10]
    assert notes == []
    assert len(copies[0]["heavy"]) == PLATFORM_LAST
    assert copies[0]["peptide"].shape == (10, 3)
    assert np.isnan(copies[1]["peptide"][5]).all()


def test_find_copies_reads_b_factor_and_occupancy(cell15: Any) -> None:
    copies, _ = cell15.find_copies(wild_type(cell15), "7OW3", "VVVGAGGVGK")
    assert copies[0]["bfactor"][0] == pytest.approx(21.0)
    assert np.isnan(copies[1]["bfactor"][5])
    assert copies[0]["platform_b"] == pytest.approx(26.5)
    assert copies[0]["occupancy"] == pytest.approx(1.0)


def test_find_copies_in_the_g12d_crystal_finds_no_usable_copy(cell15: Any) -> None:
    residues = residues_of(cell15, "VVVGADGVGK", missing=G12D_MISSING)
    copies, _ = cell15.find_copies(residues, "7OW4", "VVVGADGVGK")
    assert len(copies) == 4
    assert not any(c["usable"] for c in copies)
    assert copies[0]["recorded"] == [1, 2, 3, 4, 7, 8, 9, 10]


def test_find_copies_notes_a_residue_without_a_ca_atom(cell15: Any) -> None:
    residues = wild_type(cell15)
    next(r for r in residues if r["chain"] == "C" and r["number"] == 6)["atoms"].pop("CA")
    copies, notes = cell15.find_copies(residues, "7OW3", "VVVGAGGVGK")
    assert "residue 6 has no CA atom" in notes[0]
    assert not copies[0]["usable"]


def test_find_copies_reports_missing_chains(cell15: Any) -> None:
    with pytest.raises(cell15.StructureError, match="matches the peptide"):
        cell15.find_copies(wild_type(cell15), "7OW3", "GGGGGGGGGG")
    with pytest.raises(cell15.StructureError, match="residues or more"):
        cell15.find_copies(wild_type(cell15, long_heavy=False), "7OW3", "VVVGAGGVGK")


def test_find_copies_refuses_a_shared_heavy_chain_and_a_floating_peptide(cell15: Any) -> None:
    moved = wild_type(cell15, missing=((), (), (), ()))
    heavy_a = next(r for r in moved if r["chain"] == "A" and r["number"] == 10)["atoms"]["CA"]
    for r in moved:
        if r["chain"] == "F":
            for atom in r["atoms"]:
                r["atoms"][atom] = heavy_a + np.array([0.0, 4.0, 0.0])
    with pytest.raises(cell15.StructureError, match="claimed by peptide chains"):
        cell15.find_copies(moved, "7OW3", "VVVGAGGVGK")
    far = wild_type(cell15)
    for r in far:
        if r["chain"] == "C":
            for atom in r["atoms"]:
                r["atoms"][atom] = r["atoms"][atom] + 5000.0
    with pytest.raises(cell15.StructureError, match="touches no heavy chain"):
        cell15.find_copies(far, "7OW3", "VVVGAGGVGK")


def test_copy_deviation_is_zero_for_the_same_shape_and_nan_where_not_recorded(
    cell15: Any,
) -> None:
    copies, _ = cell15.find_copies(wild_type(cell15, spread=3.0), "7OW3", "VVVGAGGVGK")
    construct = construct_of(cell15)
    platform = np.array([copies[0]["heavy"][n][1] for n in range(1, PLATFORM_LAST + 1)])
    same = np.vstack([platform, copies[0]["peptide"]])
    assert np.nanmax(cell15.copy_deviation(construct, same, copies[0])) == pytest.approx(
        0.0, abs=0.01
    )
    moved = same.copy()
    moved[PLATFORM_LAST + 5] += np.array([3.0, 0.0, 0.0])
    deviation = cell15.copy_deviation(construct, moved, copies[0])
    assert deviation[5] > 2.0
    assert np.isnan(cell15.copy_deviation(construct, same, copies[1])[5])


def test_copy_deviation_needs_shared_platform_residues(cell15: Any) -> None:
    copies, _ = cell15.find_copies(wild_type(cell15, heavy_offset=100), "7OW3", "VVVGAGGVGK")
    with pytest.raises(cell15.StructureError, match="shares 0 of"):
        cell15.copy_deviation(construct_of(cell15), np.zeros((22, 3)), copies[0])


def test_copy_deviation_matches_a_chain_numbered_with_a_shift(cell15: Any) -> None:
    flat, _ = cell15.find_copies(wild_type(cell15), "7OW3", "VVVGAGGVGK")
    shifted, _ = cell15.find_copies(wild_type(cell15, heavy_offset=1), "7OW3", "VVVGAGGVGK")
    construct = construct_of(cell15)
    platform = np.array([flat[0]["heavy"][n][1] for n in range(1, PLATFORM_LAST + 1)])
    pred = np.vstack([platform, flat[0]["peptide"]])
    plain = cell15.copy_deviation(construct, pred, flat[0])
    moved = cell15.copy_deviation(construct, pred, shifted[0])
    assert np.allclose(np.nan_to_num(plain), np.nan_to_num(moved), atol=0.05)


def test_pairing_follows_the_sequence_when_a_file_numbers_the_chain_from_25(
    cell15: Any,
) -> None:
    """8K4T, 8K4V and 8K50 number the HLA chain from 25; 7OW and 9WVE from 1."""
    flat, _ = cell15.find_copies(wild_type(cell15), "7OW3", "VVVGAGGVGK")
    uniprot, _ = cell15.find_copies(wild_type(cell15, heavy_offset=24), "8K4T", "VVVGAGGVGK")
    construct = construct_of(cell15)
    platform = construct["chain_data"][0]["residues"]
    shift, pairs = cell15.best_pairing(platform, cell15.reference(uniprot[0]))
    assert shift == 24
    assert len(pairs) == len(platform)
    pred = np.array([r["atoms"]["CA"] for ch in construct["chain_data"] for r in ch["residues"]])
    plain = cell15.copy_deviation(construct, pred, flat[0])
    moved = cell15.copy_deviation(construct, pred, uniprot[0])
    assert np.allclose(np.nan_to_num(plain), np.nan_to_num(moved), atol=0.05)


def test_the_spread_between_copies_does_not_depend_on_the_pairing_change(cell15: Any) -> None:
    copies, _ = cell15.find_copies(wild_type(cell15, spread=3.0), "7OW3", "VVVGAGGVGK")
    assert set(copies[0]["heavy"]) == set(range(1, PLATFORM_LAST + 1))
    assert len(copies[0]["heavy_all"]) > len(copies[0]["heavy"])
    assert cell15.copy_spread(copies) == pytest.approx(3.0, abs=0.2)


def test_a_mismatch_in_a_report_only_structure_does_not_stop_the_comparison(
    cell15: Any,
) -> None:
    copies, _ = cell15.find_copies(wild_type(cell15), "7OW3", "VVVGAGGVGK")
    odd, _ = cell15.find_copies(wild_type(cell15, heavy_offset=100), "7OW3", "VVVGAGGVGK")
    construct = construct_of(cell15)
    rows = [
        r for r in crystal_rows() if r[0] in ("A", "C") and (r[0] == "C" or r[1] <= PLATFORM_LAST)
    ]
    info = cell15.analyse_fold(construct, writer["write_cif"](rows), copies, {"8K4T": odd})
    assert "shares 0 of" in info["supplementary"]["8K4T"]["not_comparable"]


def test_audit_reports_identity_control_and_superposition(cell15: Any) -> None:
    copies, _ = cell15.find_copies(wild_type(cell15), "7OW3", "VVVGAGGVGK")
    lines, ok = cell15.audit_data([construct_of(cell15)], {"T": copies}, {})
    text = "\n".join(lines)
    assert ok, text
    assert "same-letter (100%), shift 0" in text
    assert "7OW3 chain" in text
    assert "closed form" in text
    assert "Data audit: passed" in text


def test_audit_reports_a_numbering_shift(cell15: Any) -> None:
    copies, _ = cell15.find_copies(wild_type(cell15, heavy_offset=1), "7OW3", "VVVGAGGVGK")
    lines, ok = cell15.audit_data([construct_of(cell15)], {"T": copies}, {})
    assert ok
    assert any("shift 1" in line for line in lines)


def test_audit_fails_when_a_free_copy_shares_too_little(cell15: Any) -> None:
    copies, _ = cell15.find_copies(wild_type(cell15, heavy_offset=100), "7OW3", "VVVGAGGVGK")
    lines, ok = cell15.audit_data([construct_of(cell15)], {"T": copies}, {})
    assert not ok
    assert any("below the floor" in line for line in lines)
    assert "FAILED" in lines[-1]


def test_audit_report_only_structure_below_the_floor_does_not_fail_it(cell15: Any) -> None:
    copies, _ = cell15.find_copies(wild_type(cell15), "7OW3", "VVVGAGGVGK")
    odd, _ = cell15.find_copies(wild_type(cell15, heavy_offset=100), "8K4T", "VVVGAGGVGK")
    lines, ok = cell15.audit_data([construct_of(cell15)], {"T": copies}, {"8K4T": odd})
    assert ok
    assert any("8K4T" in line and "below the floor" in line for line in lines)


def test_control_fails_when_the_anchors_are_far_from_the_crystal(cell15: Any) -> None:
    copies, _ = cell15.find_copies(wild_type(cell15), "7OW3", "VVVGAGGVGK")
    copies[0]["peptide"][0] = copies[0]["peptide"][0] + 6.0
    lines, ok = cell15.crystal_control(construct_of(cell15), copies)
    assert not ok
    assert any("CONTROL FAILED" in line for line in lines)


def test_control_lists_but_does_not_judge_residues_next_to_the_variable_middle(
    cell15: Any,
) -> None:
    copies, _ = cell15.find_copies(wild_type(cell15), "7OW3", "VVVGAGGVGK")
    copies[0]["peptide"][3] = copies[0]["peptide"][3] + 6.0
    copies[0]["peptide"][7] = copies[0]["peptide"][7] + 6.0
    lines, ok = cell15.crystal_control(construct_of(cell15), copies)
    assert ok
    assert any("10.4" in line for line in lines)


def test_superposition_check_agrees_and_catches_a_wrong_rotation(
    cell15: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    copies, _ = cell15.find_copies(wild_type(cell15), "7OW3", "VVVGAGGVGK")
    construct = construct_of(cell15)
    monkeypatch.setitem(sys.modules, "Bio.SVDSuperimposer", None)
    lines, ok = cell15.superposition_check(construct, copies[1])
    assert ok
    assert any("Biopython is not installed" in line for line in lines)
    monkeypatch.setattr(cell15, "kabsch", lambda _m, _f: (np.eye(3), np.zeros(3)))
    _lines, broken = cell15.superposition_check(construct, copies[1])
    assert not broken


def test_superposition_check_uses_biopython_when_it_is_there(
    cell15: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    class Fake:
        def set(self, fixed: Any, moving: Any) -> None:
            self.value = cell15.rmsd_closed_form(moving, fixed)

        def run(self) -> None:
            return None

        def get_rms(self) -> float:
            return float(self.value)

    module = types.ModuleType("Bio.SVDSuperimposer")
    module.SVDSuperimposer = Fake  # type: ignore[attr-defined]
    monkeypatch.setitem(sys.modules, "Bio", types.ModuleType("Bio"))
    monkeypatch.setitem(sys.modules, "Bio.SVDSuperimposer", module)
    copies, _ = cell15.find_copies(wild_type(cell15), "7OW3", "VVVGAGGVGK")
    lines, ok = cell15.superposition_check(construct_of(cell15), copies[0])
    assert ok
    assert any("Biopython 0." in line for line in lines)


def test_closed_form_rmsd_is_zero_for_a_rotated_copy_and_handles_a_mirror_image() -> None:
    cell = load("cell15_esmfold2_free_pmhc")
    rng = np.random.default_rng(1)
    points = rng.normal(size=(30, 3))
    turn = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    assert cell.rmsd_closed_form(points @ turn.T + 5.0, points) == pytest.approx(0.0, abs=1e-6)
    mirror = points * np.array([1.0, 1.0, -1.0])
    assert cell.rmsd_closed_form(mirror, points) > 0.1


def test_copy_spread_uses_only_usable_copies(cell15: Any) -> None:
    flat, _ = cell15.find_copies(wild_type(cell15), "7OW3", "VVVGAGGVGK")
    assert cell15.copy_spread(flat) == pytest.approx(0.0, abs=0.01)
    moved, _ = cell15.find_copies(wild_type(cell15, spread=3.0), "7OW3", "VVVGAGGVGK")
    assert cell15.copy_spread(moved) == pytest.approx(3.0, abs=0.2)
    assert cell15.copy_spread(moved[:1]) == 0.0
    assert cell15.copy_spread(moved[1:3]) == 0.0


def test_copy_spread_refuses_copies_that_share_no_platform(cell15: Any) -> None:
    copies, _ = cell15.find_copies(wild_type(cell15), "7OW3", "VVVGAGGVGK")
    other = {**copies[3], "heavy": {n + 100: v for n, v in copies[3]["heavy"].items()}}
    with pytest.raises(cell15.StructureError, match="share only 0 residues"):
        cell15.copy_spread([copies[0], other])


def test_best_per_residue_and_closest_usable(cell15: Any) -> None:
    nan = np.nan
    deviations = np.array(
        [
            [0.1, 0.2, 0.3, 0.4, 3.0, 3.5, 3.1, 0.1, 0.2, 0.3],
            [0.5, 0.5, 0.5, 0.5, nan, nan, nan, 0.5, 0.5, 0.5],
            [0.4, 0.4, 0.4, 0.4, 1.0, 1.5, 1.1, 0.4, 0.4, 0.4],
        ]
    )
    best = cell15.best_per_residue(deviations)
    assert best[4] == 1.0
    assert best[0] == 0.1
    assert cell15.best_per_residue(np.array([[nan, 1.0]]))[0] is None
    copies = [{"usable": True, "heavy_chain": "A"}, {"usable": False, "heavy_chain": "D"}]
    copies.append({"usable": True, "heavy_chain": "G"})
    result = cell15.closest_usable(deviations, copies)
    assert result["closest_copy"] == "G"
    assert not result["displaced"]
    assert set(result["segment_max_per_copy"]) == {"A", "G"}
    assert cell15.closest_usable(deviations, [{"usable": False}] * 3) is None


def test_analyse_fold_refuses_a_prediction_that_does_not_match_the_construct(cell15: Any) -> None:
    copies, _ = cell15.find_copies(wild_type(cell15), "7OW3", "VVVGAGGVGK")
    construct = construct_of(cell15)
    short = writer["write_cif"]([r for r in crystal_rows() if r[0] == "A"])
    with pytest.raises(cell15.StructureError, match="prediction has"):
        cell15.analyse_fold(construct, short, copies, {})
    wrong = [
        (c, n, "V" if (c, n) == ("A", 1) else s, xyz)
        for c, n, s, xyz in crystal_rows()
        if c in ("A", "C") and (c == "C" or n <= PLATFORM_LAST)
    ]
    with pytest.raises(cell15.StructureError, match="do not follow"):
        cell15.analyse_fold(construct, writer["write_cif"](wrong), copies, {})


# ---------------------------------------------------------------------- the rule


def fold_row(name: str, seed: int, displaced: bool | None, ok: bool = True) -> dict[str, Any]:
    return {"name": name, "seed": seed, "displaced": displaced, "status": "ok" if ok else "failed"}


def rows_with(n: int, target: bool | None = None) -> list[dict[str, Any]]:
    seeds = (101, 102, 103, 104, 105)
    decoy = [fold_row("D", s, i < n) for i, s in enumerate(seeds)]
    return [fold_row("T", s, target) for s in seeds] + decoy


@pytest.mark.parametrize(
    ("n", "case"),
    [(0, 1), (1, 1), (2, 3), (3, 3), (4, 2), (5, 2)],
)
def test_construct_call_follows_the_stated_thresholds(n: int, case: int) -> None:
    cell = load("cell15_esmfold2_free_pmhc")
    assert cell.construct_call(rows_with(n), 0.5, 2)["case"] == case


def test_construct_call_counts_only_wild_type_folds() -> None:
    cell = load("cell15_esmfold2_free_pmhc")
    assert cell.construct_call(rows_with(0, target=True), 0.5, 2)["case"] == 1
    rows = rows_with(0)
    rows[0]["status"] = "failed"
    assert cell.construct_call(rows, 0.5, 2)["case"] == 1


def test_construct_call_is_unresolved_for_few_copies_unfinished_folds_and_a_large_spread() -> None:
    cell = load("cell15_esmfold2_free_pmhc")
    few = cell.construct_call(rows_with(0), 0.5, 1)
    assert few["case"] == 3
    assert "only 1 usable" in few["reason"]
    rows = rows_with(0)
    rows[-1]["status"] = "failed"
    unfinished = cell.construct_call(rows, 0.5, 2)
    assert unfinished["case"] == 3
    assert "wild-type fold" in unfinished["reason"]
    wide = cell.construct_call(rows_with(0), 2.5, 2)
    assert wide["case"] == 3
    assert "copy spread" in wide["reason"]
    assert cell.construct_call(rows_with(0), 2.0, 2)["case"] == 1


def test_displaced_counts_leave_out_folds_without_a_usable_reference() -> None:
    cell = load("cell15_esmfold2_free_pmhc")
    assert cell.displaced_counts(rows_with(3)) == {"T": (0, 0), "D": (3, 5)}
    assert cell.displaced_counts(rows_with(3, target=True)) == {"T": (5, 5), "D": (3, 5)}


def test_numbers_text_marks_missing_values() -> None:
    cell = load("cell15_esmfold2_free_pmhc")
    assert cell.numbers_text([1.0, None, float("nan"), 2.25]) == "1.0 - - 2.2"
    assert cell.numbers_text([0.5], digits=2) == "0.50"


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
    (cell15.WORK / "7OW4.cif").unlink()

    def refuse(*_a: object, **_k: object) -> None:
        reason = "blocked"
        raise urllib.error.URLError(reason)

    monkeypatch.setattr(cell15.urllib.request, "urlopen", refuse)
    assert cell15.fetch_crystal("7OW4") is None
    assert "Could not download" in capsys.readouterr().out


def test_cell15_reports_the_crystals_and_finds_case_one(
    cell15: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    assert cell15.main() == 0
    out = capsys.readouterr().out
    assert "7OW4 (target (G12D)): 4 copies, 0 usable" in out
    assert "7OW3 (decoy (wild type)): 4 copies, 2 usable" in out
    assert "peptide residues recorded 1-4, 7-10; usable no" in out
    assert "CA B-factor per residue (A^2): 21.0 22.0 23.0 24.0 - - 27.0" in out
    assert "not testable: no usable copy" in out
    assert "Wild-type folds displaced: 0 of 5. G12D folds: not testable" in out
    assert "Overall: case 1" in out
    summary = summary_of(cell15)
    assert summary["call"]["case"] == 1
    target = [f for f in summary["folds"] if f["name"] == "T"]
    assert all(f["displaced"] is None and f["closest_copy"] is None for f in target)
    assert all(f["recorded_deviation"][4] is None for f in target)
    decoy = [f for f in summary["folds"] if f["name"] == "D"]
    assert all(f["closest_copy"] in ("A", "J") and not f["displaced"] for f in decoy)
    assert all(max(d for d in f["recorded_deviation"] if d is not None) < 0.5 for f in decoy)


def test_cell15_reports_the_other_free_structures_without_using_them_in_the_rule(
    cell15: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_T", "5")
    assert cell15.main() == 0
    out = capsys.readouterr().out
    assert "8K4T (G12A): 4 usable copies; G12D folds displaced 5 of 5" in out
    assert "wild-type folds displaced 0 of 5" in out
    assert "8K4V (G12S): 4 copies, none records residues 5 to 7" in out
    assert "8K50 (G12R): not available" in out
    assert "9WVE (G12C): not usable: no chain of 9WVE matches the peptide" in out
    assert summary_of(cell15)["call"]["case"] == 1


def test_cell15_finds_case_two_when_the_wild_type_folds_are_displaced(
    cell15: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_D", "5")
    assert cell15.main() == 0
    assert "Overall: case 2" in capsys.readouterr().out
    decoy = [f for f in summary_of(cell15)["folds"] if f["name"] == "D"]
    assert all(f["displaced"] and f["recorded_deviation"][5] > 2.0 for f in decoy)


def test_cell15_applies_the_thresholds_on_counts_and_ignores_the_target_arm(
    cell15: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    for displaced, case in (("1", 1), ("2", 3), ("3", 3), ("4", 2)):
        monkeypatch.setenv("FAKE_D", displaced)
        assert cell15.main() == 0
        assert summary_of(cell15)["call"]["case"] == case
    monkeypatch.setenv("FAKE_D", "0")
    monkeypatch.setenv("FAKE_T", "5")
    assert cell15.main() == 0
    assert summary_of(cell15)["call"]["case"] == 1


def test_cell15_is_unresolved_when_the_usable_copies_differ_too_much(
    cell15: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    (cell15.WORK / "7OW3.cif").write_text(
        writer["write_cif"](free_rows("VVVGAGGVGK", spread=3.0, missing=WT_MISSING))
    )
    assert cell15.main() == 0
    assert "Overall: case 3 (the copy spread" in capsys.readouterr().out
    assert summary_of(cell15)["spread"] == pytest.approx(3.0, abs=0.2)


def test_cell15_uses_the_closest_usable_copy(cell15: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    write = writer["write_cif"]
    (cell15.WORK / "7OW3.cif").write_text(
        write(free_rows("VVVGAGGVGK", spread=3.0, missing=WT_MISSING))
    )
    (cell15.WORK / "full_D.cif").write_text(write(free_rows("VVVGAGGVGK", spread=3.0)))
    monkeypatch.setenv("FAKE_COPY", "3")
    assert cell15.main() == 0
    decoy = [f for f in summary_of(cell15)["folds"] if f["name"] == "D"]
    assert all(f["closest_copy"] == "J" and not f["displaced"] for f in decoy)
    assert decoy[0]["segment_max_per_copy"]["A"] > 2.0


def test_cell15_is_unresolved_with_fewer_than_two_usable_wild_type_copies(
    cell15: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    (cell15.WORK / "7OW3.cif").write_text(
        writer["write_cif"](free_rows("VVVGAGGVGK", missing=WT_ONE_USABLE))
    )
    assert cell15.main() == 0
    out = capsys.readouterr().out
    assert "copy spread not defined" in out
    assert "Overall: case 3 (only 1 usable wild-type copies)" in out


def test_cell15_goes_on_after_a_failed_fold(
    cell15: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "fail_target_103")
    assert cell15.main() == 0
    out = capsys.readouterr().out
    assert "failed: ValueError: bad input" in out
    assert summary_of(cell15)["call"]["case"] == 1
    monkeypatch.setenv("FAKE_MODE", "fail_decoy_103")
    assert cell15.main() == 0
    assert summary_of(cell15)["call"]["case"] == 3


def test_cell15_stops_when_a_prediction_does_not_match(
    cell15: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "short")
    assert cell15.main() == cell15.MISMATCH
    assert "Prediction not comparable" in capsys.readouterr().out


def test_cell15_stops_before_folding_when_a_free_crystal_does_not_fit_the_construct(
    cell15: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    write_free(cell15.WORK, heavy_offset=100)
    assert cell15.main() == cell15.MISMATCH
    out = capsys.readouterr().out
    assert "below the floor" in out
    assert "The data audit failed. Nothing was folded." in out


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
    (cell15.WORK / "7OW5.cif").write_text(writer["write_cif"](crystal_rows(peptide="VVVGAGGVGK")))
    (cell15.WORK / "7OW4.cif").write_text(writer["write_cif"](free_rows("GGGGGGGGGG")))
    assert cell15.main() == cell15.MISMATCH
    assert "matches the peptide" in capsys.readouterr().out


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

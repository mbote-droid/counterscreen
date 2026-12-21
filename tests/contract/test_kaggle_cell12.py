"""Cell 12: the ESMFold2 size ladder, with the model replaced.

The child process runs for real against small stand-ins for `torch` and `esm`.
The stand-in model returns the crystal with some residue frames turned and a PAE
equal to the true aligned error (or its transpose, or noise), and can run out of
memory above a size. What the real model does is shown only by running cell 12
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
import cell12_esmfold2_ladder as cell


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
        if total > int(os.environ.get("FAKE_MAX_RESIDUES", "100000")):
            raise RuntimeError("CUDA out of memory. Tried to allocate 20 GiB")
        if mode == "fail_r2" and len(spi.sequences) == 3 and total < 50:
            raise ValueError("bad input")
        residues = cell.parse_residues(open(os.environ["FAKE_CRYSTAL"]).read())
        rows = []
        for entry in spi.sequences:
            chain = [r for r in residues if r["chain"] == entry.id][: len(entry.sequence)]
            for i, r in enumerate(chain):
                xyz = np.array([r["atoms"][a] for a in ("N", "CA", "C")])
                if i % 3 == 0:
                    turn = np.array([[0.8, -0.6, 0], [0.6, 0.8, 0], [0, 0, 1]])
                    xyz = np.array([xyz[1] + turn @ (xyz[0] - xyz[1]), xyz[1],
                                    xyz[1] + turn @ (xyz[2] - xyz[1])])
                rows.append((entry.id, r["number"], cell.one_letter([r]), xyz))
        true = cell.backbone([r for e in spi.sequences for r in
                              [x for x in residues if x["chain"] == e.id][: len(e.sequence)]])
        error = cell.aligned_error(np.array([row[3] for row in rows]), true)
        rng = np.random.default_rng(1)
        pae = error.T if mode == "columns" else error + rng.normal(size=error.shape) * 0.05
        if mode == "short":
            rows = rows[:-1]
        return _Result(pae, write_cif(rows), len(spi.sequences))
"""
)


@pytest.fixture
def cell12(monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path) -> Any:
    cell = load("cell12_esmfold2_ladder")
    work = tmp_path / "work"
    work.mkdir()
    for name, filename in {
        "WORK": "",
        "SCRIPT": "ladder_run.py",
        "CRYSTAL": "7OW6.cif",
        "RUNGS_FILE": "esm_ladder_rungs.json",
        "SUMMARY": "esm_ladder.json",
        "ARRAYS": "esm_ladder_arrays.npz",
        "FOLD_SUMMARY": "esm_ladder_fold.json",
        "FOLD_PAE": "esm_ladder_pae.npz",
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


# ------------------------------------------------------------------ the maths


def test_ipsae_between_matches_a_value_worked_by_hand() -> None:
    cell = load("cell12_esmfold2_ladder")
    source = np.array([True, True, False, False])
    target = ~source
    pae = np.full((4, 4), 20.0)
    pae[0, 2], pae[0, 3] = 2.0, 4.0
    score, below = cell.ipsae_between(pae, source, target)
    d0 = max(1.0, 1.24 * (26 - 15) ** (1 / 3) - 1.8)
    assert score == pytest.approx(np.mean([1 / (1 + (2 / d0) ** 2), 1 / (1 + (4 / d0) ** 2)]))
    assert below == 2
    assert cell.ipsae_between(pae, target, source) == (0.0, 0)


def test_fitted_rmsd_is_zero_for_a_rigid_copy_and_sees_a_moved_group() -> None:
    cell = load("cell12_esmfold2_ladder")
    rng = np.random.default_rng(2)
    true = rng.normal(size=(12, 3)) * 5
    fit = np.arange(12) < 8
    rest = ~fit
    assert cell.fitted_rmsd(true + 3.0, true, fit, rest) == pytest.approx(0.0, abs=1e-9)
    moved = true.copy()
    moved[rest] += np.array([4.0, 0.0, 0.0])
    assert cell.fitted_rmsd(moved, true, fit, rest) == pytest.approx(4.0)


def test_orientation_difference_is_positive_for_pae_and_negative_for_its_transpose() -> None:
    cell = load("cell12_esmfold2_ladder")
    rng = np.random.default_rng(3)
    true = rng.normal(size=(30, 3, 3)) * 5
    turned = true.copy()
    ca = turned[:, 1]
    turned[::3, 0] = ca[::3] + (turned[::3, 0] - ca[::3])[:, [1, 0, 2]] * np.array([1, -1, 1])
    error = cell.aligned_error(turned, true)
    assert cell.orientation_difference(error, error)["difference"] > 0
    assert cell.orientation_difference(error.T, error)["difference"] < 0


# ----------------------------------------------------------------- the rungs


def test_build_rungs_makes_four_rungs_of_growing_size(cell12: Any) -> None:
    rungs = cell12.build_rungs(residues_of(cell12, crystal_rows()))
    sizes = [sum(len(c["residues"]) for c in r["chain_data"]) for r in rungs]
    assert [r["name"] for r in rungs] == ["R1", "R2", "R3", "R4"]
    assert sizes == [12 + 10, 20 + 6 + 10, 12 + 10 + 15, 20 + 6 + 10 + 15]
    assert [c["id"] for c in rungs[3]["chain_data"]] == ["A", "B", "C", "D", "E"]


def test_build_rungs_counts_gaps_inside_a_chain(cell12: Any) -> None:
    rungs = cell12.build_rungs(residues_of(cell12, crystal_rows(skip=(("D", 3), ("D", 4)))))
    tcr = next(c for c in rungs[2]["chain_data"] if c["id"] == "D")
    assert tcr["gaps"] == 2
    assert len(tcr["residues"]) == CHAIN_LENGTHS["D"] - 2


def test_build_rungs_refuses_a_missing_chain_and_a_wrong_peptide(cell12: Any) -> None:
    without_e = [r for r in crystal_rows() if r[0] != "E"]
    with pytest.raises(cell12.StructureError, match="chain 'E' not found"):
        cell12.build_rungs(residues_of(cell12, without_e))
    with pytest.raises(cell12.StructureError, match="expected VVVGADGVGK"):
        cell12.build_rungs(residues_of(cell12, crystal_rows(peptide="VVVGAGGVGK")))


def test_build_rungs_refuses_residues_without_backbone_atoms(cell12: Any) -> None:
    residues = residues_of(cell12, crystal_rows())
    residues[3]["atoms"].pop("C")
    with pytest.raises(cell12.StructureError, match="without backbone atoms"):
        cell12.build_rungs(residues)


def test_groups_mark_mhc_peptide_tcr_and_pmhc(cell12: Any) -> None:
    rungs = cell12.build_rungs(residues_of(cell12, crystal_rows()))
    groups = cell12.groups_for(rungs[2]["chain_data"])
    assert groups["mhc"].sum() == 12
    assert groups["peptide"].sum() == 10
    assert groups["tcr"].sum() == 15
    assert groups["pmhc"].sum() == 22
    assert groups["chain_a"].sum() == 12


# -------------------------------------------------------------------- the cell


def test_fetch_crystal_reads_downloads_and_reports_a_failure(
    cell12: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    assert "ATOM" in cell12.fetch_crystal()
    cell12.CRYSTAL.unlink()

    class Reply:
        def __enter__(self) -> "Reply":
            return self

        def __exit__(self, *_a: object) -> None:
            return None

        def read(self) -> bytes:
            return b"ATOM downloaded"

    monkeypatch.setattr(cell12.urllib.request, "urlopen", lambda *_a, **_k: Reply())
    assert cell12.fetch_crystal() == "ATOM downloaded"

    def refuse(*_a: object, **_k: object) -> None:
        reason = "blocked"
        raise urllib.error.URLError(reason)

    cell12.CRYSTAL.unlink()
    monkeypatch.setattr(cell12.urllib.request, "urlopen", refuse)
    assert cell12.fetch_crystal() is None
    assert "Could not download" in capsys.readouterr().out


def test_cell12_folds_every_rung_and_reports_each(
    cell12: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    assert cell12.main() == 0
    out = capsys.readouterr().out
    assert "Finished: R1, R2, R3, R4. Largest: R4." in out
    assert "R3  platform + peptide + TCR (37 residues)" in out
    summary = summary_of(cell12)
    rungs = {r["name"]: r for r in summary["rungs"]}
    assert all(r["status"] == "ok" for r in rungs.values())
    assert rungs["R1"]["peak_gib"] == 3.0
    assert "tcr_ca_rmsd" not in rungs["R2"]
    assert rungs["R4"]["tcr_ca_rmsd"] >= 0
    assert rungs["R4"]["tcr_interface_entries_below_cutoff"] >= 0
    assert all(r["orientation"]["difference"] > 0 for r in rungs.values())
    assert len(np.load(cell12.ARRAYS).files) == 4


def test_cell12_sees_a_transposed_matrix(cell12: Any, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("FAKE_MODE", "columns")
    assert cell12.main() == 0
    assert all(r["orientation"]["difference"] < 0 for r in summary_of(cell12)["rungs"])


def test_cell12_stops_the_ladder_at_the_first_out_of_memory(
    cell12: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MAX_RESIDUES", "36")
    assert cell12.main() == 0
    rungs = {r["name"]: r for r in summary_of(cell12)["rungs"]}
    assert rungs["R1"]["status"] == rungs["R2"]["status"] == "ok"
    assert rungs["R3"]["status"] == "out of memory"
    assert rungs["R4"]["status"] == "not run"
    assert "Finished: R1, R2. Largest: R2." in capsys.readouterr().out


def test_cell12_goes_on_after_a_failure_that_is_not_out_of_memory(
    cell12: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("FAKE_MODE", "fail_r2")
    assert cell12.main() == 0
    rungs = {r["name"]: r for r in summary_of(cell12)["rungs"]}
    assert rungs["R2"]["status"] == "failed"
    assert "bad input" in rungs["R2"]["error"]
    assert rungs["R3"]["status"] == "ok"


def test_cell12_stops_when_a_prediction_does_not_match(
    cell12: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "short")
    assert cell12.main() == cell12.MISMATCH
    assert "Prediction not comparable" in capsys.readouterr().out


def test_cell12_stops_when_the_model_does_not_load(
    cell12: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "load_fails")
    assert cell12.main() == cell12.RUN_FAILED
    assert "The model did not load" in capsys.readouterr().out


def test_cell12_stops_without_the_environment_or_the_crystal(
    cell12: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
) -> None:
    monkeypatch.setattr(cell12, "fetch_crystal", lambda: None)
    assert cell12.main() == cell12.NO_CRYSTAL
    monkeypatch.setattr(cell12, "VENV_PYTHON", tmp_path / "missing" / "python")
    assert cell12.main() == cell12.NO_ENVIRONMENT


def test_cell12_stops_on_a_crystal_that_is_not_usable(
    cell12: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    cell12.CRYSTAL.write_text(writer["write_cif"](crystal_rows(peptide="VVVGAGGVGK")))
    assert cell12.main() == cell12.MISMATCH
    assert "Crystal not usable" in capsys.readouterr().out


def test_cell12_reports_a_timeout_a_silent_child_and_no_gpu(
    cell12: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def too_slow(*_a: object, **_k: object) -> None:
        command = "x"
        raise subprocess.TimeoutExpired(command, 1)

    monkeypatch.setattr(cell12.subprocess, "run", too_slow)
    assert cell12.main() == cell12.RUN_FAILED
    assert "went past" in capsys.readouterr().out
    monkeypatch.setattr(cell12.subprocess, "run", lambda *_a, **_k: None)
    assert cell12.main() == cell12.RUN_FAILED
    assert "wrote no summary" in capsys.readouterr().out

    def no_gpu(*_a: object, **_k: object) -> None:
        cell12.FOLD_SUMMARY.write_text(json.dumps({"cuda": False}))

    monkeypatch.setattr(cell12.subprocess, "run", no_gpu)
    assert cell12.main() == cell12.NO_GPU


def test_cell12_stops_when_no_rung_finished(
    cell12: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def none_done(*_a: object, **_k: object) -> None:
        cell12.FOLD_SUMMARY.write_text(json.dumps({"cuda": True, "rungs": {}}))

    monkeypatch.setattr(cell12.subprocess, "run", none_done)
    assert cell12.main() == cell12.RUN_FAILED
    assert "No rung finished" in capsys.readouterr().out

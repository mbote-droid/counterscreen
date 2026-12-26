"""Cell 14: the target and decoy peptide comparison, with the model replaced.

The child process runs for real against small stand-ins for `torch` and `esm`.
The stand-in model returns the crystal with some residue frames turned and a PAE
equal to the true aligned error (or its transpose, or noise), and can run out of
memory above a size. What the real model does is shown only by running cell 14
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
import cell14_esmfold2_paired as cell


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
        if mode == "fail_decoy_103" and kw["seed"] == 103 and spi.sequences[-1].sequence[5] == "G":
            raise ValueError("bad input")
        peptide = spi.sequences[-1].sequence
        is_target = peptide[5] == "D"
        path = os.environ["FAKE_CRYSTAL_T" if is_target else "FAKE_CRYSTAL_D"]
        residues = cell.parse_residues(open(path).read())
        seed = kw["seed"]
        displaced = {
            "target_displaced": is_target,
            "both_displaced": True,
            "three_of_five": is_target and seed in (101, 102, 103),
            "two_of_five": is_target and seed in (101, 102),
        }.get(mode, False)
        rows = []
        for entry in spi.sequences:
            chain = [r for r in residues if r["chain"] == entry.id][: len(entry.sequence)]
            for i, r in enumerate(chain):
                xyz = np.array([r["atoms"][a] for a in ("N", "CA", "C")])
                if displaced and entry.id == "C" and 4 <= i <= 6:
                    xyz = xyz + np.array([3.0, 0.0, 0.0])
                rows.append((entry.id, r["number"], cell.one_letter([r]), xyz))
        true = cell.backbone([r for e in spi.sequences for r in
                              [x for x in residues if x["chain"] == e.id][: len(e.sequence)]])
        error = cell.aligned_error(np.array([row[3] for row in rows]), true)
        rng = np.random.default_rng(seed)
        pae = error + rng.normal(size=error.shape) * 0.05
        if mode == "short":
            rows = rows[:-1]
        return _Result(pae, write_cif(rows), len(spi.sequences))
"""
)


@pytest.fixture
def cell14(monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path) -> Any:
    cell = load("cell14_esmfold2_paired")
    work = tmp_path / "work"
    work.mkdir()
    for name, filename in {
        "WORK": "",
        "SCRIPT": "paired_run.py",
        "RUNGS_FILE": "esm_paired_rungs.json",
        "SUMMARY": "esm_paired.json",
        "ARRAYS": "esm_paired_arrays.npz",
        "FOLD_SUMMARY": "esm_paired_fold.json",
        "FOLD_PAE": "esm_paired_pae.npz",
    }.items():
        monkeypatch.setattr(cell, name, work / filename if filename else work)
    monkeypatch.setattr(cell, "VENV_PYTHON", pathlib.Path(sys.executable))
    monkeypatch.setattr(cell, "PLATFORM_LAST", PLATFORM_LAST)
    (work / "7OW6.cif").write_text(writer["write_cif"](crystal_rows()))
    (work / "7OW5.cif").write_text(writer["write_cif"](crystal_rows(peptide="VVVGAGGVGK")))
    stubs = tmp_path / "stubs"
    (stubs / "esm" / "models" / "esmfold2").mkdir(parents=True)
    (stubs / "torch.py").write_text(textwrap.dedent(FAKE_TORCH))
    for pkg in (stubs / "esm", stubs / "esm" / "models"):
        (pkg / "__init__.py").write_text("")
    (stubs / "esm" / "models" / "esmfold2" / "__init__.py").write_text(FAKE_ESM)
    monkeypatch.setenv("PYTHONPATH", str(stubs))
    monkeypatch.setenv("FAKE_KAGGLE", str(KAGGLE))
    monkeypatch.setenv("FAKE_CRYSTAL_T", str(work / "7OW6.cif"))
    monkeypatch.setenv("FAKE_CRYSTAL_D", str(work / "7OW5.cif"))
    monkeypatch.delenv("FAKE_MODE", raising=False)
    monkeypatch.delenv("FAKE_MAX_RESIDUES", raising=False)
    return cell


def summary_of(cell: Any) -> dict[str, Any]:
    summary: dict[str, Any] = json.loads(cell.SUMMARY.read_text())
    return summary


def residues_of(cell: Any, rows: list[Any]) -> list[dict[str, Any]]:
    return list(cell.parse_residues(writer["write_cif"](rows)))


def test_fitted_deviations_give_one_distance_per_residue() -> None:
    cell = load("cell14_esmfold2_paired")
    rng = np.random.default_rng(2)
    true = rng.normal(size=(12, 3)) * 5
    fit = np.arange(12) < 8
    rest = ~fit
    moved = true.copy()
    moved[9] += np.array([3.0, 0.0, 0.0])
    deviations = cell.fitted_deviations(moved, true, fit, rest)
    assert list(np.round(deviations, 6)) == [0.0, 3.0, 0.0, 0.0]
    assert cell.fitted_rmsd(moved, true, fit, rest) == pytest.approx(1.5)


# ------------------------------------------------------------------ the rule


def fold_row(which: str, seed: int, displaced: bool, ok: bool = True) -> dict[str, Any]:
    return {"name": which, "seed": seed, "displaced": displaced, "status": "ok" if ok else "failed"}


def rows_for(target: int, decoy: int) -> list[dict[str, Any]]:
    seeds = load("cell14_esmfold2_paired").SEEDS
    return [fold_row("T", s, i < target) for i, s in enumerate(seeds)] + [
        fold_row("D", s, i < decoy) for i, s in enumerate(seeds)
    ]


@pytest.mark.parametrize(
    ("target", "decoy", "call"),
    [
        (5, 0, "depends"),
        (3, 0, "depends"),
        (0, 4, "depends"),
        (5, 5, "does not depend"),
        (0, 0, "does not depend"),
        (4, 3, "does not depend"),
        (2, 0, "unresolved"),
        (4, 2, "unresolved"),
    ],
)
def test_dependence_call_follows_the_stated_rule(target: int, decoy: int, call: str) -> None:
    cell = load("cell14_esmfold2_paired")
    assert cell.dependence_call(rows_for(target, decoy)) == call


def test_dependence_call_needs_every_fold() -> None:
    cell = load("cell14_esmfold2_paired")
    rows = rows_for(5, 0)
    rows[-1]["status"] = "failed"
    assert cell.dependence_call(rows) == "unresolved"
    assert cell.displaced_fractions(rows) == {"T": (5, 5), "D": (0, 4)}


def test_noise_floor_gives_mean_sd_and_paired_difference() -> None:
    cell = load("cell14_esmfold2_paired")
    rows = []
    for seed, t, d in [(101, 0.50, 0.40), (102, 0.60, 0.40), (103, 0.55, 0.40)]:
        for which, value in (("T", t), ("D", d)):
            rows.append(
                {
                    "name": which,
                    "seed": seed,
                    "status": "ok",
                    "ipsae_mhc_to_peptide": value,
                    "ipsae_peptide_to_mhc": value + 0.3,
                }
            )
    floor = cell.noise_floor(rows)["ipsae_mhc_to_peptide"]
    assert floor["target"]["mean"] == pytest.approx(0.55)
    assert floor["target"]["sd"] == pytest.approx(0.05)
    assert floor["decoy"]["sd"] == pytest.approx(0.0)
    assert floor["paired_difference"]["mean"] == pytest.approx(0.15)
    assert floor["paired_seeds"] == 3
    assert cell.noise_floor([])["ipsae_mhc_to_peptide"]["paired_seeds"] == 0


# -------------------------------------------------------------- the constructs


def residues_from(cell: Any, peptide: str | None = None, skip: Any = ()) -> list[dict[str, Any]]:
    return list(cell.parse_residues(writer["write_cif"](crystal_rows(peptide=peptide, skip=skip))))


def test_build_construct_makes_platform_plus_peptide(cell14: Any) -> None:
    target = cell14.build_construct(residues_from(cell14), "T")
    decoy = cell14.build_construct(residues_from(cell14, peptide="VVVGAGGVGK"), "D")
    assert [c["id"] for c in target["chain_data"]] == ["A", "C"]
    assert sum(len(c["residues"]) for c in target["chain_data"]) == 12 + 10
    assert target["pdb_id"] == "7OW6"
    assert decoy["chain_data"][1]["sequence"] == "VVVGAGGVGK"


def test_build_construct_refuses_the_wrong_peptide_a_missing_chain_and_no_backbone(
    cell14: Any,
) -> None:
    with pytest.raises(cell14.StructureError, match="expected VVVGAGGVGK"):
        cell14.build_construct(residues_from(cell14), "D")
    without_c = [r for r in residues_from(cell14) if r["chain"] != "C"]
    with pytest.raises(cell14.StructureError, match="chain 'C' not found"):
        cell14.build_construct(without_c, "T")
    broken = residues_from(cell14)
    broken[2]["atoms"].pop("C")
    with pytest.raises(cell14.StructureError, match="without backbone atoms"):
        cell14.build_construct(broken, "T")


def test_build_construct_counts_gaps(cell14: Any) -> None:
    construct = cell14.build_construct(residues_from(cell14, skip=(("A", 5),)), "T")
    assert construct["chain_data"][0]["gaps"] == 1


# -------------------------------------------------------------------- the cell


def test_fetch_crystal_reads_downloads_and_reports_a_failure(
    cell14: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    assert "ATOM" in cell14.fetch_crystal("7OW6")
    (cell14.WORK / "7OW6.cif").unlink()

    class Reply:
        def __enter__(self) -> "Reply":
            return self

        def __exit__(self, *_a: object) -> None:
            return None

        def read(self) -> bytes:
            return b"ATOM downloaded"

    monkeypatch.setattr(cell14.urllib.request, "urlopen", lambda *_a, **_k: Reply())
    assert cell14.fetch_crystal("7OW6") == "ATOM downloaded"

    def refuse(*_a: object, **_k: object) -> None:
        reason = "blocked"
        raise urllib.error.URLError(reason)

    (cell14.WORK / "7OW6.cif").unlink()
    monkeypatch.setattr(cell14.urllib.request, "urlopen", refuse)
    assert cell14.fetch_crystal("7OW6") is None
    assert "Could not download" in capsys.readouterr().out


def test_cell14_finds_that_the_outcome_depends_on_residue_six(
    cell14: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "target_displaced")
    assert cell14.main() == 0
    out = capsys.readouterr().out
    assert "Displaced folds: target 5 of 5, decoy 0 of 5" in out
    assert "Overall: depends." in out
    summary = summary_of(cell14)
    assert len(summary["folds"]) == 10
    assert all(len(f["peptide_deviation"]) == 10 for f in summary["folds"])
    assert "ipSAE MHC to peptide: target" in out
    assert len(np.load(cell14.ARRAYS).files) == 10


def test_cell14_finds_no_dependence_when_both_or_neither_are_displaced(
    cell14: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    assert cell14.main() == 0
    assert summary_of(cell14)["dependence"] == "does not depend"
    monkeypatch.setenv("FAKE_MODE", "both_displaced")
    assert cell14.main() == 0
    assert summary_of(cell14)["dependence"] == "does not depend"


def test_cell14_applies_the_thresholds_on_counts(
    cell14: Any, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("FAKE_MODE", "three_of_five")
    assert cell14.main() == 0
    assert summary_of(cell14)["dependence"] == "depends"
    monkeypatch.setenv("FAKE_MODE", "two_of_five")
    assert cell14.main() == 0
    assert summary_of(cell14)["dependence"] == "unresolved"


def test_cell14_goes_on_after_a_failed_fold(
    cell14: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "fail_decoy_103")
    assert cell14.main() == 0
    assert "failed: ValueError: bad input" in capsys.readouterr().out
    assert summary_of(cell14)["dependence"] == "unresolved"


def test_cell14_stops_when_a_prediction_does_not_match(
    cell14: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "short")
    assert cell14.main() == cell14.MISMATCH
    assert "Prediction not comparable" in capsys.readouterr().out


def test_cell14_stops_when_the_model_does_not_load(
    cell14: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("FAKE_MODE", "load_fails")
    assert cell14.main() == cell14.RUN_FAILED
    assert "The model did not load" in capsys.readouterr().out


def test_cell14_stops_without_the_environment_or_a_crystal(
    cell14: Any, monkeypatch: pytest.MonkeyPatch, tmp_path: pathlib.Path
) -> None:
    monkeypatch.setattr(cell14, "fetch_crystal", lambda _pdb: None)
    assert cell14.main() == cell14.NO_CRYSTAL
    monkeypatch.setattr(cell14, "VENV_PYTHON", tmp_path / "missing" / "python")
    assert cell14.main() == cell14.NO_ENVIRONMENT


def test_cell14_stops_on_a_crystal_that_is_not_usable(
    cell14: Any, capsys: pytest.CaptureFixture[str]
) -> None:
    (cell14.WORK / "7OW5.cif").write_text(writer["write_cif"](crystal_rows()))
    assert cell14.main() == cell14.MISMATCH
    assert "Crystal not usable" in capsys.readouterr().out


def test_cell14_reports_a_timeout_a_silent_child_and_no_gpu(
    cell14: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def too_slow(*_a: object, **_k: object) -> None:
        command = "x"
        raise subprocess.TimeoutExpired(command, 1)

    monkeypatch.setattr(cell14.subprocess, "run", too_slow)
    assert cell14.main() == cell14.RUN_FAILED
    assert "went past" in capsys.readouterr().out
    monkeypatch.setattr(cell14.subprocess, "run", lambda *_a, **_k: None)
    assert cell14.main() == cell14.RUN_FAILED
    assert "wrote no summary" in capsys.readouterr().out

    def no_gpu(*_a: object, **_k: object) -> None:
        cell14.FOLD_SUMMARY.write_text(json.dumps({"cuda": False}))

    monkeypatch.setattr(cell14.subprocess, "run", no_gpu)
    assert cell14.main() == cell14.NO_GPU


def test_cell14_stops_when_no_fold_finished(
    cell14: Any, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    def none_done(*_a: object, **_k: object) -> None:
        cell14.FOLD_SUMMARY.write_text(json.dumps({"cuda": True, "rungs": {}}))

    monkeypatch.setattr(cell14.subprocess, "run", none_done)
    assert cell14.main() == cell14.RUN_FAILED
    assert "No fold finished" in capsys.readouterr().out

"""Cell 15 -- the displaced peptide against free pMHC crystals.

Cell 14 compared ESMFold2 predictions of the platform + peptide construct with
the TCR-bound crystals 7OW6 (G12D) and 7OW5 (wild type). Residues 5 to 7 of the
peptide sat 1.5 to 4.2 A from those crystals in 9 of 10 folds. Both crystals
hold a TCR, so that position may be a real free-state shape and not an error.
This cell compares the same predictions with free pMHC crystals that hold no
TCR: 7OW4 (G12D) and 7OW3 (wild type), which have four copies of the complex
each.

Constructs and seeds are those of cell 14: HLA platform (chain A, residues 1 to
180) + peptide (chain C) from 7OW6 and 7OW5, seeds 101 to 105, 20 loops, 100
sampling steps, PyTorch deterministic mode. Folds are reproducible across
sessions in deterministic mode, so these folds equal the cell 14 folds.

Missing residues (amendment A16). A residue is recorded when the crystal file
holds a CA atom for it. In 7OW4 residues 5 and 6 are missing in all four
copies; in 7OW3 two copies lack residues 5 to 7. A copy is usable only if
residues 5, 6 and 7 are all recorded. Each prediction is fitted on the platform
CA atoms paired with a copy by residue type (the numbering shift between the
files is found from the sequence) and compared with that copy over the recorded
peptide residues. A wild-type fold is displaced if the largest CA deviation over
residues 5 to 7 from the closest usable copy is above 2.0 A.

Rule, from amendments A15 and A16 and fixed before the run. The G12D arm has no
usable copy, so it is not testable and is not counted. The decision uses the
five wild-type folds. The copy spread is the largest deviation at residues 5 to
7 between any two usable copies, after fitting on the shared platform.
- Fewer than two usable wild-type copies, a spread above 2.0 A, or a wild-type
  fold that did not finish: case 3.
- At most 1 of 5 wild-type folds displaced: case 1. The displacement is a
  TCR-bound shape, not an error. Platform-only is kept.
- At least 4 of 5 displaced: case 2. The model is wrong at residue 6 in the free
  state too. Platform-only is compared with platform + beta-2 microglobulin next.
- Anything else: case 3, unresolved. Platform-only is kept and the limit is
  stated.

Reported, not part of the rule: the recorded residues, B-factor and occupancy
of every peptide copy next to the platform mean, and a comparison with free
10-mer structures of other KRAS G12 variants (8K4T, 8K4V, 8K50, 9WVE, 9WVF).
Those use the backbone only; the residue-6 side chain differs.

Data audit, run before any fold and not part of the rule. It prints, for every
crystal copy, how many platform residues match the construct by letter and the
numbering shift used. It compares the construct crystal itself with each free
copy as a control: the anchor residues (1 to 3 and 9 to 10) should agree, and a
largest gap above 2.0 A there stops the cell, as that points at the code or the
files. All residues are printed. It checks the platform
superposition RMSD against a closed-form calculation and, if installed,
Biopython. A free copy below the 0.9 shared-residue floor stops the cell.

Needs cell 8 first and internet for the crystals (or the `.cif` files in the
work folder). Accelerator **on**. About 20 minutes on a T4 after the model
loads. Writes `esm_free.json` in `/kaggle/working/esmfold2`.
"""

import itertools
import json
import math
import subprocess
import sys
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np

NO_ENVIRONMENT = 4
NO_GPU = 5
RUN_FAILED = 6
NO_CRYSTAL = 7
MISMATCH = 8

MODEL_ID = "biohub/ESMFold2.1"
TIMEOUT_SECONDS = 5400
SEEDS = [101, 102, 103, 104, 105]
CRYSTALS = {"T": "7OW6", "D": "7OW5"}
FREE = {"T": "7OW4", "D": "7OW3"}
PEPTIDES = {"T": "VVVGADGVGK", "D": "VVVGAGGVGK"}
LABELS = {"T": "target (G12D)", "D": "decoy (wild type)"}
PLATFORM_LAST = 180
SEGMENT = slice(4, 7)
DISPLACED_ABOVE = 2.0
SPREAD_LIMIT = 2.0
KEPT_AT_MOST = 1
TEST_AT_LEAST = 4
SUPPLEMENTARY = {
    "8K4T": "G12C",
    "8K4V": "G12R",
    "8K50": "G12V",
    "9WVE": "G12A",
    "9WVF": "G12S",
}
PEPTIDE_LENGTH = 10
MIN_PEPTIDE_RESIDUES = 3
MIN_HEAVY = 150
MIN_COPIES = 2
MIN_SHARED = 0.9
CONTACT = 8.0
MAX_SHIFT = 50
SUPERPOSITION_TOLERANCE = 1e-3
ANCHORS = (0, 1, 2, 8, 9)
THREE_TO_ONE = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}


class StructureError(ValueError):
    """The crystal or the prediction cannot be used as described."""


def _number(value: str | None) -> float:
    """Return a float from a file field, or NaN when it is absent or not a number."""
    try:
        return float(value) if value is not None else math.nan
    except ValueError:
        return math.nan


def parse_residues(text: str) -> list[dict[str, Any]]:
    """Residues of the first model of an mmCIF file, in file order.

    Reads only `ATOM` rows. For alternate locations the first one seen is kept.
    Each residue is `{"chain", "number", "name", "atoms": {name: xyz}}`.
    """
    columns: list[str] = []
    residues: list[dict[str, Any]] = []
    key: tuple[str, str, str] | None = None
    model: str | None = None
    alt_kept: dict[str, str] = {}
    in_header = False
    for line in text.splitlines():
        if line.startswith("_atom_site."):
            columns.append(line.split(".", 1)[1].strip())
            in_header = True
            continue
        if not line.startswith("ATOM"):
            if in_header and columns and line.strip() == "#":
                break
            continue
        row = dict(zip(columns, line.split(), strict=False))
        this_model = row.get("pdbx_PDB_model_num", "1")
        if model is None:
            model = this_model
        if this_model != model:
            break
        alt = row.get("label_alt_id", ".")
        atom = row["label_atom_id"].strip('"')
        chain = row.get("auth_asym_id", row.get("label_asym_id", "?"))
        number = row.get("auth_seq_id", row.get("label_seq_id", "0"))
        icode = row.get("pdbx_PDB_ins_code", "?")
        if alt not in (".", "?"):
            kept = alt_kept.setdefault(f"{chain}{number}{icode}", alt)
            if kept != alt:
                continue
        this_key = (chain, number, icode)
        if this_key != key:
            residues.append(
                {
                    "chain": chain,
                    "number": int(number),
                    "name": row["label_comp_id"],
                    "atoms": {},
                    "b": {},
                    "occ": {},
                }
            )
            key = this_key
        xyz = [float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])]
        residues[-1]["atoms"][atom] = np.array(xyz)
        residues[-1]["b"][atom] = _number(row.get("B_iso_or_equiv"))
        residues[-1]["occ"][atom] = _number(row.get("occupancy"))
    return residues


def one_letter(residues: list[dict[str, Any]]) -> str:
    """One-letter sequence of a residue list (`X` for anything unknown)."""
    return "".join(THREE_TO_ONE.get(r["name"], "X") for r in residues)


def kabsch(moving: np.ndarray, fixed: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Rotation and translation that move `moving` onto `fixed` (least squares)."""
    mc, fc = moving.mean(axis=0), fixed.mean(axis=0)
    h = (moving - mc).T @ (fixed - fc)
    u, _s, vt = np.linalg.svd(h)
    sign = np.sign(np.linalg.det(vt.T @ u.T))
    fix = np.diag([1.0, 1.0, sign or 1.0])
    rotation = vt.T @ fix @ u.T
    return rotation, fc - rotation @ mc


FOLD_SCRIPT = """
import json
import os
import sys
import time
import traceback
from pathlib import Path

os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")

import numpy as np

work = Path(sys.argv[1])
model_id = sys.argv[2]
rungs = json.loads((work / "esm_free_rungs.json").read_text())
out = {"model_id": model_id, "rungs": {}}


def save():
    (work / "esm_free_fold.json").write_text(json.dumps(out, indent=2))


import torch

out["torch"] = torch.__version__
out["cuda"] = bool(torch.cuda.is_available())
if out["cuda"]:
    props = torch.cuda.get_device_properties(0)
    out["gpu"] = props.name
    out["gpu_memory_gib"] = round(props.total_memory / 2**30, 1)
save()

from esm.models.esmfold2 import (
    ESMFold2InputBuilder,
    EsmFold2Model,
    ProteinInput,
    StructurePredictionInput,
)

try:
    model = EsmFold2Model.from_pretrained(model_id, device="cuda").eval()
except Exception as exc:
    out["load_error"] = f"{type(exc).__name__}: {exc}"
    save()
    sys.exit(0)

builder = ESMFold2InputBuilder()


def is_oom(exc):
    return "out of memory" in str(exc).lower() or type(exc).__name__ == "OutOfMemoryError"


for rung in rungs:
    name = rung["key"]
    seed = rung["seed"]
    spi = StructurePredictionInput(
        sequences=[ProteinInput(id=c["id"], sequence=c["sequence"]) for c in rung["chains"]]
    )
    try:
        torch.cuda.empty_cache()
        torch.cuda.reset_peak_memory_stats()
        torch.use_deterministic_algorithms(True, warn_only=True)
        start = time.monotonic()
        r = builder.fold(
            model, spi, num_loops=20, num_sampling_steps=100, num_diffusion_samples=1, seed=seed
        )
        seconds = round(time.monotonic() - start, 1)
        (work / f"esm_free_{name}.cif").write_text(r.complex.to_mmcif())
        out["rungs"][name] = {
            "ok": True,
            "seconds": seconds,
            "peak_gib": round(torch.cuda.max_memory_allocated() / 2**30, 2),
            "ptm": float(r.ptm),
            "iptm": float(r.iptm),
        }
    except Exception as exc:
        oom = is_oom(exc)
        out["rungs"][name] = {
            "ok": False,
            "oom": oom,
            "error": f"{type(exc).__name__}: {str(exc)[:300]}",
            "trace": traceback.format_exc()[-1200:],
        }
        save()
        if oom:
            break
    finally:
        torch.use_deterministic_algorithms(False)
        torch.cuda.empty_cache()
    save()
save()
"""

_WORKING = Path("/kaggle/working")
_BASE = _WORKING if _WORKING.is_dir() else Path.cwd()
VENV_PYTHON = _BASE / "esm-venv" / "bin" / "python"
WORK = _BASE / "esmfold2"
SCRIPT = WORK / "free_run.py"
RUNGS_FILE = WORK / "esm_free_rungs.json"
SUMMARY = WORK / "esm_free.json"
FOLD_SUMMARY = WORK / "esm_free_fold.json"


# ------------------------------------------------------------- the constructs


def build_construct(residues: list[dict[str, Any]], which: str) -> dict[str, Any]:
    """Return the platform + peptide construct of one crystal.

    Raises StructureError when a chain is missing, the peptide is not the
    expected one, or a residue lacks backbone atoms.
    """
    present = sorted({str(r["chain"]) for r in residues})
    chains = []
    for chain, last in (("A", PLATFORM_LAST), ("C", None)):
        found = [
            r for r in residues if r["chain"] == chain and (last is None or r["number"] <= last)
        ]
        if not found:
            msg = f"chain {chain!r} not found in {CRYSTALS[which]}; chains present: {present}"
            raise StructureError(msg)
        if any(a not in r["atoms"] for r in found for a in ("N", "CA", "C")):
            msg = f"chain {chain} of {CRYSTALS[which]} has residues without backbone atoms"
            raise StructureError(msg)
        numbers = [r["number"] for r in found]
        gaps = max(numbers) - min(numbers) + 1 - len(numbers)
        chains.append({"id": chain, "residues": found, "sequence": one_letter(found), "gaps": gaps})
    peptide = chains[1]["sequence"]
    if peptide != PEPTIDES[which]:
        msg = f"chain C of {CRYSTALS[which]} reads {peptide}, expected {PEPTIDES[which]}"
        raise StructureError(msg)
    return {"name": which, "label": LABELS[which], "pdb_id": CRYSTALS[which], "chain_data": chains}


# ------------------------------------------------------------ the free copies


def is_peptide_chain(residues: list[dict[str, Any]], expected: str, skip: tuple[int, ...]) -> bool:
    """Return whether a chain is a peptide: short, numbered 1 to 10, matching `expected`."""
    if not MIN_PEPTIDE_RESIDUES <= len(residues) <= PEPTIDE_LENGTH + 2:
        return False
    for r in residues:
        number = r["number"]
        if not 1 <= number <= len(expected):
            return False
        if number not in skip and THREE_TO_ONE.get(r["name"], "X") != expected[number - 1]:
            return False
    return True


def recorded_text(numbers: list[int]) -> str:
    """Residue numbers as ranges, for example `1-4, 7-10`."""
    runs = []
    for _key, group in itertools.groupby(enumerate(numbers), lambda pair: pair[1] - pair[0]):
        run = [n for _i, n in group]
        runs.append(f"{run[0]}-{run[-1]}" if len(run) > 1 else str(run[0]))
    return ", ".join(runs) or "none"


def find_copies(
    residues: list[dict[str, Any]], label: str, expected: str, skip: tuple[int, ...] = ()
) -> tuple[list[dict[str, Any]], list[str]]:
    """Return every copy of a free pMHC crystal, and notes.

    A peptide chain is a short chain that matches `expected` at the residue
    numbers it records (except the numbers in `skip`). Its heavy chain is the
    long chain with the most CA atoms within 8 A of it. A copy is usable if CA
    atoms of peptide residues 5, 6 and 7 are all recorded. Raises StructureError
    when no peptide or heavy chain exists or two peptide chains claim one heavy
    chain.
    """
    by_chain: dict[str, list[dict[str, Any]]] = {}
    for residue in residues:
        by_chain.setdefault(str(residue["chain"]), []).append(residue)
    peptides = [c for c, rs in by_chain.items() if is_peptide_chain(rs, expected, skip)]
    heavies = [c for c, rs in by_chain.items() if len(rs) >= MIN_HEAVY]
    if not peptides:
        msg = f"no chain of {label} matches the peptide {expected}; chains: {sorted(by_chain)}"
        raise StructureError(msg)
    if not heavies:
        msg = f"no chain of {label} has {MIN_HEAVY} residues or more"
        raise StructureError(msg)
    copies: list[dict[str, Any]] = []
    notes: list[str] = []
    claimed: dict[str, str] = {}
    for chain in peptides:
        peptide = np.full((len(expected), 3), np.nan)
        bfactor = np.full(len(expected), np.nan)
        occupancy = math.nan
        for r in by_chain[chain]:
            if "CA" not in r["atoms"]:
                notes.append(f"{label} peptide chain {chain} residue {r['number']} has no CA atom")
                continue
            peptide[r["number"] - 1] = r["atoms"]["CA"]
            bfactor[r["number"] - 1] = r["b"].get("CA", math.nan)
            occupancy = np.nanmin([occupancy, *r["occ"].values()])
        recorded = ~np.isnan(peptide[:, 0])
        best, best_count = "", 0
        for heavy in heavies:
            ca = np.array([r["atoms"]["CA"] for r in by_chain[heavy] if "CA" in r["atoms"]])
            distance = np.linalg.norm(peptide[recorded][:, None, :] - ca[None, :, :], axis=2)
            count = int((distance < CONTACT).sum())
            if count > best_count:
                best, best_count = heavy, count
        if not best:
            msg = f"peptide chain {chain} of {label} touches no heavy chain"
            raise StructureError(msg)
        if best in claimed:
            msg = (
                f"heavy chain {best} of {label} is claimed by peptide chains "
                f"{claimed[best]} and {chain}"
            )
            raise StructureError(msg)
        claimed[best] = chain
        platform = [
            r for r in by_chain[best] if r["number"] <= PLATFORM_LAST and "CA" in r["atoms"]
        ]
        heavy_ca = {
            r["number"]: (THREE_TO_ONE.get(r["name"], "X"), r["atoms"]["CA"]) for r in platform
        }
        heavy_all = {
            r["number"]: (THREE_TO_ONE.get(r["name"], "X"), r["atoms"]["CA"])
            for r in by_chain[best]
            if "CA" in r["atoms"]
        }
        platform_values = [r["b"].get("CA", math.nan) for r in platform]
        platform_values = [v for v in platform_values if not math.isnan(v)]
        platform_b = float(np.mean(platform_values)) if platform_values else math.nan
        copies.append(
            {
                "label": label,
                "heavy_chain": best,
                "peptide_chain": chain,
                "heavy": heavy_ca,
                "heavy_all": heavy_all,
                "peptide": peptide,
                "recorded": [int(n) + 1 for n in np.flatnonzero(recorded)],
                "usable": bool(recorded[SEGMENT].all()),
                "bfactor": bfactor,
                "platform_b": platform_b,
                "occupancy": float(occupancy),
            }
        )
    return copies, notes


def reference(copy: dict[str, Any]) -> dict[int, tuple[str, np.ndarray]]:
    """Every heavy-chain CA of a copy, for pairing with the construct by sequence.

    Files number the same chain differently (7OW and 9WVE from 1, 8K4T from 25), so
    pairing must not depend on the numbers. `heavy` (numbers up to the platform
    limit) is kept for the spread between copies of one file, where numbers agree.
    """
    chain: dict[int, tuple[str, np.ndarray]] = copy.get("heavy_all", copy["heavy"])
    return chain


def best_pairing(
    platform: list[dict[str, Any]], heavy: dict[int, tuple[str, np.ndarray]]
) -> tuple[int, list[tuple[int, int]]]:
    """Return the numbering shift and the (construct index, copy number) pairs.

    Files can number the same chain differently (a shift of a few places). The pairing
    is tried at shifts -MAX_SHIFT..MAX_SHIFT and the shift with most identical letters
    is used (zero wins a tie). The caller still checks the shared-residue floor.
    """
    best_shift = 0
    best: list[tuple[int, int]] = []
    for shift in sorted(range(-MAX_SHIFT, MAX_SHIFT + 1), key=abs):
        pairs = [
            (i, r["number"] + shift)
            for i, r in enumerate(platform)
            if r["number"] + shift in heavy
            and heavy[r["number"] + shift][0] == THREE_TO_ONE.get(r["name"], "X")
        ]
        if len(pairs) > len(best):
            best_shift, best = shift, pairs
    return best_shift, best


def platform_pairs(
    platform: list[dict[str, Any]], heavy: dict[int, tuple[str, np.ndarray]]
) -> list[tuple[int, int]]:
    """Pair construct platform residues with copy residues of the same letter."""
    return best_pairing(platform, heavy)[1]


def copy_deviation(
    construct: dict[str, Any], pred_ca: np.ndarray, copy: dict[str, Any]
) -> np.ndarray:
    """CA distance of each peptide residue from one copy, fitted on the platform.

    Residues the copy does not record are NaN.
    """
    platform = construct["chain_data"][0]["residues"]
    pairs = platform_pairs(platform, reference(copy))
    if len(pairs) < MIN_SHARED * len(platform):
        msg = (
            f"chain {copy['heavy_chain']} of {copy.get('label', '?')} shares {len(pairs)} of "
            f"{len(platform)} platform "
            "residues with the construct"
        )
        raise StructureError(msg)
    shared = [i for i, _n in pairs]
    true_fit = np.array([reference(copy)[n][1] for _i, n in pairs])
    rotation, shift = kabsch(pred_ca[shared], true_fit)
    moved = pred_ca[len(platform) :] @ rotation.T + shift
    return np.asarray(np.linalg.norm(moved - copy["peptide"], axis=1))


def copy_spread(copies: list[dict[str, Any]]) -> float:
    """Largest deviation at residues 5 to 7 between any two usable copies.

    Zero when fewer than two copies are usable (the rule treats that as case 3).
    """
    usable = [c for c in copies if c["usable"]]
    worst = 0.0
    for a, b in itertools.combinations(usable, 2):
        shared = [n for n in a["heavy"] if n in b["heavy"] and a["heavy"][n][0] == b["heavy"][n][0]]
        if not shared or len(shared) < MIN_SHARED * min(len(a["heavy"]), len(b["heavy"])):
            msg = (
                f"chains {a['heavy_chain']} and {b['heavy_chain']} share only "
                f"{len(shared)} residues"
            )
            raise StructureError(msg)
        rotation, shift = kabsch(
            np.array([a["heavy"][n][1] for n in shared]),
            np.array([b["heavy"][n][1] for n in shared]),
        )
        moved = a["peptide"] @ rotation.T + shift
        worst = max(worst, float(np.linalg.norm(moved - b["peptide"], axis=1)[SEGMENT].max()))
    return worst


def best_per_residue(deviations: np.ndarray) -> list[float | None]:
    """For each peptide residue the smallest deviation over copies that record it."""
    out: list[float | None] = []
    for column in deviations.T:
        values = column[~np.isnan(column)]
        out.append(round(float(values.min()), 2) if values.size else None)
    return out


def closest_usable(deviations: np.ndarray, copies: list[dict[str, Any]]) -> dict[str, Any] | None:
    """Return the usable copy with the smallest largest deviation at residues 5 to 7, or None."""
    usable = [i for i, c in enumerate(copies) if c["usable"]]
    if not usable:
        return None
    segment = deviations[usable][:, SEGMENT].max(axis=1)
    k = int(np.argmin(segment))
    best = deviations[usable[k]]
    recorded = best[~np.isnan(best)]
    return {
        "closest_copy": copies[usable[k]]["heavy_chain"],
        "segment_max_per_copy": {
            copies[i]["heavy_chain"]: round(float(m), 2)
            for i, m in zip(usable, segment, strict=True)
        },
        "peptide_ca_rmsd": float(math.sqrt(np.mean(recorded**2))),
        "displaced": bool(segment[k] > DISPLACED_ABOVE),
    }


def analyse_fold(
    construct: dict[str, Any],
    cif: str,
    copies: list[dict[str, Any]],
    extras: dict[str, list[dict[str, Any]]],
) -> dict[str, Any]:
    """Compare one prediction with every copy. Raises StructureError on a mismatch."""
    predicted = parse_residues(cif)
    sequence = "".join(c["sequence"] for c in construct["chain_data"])
    if len(predicted) != len(sequence):
        msg = (
            f"{construct['name']}: prediction has {len(predicted)} residues, "
            f"construct {len(sequence)}"
        )
        raise StructureError(msg)
    if one_letter(predicted) != sequence:
        msg = f"{construct['name']}: predicted residues do not follow the construct sequence"
        raise StructureError(msg)
    pred_ca = np.array([r["atoms"]["CA"] for r in predicted])
    deviations = np.array([copy_deviation(construct, pred_ca, c) for c in copies])
    info: dict[str, Any] = {
        "residues": len(sequence),
        "recorded_deviation": best_per_residue(deviations),
        "closest_copy": None,
        "segment_max_per_copy": {},
        "peptide_ca_rmsd": None,
        "displaced": None,
    }
    info.update(closest_usable(deviations, copies) or {})
    info["supplementary"] = {}
    for pdb, other in extras.items():
        try:
            other_dev = np.array([copy_deviation(construct, pred_ca, c) for c in other])
        except StructureError as exc:
            info["supplementary"][pdb] = {"not_comparable": str(exc)}
            continue
        info["supplementary"][pdb] = closest_usable(other_dev, other)
    return info


def rmsd_closed_form(moving: np.ndarray, fixed: np.ndarray) -> float:
    """Least-squares RMSD from singular values, with no rotation matrix involved.

    An independent route to the number `kabsch` produces, used as a check on it.
    """
    a, b = moving - moving.mean(axis=0), fixed - fixed.mean(axis=0)
    singular = np.linalg.svd(a.T @ b, compute_uv=False)
    if np.linalg.det(a.T @ b) < 0:
        singular[-1] = -singular[-1]
    value = ((a**2).sum() + (b**2).sum() - 2.0 * singular.sum()) / len(a)
    return float(math.sqrt(max(value, 0.0)))


def superposition_check(construct: dict[str, Any], copy: dict[str, Any]) -> tuple[list[str], bool]:
    """Compare the cell's superposition RMSD with two independent calculations."""
    platform = construct["chain_data"][0]["residues"]
    pairs = platform_pairs(platform, reference(copy))
    moving = np.array([platform[i]["atoms"]["CA"] for i, _n in pairs])
    fixed = np.array([reference(copy)[n][1] for _i, n in pairs])
    rotation, shift = kabsch(moving, fixed)
    ours = float(np.sqrt(np.mean(np.sum((moving @ rotation.T + shift - fixed) ** 2, axis=1))))
    closed = rmsd_closed_form(moving, fixed)
    lines = [f"   platform fit RMSD: cell {ours:.4f} A, closed form {closed:.4f} A"]
    ok = abs(ours - closed) < SUPERPOSITION_TOLERANCE
    try:
        from Bio.SVDSuperimposer import SVDSuperimposer  # type: ignore[import-not-found,unused-ignore]  # noqa: PLC0415
    except ImportError:
        lines.append("   Biopython is not installed; its check was skipped")
    else:
        sup = SVDSuperimposer()
        sup.set(fixed, moving)
        sup.run()
        theirs = float(sup.get_rms())
        lines.append(f"   platform fit RMSD: Biopython {theirs:.4f} A")
        ok = ok and abs(ours - theirs) < SUPERPOSITION_TOLERANCE
    lines.append("   superposition check: " + ("agrees" if ok else "DISAGREES"))
    return lines, ok


def crystal_control(
    construct: dict[str, Any], copies: list[dict[str, Any]]
) -> tuple[list[str], bool]:
    """Compare the construct crystal itself with the free copies, as a control.

    The TCR-bound and free crystals of one peptide should agree at the anchor
    residues (1 to 3 and 9 to 10), which sit in the groove pockets. A large gap
    there points at the code or the files, not at the biology. Every residue is
    printed; only the anchors are judged. Residues 4 and 8 border the variable
    middle and are listed, not judged: the first real run showed the deviation
    growing from about 0.3 A at the anchors to 2 A at residue 8.
    """
    pred = np.array(
        [r["atoms"]["CA"] for chain in construct["chain_data"] for r in chain["residues"]]
    )
    lines, ok = [], True
    for copy in copies:
        try:
            dev = copy_deviation(construct, pred, copy)
        except StructureError as exc:
            lines.append(f"   {copy['label']} chain {copy['heavy_chain']}: {exc}")
            ok = False
            continue
        anchors = [float(dev[i]) for i in ANCHORS if i < len(dev) and not math.isnan(dev[i])]
        every = [f"{d:.1f}" if not math.isnan(d) else "-" for d in dev]
        worst = max(anchors, default=0.0)
        good = worst <= DISPLACED_ABOVE
        ok = ok and good
        lines.append(
            f"   {copy['label']} chain {copy['heavy_chain']}: anchors (1-3, 9-10) largest "
            f"{worst:.2f} A; all residues {every} " + ("" if good else "<-- CONTROL FAILED")
        )
    return lines, ok


def audit_data(
    constructs: list[dict[str, Any]],
    copies: dict[str, list[dict[str, Any]]],
    extras: dict[str, list[dict[str, Any]]],
) -> tuple[list[str], bool]:
    """Check the files and the geometry code before any fold is run."""
    lines = ["Data audit (before the folds):"]
    ok = True
    for construct in constructs:
        which = construct["name"]
        platform = construct["chain_data"][0]["residues"]
        lines.append(
            f" Construct {which} ({construct['pdb_id']}): {len(platform)} platform residues"
        )
        groups = [("free", copies[which])]
        if which == "T":
            groups += [("report-only", c) for c in extras.values()]
        for kind, group in groups:
            for copy in group:
                shift, pairs = best_pairing(platform, reference(copy))
                share = len(pairs) / len(platform)
                floor = share >= MIN_SHARED
                if kind == "free" and not floor:
                    ok = False
                lines.append(
                    f"   {copy['label']} chain {copy['heavy_chain']} ({kind}): "
                    f"{len(pairs)} of {len(platform)} same-letter ({share:.0%}), shift {shift}"
                    + ("" if floor else " <-- below the floor")
                )
        control, good = crystal_control(construct, copies[which])
        lines.append(f" Control, {construct['pdb_id']} against the free copies:")
        lines.extend(control)
        ok = ok and good
        shared = [c for c in copies[which] if len(platform_pairs(platform, reference(c))) > 0]
        if shared:
            check, same = superposition_check(construct, shared[0])
            lines.extend(check)
            ok = ok and same
    lines.append("Data audit: " + ("passed" if ok else "FAILED; no fold was run"))
    return lines, ok


class Stop(Exception):  # noqa: N818
    """The cell cannot go on; `status` is its exit code."""

    def __init__(self, status: int, message: str) -> None:
        """Print the reason and keep the exit code."""
        super().__init__(message)
        print(message)
        self.status = status


# ----------------------------------------------------------------- the cell


def fetch_crystal(pdb_id: str) -> str | None:
    """Read a crystal from the work folder, or download it."""
    path = WORK / f"{pdb_id}.cif"
    if not path.exists():
        url = f"https://files.rcsb.org/download/{pdb_id}.cif"
        try:
            with urllib.request.urlopen(url, timeout=60) as response:
                path.write_bytes(response.read())
        except OSError as exc:
            print(f"Could not download {url}: {exc}")
            print(f"Place the file at {path} and run the cell again.")
            return None
    return path.read_text(encoding="utf-8", errors="replace")


def run_fold(constructs: list[dict[str, Any]]) -> dict[str, Any]:
    """Run the fold child process over every (seed, construct) and return its summary."""
    FOLD_SUMMARY.unlink(missing_ok=True)
    SUMMARY.unlink(missing_ok=True)
    SCRIPT.write_text(FOLD_SCRIPT, encoding="utf-8")
    payload = [
        {
            "key": f"{c['name']}_s{seed}",
            "seed": seed,
            "chains": [{"id": ch["id"], "sequence": ch["sequence"]} for ch in c["chain_data"]],
        }
        for seed in SEEDS
        for c in constructs
    ]
    RUNGS_FILE.write_text(json.dumps(payload), encoding="utf-8")
    command = [str(VENV_PYTHON), str(SCRIPT), str(WORK), MODEL_ID]
    try:
        subprocess.run(command, text=True, timeout=TIMEOUT_SECONDS, check=False)
    except subprocess.TimeoutExpired:
        message = f"The run went past {TIMEOUT_SECONDS} s and was stopped."
        raise Stop(RUN_FAILED, message) from None
    if not FOLD_SUMMARY.exists():
        raise Stop(RUN_FAILED, "The fold wrote no summary; its output is above.")
    info: dict[str, Any] = json.loads(FOLD_SUMMARY.read_text(encoding="utf-8"))
    if not info.get("cuda"):
        raise Stop(NO_GPU, "No GPU is visible to PyTorch in the esm environment.")
    if "load_error" in info:
        raise Stop(RUN_FAILED, f"The model did not load: {info['load_error']}")
    return info


def compare_folds(
    fold_info: dict[str, Any],
    constructs: list[dict[str, Any]],
    copies: dict[str, list[dict[str, Any]]],
    extras: dict[str, list[dict[str, Any]]],
) -> list[dict[str, Any]]:
    """Merge each fold result with its comparison to the free copies, or raise Stop."""
    rows: list[dict[str, Any]] = []
    for seed in SEEDS:
        for construct in constructs:
            key = f"{construct['name']}_s{seed}"
            result = fold_info["rungs"].get(key)
            row: dict[str, Any] = {
                "name": construct["name"],
                "label": construct["label"],
                "pdb_id": construct["pdb_id"],
                "seed": seed,
            }
            if result is None:
                row["status"] = "not run"
            elif not result.get("ok"):
                row["status"] = "out of memory" if result.get("oom") else "failed"
                row["error"] = result.get("error")
            else:
                cif = (WORK / f"esm_free_{key}.cif").read_text(encoding="utf-8")
                try:
                    row.update(analyse_fold(construct, cif, copies[construct["name"]], extras))
                except StructureError as exc:
                    raise Stop(MISMATCH, f"Prediction not comparable: {exc}") from None
                row.update({k: result[k] for k in ("seconds", "peak_gib", "ptm", "iptm")})
                row["status"] = "ok"
            rows.append(row)
    if not any(r["status"] == "ok" for r in rows):
        raise Stop(RUN_FAILED, "No fold finished.")
    return rows


def displaced_counts(rows: list[dict[str, Any]]) -> dict[str, tuple[int, int]]:
    """Return (displaced folds, folds with a usable reference) for the target and the decoy."""
    out = {}
    for which in ("T", "D"):
        tested = [r for r in rows if r["name"] == which and r.get("displaced") is not None]
        out[which] = (sum(1 for r in tested if r["displaced"]), len(tested))
    return out


def construct_call(rows: list[dict[str, Any]], spread: float, usable: int) -> dict[str, Any]:
    """Return the case (1, 2 or 3) and its reason, by the rule in the docstring.

    `usable` is the number of usable wild-type copies. Only wild-type folds count.
    """
    decoy = [r for r in rows if r["name"] == "D"]
    if usable < MIN_COPIES:
        return {"case": 3, "reason": f"only {usable} usable wild-type copies"}
    if any(r["status"] != "ok" for r in decoy):
        return {"case": 3, "reason": "not every wild-type fold finished"}
    if spread > SPREAD_LIMIT:
        reason = f"the copy spread {spread:.2f} A is above {SPREAD_LIMIT} A"
        return {"case": 3, "reason": reason}
    displaced = sum(1 for r in decoy if r["displaced"])
    reason = f"{displaced} of {len(decoy)} wild-type folds displaced"
    if displaced <= KEPT_AT_MOST:
        return {"case": 1, "reason": reason}
    if displaced >= TEST_AT_LEAST:
        return {"case": 2, "reason": reason}
    return {"case": 3, "reason": reason}


def numbers_text(values: list[float | None], digits: int = 1) -> str:
    """Values to a fixed number of decimals, with `-` where nothing is recorded."""
    return " ".join("-" if v is None or math.isnan(v) else f"{v:.{digits}f}" for v in values)


def crystal_lines(which: str, info: dict[str, Any]) -> list[str]:
    """Lines that describe the copies of one free crystal."""
    usable = sum(1 for c in info["copies"] if c["usable"])
    spread = f"{info['spread']:.2f} A" if usable >= MIN_COPIES else "not defined"
    lines = [
        (
            f"{info['pdb_id']} ({LABELS[which]}): {len(info['copies'])} copies, {usable} usable "
            f"(residues 5 to 7 all recorded); copy spread {spread}"
        )
    ]
    for c in info["copies"]:
        lines.append(
            f"   copy {c['heavy_chain']}/{c['peptide_chain']}: peptide residues recorded "
            f"{recorded_text(c['recorded'])}; usable {'yes' if c['usable'] else 'no'}"
        )
        lines.append(
            f"      CA B-factor per residue (A^2): {numbers_text(c['bfactor'])}; "
            f"platform mean {c['platform_b']:.1f}; lowest occupancy {c['occupancy']:.2f}"
        )
    lines.extend(f"   {note}" for note in info["notes"])
    return lines


def verdict(summary: dict[str, Any]) -> list[str]:
    """Return the lines that state what the run showed."""
    lines = [f"GPU: {summary.get('gpu', '?')}; seeds {SEEDS}"]
    for which, info in summary["crystals"].items():
        lines.extend(crystal_lines(which, info))
    for r in summary["folds"]:
        head = f"{r['label']} {r['pdb_id']} seed {r['seed']}"
        if r["status"] != "ok":
            detail = f": {r['error']}" if r.get("error") else ""
            lines.append(f"{head}: {r['status']}{detail}")
            continue
        if r["displaced"] is None:
            state = "not testable: no usable copy"
            lines.append(
                f"{head}: {r['seconds']:.0f} s; {state}; ptm {r['ptm']:.3f}, iptm {r['iptm']:.3f}"
            )
        else:
            state = "displaced" if r["displaced"] else "free-crystal-like"
            lines.append(
                f"{head}: {r['seconds']:.0f} s; closest copy {r['closest_copy']}, "
                f"peptide CA RMSD {r['peptide_ca_rmsd']:.2f} A ({state}); "
                f"ptm {r['ptm']:.3f}, iptm {r['iptm']:.3f}"
            )
        lines.append(
            "   CA deviation per residue, smallest over copies that record it (A): "
            + numbers_text(r["recorded_deviation"])
        )
        if r["segment_max_per_copy"]:
            per_copy = ", ".join(f"{c} {m:.1f}" for c, m in r["segment_max_per_copy"].items())
            lines.append(f"   largest deviation at residues 5 to 7 per usable copy (A): {per_copy}")
    counts = summary["displaced"]
    target = "not testable" if not counts["T"][1] else f"{counts['T'][0]} of {counts['T'][1]}"
    lines.append(
        f"Wild-type folds displaced: {counts['D'][0]} of {counts['D'][1]}. G12D folds: {target}"
    )
    lines.append(f"Copy spread, wild type: {summary['spread']:.2f} A")
    lines.extend(supplementary_lines(summary))
    call = summary["call"]
    meaning = {
        1: "The displacement is a TCR-bound shape, not an error. Platform-only is kept.",
        2: (
            "The model is wrong at residue 6 in the free state too. Platform-only is compared "
            "with platform + beta-2 microglobulin next."
        ),
        3: "Unresolved. Platform-only is kept and the limit is stated.",
    }[call["case"]]
    lines.append(f"Overall: case {call['case']} ({call['reason']}). {meaning}")
    return lines


def supplementary_lines(summary: dict[str, Any]) -> list[str]:
    """Report-only lines for the free 10-mer structures of other G12 variants."""
    lines = ["Other free 10-mer structures (backbone only, report only, not part of the rule):"]
    for pdb, info in summary["supplementary"].items():
        head = f"   {pdb} ({info['variant']}): "
        if not info["usable"]:
            lines.append(head + info["note"])
            continue
        parts = []
        for which, name in (("T", "G12D"), ("D", "wild-type")):
            folds = [
                r["supplementary"][pdb]
                for r in summary["folds"]
                if r["name"] == which
                and r["status"] == "ok"
                and "displaced" in (r["supplementary"].get(pdb) or {})
            ]
            if folds:
                shown = sum(1 for f in folds if f["displaced"])
                largest = [max(f["segment_max_per_copy"].values()) for f in folds]
                parts.append(f"{name} folds displaced {shown} of {len(folds)}")
                parts.append(f"{name} range {min(largest):.1f} to {max(largest):.1f} A")
        if not parts:
            reasons = {
                r["supplementary"][pdb]["not_comparable"]
                for r in summary["folds"]
                if r["status"] == "ok" and "not_comparable" in (r["supplementary"].get(pdb) or {})
            }
            parts = ["not comparable: " + "; ".join(sorted(reasons))]
        lines.append(head + f"{info['usable']} usable copies; " + "; ".join(parts))
    return lines


def load_free(
    which: str, texts: dict[str, str]
) -> tuple[dict[str, Any], dict[str, Any], list[dict[str, Any]]]:
    """Return the construct, a record of the free crystal and its copies."""
    construct = build_construct(parse_residues(texts["construct"]), which)
    found, notes = find_copies(parse_residues(texts["free"]), FREE[which], PEPTIDES[which])
    crystal = {
        "pdb_id": FREE[which],
        "copies": [
            {
                "heavy_chain": c["heavy_chain"],
                "peptide_chain": c["peptide_chain"],
                "recorded": c["recorded"],
                "usable": c["usable"],
                "bfactor": [None if math.isnan(b) else round(float(b), 1) for b in c["bfactor"]],
                "platform_b": c["platform_b"],
                "occupancy": c["occupancy"],
            }
            for c in found
        ],
        "notes": notes,
        "spread": copy_spread(found),
    }
    return construct, crystal, found


def load_supplementary() -> tuple[dict[str, list[dict[str, Any]]], dict[str, Any]]:
    """Return usable copies and a short record for each supplementary structure."""
    extras: dict[str, list[dict[str, Any]]] = {}
    record: dict[str, Any] = {}
    for pdb, variant in SUPPLEMENTARY.items():
        entry: dict[str, Any] = {"variant": variant, "usable": 0, "note": ""}
        record[pdb] = entry
        text = fetch_crystal(pdb)
        if text is None:
            entry["note"] = "not available"
            continue
        try:
            found, _notes = find_copies(parse_residues(text), pdb, PEPTIDES["D"], skip=(6,))
        except StructureError as exc:
            entry["note"] = f"not usable: {exc}"
            continue
        usable = [c for c in found if c["usable"]]
        entry["usable"] = len(usable)
        entry["copies"] = len(found)
        if usable:
            extras[pdb] = usable
        else:
            entry["note"] = f"{len(found)} copies, none records residues 5 to 7"
    return extras, record


def run() -> None:
    """Build the constructs, find the free copies, fold, compare, and apply the rule."""
    if not VENV_PYTHON.exists():
        raise Stop(NO_ENVIRONMENT, f"No esm environment at {VENV_PYTHON}. Cell 8 creates it.")
    WORK.mkdir(parents=True, exist_ok=True)
    constructs = []
    copies: dict[str, list[dict[str, Any]]] = {}
    crystals: dict[str, Any] = {}
    for which in ("T", "D"):
        texts = {}
        for kind, table in (("construct", CRYSTALS), ("free", FREE)):
            text = fetch_crystal(table[which])
            if text is None:
                raise Stop(NO_CRYSTAL, f"The crystal structure {table[which]} is not available.")
            texts[kind] = text
        try:
            construct, crystal, found = load_free(which, texts)
        except StructureError as exc:
            raise Stop(MISMATCH, f"Crystal not usable: {exc}") from None
        constructs.append(construct)
        copies[which] = found
        crystals[which] = crystal
    extras, supplementary = load_supplementary()
    audit, audit_ok = audit_data(constructs, copies, extras)
    print("\n".join(audit))
    if not audit_ok:
        raise Stop(MISMATCH, "The data audit failed. Nothing was folded.")
    fold_info = run_fold(constructs)
    rows = compare_folds(fold_info, constructs, copies, extras)
    spread = crystals["D"]["spread"]
    usable = sum(1 for c in copies["D"] if c["usable"])
    summary = {
        "seeds": SEEDS,
        "gpu": fold_info.get("gpu"),
        "gpu_memory_gib": fold_info.get("gpu_memory_gib"),
        "crystals": crystals,
        "audit": audit,
        "supplementary": supplementary,
        "folds": rows,
        "displaced": displaced_counts(rows),
        "spread": spread,
        "call": construct_call(rows, spread, usable),
    }
    SUMMARY.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("\n".join(verdict(summary)))
    print(f"Summary: {SUMMARY}")


def main() -> int:
    """Run the cell and return its exit code."""
    try:
        run()
    except Stop as stop:
        return stop.status
    return 0


if __name__ == "__main__":
    _status = main()
    if _status and "IPython" not in sys.modules:
        raise SystemExit(_status)

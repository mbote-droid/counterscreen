"""Cell 15 -- the displaced peptide against free pMHC crystals.

Cell 14 compared ESMFold2 predictions of the platform + peptide construct with
the TCR-bound crystals 7OW6 (G12D) and 7OW5 (wild type). Residues 5 to 7 of the
peptide sat 1.5 to 4.2 A from those crystals in 9 of 10 folds. Both crystals
hold a TCR, so that position may be a real free-state shape and not an error.
This cell compares the same predictions with free pMHC crystals that hold no
TCR: 7OW4 (G12D) and 7OW3 (wild type), which have several copies of the
complex each.

Constructs and seeds are those of cell 14: HLA platform (chain A, residues 1 to
180) + peptide (chain C) from 7OW6 and 7OW5, seeds 101 to 105, 20 loops, 100
sampling steps, PyTorch deterministic mode. Folds are reproducible across
sessions in deterministic mode, so these folds equal the cell 14 folds.

Each prediction is fitted on the platform CA atoms shared with a crystal copy
(same residue number and residue type) and compared with that copy over the ten
peptide residues. A prediction is displaced if the largest CA deviation over
peptide residues 5 to 7 from the closest copy is above 2.0 A. The closest copy
is the one with the smallest such deviation.

Rule, from amendment A15 and fixed before the run. The copy spread is the
largest deviation at residues 5 to 7 between any two copies of one crystal,
after fitting on the shared platform. Let n be the number of displaced folds
out of ten.
- If the copy spread is above 2.0 A, or a fold did not finish: case 3.
- n at most 2: case 1. The displacement is a TCR-bound shape, not an error.
  Platform-only is kept.
- n at least 8: case 2. The model is wrong at residue 6 in the free state too.
  Platform-only is compared with platform + beta-2 microglobulin next.
- Anything else: case 3, unresolved. Platform-only is kept and the limit is
  stated.

Needs cell 8 first and internet for the four crystals (or `7OW6.cif`,
`7OW5.cif`, `7OW4.cif`, `7OW3.cif` in the work folder). Accelerator **on**.
About 20 minutes on a T4 after the model loads. Writes `esm_free.json` in
`/kaggle/working/esmfold2`.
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
KEPT_AT_MOST = 2
TEST_AT_LEAST = 8
MIN_HEAVY = 150
MIN_COPIES = 2
MIN_SHARED = 0.9
CONTACT = 8.0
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
                {"chain": chain, "number": int(number), "name": row["label_comp_id"], "atoms": {}}
            )
            key = this_key
        xyz = [float(row["Cartn_x"]), float(row["Cartn_y"]), float(row["Cartn_z"])]
        residues[-1]["atoms"][atom] = np.array(xyz)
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


def find_copies(
    residues: list[dict[str, Any]], which: str
) -> tuple[list[dict[str, Any]], list[str]]:
    """Return the usable copies of a free pMHC crystal, and notes on skipped ones.

    A peptide chain is one whose sequence reads the expected peptide. Its heavy
    chain is the long chain with the most CA atoms within 8 A of it. Raises
    StructureError when no peptide or heavy chain exists or two peptide chains
    claim one heavy chain.
    """
    by_chain: dict[str, list[dict[str, Any]]] = {}
    for residue in residues:
        by_chain.setdefault(str(residue["chain"]), []).append(residue)
    peptides = [c for c, rs in by_chain.items() if one_letter(rs) == PEPTIDES[which]]
    heavies = [c for c, rs in by_chain.items() if len(rs) >= MIN_HEAVY]
    if not peptides:
        msg = f"no chain of {FREE[which]} reads {PEPTIDES[which]}; chains: {sorted(by_chain)}"
        raise StructureError(msg)
    if not heavies:
        msg = f"no chain of {FREE[which]} has {MIN_HEAVY} residues or more"
        raise StructureError(msg)
    copies: list[dict[str, Any]] = []
    notes: list[str] = []
    claimed: dict[str, str] = {}
    for chain in peptides:
        if any("CA" not in r["atoms"] for r in by_chain[chain]):
            notes.append(f"peptide chain {chain} of {FREE[which]} has no CA atoms; skipped")
            continue
        peptide = np.array([r["atoms"]["CA"] for r in by_chain[chain]])
        best, best_count = "", 0
        for heavy in heavies:
            ca = np.array([r["atoms"]["CA"] for r in by_chain[heavy] if "CA" in r["atoms"]])
            distance = np.linalg.norm(peptide[:, None, :] - ca[None, :, :], axis=2)
            count = int((distance < CONTACT).sum())
            if count > best_count:
                best, best_count = heavy, count
        if not best:
            msg = f"peptide chain {chain} of {FREE[which]} touches no heavy chain"
            raise StructureError(msg)
        if best in claimed:
            msg = (
                f"heavy chain {best} of {FREE[which]} is claimed by peptide chains "
                f"{claimed[best]} and {chain}"
            )
            raise StructureError(msg)
        claimed[best] = chain
        heavy_ca = {
            r["number"]: (THREE_TO_ONE.get(r["name"], "X"), r["atoms"]["CA"])
            for r in by_chain[best]
            if r["number"] <= PLATFORM_LAST and "CA" in r["atoms"]
        }
        copies.append(
            {"heavy_chain": best, "peptide_chain": chain, "heavy": heavy_ca, "peptide": peptide}
        )
    return copies, notes


def copy_deviation(
    construct: dict[str, Any], pred_ca: np.ndarray, copy: dict[str, Any]
) -> np.ndarray:
    """CA distance of each peptide residue from one crystal copy, fitted on the platform."""
    platform = construct["chain_data"][0]["residues"]
    shared = [
        i
        for i, r in enumerate(platform)
        if r["number"] in copy["heavy"]
        and copy["heavy"][r["number"]][0] == THREE_TO_ONE.get(r["name"], "X")
    ]
    if len(shared) < MIN_SHARED * len(platform):
        msg = (
            f"chain {copy['heavy_chain']} shares {len(shared)} of {len(platform)} platform "
            "residues with the construct"
        )
        raise StructureError(msg)
    true_fit = np.array([copy["heavy"][platform[i]["number"]][1] for i in shared])
    rotation, shift = kabsch(pred_ca[shared], true_fit)
    moved = pred_ca[len(platform) :] @ rotation.T + shift
    return np.asarray(np.linalg.norm(moved - copy["peptide"], axis=1))


def copy_spread(copies: list[dict[str, Any]], which: str) -> float:
    """Largest deviation at residues 5 to 7 between any two copies of one crystal.

    Raises StructureError when fewer than two copies are usable.
    """
    if len(copies) < MIN_COPIES:
        msg = f"only {len(copies)} usable copies in {FREE[which]}; at least {MIN_COPIES} needed"
        raise StructureError(msg)
    worst = 0.0
    for a, b in itertools.combinations(copies, 2):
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


def analyse_fold(
    construct: dict[str, Any], cif: str, copies: list[dict[str, Any]]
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
    per_copy = np.array([copy_deviation(construct, pred_ca, c) for c in copies])
    segment_max = per_copy[:, SEGMENT].max(axis=1)
    closest = int(np.argmin(segment_max))
    deviation = per_copy[closest]
    return {
        "residues": len(sequence),
        "closest_copy": copies[closest]["heavy_chain"],
        "segment_max_per_copy": {
            c["heavy_chain"]: round(float(m), 2) for c, m in zip(copies, segment_max, strict=True)
        },
        "peptide_deviation": [round(float(d), 2) for d in deviation],
        "peptide_ca_rmsd": float(math.sqrt(np.mean(deviation**2))),
        "displaced": bool(segment_max[closest] > DISPLACED_ABOVE),
    }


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
                    row.update(analyse_fold(construct, cif, copies[construct["name"]]))
                except StructureError as exc:
                    raise Stop(MISMATCH, f"Prediction not comparable: {exc}") from None
                row.update({k: result[k] for k in ("seconds", "peak_gib", "ptm", "iptm")})
                row["status"] = "ok"
            rows.append(row)
    if not any(r["status"] == "ok" for r in rows):
        raise Stop(RUN_FAILED, "No fold finished.")
    return rows


def displaced_counts(rows: list[dict[str, Any]]) -> dict[str, tuple[int, int]]:
    """Return (displaced folds, finished folds) for the target, the decoy and both."""
    out = {}
    for label, names in (("T", "T"), ("D", "D"), ("all", "TD")):
        done = [r for r in rows if r["name"] in names and r["status"] == "ok"]
        out[label] = (sum(1 for r in done if r["displaced"]), len(done))
    return out


def construct_call(rows: list[dict[str, Any]], spread: float) -> dict[str, Any]:
    """Return the case (1, 2 or 3) and its reason, by the rule in the docstring."""
    if any(r["status"] != "ok" for r in rows):
        return {"case": 3, "reason": "not every fold finished"}
    if spread > SPREAD_LIMIT:
        reason = f"the copy spread {spread:.2f} A is above {SPREAD_LIMIT} A"
        return {"case": 3, "reason": reason}
    displaced = displaced_counts(rows)["all"][0]
    if displaced <= KEPT_AT_MOST:
        return {"case": 1, "reason": f"{displaced} of {len(rows)} folds displaced"}
    if displaced >= TEST_AT_LEAST:
        return {"case": 2, "reason": f"{displaced} of {len(rows)} folds displaced"}
    return {"case": 3, "reason": f"{displaced} of {len(rows)} folds displaced"}


def verdict(summary: dict[str, Any]) -> list[str]:
    """Return the lines that state what the run showed."""
    lines = [f"GPU: {summary.get('gpu', '?')}; seeds {SEEDS}"]
    for which, info in summary["crystals"].items():
        chains = ", ".join(f"{c['heavy_chain']}/{c['peptide_chain']}" for c in info["copies"])
        lines.append(
            f"{info['pdb_id']} ({LABELS[which]}): {len(info['copies'])} copies "
            f"(heavy/peptide chains {chains}); copy spread {info['spread']:.2f} A"
        )
        lines.extend(f"   {note}" for note in info["notes"])
    for r in summary["folds"]:
        head = f"{r['label']} {r['pdb_id']} seed {r['seed']}"
        if r["status"] != "ok":
            detail = f": {r['error']}" if r.get("error") else ""
            lines.append(f"{head}: {r['status']}{detail}")
            continue
        state = "displaced" if r["displaced"] else "free-crystal-like"
        deviations = " ".join(f"{d:.1f}" for d in r["peptide_deviation"])
        lines.append(
            f"{head}: {r['seconds']:.0f} s; closest copy {r['closest_copy']}, "
            f"peptide CA RMSD {r['peptide_ca_rmsd']:.2f} A ({state}); "
            f"ptm {r['ptm']:.3f}, iptm {r['iptm']:.3f}"
        )
        lines.append(f"   peptide CA deviation per residue from the closest copy (A): {deviations}")
        per_copy = ", ".join(f"{c} {m:.1f}" for c, m in r["segment_max_per_copy"].items())
        lines.append(f"   largest deviation at residues 5 to 7 per copy (A): {per_copy}")
    counts = summary["displaced"]
    lines.append(
        f"Displaced folds: {counts['all'][0]} of {counts['all'][1]} "
        f"(target {counts['T'][0]} of {counts['T'][1]}, decoy {counts['D'][0]} of {counts['D'][1]})"
    )
    lines.append(f"Copy spread (largest over both crystals): {summary['spread']:.2f} A")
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
            constructs.append(build_construct(parse_residues(texts["construct"]), which))
            found, notes = find_copies(parse_residues(texts["free"]), which)
            spread = copy_spread(found, which)
        except StructureError as exc:
            raise Stop(MISMATCH, f"Crystal not usable: {exc}") from None
        copies[which] = found
        crystals[which] = {
            "pdb_id": FREE[which],
            "copies": [
                {"heavy_chain": c["heavy_chain"], "peptide_chain": c["peptide_chain"]}
                for c in found
            ],
            "notes": notes,
            "spread": spread,
        }
    fold_info = run_fold(constructs)
    rows = compare_folds(fold_info, constructs, copies)
    spread = max(c["spread"] for c in crystals.values())
    summary = {
        "seeds": SEEDS,
        "gpu": fold_info.get("gpu"),
        "gpu_memory_gib": fold_info.get("gpu_memory_gib"),
        "crystals": crystals,
        "folds": rows,
        "displaced": displaced_counts(rows),
        "spread": spread,
        "call": construct_call(rows, spread),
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

"""Cell 14 -- the same peptide with aspartate (G12D) and with glycine (wild type).

Cell 13 showed two outcomes for the central peptide residues of the 7OW6
peptide `VVVGADGVGK` in the platform + peptide construct: a placement close to
the crystal (about 0.4 A) and a displaced one (residues 5 to 7 off by 1.5 to
4.2 A, residue 6 the most). Residue 6 is the aspartate of G12D. This cell asks
whether the outcome depends on that residue, by folding the 7OW6 peptide and
the 7OW5 wild-type peptide `VVVGAGGVGK` with the same seeds.

Constructs: HLA platform (chain A, residues 1 to 180) + peptide (chain C), each
taken from its own crystal structure (7OW6 target, 7OW5 wild-type decoy).
Seeds 101 to 105, so ten folds of about 85 s. Every fold uses 20 loops, 100
sampling steps and PyTorch deterministic mode. Each prediction is compared with
the crystal it was built from.

A fold is called displaced if the largest CA deviation among peptide residues 5
to 7 (after fitting on chain A) is above 2.0 A. Rule, fixed before the run: the
outcome depends on the residue-6 identity if the displaced fractions of target
and decoy differ by at least 0.6 (three of five seeds); it does not if they
differ by at most 0.2 (one seed); otherwise the call is unresolved.

The cell also reports, for each of the two ipSAE directions, the mean and
standard deviation over seeds for target and decoy, and the paired difference
target minus decoy per seed. These are values for the pMHC alone, with no
binder, so they are not the project margin; they are a noise floor and a check
of whether the model separates the two peptides at all.

Needs cell 8 first and internet for the crystals (or `7OW6.cif` and `7OW5.cif`
in the work folder). Accelerator **on**. About 20 minutes on a T4 after the
model loads. Writes `esm_paired.json` and `esm_paired_arrays.npz` in
`/kaggle/working/esmfold2`.
"""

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
PEPTIDES = {"T": "VVVGADGVGK", "D": "VVVGAGGVGK"}
LABELS = {"T": "target (G12D)", "D": "decoy (wild type)"}
PLATFORM_LAST = 180
SEGMENT = slice(4, 7)
DISPLACED_ABOVE = 2.0
DIFFERENT = 0.6
SAME = 0.2
IPSAE_CUTOFF = 10.0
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


def backbone(residues: list[dict[str, Any]]) -> np.ndarray:
    """Array of shape (n, 3, 3): N, CA, C for each residue."""
    return np.array([[r["atoms"]["N"], r["atoms"]["CA"], r["atoms"]["C"]] for r in residues])


def kabsch(moving: np.ndarray, fixed: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Rotation and translation that move `moving` onto `fixed` (least squares)."""
    mc, fc = moving.mean(axis=0), fixed.mean(axis=0)
    h = (moving - mc).T @ (fixed - fc)
    u, _s, vt = np.linalg.svd(h)
    sign = np.sign(np.linalg.det(vt.T @ u.T))
    fix = np.diag([1.0, 1.0, sign or 1.0])
    rotation = vt.T @ fix @ u.T
    return rotation, fc - rotation @ mc


def aligned_error(pred: np.ndarray, true: np.ndarray) -> np.ndarray:
    """Return the true aligned error E[i, j] from backbone frames of shape (n, 3, 3).

    For each residue i the predicted backbone triplet (N, CA, C) is fitted onto
    the crystal triplet of the same residue. The same motion is applied to every
    predicted CA, and E[i, j] is the distance from the crystal CA of residue j.
    """
    n = pred.shape[0]
    pred_ca, true_ca = pred[:, 1, :], true[:, 1, :]
    error = np.zeros((n, n))
    for i in range(n):
        rotation, shift = kabsch(pred[i], true[i])
        moved = pred_ca @ rotation.T + shift
        error[i] = np.linalg.norm(moved - true_ca, axis=1)
    return error


def ranks(values: np.ndarray) -> np.ndarray:
    """Ranks starting at 1, ties given their average rank."""
    order = np.argsort(values, kind="mergesort")
    sorted_values = values[order]
    result = np.empty(len(values))
    start = 0
    while start < len(values):
        stop = start
        while stop + 1 < len(values) and sorted_values[stop + 1] == sorted_values[start]:
            stop += 1
        result[order[start : stop + 1]] = (start + stop) / 2.0 + 1.0
        start = stop + 1
    return result


def spearman(a: np.ndarray, b: np.ndarray) -> float:
    """Spearman rank correlation; 0.0 when either input is constant."""
    ra, rb = ranks(a) - ranks(a).mean(), ranks(b) - ranks(b).mean()
    denominator = math.sqrt(float((ra**2).sum() * (rb**2).sum()))
    return float((ra * rb).sum() / denominator) if denominator else 0.0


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
rungs = json.loads((work / "esm_paired_rungs.json").read_text())
out = {"model_id": model_id, "rungs": {}}
paes = {}


def save():
    (work / "esm_paired_fold.json").write_text(json.dumps(out, indent=2))
    if paes:
        np.savez(work / "esm_paired_pae.npz", **paes)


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


def to_np(value):
    if hasattr(value, "detach"):
        value = value.detach().cpu()
    if hasattr(value, "numpy"):
        return value.numpy()
    return np.asarray(value)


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
        paes[f"pae_{name}"] = to_np(r.pae.float()).astype(np.float64)
        (work / f"esm_paired_{name}.cif").write_text(r.complex.to_mmcif())
        pair = getattr(r, "pair_chains_iptm", None)
        out["rungs"][name] = {
            "ok": True,
            "seconds": seconds,
            "peak_gib": round(torch.cuda.max_memory_allocated() / 2**30, 2),
            "ptm": float(r.ptm),
            "iptm": float(r.iptm),
            "pair_chains_iptm": None if pair is None else pair.float().tolist(),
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
SCRIPT = WORK / "paired_run.py"
RUNGS_FILE = WORK / "esm_paired_rungs.json"
SUMMARY = WORK / "esm_paired.json"
ARRAYS = WORK / "esm_paired_arrays.npz"
FOLD_SUMMARY = WORK / "esm_paired_fold.json"
FOLD_PAE = WORK / "esm_paired_pae.npz"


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


def groups_for(chain_data: list[dict[str, Any]]) -> dict[str, np.ndarray]:
    """Boolean residue masks over the construct: MHC, peptide, TCR, and pMHC."""
    labels = np.concatenate([[c["id"]] * len(c["residues"]) for c in chain_data])
    return {
        "mhc": np.isin(labels, ["A", "B"]),
        "peptide": labels == "C",
        "tcr": np.isin(labels, ["D", "E"]),
        "pmhc": np.isin(labels, ["A", "B", "C"]),
        "chain_a": labels == "A",
    }


def ipsae_between(pae: np.ndarray, source: np.ndarray, target: np.ndarray) -> tuple[float, int]:
    """Return ipSAE from residue set `source` to `target`, and entries under the cutoff.

    Rows are the aligned residue (confirmed for ESMFold2 by cell 11).
    """
    block = pae[np.ix_(np.flatnonzero(source), np.flatnonzero(target))]
    best, below = 0.0, int((block < IPSAE_CUTOFF).sum())
    for row in block:
        close = row[row < IPSAE_CUTOFF]
        if close.size == 0:
            continue
        d0 = max(1.0, 1.24 * (max(close.size, 26) - 15) ** (1.0 / 3.0) - 1.8)
        best = max(best, float(np.mean(1.0 / (1.0 + (close / d0) ** 2))))
    return best, below


def fitted_deviations(
    pred_ca: np.ndarray, true_ca: np.ndarray, fit: np.ndarray, evaluate: np.ndarray
) -> np.ndarray:
    """CA distance of each residue in `evaluate` after fitting on the CA atoms in `fit`."""
    rotation, shift = kabsch(pred_ca[fit], true_ca[fit])
    moved = pred_ca @ rotation.T + shift
    return np.asarray(np.linalg.norm(moved[evaluate] - true_ca[evaluate], axis=1))


def fitted_rmsd(
    pred_ca: np.ndarray, true_ca: np.ndarray, fit: np.ndarray, evaluate: np.ndarray
) -> float:
    """CA RMSD over `evaluate` after fitting on the CA atoms in `fit`."""
    delta = fitted_deviations(pred_ca, true_ca, fit, evaluate)
    return float(math.sqrt(np.mean(delta**2)))


def orientation_difference(pae: np.ndarray, error: np.ndarray) -> dict[str, float]:
    """Spearman correlation of E with PAE and with PAE transposed, off the diagonal."""
    keep = ~np.eye(pae.shape[0], dtype=bool)
    rows = spearman(pae[keep], error[keep])
    cols = spearman(pae.T[keep], error[keep])
    return {"rho_rows_aligned": rows, "rho_columns_aligned": cols, "difference": rows - cols}


def analyse_rung(rung: dict[str, Any], pae: np.ndarray, cif: str) -> dict[str, Any]:
    """Compare one prediction with the crystal. Raises StructureError on a mismatch."""
    true_residues = [r for c in rung["chain_data"] for r in c["residues"]]
    predicted = parse_residues(cif)
    sequence = "".join(c["sequence"] for c in rung["chain_data"])
    if len(predicted) != len(sequence) or pae.shape != (len(sequence), len(sequence)):
        msg = (
            f"{rung['name']}: prediction has {len(predicted)} residues, PAE {pae.shape}, "
            f"construct {len(sequence)}"
        )
        raise StructureError(msg)
    if one_letter(predicted) != sequence:
        msg = f"{rung['name']}: predicted residues do not follow the construct sequence"
        raise StructureError(msg)
    pred_frames, true_frames = backbone(predicted), backbone(true_residues)
    pred_ca, true_ca = pred_frames[:, 1, :], true_frames[:, 1, :]
    g = groups_for(rung["chain_data"])
    deviations = fitted_deviations(pred_ca, true_ca, g["chain_a"], g["peptide"])
    info: dict[str, Any] = {
        "residues": len(sequence),
        "mhc_ca_rmsd": fitted_rmsd(pred_ca, true_ca, g["chain_a"], g["mhc"]),
        "peptide_ca_rmsd": fitted_rmsd(pred_ca, true_ca, g["chain_a"], g["peptide"]),
        "peptide_deviation": [round(float(d), 2) for d in deviations],
        "displaced": bool(deviations[SEGMENT].max() > DISPLACED_ABOVE),
        "orientation": orientation_difference(pae, aligned_error(pred_frames, true_frames)),
    }
    info["ipsae_mhc_to_peptide"], _ = ipsae_between(pae, g["mhc"], g["peptide"])
    info["ipsae_peptide_to_mhc"], _ = ipsae_between(pae, g["peptide"], g["mhc"])
    if g["tcr"].any():
        info["tcr_ca_rmsd"] = fitted_rmsd(pred_ca, true_ca, g["chain_a"], g["tcr"])
        info["ipsae_tcr_to_pmhc"], below_a = ipsae_between(pae, g["tcr"], g["pmhc"])
        info["ipsae_pmhc_to_tcr"], below_b = ipsae_between(pae, g["pmhc"], g["tcr"])
        info["tcr_interface_entries_below_cutoff"] = below_a + below_b
    return info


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
    fold_info: dict[str, Any], constructs: list[dict[str, Any]]
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Merge each fold result with its crystal comparison, or raise Stop."""
    paes = np.load(FOLD_PAE) if FOLD_PAE.exists() else {}
    rows: list[dict[str, Any]] = []
    arrays: dict[str, Any] = {}
    for seed in SEEDS:
        for construct in constructs:
            key = f"{construct['name']}_s{seed}"
            result = fold_info["rungs"].get(key)
            row: dict[str, Any] = {
                "name": construct["name"],
                "label": construct["label"],
                "pdb_id": construct["pdb_id"],
                "seed": seed,
                "gaps": {c["id"]: c["gaps"] for c in construct["chain_data"] if c["gaps"]},
            }
            if result is None:
                row["status"] = "not run"
            elif not result.get("ok"):
                row["status"] = "out of memory" if result.get("oom") else "failed"
                row["error"] = result.get("error")
            else:
                cif = (WORK / f"esm_paired_{key}.cif").read_text(encoding="utf-8")
                try:
                    row.update(analyse_rung(construct, paes[f"pae_{key}"], cif))
                except StructureError as exc:
                    raise Stop(MISMATCH, f"Prediction not comparable: {exc}") from None
                row.update({k: result[k] for k in ("seconds", "peak_gib", "ptm", "iptm")})
                row["status"] = "ok"
                arrays[f"pae_{key}"] = paes[f"pae_{key}"]
            rows.append(row)
    if not any(r["status"] == "ok" for r in rows):
        raise Stop(RUN_FAILED, "No fold finished.")
    return rows, arrays


def displaced_fractions(rows: list[dict[str, Any]]) -> dict[str, tuple[int, int]]:
    """Return (displaced folds, finished folds) for the target and the decoy."""
    out = {}
    for which in ("T", "D"):
        done = [r for r in rows if r["name"] == which and r["status"] == "ok"]
        out[which] = (sum(1 for r in done if r["displaced"]), len(done))
    return out


def dependence_call(rows: list[dict[str, Any]]) -> str:
    """Return `depends`, `does not depend` or `unresolved`, by the rule in the docstring."""
    counts = displaced_fractions(rows)
    if any(total < len(SEEDS) for _d, total in counts.values()):
        return "unresolved"
    gap = abs(counts["T"][0] - counts["D"][0]) / len(SEEDS)
    if gap >= DIFFERENT:
        return "depends"
    if gap <= SAME:
        return "does not depend"
    return "unresolved"


def noise_floor(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Mean and standard deviation over seeds, and the paired difference, per direction."""
    result: dict[str, Any] = {}
    for field in ("ipsae_mhc_to_peptide", "ipsae_peptide_to_mhc"):
        by = {
            w: {r["seed"]: r[field] for r in rows if r["name"] == w and r["status"] == "ok"}
            for w in "TD"
        }
        pairs = sorted(set(by["T"]) & set(by["D"]))
        diffs = [by["T"][s] - by["D"][s] for s in pairs]

        def stats(values: list[float]) -> dict[str, float]:
            if not values:
                return {"mean": 0.0, "sd": 0.0}
            sd = float(np.std(values, ddof=1)) if len(values) > 1 else 0.0
            return {"mean": float(np.mean(values)), "sd": sd}

        result[field] = {
            "target": stats(list(by["T"].values())),
            "decoy": stats(list(by["D"].values())),
            "paired_difference": stats(diffs),
            "paired_seeds": len(pairs),
        }
    return result


def verdict(summary: dict[str, Any]) -> list[str]:
    """Return the lines that state what the run showed."""
    lines = [f"GPU: {summary.get('gpu', '?')}; seeds {SEEDS}"]
    for r in summary["folds"]:
        head = f"{r['label']} {r['pdb_id']} seed {r['seed']}"
        if r["status"] != "ok":
            detail = f": {r['error']}" if r.get("error") else ""
            lines.append(f"{head}: {r['status']}{detail}")
            continue
        deviations = " ".join(f"{d:.1f}" for d in r["peptide_deviation"])
        state = "displaced" if r["displaced"] else "crystal-like"
        lines.append(
            f"{head}: {r['seconds']:.0f} s; peptide CA RMSD {r['peptide_ca_rmsd']:.2f} A "
            f"({state}); ptm {r['ptm']:.3f}, iptm {r['iptm']:.3f}"
        )
        lines.append(f"   peptide CA deviation per residue (A): {deviations}")
        lines.append(
            f"   ipSAE MHC to peptide {r['ipsae_mhc_to_peptide']:.3f}, "
            f"peptide to MHC {r['ipsae_peptide_to_mhc']:.3f}"
        )
        if r["gaps"]:
            lines.append(f"   unobserved residues folded as continuous chains: {r['gaps']}")
    counts = summary["displaced"]
    lines.append(
        f"Displaced folds: target {counts['T'][0]} of {counts['T'][1]}, "
        f"decoy {counts['D'][0]} of {counts['D'][1]}"
    )
    for field, name in (
        ("ipsae_mhc_to_peptide", "ipSAE MHC to peptide"),
        ("ipsae_peptide_to_mhc", "ipSAE peptide to MHC"),
    ):
        n = summary["noise"][field]
        lines.append(
            f"{name}: target {n['target']['mean']:.3f} (SD {n['target']['sd']:.3f}), "
            f"decoy {n['decoy']['mean']:.3f} (SD {n['decoy']['sd']:.3f}), "
            f"paired difference {n['paired_difference']['mean']:+.3f} "
            f"(SD {n['paired_difference']['sd']:.3f}, {n['paired_seeds']} seeds)"
        )
    meaning = {
        "depends": "The displaced outcome depends on the residue-6 identity.",
        "does not depend": "The displaced outcome does not depend on the residue-6 identity.",
        "unresolved": "The seeds do not decide it.",
    }[summary["dependence"]]
    lines.append(f"Overall: {summary['dependence']}. {meaning}")
    return lines


def run() -> None:
    """Build both constructs, fold them for every seed, compare each with its crystal."""
    if not VENV_PYTHON.exists():
        raise Stop(NO_ENVIRONMENT, f"No esm environment at {VENV_PYTHON}. Cell 8 creates it.")
    WORK.mkdir(parents=True, exist_ok=True)
    constructs = []
    for which in ("T", "D"):
        text = fetch_crystal(CRYSTALS[which])
        if text is None:
            raise Stop(NO_CRYSTAL, f"The crystal structure {CRYSTALS[which]} is not available.")
        try:
            constructs.append(build_construct(parse_residues(text), which))
        except StructureError as exc:
            raise Stop(MISMATCH, f"Crystal not usable: {exc}") from None
    fold_info = run_fold(constructs)
    rows, arrays = compare_folds(fold_info, constructs)
    summary = {
        "seeds": SEEDS,
        "gpu": fold_info.get("gpu"),
        "gpu_memory_gib": fold_info.get("gpu_memory_gib"),
        "folds": rows,
        "displaced": displaced_fractions(rows),
        "noise": noise_floor(rows),
        "dependence": dependence_call(rows),
    }
    SUMMARY.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    np.savez(ARRAYS, **arrays)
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

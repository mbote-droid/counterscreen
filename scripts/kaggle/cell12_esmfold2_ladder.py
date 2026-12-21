"""Cell 12 -- ESMFold2 on real constructs of growing size: fit, time, accuracy.

The only control with a foldable sequence is the 7OW6 TCR (`FINDINGS.md` F-23),
so a noise floor on a real control means folding a pMHC plus TCR complex of
roughly 640 to 740 residues. ESMFold2 peaked at 7.3 GiB on a 179-residue input
on a T4, and the cost grows steeply with length, so whether it fits is unknown.
This cell finds out before anything else is built on it.

Constructs, all from the 7OW6 crystal structure (observed residues only):

R1  HLA platform (chain A, residues 1 to 180) + peptide (chain C)
R2  full HLA heavy chain (A) + beta-2 microglobulin (B) + peptide (C)
R3  R1 + TCR alpha and beta (chains D and E)
R4  R2 + TCR alpha and beta: the full complex

Each rung is folded once (seed 101, 20 loops, 100 sampling steps, PyTorch
deterministic mode) in ascending size, in one child process. The ladder stops
at the first rung that runs out of GPU memory. For every rung that finishes the
cell reports seconds, peak GPU memory, ptm, iptm, accuracy against the crystal
(CA RMSD of each chain group after fitting on HLA chain A, so a wrong TCR
placement shows as a large number), ipSAE in both directions for the peptide
and, where present, the TCR against the pMHC, and the rank-correlation
difference between PAE and PAE transposed with the true aligned error (the
cell 11 test, without the bootstrap, as a second complex for that finding).

Gaps: residues missing from the crystal are left out and each chain is folded
as one continuous chain. The number of gaps per chain is reported.

Needs cell 8 first and internet for the crystal (or `7OW6.cif` in the work
folder). Accelerator **on**. Up to about an hour on a T4. Writes
`esm_ladder.json` and `esm_ladder_arrays.npz` in `/kaggle/working/esmfold2`.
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
SEED = 101
PDB_ID = "7OW6"
CRYSTAL_URL = f"https://files.rcsb.org/download/{PDB_ID}.cif"
PLATFORM_LAST = 180
TARGET_PEPTIDE = "VVVGADGVGK"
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
seed = int(sys.argv[3])
rungs = json.loads((work / "esm_ladder_rungs.json").read_text())
out = {"model_id": model_id, "rungs": {}}
paes = {}


def save():
    (work / "esm_ladder_fold.json").write_text(json.dumps(out, indent=2))
    if paes:
        np.savez(work / "esm_ladder_pae.npz", **paes)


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
    name = rung["name"]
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
        (work / f"esm_ladder_{name}.cif").write_text(r.complex.to_mmcif())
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
SCRIPT = WORK / "ladder_run.py"
CRYSTAL = WORK / f"{PDB_ID}.cif"
RUNGS_FILE = WORK / "esm_ladder_rungs.json"
SUMMARY = WORK / "esm_ladder.json"
ARRAYS = WORK / "esm_ladder_arrays.npz"
FOLD_SUMMARY = WORK / "esm_ladder_fold.json"
FOLD_PAE = WORK / "esm_ladder_pae.npz"


# ------------------------------------------------------------------ the rungs


def chain_residues(
    residues: list[dict[str, Any]], chain: str, last: int | None = None
) -> list[dict[str, Any]]:
    """Observed residues of one chain, optionally up to residue number `last`."""
    return [r for r in residues if r["chain"] == chain and (last is None or r["number"] <= last)]


def rung_specs() -> list[dict[str, Any]]:
    """Return the ladder: name, label, and the chains (with an optional last residue)."""
    platform = [("A", PLATFORM_LAST), ("C", None)]
    full = [("A", None), ("B", None), ("C", None)]
    tcr = [("D", None), ("E", None)]
    return [
        {"name": "R1", "label": "platform + peptide", "chains": platform},
        {"name": "R2", "label": "full pMHC", "chains": full},
        {"name": "R3", "label": "platform + peptide + TCR", "chains": platform + tcr},
        {"name": "R4", "label": "full pMHC + TCR", "chains": full + tcr},
    ]


def build_rungs(residues: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Attach the crystal residues and sequences to each rung.

    Raises StructureError when a chain is missing, the peptide is not the
    target peptide, or a residue lacks backbone atoms.
    """
    present = sorted({str(r["chain"]) for r in residues})
    rungs = []
    for spec in rung_specs():
        chains = []
        for chain, last in spec["chains"]:
            found = chain_residues(residues, chain, last)
            if not found:
                msg = f"chain {chain!r} not found for {spec['name']}; chains present: {present}"
                raise StructureError(msg)
            missing = [a for r in found for a in ("N", "CA", "C") if a not in r["atoms"]]
            if missing:
                msg = f"chain {chain} has residues without backbone atoms ({len(missing)} atoms)"
                raise StructureError(msg)
            numbers = [r["number"] for r in found]
            gaps = max(numbers) - min(numbers) + 1 - len(numbers)
            chains.append(
                {"id": chain, "residues": found, "sequence": one_letter(found), "gaps": gaps}
            )
        peptide = next(c for c in chains if c["id"] == "C")
        if peptide["sequence"] != TARGET_PEPTIDE:
            msg = f"chain C reads {peptide['sequence']}, expected {TARGET_PEPTIDE}"
            raise StructureError(msg)
        rungs.append({**spec, "chain_data": chains})
    return rungs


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


# ----------------------------------------------------------------- statistics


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


def fitted_rmsd(
    pred_ca: np.ndarray, true_ca: np.ndarray, fit: np.ndarray, evaluate: np.ndarray
) -> float:
    """CA RMSD over `evaluate` after fitting on the CA atoms in `fit`."""
    rotation, shift = kabsch(pred_ca[fit], true_ca[fit])
    moved = pred_ca @ rotation.T + shift
    delta = np.linalg.norm(moved[evaluate] - true_ca[evaluate], axis=1)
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
    info: dict[str, Any] = {
        "residues": len(sequence),
        "mhc_ca_rmsd": fitted_rmsd(pred_ca, true_ca, g["chain_a"], g["mhc"]),
        "peptide_ca_rmsd": fitted_rmsd(pred_ca, true_ca, g["chain_a"], g["peptide"]),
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


# ----------------------------------------------------------------- the cell


def fetch_crystal() -> str | None:
    """Read the crystal from the work folder, or download it."""
    if not CRYSTAL.exists():
        try:
            with urllib.request.urlopen(CRYSTAL_URL, timeout=60) as response:
                CRYSTAL.write_bytes(response.read())
        except OSError as exc:
            print(f"Could not download {CRYSTAL_URL}: {exc}")
            print(f"Place the file at {CRYSTAL} and run the cell again.")
            return None
    return CRYSTAL.read_text(encoding="utf-8", errors="replace")


class Stop(Exception):  # noqa: N818
    """The cell cannot go on; `status` is its exit code."""

    def __init__(self, status: int, message: str) -> None:
        """Print the reason and keep the exit code."""
        super().__init__(message)
        print(message)
        self.status = status


def run_fold(rungs: list[dict[str, Any]]) -> dict[str, Any]:
    """Run the fold child process over the rungs and return its summary, or raise Stop."""
    FOLD_SUMMARY.unlink(missing_ok=True)
    SUMMARY.unlink(missing_ok=True)
    SCRIPT.write_text(FOLD_SCRIPT, encoding="utf-8")
    payload = [
        {
            "name": r["name"],
            "chains": [{"id": c["id"], "sequence": c["sequence"]} for c in r["chain_data"]],
        }
        for r in rungs
    ]
    RUNGS_FILE.write_text(json.dumps(payload), encoding="utf-8")
    command = [str(VENV_PYTHON), str(SCRIPT), str(WORK), MODEL_ID, str(SEED)]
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


def compare_rungs(
    fold_info: dict[str, Any], rungs: list[dict[str, Any]]
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Merge each rung's fold result with its crystal comparison, or raise Stop."""
    paes = np.load(FOLD_PAE) if FOLD_PAE.exists() else {}
    rows: list[dict[str, Any]] = []
    arrays: dict[str, Any] = {}
    for rung in rungs:
        name = rung["name"]
        result = fold_info["rungs"].get(name)
        row: dict[str, Any] = {
            "name": name,
            "label": rung["label"],
            "chains": {c["id"]: len(c["residues"]) for c in rung["chain_data"]},
            "gaps": {c["id"]: c["gaps"] for c in rung["chain_data"] if c["gaps"]},
        }
        if result is None:
            row["status"] = "not run"
        elif not result.get("ok"):
            row["status"] = "out of memory" if result.get("oom") else "failed"
            row["error"] = result.get("error")
        else:
            cif = (WORK / f"esm_ladder_{name}.cif").read_text(encoding="utf-8")
            try:
                row.update(analyse_rung(rung, paes[f"pae_{name}"], cif))
            except StructureError as exc:
                raise Stop(MISMATCH, f"Prediction not comparable: {exc}") from None
            row.update({k: result[k] for k in ("seconds", "peak_gib", "ptm", "iptm")})
            row["status"] = "ok"
            arrays[f"pae_{name}"] = paes[f"pae_{name}"]
        rows.append(row)
    if not any(r["status"] == "ok" for r in rows):
        raise Stop(RUN_FAILED, "No rung finished.")
    return rows, arrays


def verdict(summary: dict[str, Any]) -> list[str]:
    """Return the lines that state what the ladder showed."""
    lines = [f"Crystal: {PDB_ID}; GPU: {summary.get('gpu', '?')}; seed {SEED}"]
    for r in summary["rungs"]:
        head = f"{r['name']}  {r['label']} ({sum(r['chains'].values())} residues)"
        if r["status"] != "ok":
            detail = f": {r['error']}" if r.get("error") else ""
            lines.append(f"{head}: {r['status']}{detail}")
            continue
        lines.append(f"{head}: {r['seconds']:.0f} s, peak {r['peak_gib']:.1f} GiB")
        lines.append(f"   ptm {r['ptm']:.3f}, iptm {r['iptm']:.3f}")
        lines.append(
            f"   CA RMSD after fitting on chain A: MHC {r['mhc_ca_rmsd']:.2f} A, "
            f"peptide {r['peptide_ca_rmsd']:.2f} A"
            + (f", TCR {r['tcr_ca_rmsd']:.1f} A" if "tcr_ca_rmsd" in r else "")
        )
        lines.append(
            f"   ipSAE MHC to peptide {r['ipsae_mhc_to_peptide']:.3f}, "
            f"peptide to MHC {r['ipsae_peptide_to_mhc']:.3f}"
            + (
                f"; TCR to pMHC {r['ipsae_tcr_to_pmhc']:.3f}, "
                f"pMHC to TCR {r['ipsae_pmhc_to_tcr']:.3f}"
                if "ipsae_tcr_to_pmhc" in r
                else ""
            )
        )
        o = r["orientation"]
        lines.append(
            f"   rho(PAE, E) {o['rho_rows_aligned']:+.3f}, rho(PAE.T, E) "
            f"{o['rho_columns_aligned']:+.3f}, difference {o['difference']:+.3f}"
        )
        if r["gaps"]:
            lines.append(f"   unobserved residues folded as continuous chains: {r['gaps']}")
    finished = [r["name"] for r in summary["rungs"] if r["status"] == "ok"]
    lines.append(f"Finished: {', '.join(finished)}. Largest: {finished[-1]}.")
    return lines


def run() -> None:
    """Build the rungs from the crystal, fold them, compare each with the crystal."""
    if not VENV_PYTHON.exists():
        raise Stop(NO_ENVIRONMENT, f"No esm environment at {VENV_PYTHON}. Cell 8 creates it.")
    WORK.mkdir(parents=True, exist_ok=True)
    text = fetch_crystal()
    if text is None:
        raise Stop(NO_CRYSTAL, "The crystal structure is not available.")
    try:
        rungs = build_rungs(parse_residues(text))
    except StructureError as exc:
        raise Stop(MISMATCH, f"Crystal not usable: {exc}") from None
    fold_info = run_fold(rungs)
    rows, arrays = compare_rungs(fold_info, rungs)
    summary = {
        "pdb_id": PDB_ID,
        "seed": SEED,
        "gpu": fold_info.get("gpu"),
        "gpu_memory_gib": fold_info.get("gpu_memory_gib"),
        "rungs": rows,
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

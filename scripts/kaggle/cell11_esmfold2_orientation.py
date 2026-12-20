"""Cell 11 -- which index of the ESMFold2 PAE matrix is the aligned residue.

`PAE[i, j]` is documented as the error at residue j when the structure is
aligned on residue i (rows aligned, columns scored). That reading comes from
AlphaFold's definition, from the author's `ipsae.py` and from ESMFold2's own
source. It does not show what the trained head learned. This cell tests it
against a real structure.

Input: the HLA-A*11:01 alpha-1/alpha-2 platform (chain A, residues 1 to 180)
plus the wild-type peptide `VVVGAGGVGK` (chain C), taken from the 7OW5 crystal
structure. 7OW5 is downloaded from RCSB (needs internet) unless
`7OW5.cif` is already in the work folder.

Steps
1. Read the observed residues from the crystal and build the construct.
2. Fold it with ESMFold2 (PyTorch deterministic mode) for three seeds.
3. For every residue i, align the predicted structure to the crystal on the
   backbone frame of residue i (N, CA, C) and measure the CA distance error at
   every residue j. This is the true aligned error, E[i, j].
4. Compare E with PAE and with PAE transposed, using Spearman correlation over
   all off-diagonal pairs, with a bootstrap over residues.

Decision rule, fixed before the run
- difference d = rho(PAE, E) - rho(PAE.T, E)
- rows aligned is confirmed if d >= 0.05 and the 95% bootstrap interval of d
  is above 0
- columns aligned is confirmed if d <= -0.05 and the interval is below 0
- otherwise the call is unresolved
- the overall call is the common call of all seeds; seeds that disagree give
  unresolved

The cell also reports accuracy against the crystal (HLA platform and peptide
RMSD) and ipSAE from the predicted PAE, which on a real complex can be non-zero.

Runs the fold in a child process using the `esm-venv` environment from cell 8.
Accelerator **on**. About ten minutes on a T4 after the model loads. Writes
`esm_orientation.json` and `esm_orientation_arrays.npz` in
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
TIMEOUT_SECONDS = 3600
SEEDS = [101, 102, 103]
PDB_ID = "7OW5"
CRYSTAL_URL = f"https://files.rcsb.org/download/{PDB_ID}.cif"
HEAVY_CHAIN = "A"
PEPTIDE_CHAIN = "C"
FIRST_RESIDUE = 1
LAST_RESIDUE = 180
WILD_TYPE_PEPTIDE = "VVVGAGGVGK"
MAX_GAPS = 3
MIN_DIFFERENCE = 0.05
BOOTSTRAPS = 1000
BOOTSTRAP_SEED = 0
INTERVAL = (2.5, 97.5)
IPSAE_CUTOFF = 10.0
MIN_FRAME_ATOMS = 3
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
seq_a, seq_b = sys.argv[3], sys.argv[4]
seeds = [int(s) for s in sys.argv[5].split(",")]
out = {"model_id": model_id, "folds": {}}
paes = {}


def save():
    (work / "esm_orientation_fold.json").write_text(json.dumps(out, indent=2))
    if paes:
        np.savez(work / "esm_orientation_pae.npz", **paes)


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
spi = StructurePredictionInput(
    sequences=[ProteinInput(id="A", sequence=seq_a), ProteinInput(id="B", sequence=seq_b)]
)


def to_np(value):
    if hasattr(value, "detach"):
        value = value.detach().cpu()
    if hasattr(value, "numpy"):
        return value.numpy()
    return np.asarray(value)


for seed in seeds:
    try:
        torch.use_deterministic_algorithms(True, warn_only=True)
        start = time.monotonic()
        r = builder.fold(
            model, spi, num_loops=20, num_sampling_steps=100, num_diffusion_samples=1, seed=seed
        )
        seconds = round(time.monotonic() - start, 1)
        paes[f"pae_{seed}"] = to_np(r.pae.float()).astype(np.float64)
        (work / f"esm_orientation_{seed}.cif").write_text(r.complex.to_mmcif())
        out["folds"][str(seed)] = {
            "ok": True,
            "seconds": seconds,
            "ptm": float(r.ptm),
            "iptm": float(r.iptm),
        }
    except Exception as exc:
        out["folds"][str(seed)] = {
            "ok": False,
            "error": f"{type(exc).__name__}: {exc}",
            "trace": traceback.format_exc()[-1200:],
        }
    finally:
        torch.use_deterministic_algorithms(False)
    save()
save()
"""

_WORKING = Path("/kaggle/working")
_BASE = _WORKING if _WORKING.is_dir() else Path.cwd()
VENV_PYTHON = _BASE / "esm-venv" / "bin" / "python"
WORK = _BASE / "esmfold2"
SCRIPT = WORK / "orientation_run.py"
CRYSTAL = WORK / f"{PDB_ID}.cif"
SUMMARY = WORK / "esm_orientation.json"
ARRAYS = WORK / "esm_orientation_arrays.npz"
FOLD_SUMMARY = WORK / "esm_orientation_fold.json"
FOLD_PAE = WORK / "esm_orientation_pae.npz"


class StructureError(ValueError):
    """The crystal or the prediction cannot be used as described."""


# ---------------------------------------------------------------- structures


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


def build_construct(
    residues: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[int]]:
    """Return the HLA platform residues, the peptide residues and the gaps.

    Raises StructureError when the chains are missing, the peptide is not the
    wild-type peptide, or more than `MAX_GAPS` residues are unobserved.
    """
    heavy = [
        r
        for r in residues
        if r["chain"] == HEAVY_CHAIN and FIRST_RESIDUE <= r["number"] <= LAST_RESIDUE
    ]
    peptide = [r for r in residues if r["chain"] == PEPTIDE_CHAIN]
    chains = sorted({str(r["chain"]) for r in residues})
    if not heavy or not peptide:
        msg = (
            f"chains {HEAVY_CHAIN!r} and {PEPTIDE_CHAIN!r} not both found; chains present: {chains}"
        )
        raise StructureError(msg)
    if one_letter(peptide) != WILD_TYPE_PEPTIDE:
        msg = f"chain {PEPTIDE_CHAIN} reads {one_letter(peptide)}, expected {WILD_TYPE_PEPTIDE}"
        raise StructureError(msg)
    seen = {r["number"] for r in heavy}
    gaps = [n for n in range(FIRST_RESIDUE, LAST_RESIDUE + 1) if n not in seen]
    if len(gaps) > MAX_GAPS:
        msg = f"{len(gaps)} of {LAST_RESIDUE} platform residues are not observed: {gaps[:20]}"
        raise StructureError(msg)
    for r in heavy + peptide:
        missing = [a for a in ("N", "CA", "C") if a not in r["atoms"]]
        if missing:
            msg = f"residue {r['chain']}{r['number']} lacks backbone atoms {missing}"
            raise StructureError(msg)
    return heavy, peptide, gaps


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


def platform_rmsds(pred: np.ndarray, true: np.ndarray, n_platform: int) -> dict[str, float]:
    """CA RMSD of the platform after fitting on it, and of the peptide after that fit."""
    pred_ca, true_ca = pred[:, 1, :], true[:, 1, :]
    rotation, shift = kabsch(pred_ca[:n_platform], true_ca[:n_platform])
    moved = pred_ca @ rotation.T + shift
    delta = np.linalg.norm(moved - true_ca, axis=1)
    return {
        "platform_ca_rmsd": float(math.sqrt(np.mean(delta[:n_platform] ** 2))),
        "peptide_ca_rmsd": float(math.sqrt(np.mean(delta[n_platform:] ** 2))),
    }


# ----------------------------------------------------------------- statistics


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


def _difference(
    pae: np.ndarray, error: np.ndarray, index: np.ndarray
) -> tuple[float, float, float]:
    """rho(PAE, E), rho(PAE.T, E) and their difference on the residues in `index`."""
    sub_pae = pae[np.ix_(index, index)]
    sub_err = error[np.ix_(index, index)]
    keep = index[:, None] != index[None, :]
    rows = spearman(sub_pae[keep], sub_err[keep])
    cols = spearman(sub_pae.T[keep], sub_err[keep])
    return rows, cols, rows - cols


def orientation_stats(
    pae: np.ndarray, error: np.ndarray, bootstraps: int = BOOTSTRAPS
) -> dict[str, Any]:
    """Correlation of E with PAE and with PAE.T, and a bootstrap over residues."""
    n = pae.shape[0]
    everyone = np.arange(n)
    rows, cols, diff = _difference(pae, error, everyone)
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    draws = [_difference(pae, error, rng.integers(0, n, size=(n,)))[2] for _ in range(bootstraps)]
    low, high = (float(x) for x in np.percentile(draws, INTERVAL))
    off = ~np.eye(n, dtype=bool)
    return {
        "rho_rows_aligned": rows,
        "rho_columns_aligned": cols,
        "difference": diff,
        "interval": [low, high],
        "bootstraps": bootstraps,
        "mean_abs_gap_pae": float(np.abs(pae - error)[off].mean()),
        "mean_abs_gap_pae_transposed": float(np.abs(pae.T - error)[off].mean()),
        "call": orientation_call(diff, low, high),
    }


def orientation_call(diff: float, low: float, high: float) -> str:
    """`rows`, `columns` or `unresolved`, by the rule in the module docstring."""
    if diff >= MIN_DIFFERENCE and low > 0:
        return "rows"
    if diff <= -MIN_DIFFERENCE and high < 0:
        return "columns"
    return "unresolved"


def overall_call(calls: list[str]) -> str:
    """Return the common call of all seeds, or `unresolved` when they differ or none ran."""
    return calls[0] if calls and len(set(calls)) == 1 else "unresolved"


def ipsae_directional(
    pae: np.ndarray, chain_ids: np.ndarray, source: int, target: int
) -> tuple[float, int]:
    """Return ipSAE from chain `source` to chain `target`, and the entries under the cutoff.

    Rows are the aligned residue, as in the author's `ipsae.py`.
    """
    from_idx = np.flatnonzero(chain_ids == source)
    to_idx = np.flatnonzero(chain_ids == target)
    block = pae[np.ix_(from_idx, to_idx)]
    best, below = 0.0, int((block < IPSAE_CUTOFF).sum())
    for row in block:
        close = row[row < IPSAE_CUTOFF]
        if close.size == 0:
            continue
        d0 = max(1.0, 1.24 * (max(close.size, 26) - 15) ** (1.0 / 3.0) - 1.8)
        best = max(best, float(np.mean(1.0 / (1.0 + (close / d0) ** 2))))
    return best, below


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


def analyse_fold(
    seed: int, pae: np.ndarray, cif: str, heavy: list[dict[str, Any]], peptide: list[dict[str, Any]]
) -> tuple[dict[str, Any], np.ndarray]:
    """Compare one prediction with the crystal. Raises StructureError on a mismatch."""
    predicted = parse_residues(cif)
    sequence = one_letter(heavy) + one_letter(peptide)
    if len(predicted) != len(sequence) or pae.shape != (len(sequence), len(sequence)):
        msg = (
            f"seed {seed}: prediction has {len(predicted)} residues, PAE {pae.shape}, "
            f"construct {len(sequence)}"
        )
        raise StructureError(msg)
    if one_letter(predicted) != sequence:
        msg = f"seed {seed}: predicted residues do not follow the construct sequence"
        raise StructureError(msg)
    pred_frames = backbone(predicted)
    true_frames = backbone(heavy + peptide)
    error = aligned_error(pred_frames, true_frames)
    chain_ids = np.array([0] * len(heavy) + [1] * len(peptide))
    forward, below_f = ipsae_directional(pae, chain_ids, 0, 1)
    backward, below_b = ipsae_directional(pae, chain_ids, 1, 0)
    info = {
        "seed": seed,
        "orientation": orientation_stats(pae, error),
        **platform_rmsds(pred_frames, true_frames, len(heavy)),
        "ipsae_platform_to_peptide": forward,
        "ipsae_peptide_to_platform": backward,
        "interface_entries_below_cutoff": below_f + below_b,
        "pae_mean": float(pae.mean()),
        "error_mean": float(error.mean()),
    }
    return info, error


def verdict(summary: dict[str, Any]) -> list[str]:
    """Lines that state what the run showed."""
    lines = [f"Crystal: {PDB_ID}; construct {summary['construct']}"]
    lines.append(f"GPU: {summary.get('gpu', '?')}; seeds {summary['seeds']}")
    for fold in summary["folds"]:
        o = fold["orientation"]
        lines.append(
            f"seed {fold['seed']}: rho rows-aligned {o['rho_rows_aligned']:+.3f}, "
            f"columns-aligned {o['rho_columns_aligned']:+.3f}, "
            f"difference {o['difference']:+.3f} "
            f"[{o['interval'][0]:+.3f}, {o['interval'][1]:+.3f}] -> {o['call']}"
        )
        lines.append(
            f"   mean |PAE - E| {o['mean_abs_gap_pae']:.2f} A, "
            f"mean |PAE.T - E| {o['mean_abs_gap_pae_transposed']:.2f} A; "
            f"platform CA RMSD {fold['platform_ca_rmsd']:.2f} A, "
            f"peptide CA RMSD {fold['peptide_ca_rmsd']:.2f} A"
        )
        lines.append(
            f"   ipSAE platform to peptide {fold['ipsae_platform_to_peptide']:.3f}, "
            f"peptide to platform {fold['ipsae_peptide_to_platform']:.3f}; "
            f"interface entries under {IPSAE_CUTOFF:.0f} A: "
            f"{fold['interface_entries_below_cutoff']}"
        )
    call = summary["overall_call"]
    meaning = {
        "rows": "PAE[i, j]: i is the aligned residue, j the scored residue. Confirmed.",
        "columns": "PAE[i, j]: j is the aligned residue. The source reading is wrong; fix it.",
        "unresolved": "The data do not decide it. The source reading stays unconfirmed.",
    }[call]
    lines.append(f"Overall: {call}. {meaning}")
    return lines


class Stop(Exception):  # noqa: N818
    """The cell cannot go on; `status` is its exit code."""

    def __init__(self, status: int, message: str) -> None:
        """Print the reason and keep the exit code."""
        super().__init__(message)
        print(message)
        self.status = status


def run_fold(seq_a: str, seq_b: str) -> dict[str, Any]:
    """Run the fold child process and return its summary, or raise Stop."""
    SUMMARY.unlink(missing_ok=True)
    FOLD_SUMMARY.unlink(missing_ok=True)
    SCRIPT.write_text(FOLD_SCRIPT, encoding="utf-8")
    seeds = ",".join(str(s) for s in SEEDS)
    command = [str(VENV_PYTHON), str(SCRIPT), str(WORK), MODEL_ID, seq_a, seq_b, seeds]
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
    fold_info: dict[str, Any], heavy: list[dict[str, Any]], peptide: list[dict[str, Any]]
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Compare each finished fold with the crystal, or raise Stop."""
    paes = np.load(FOLD_PAE) if FOLD_PAE.exists() else {}
    folds: list[dict[str, Any]] = []
    arrays: dict[str, Any] = {}
    for seed in SEEDS:
        result = fold_info["folds"].get(str(seed), {})
        if not result.get("ok") or f"pae_{seed}" not in paes:
            print(f"seed {seed}: fold failed: {result.get('error', 'no result')}")
            continue
        cif = (WORK / f"esm_orientation_{seed}.cif").read_text(encoding="utf-8")
        try:
            info, error = analyse_fold(seed, paes[f"pae_{seed}"], cif, heavy, peptide)
        except StructureError as exc:
            raise Stop(MISMATCH, f"Prediction not comparable: {exc}") from None
        info.update({k: result[k] for k in ("seconds", "ptm", "iptm")})
        folds.append(info)
        arrays[f"pae_{seed}"] = paes[f"pae_{seed}"]
        arrays[f"error_{seed}"] = error
    if not folds:
        raise Stop(RUN_FAILED, "No fold could be compared.")
    return folds, arrays


def run() -> None:
    """Build the construct, fold it, compare the PAE with the true aligned error."""
    if not VENV_PYTHON.exists():
        raise Stop(NO_ENVIRONMENT, f"No esm environment at {VENV_PYTHON}. Cell 8 creates it.")
    WORK.mkdir(parents=True, exist_ok=True)
    text = fetch_crystal()
    if text is None:
        raise Stop(NO_CRYSTAL, "The crystal structure is not available.")
    try:
        heavy, peptide, gaps = build_construct(parse_residues(text))
    except StructureError as exc:
        raise Stop(MISMATCH, f"Crystal not usable: {exc}") from None
    if gaps:
        print(f"Unobserved platform residues {gaps}: folded as one continuous chain.")
    fold_info = run_fold(one_letter(heavy), one_letter(peptide))
    folds, arrays = compare_folds(fold_info, heavy, peptide)
    summary = {
        "pdb_id": PDB_ID,
        "construct": f"{len(heavy)} platform residues + {len(peptide)} peptide residues",
        "gaps": gaps,
        "seeds": [f["seed"] for f in folds],
        "gpu": fold_info.get("gpu"),
        "folds": folds,
        "overall_call": overall_call([f["orientation"]["call"] for f in folds]),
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

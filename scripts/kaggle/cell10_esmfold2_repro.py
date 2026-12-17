"""Cell 10 -- measure how much the same ESMFold2 seed drifts, and why.

Cell 9 folded one input twice with seed 101 and the PAE differed by up to 0.99
A (Boltz reproduced to 0.00001 A). That figure is one number from one pair.
This cell measures the drift in several arms, so its size and its cause can be
read from the output:

A  same seed, five folds, default settings          drift between repeats
B  seeds 102 to 106, default settings               spread between seeds
C  same seed, LM dropout off (lm_dropout=0)         drift without the dropout
E  seeds 102 to 104, LM dropout off                 seed spread without dropout
D  same seed, PyTorch deterministic mode            drift without non-deterministic kernels
F  one fold at 200 sampling steps (the default)     time and scores at the default
P  the prepared input tensors, built twice          is the input itself identical

ESMFold2's `fold()` applies dropout to the language-model embeddings at
inference by default (`lm_dropout=0.3`, a fresh mask per loop) so repeated folds
give an ensemble. That is a setting, not a fault, and it is seeded; the arms
show how much of the drift it explains. The probe in cell 9 used the default.

Every fold uses the cell 4 plumbing input with 20 loops and 100 sampling steps
(arm F: 200). The environment variable CUBLAS_WORKSPACE_CONFIG is set for the
whole run, as deterministic mode requires. Results are labelled with the GPU.

Runs in a child process using the `esm-venv` environment from cell 8. Roughly
20 folds, about half an hour on a T4. Accelerator **on**. Writes
`esm_repro.json` and `esm_repro_pae.npz` in `/kaggle/working/esmfold2`.
"""

import json
import subprocess
import sys
from pathlib import Path
from typing import Any

NO_ENVIRONMENT = 4
NO_GPU = 5
RUN_FAILED = 6
MODEL_ID = "biohub/ESMFold2.1"
TIMEOUT_SECONDS = 5400
SAME_SEED = 101
OTHER_SEEDS = [102, 103, 104, 105, 106]

KRAS_G12D = (
    "MTEYKLVVVGADGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETCLLDILDTAGQEEYSAMRDQYMRTGEGFLC"
    "VFAINNTKSFEDIHHYREQIKRVKDSEDVPMVLVGNKCDLPSRTVDTKQAQDLARSYGIPFIETSAKTRQRVEDAFYTLV"
    "REIRQYRLK"
)
PEPTIDE = "GADGVGKSAL"  # arbitrary; plumbing only

ARMS = {
    "A": "same seed, default settings (5 folds)",
    "B": "different seeds, default settings (5 folds)",
    "C": "same seed, LM dropout off (3 folds)",
    "E": "different seeds, LM dropout off (3 folds)",
    "D": "same seed, deterministic mode (3 folds)",
    "F": "one fold at 200 sampling steps",
}

_WORKING = Path("/kaggle/working")
_BASE = _WORKING if _WORKING.is_dir() else Path.cwd()
VENV_PYTHON = _BASE / "esm-venv" / "bin" / "python"
WORK = _BASE / "esmfold2"
SCRIPT = WORK / "repro_run.py"
SUMMARY = WORK / "esm_repro.json"

REPRO_SCRIPT = """
import itertools
import json
import os
import sys
import time
import traceback
import warnings
from pathlib import Path

os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")

import numpy as np

work = Path(sys.argv[1])
model_id = sys.argv[2]
seq_a, seq_b = sys.argv[3], sys.argv[4]
same_seed = int(sys.argv[5])
other_seeds = [int(s) for s in sys.argv[6].split(",")]
out = {"model_id": model_id, "arms": {}}
paes = {}


def save():
    (work / "esm_repro.json").write_text(json.dumps(out, indent=2))
    if paes:
        np.savez(work / "esm_repro_pae.npz", **paes)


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


def summarize(results):
    base = results[0]
    vs_first = []
    for r in results[1:]:
        d = np.abs(r["pae"] - base["pae"])
        vs_first.append(
            {
                "mean": float(d.mean()),
                "max": float(d.max()),
                "dptm": r["ptm"] - base["ptm"],
                "diptm": r["iptm"] - base["iptm"],
            }
        )
    pair_means = [
        float(np.abs(a["pae"] - b["pae"]).mean()) for a, b in itertools.combinations(results, 2)
    ]
    return {
        "n": len(results),
        "vs_first": vs_first,
        "pairwise_mean_pae_gap": float(np.mean(pair_means)) if pair_means else None,
        "ptm_sd": float(np.std([r["ptm"] for r in results])),
        "iptm_sd": float(np.std([r["iptm"] for r in results])),
        "seconds": [r["seconds"] for r in results],
    }


def arm(name, seeds, steps=100, dropout=None, deterministic=False):
    try:
        results = []
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            torch.use_deterministic_algorithms(deterministic, warn_only=True)
            for i, seed in enumerate(seeds):
                kw = dict(
                    num_loops=20, num_sampling_steps=steps, num_diffusion_samples=1, seed=seed
                )
                if dropout is not None:
                    kw["lm_dropout"] = dropout
                start = time.monotonic()
                r = builder.fold(model, spi, **kw)
                seconds = round(time.monotonic() - start, 1)
                pae = to_np(r.pae.float()).astype(np.float64)
                paes[f"{name}{i}"] = pae
                results.append(
                    {"pae": pae, "ptm": float(r.ptm), "iptm": float(r.iptm), "seconds": seconds}
                )
        summary = summarize(results)
        summary["seeds"] = list(seeds)
        if deterministic:
            summary["warnings"] = sorted({str(w.message)[:160] for w in caught})[:3]
        out["arms"][name] = {"ok": True, **summary}
    except Exception as exc:
        out["arms"][name] = {
            "ok": False,
            "error": f"{type(exc).__name__}: {exc}",
            "trace": traceback.format_exc()[-1200:],
        }
    finally:
        torch.use_deterministic_algorithms(False)
    save()


try:
    first, _ = builder.prepare_input(spi, seed=same_seed, device="cuda")
    second, _ = builder.prepare_input(spi, seed=same_seed, device="cuda")
    differing = [
        k
        for k in first
        if hasattr(first[k], "shape") and not np.array_equal(to_np(first[k]), to_np(second[k]))
    ]
    out["input_prep"] = {"ok": True, "tensors": len(first), "differing": differing}
except Exception as exc:
    out["input_prep"] = {"ok": False, "error": f"{type(exc).__name__}: {exc}"}
save()

arm("A", [same_seed] * 5)
arm("B", other_seeds)
arm("C", [same_seed] * 3, dropout=0.0)
arm("E", other_seeds[:3], dropout=0.0)
arm("D", [same_seed] * 3, deterministic=True)
arm("F", [same_seed], steps=200)
save()
"""


def fmt_gaps(arm: dict[str, Any]) -> list[str]:
    """Lines giving each fold's difference from the first fold of an arm."""
    lines = []
    for i, gap in enumerate(arm["vs_first"], start=2):
        lines.append(
            f"    fold {i} vs fold 1: mean |dPAE| {gap['mean']:.4f} A, max {gap['max']:.3f} A, "
            f"dptm {gap['dptm']:+.4f}, diptm {gap['diptm']:+.4f}"
        )
    return lines


def arm_lines(name: str, arm: dict[str, Any]) -> list[str]:
    """Plain lines for one arm."""
    title = f"{name}  {ARMS[name]}"
    if not arm["ok"]:
        return [f"{title}: FAILED {arm['error']}"]
    lines = [f"{title}: seconds per fold {arm['seconds']}"]
    if arm["n"] > 1:
        lines += fmt_gaps(arm)
        lines.append(
            f"    mean pairwise |dPAE| {arm['pairwise_mean_pae_gap']:.4f} A; "
            f"ptm SD {arm['ptm_sd']:.4f}; iptm SD {arm['iptm_sd']:.4f}"
        )
    return lines


def ratio_line(label: str, same: dict[str, Any], across: dict[str, Any]) -> str:
    """Drift between same-seed repeats as a fraction of the spread between seeds."""
    drift = same["pairwise_mean_pae_gap"]
    spread = across["pairwise_mean_pae_gap"]
    if not spread:
        return f"{label}: seed spread is zero, so no ratio."
    return (
        f"{label}: same-seed drift {drift:.4f} A is {100 * drift / spread:.0f}% of the "
        f"seed-to-seed spread {spread:.4f} A"
    )


def verdict(summary: dict[str, Any]) -> tuple[int, list[str]]:
    """Turn the child's summary into a status and plain lines."""
    gpu = f"{summary.get('gpu', 'none')}, {summary.get('gpu_memory_gib', '?')} GiB"
    lines = [f"GPU: {gpu}; torch {summary.get('torch')}"]
    if "load_error" in summary:
        lines.append(f"Model did not load: {summary['load_error']}")
        return RUN_FAILED, lines
    prep = summary.get("input_prep", {})
    if prep.get("ok"):
        same = "identical" if not prep["differing"] else f"differ in {prep['differing']}"
        lines.append(f"P  prepared input tensors built twice with one seed: {same}")
    else:
        lines.append(f"P  input preparation check FAILED {prep.get('error')}")
    arms = summary.get("arms", {})
    for name, label in ARMS.items():
        if name in arms:
            lines += arm_lines(name, arms[name])
        else:
            lines.append(f"{name}  {label}: not reached")
    if "warnings" in arms.get("D", {}):
        lines.append(f"    deterministic-mode warnings (first 3): {arms['D']['warnings']}")
    for same_name, across_name, label in (("A", "B", "default"), ("C", "E", "dropout off")):
        if arms.get(same_name, {}).get("ok") and arms.get(across_name, {}).get("ok"):
            lines.append(ratio_line(label, arms[same_name], arms[across_name]))
    if arms.get("D", {}).get("ok") and arms.get("B", {}).get("ok"):
        lines.append(ratio_line("deterministic mode", arms["D"], arms["B"]))
    ok_arms = [a for a in arms.values() if a.get("ok")]
    return (0 if ok_arms else RUN_FAILED), lines


def main() -> int:
    """Run the arms in the esm environment and print what they show."""
    if not VENV_PYTHON.exists():
        print(f"No esm environment at {VENV_PYTHON}. Cell 8 creates it.")
        return NO_ENVIRONMENT
    WORK.mkdir(parents=True, exist_ok=True)
    SUMMARY.unlink(missing_ok=True)
    SCRIPT.write_text(REPRO_SCRIPT, encoding="utf-8")
    command = [
        str(VENV_PYTHON),
        str(SCRIPT),
        str(WORK),
        MODEL_ID,
        KRAS_G12D,
        PEPTIDE,
        str(SAME_SEED),
        ",".join(str(s) for s in OTHER_SEEDS),
    ]
    try:
        proc = subprocess.run(command, text=True, timeout=TIMEOUT_SECONDS, check=False)
    except subprocess.TimeoutExpired:
        print(f"The run went past {TIMEOUT_SECONDS} s and was stopped.")
        print(f"Partial results, if any: {SUMMARY}")
        return RUN_FAILED
    if not SUMMARY.exists():
        print(f"The run wrote no summary (exit {proc.returncode}); its output is above.")
        return RUN_FAILED
    summary = json.loads(SUMMARY.read_text(encoding="utf-8"))
    if not summary.get("cuda"):
        print("No GPU is visible to PyTorch in the esm environment.")
        return NO_GPU
    status, lines = verdict(summary)
    print("\n".join(lines))
    print(f"Summary: {SUMMARY}")
    return status


if __name__ == "__main__":
    _status = main()
    if _status and "IPython" not in sys.modules:
        raise SystemExit(_status)

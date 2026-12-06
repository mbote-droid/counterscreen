"""Cell 6 -- the campaign noise floor, and whether a seed can be reproduced.

`benchmarks/day1_gpu_benchmark.md` requires the same input to be folded at
least five times, with the spread of every confidence metric recorded: that
spread is the noise floor that G4 and the ranking tie tolerance divide by
(`PREREGISTRATION.md` §5, amendments A6 and A9). Two earlier runs of an
identical input gave an ipTM of 0.786 and 0.603 with no seed fixed, which is
the reason this cell exists.

It folds the plumbing input from cells 4 and 5 six times through the wrapper
cell 5 wrote: seeds 101 to 105, then seed 101 again. The sixth run answers a
separate question that matters as much as the spread: does the same seed give
the same numbers? If it does not, seeds cannot be used to reproduce a result,
and that is recorded as a finding rather than worked around.

Per metric it prints the mean, the sample standard deviation across the five
seeds, and the gap between the two runs of seed 101. It also prints the time
per run. The input is a plumbing test (KRAS G12D and an arbitrary peptide, no
MSA), so these numbers show the method works and are a first look at the
spread, not the floor to register. The floor to register comes from the real
control-panel constructs.

Run cell 5 first, in the same session: this cell uses the wrapper it wrote.
Accelerator **on**. Six runs take roughly six to eight minutes of quota.
"""

import json
import os
import statistics
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

UNUSABLE_ENVIRONMENT = 4
NO_GPU = 5
RUN_FAILED = 6
NO_WRAPPER = 8

SEEDS = (101, 102, 103, 104, 105)
REPEAT_SEED = 101

_WORKING = Path("/kaggle/working")
_BASE = _WORKING if _WORKING.is_dir() else Path.cwd()
VENV_BIN = _BASE / "boltz-venv" / "bin"
WORK = _BASE / "smoke"
INPUT = WORK / "smoke.yaml"
WRAPPER_PATH = WORK / "boltz_with_logits.py"
OUT_ROOT = WORK / "noise"
SUMMARY = WORK / "noise_floor.json"

#: Confidence fields read from Boltz's own JSON.
BOLTZ_METRICS = ("iptm", "ptm", "complex_plddt", "complex_iplddt", "confidence_score")


# --- the pTMEnergy arithmetic, identical to counterscreen.score.ptm_energy -----


def bin_centres(n_bins: int) -> np.ndarray:
    """Centres of equal error bins over 0 to 32 angstroms, as Boltz lays them out."""
    return (np.arange(n_bins) + 0.5) * (32.0 / n_bins)


def kernel(distance: np.ndarray, n_tokens: int) -> np.ndarray:
    """Return the pTM kernel, with Boltz's clip of the length at 19."""
    d0 = 1.24 * (max(n_tokens, 19) - 15) ** (1.0 / 3.0) - 1.8
    return np.asarray(1.0 / (1.0 + (distance / d0) ** 2), dtype=np.float64)


def ptm_energy(logits: np.ndarray, asym_id: np.ndarray) -> float:
    """Return pTMEnergy (Nori et al. 2025, Eq. 8): minus the mean log-sum over inter-chain pairs."""
    log_g = np.log(kernel(bin_centres(logits.shape[-1]), logits.shape[0]))
    inter = asym_id[:, None] != asym_id[None, :]
    shifted = logits[inter].astype(np.float64) + log_g
    peak = shifted.max(axis=-1, keepdims=True)
    log_sum = peak[:, 0] + np.log(np.exp(shifted - peak).sum(axis=-1))
    return float(-log_sum.mean())


# --- reading one run -------------------------------------------------------------


def read_run(folder: Path) -> dict[str, float]:
    """Return every metric of one prediction, including pTMEnergy from the saved logits."""
    name = folder.name
    confidence = json.loads((folder / f"confidence_{name}_model_0.json").read_text())
    values = {key: float(confidence[key]) for key in BOLTZ_METRICS}
    saved = np.load(folder / f"pae_logits_{name}_model_0.npz")
    values["ptm_energy"] = ptm_energy(saved["logits"], saved["asym_id"])
    return values


def summarise(runs: list[dict[str, float]]) -> dict[str, dict[str, float]]:
    """Mean and sample standard deviation per metric across runs (needs at least two)."""
    out: dict[str, dict[str, float]] = {}
    for metric in runs[0]:
        series = [run[metric] for run in runs]
        out[metric] = {
            "mean": statistics.fmean(series),
            "sd": statistics.stdev(series),
            "min": min(series),
            "max": max(series),
        }
    return out


# --- running ---------------------------------------------------------------------


def venv_ready() -> bool:
    """Whether the Boltz environment's Python can run."""
    python = VENV_BIN / "python"
    if not (python.exists() and os.access(python, os.X_OK)):
        return False
    return (
        subprocess.run([str(python), "--version"], capture_output=True, check=False).returncode == 0
    )


def gpu_visible() -> bool:
    """Whether nvidia-smi can see a GPU."""
    probe = subprocess.run(["nvidia-smi", "-L"], capture_output=True, check=False)
    return probe.returncode == 0 and b"GPU" in probe.stdout


def command_for(seed: int, out_dir: Path) -> list[str]:
    """Boltz's command line through the wrapper, with the seed fixed."""
    return [
        str(VENV_BIN / "python"),
        str(WRAPPER_PATH),
        "predict",
        str(INPUT),
        "--out_dir",
        str(out_dir),
        "--write_full_pae",
        "--output_format",
        "pdb",
        "--accelerator",
        "gpu",
        "--seed",
        str(seed),
        "--override",
    ]


def fold(seed: int, label: str) -> tuple[Path | None, float]:
    """Run one seeded prediction quietly; return its predictions folder and seconds."""
    out_dir = OUT_ROOT / label
    started = time.monotonic()
    result = subprocess.run(command_for(seed, out_dir), capture_output=True, text=True, check=False)
    seconds = time.monotonic() - started
    if result.returncode:
        print(f"{label}: Boltz exited with status {result.returncode}")
        print(result.stdout[-1500:], result.stderr[-1500:])
        return None, seconds
    folder = next((out_dir / "boltz_results_smoke" / "predictions").glob("*"), None)
    return folder, seconds


def main() -> int:
    """Fold the input six times, then print the spread and the repeat gap."""
    if not venv_ready():
        print("The Boltz environment is missing or cannot run. Run cell 2 in this")
        print("session first, with the accelerator already on, then cell 5, then this cell.")
        return UNUSABLE_ENVIRONMENT
    if not gpu_visible():
        print("No GPU is visible. Turn the accelerator on and run cells 0 to 2 and 5 again.")
        return NO_GPU
    if not (WRAPPER_PATH.exists() and INPUT.exists()):
        print("Cell 5 has not been run in this session: its wrapper and input are missing.")
        print("Run cell 5 first.")
        return NO_WRAPPER

    runs: list[dict[str, float]] = []
    seconds_each: list[float] = []
    plan = [(seed, f"seed{seed}") for seed in SEEDS] + [(REPEAT_SEED, f"seed{REPEAT_SEED}_again")]
    repeat: dict[str, float] = {}
    for seed, label in plan:
        folder, seconds = fold(seed, label)
        if folder is None:
            return RUN_FAILED
        values = read_run(folder)
        seconds_each.append(seconds)
        print(
            f"{label}: {seconds:.0f} s  " + "  ".join(f"{k}={v:.4f}" for k, v in values.items()),
            flush=True,
        )
        if label.endswith("_again"):
            repeat = values
        else:
            runs.append(values)

    summary = summarise(runs)
    print("\nSpread across seeds " + ", ".join(str(s) for s in SEEDS) + " (n = 5):")
    print(f"  {'metric':<16}{'mean':>10}{'SD':>10}{'min':>10}{'max':>10}")
    for metric, stats in summary.items():
        print(
            f"  {metric:<16}{stats['mean']:>10.4f}{stats['sd']:>10.4f}"
            f"{stats['min']:>10.4f}{stats['max']:>10.4f}"
        )

    first = runs[0]
    print(f"\nSame seed ({REPEAT_SEED}) run twice, gap per metric (0 means reproducible):")
    gaps = {metric: abs(first[metric] - repeat[metric]) for metric in first}
    for metric, gap in gaps.items():
        print(f"  {metric:<16}{gap:>12.6f}")

    seconds_mean = statistics.fmean(seconds_each)
    print(f"\nWall clock per run, model loading included: mean {seconds_mean:.0f} s")
    SUMMARY.write_text(
        json.dumps(
            {
                "seeds": list(SEEDS),
                "summary": summary,
                "repeat_gap": gaps,
                "seconds_each": [round(s) for s in seconds_each],
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"Saved {SUMMARY}. Record the table and the repeat gaps in")
    print(
        "benchmarks/day1_gpu_benchmark.md. This is the plumbing input, not the floor to register."
    )
    return 0


if __name__ == "__main__":
    _status = main()
    if _status and "IPython" not in sys.modules:
        raise SystemExit(_status)

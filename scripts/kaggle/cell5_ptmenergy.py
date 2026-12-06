"""Cell 5 -- save Boltz's PAE logits without editing Boltz, and check them.

Cell 4 showed that Boltz computes the PAE-head logits (``pae_logits``) and then
discards them; it writes only the averaged PAE. pTMEnergy (amendment A14, RH3;
Nori et al. 2025) is built from those logits, so RH3 needs them saved.

This cell does that without changing Boltz's code. It writes a small wrapper
next to the run and starts Boltz through it. The wrapper wraps two Boltz
methods, one to keep the logits and one to write them beside the normal outputs,
and then runs Boltz's own command line unchanged. Every score Boltz writes is
the same as without the wrapper. The wrapper refuses to run on any Boltz
version other than the one it was checked against.

Then the cell proves the saved logits are the right ones, three ways:

1. They have shape (residues, residues, 64) with the chains in the order given.
2. Their expected error, computed here, equals the PAE file Boltz wrote.
3. An ipTM recomputed from them is close to the ipTM Boltz wrote. (Close, not
   equal: Boltz also masks tokens with degenerate frames.)

Only if those hold is the pTMEnergy value printed worth recording. The input is
the same plumbing test as cell 4 and its result is not a finding. Accelerator
**on**, in the same session as cell 2.
"""

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

UNUSABLE_ENVIRONMENT = 4
NO_GPU = 5
RUN_FAILED = 6
CHECK_FAILED = 7
PAE_TOLERANCE = 1e-2  # angstroms
IPTM_TOLERANCE = 0.02

KRAS_G12D = (
    "MTEYKLVVVGADGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETCLLDILDTAGQEEYSAMRDQYMRTGEGF"
    "LCVFAINNTKSFEDIHHYREQIKRVKDSEDVPMVLVGNKCDLPSRTVDTKQAQDLARSYGIPFIETSAKTRQGVDDAFY"
    "TLVREIRKHKEK"
)
PEPTIDE = "GADGVGKSAL"  # arbitrary; plumbing only

_WORKING = Path("/kaggle/working")
_BASE = _WORKING if _WORKING.is_dir() else Path.cwd()
VENV_BIN = _BASE / "boltz-venv" / "bin"
WORK = _BASE / "smoke"
INPUT = WORK / "smoke.yaml"
WRAPPER_PATH = WORK / "boltz_with_logits.py"
OUT_DIR = WORK / "with_logits"

YAML = f"""version: 1
sequences:
  - protein:
      id: A
      sequence: {KRAS_G12D}
      msa: empty
  - protein:
      id: B
      sequence: {PEPTIDE}
      msa: empty
"""

#: The wrapper, written to disk and run in the Boltz environment. It is kept in
#: this cell so there is one file to paste; the tests compile it and run its
#: logic against stand-ins for Boltz.
WRAPPER = r'''"""Run Boltz unchanged, and also save the PAE logits it computes and discards."""

import importlib
import importlib.metadata
import sys
from pathlib import Path

import numpy as np

SUPPORTED = "2.2.1"
_STASH = {}


def to_numpy(tensor):
    """A tensor as a float numpy array on the CPU."""
    return np.asarray(tensor.detach().float().cpu().numpy())


def rank_of(scores):
    """Boltz's file numbering: model 0 is the one with the highest confidence."""
    order = np.argsort(-np.asarray(scores).ravel(), kind="stable")
    return {int(index): rank for rank, index in enumerate(order)}


def valid_part(logits, asym_id, token_mask):
    """Drop padding tokens from one model's logits and its chain ids."""
    keep = np.asarray(token_mask).astype(bool)
    return logits[keep][:, keep], asym_id[keep]


def install():
    """Wrap one Boltz method to keep the logits and one to write them."""
    model = importlib.import_module("boltz.model.models.boltz2").Boltz2
    writer = importlib.import_module("boltz.data.write.writer").BoltzWriter
    forward_original = model.forward
    write_original = writer.write_on_batch_end

    def forward(self, feats, *args, **kwargs):
        out = forward_original(self, feats, *args, **kwargs)
        if "pae_logits" in out:
            _STASH["logits"] = to_numpy(out["pae_logits"])
            _STASH["asym_id"] = to_numpy(feats["asym_id"])[0].astype(int)
            _STASH["token_mask"] = to_numpy(feats["token_pad_mask"])[0]
        return out

    def write_on_batch_end(
        self, trainer, pl_module, prediction, batch_indices, batch, batch_idx, dataloader_idx
    ):
        write_original(
            self, trainer, pl_module, prediction, batch_indices, batch, batch_idx, dataloader_idx
        )
        if prediction["exception"] or "logits" not in _STASH:
            return
        records = batch["record"]
        if len(records) != 1:
            raise RuntimeError("expected one record per batch; the logits would be mislabelled")
        record = records[0]
        logits = _STASH.pop("logits")
        if "confidence_score" in prediction:
            ranks = rank_of(to_numpy(prediction["confidence_score"]))
        else:
            ranks = {index: index for index in range(len(logits))}
        folder = Path(self.output_dir) / record.id
        folder.mkdir(exist_ok=True)
        for index in range(len(logits)):
            part, chains = valid_part(logits[index], _STASH["asym_id"], _STASH["token_mask"])
            name = f"pae_logits_{record.id}_model_{ranks[index]}.npz"
            np.savez_compressed(folder / name, logits=part, asym_id=chains)

    model.forward = forward
    writer.write_on_batch_end = write_on_batch_end


def main():
    """Check the Boltz version, install the wrapping, then run Boltz's own CLI."""
    version = importlib.metadata.version("boltz")
    if version != SUPPORTED:
        print(f"This wrapper was checked against Boltz {SUPPORTED}, not {version}. Not running.")
        return 2
    install()
    importlib.import_module("boltz.main").cli(prog_name="boltz")
    return 0


if __name__ == "__main__":
    sys.exit(main())
'''


# --- the checks, in plain numpy -------------------------------------------------


def bin_centres(n_bins: int) -> np.ndarray:
    """Centres of equal error bins over 0 to 32 angstroms, as Boltz lays them out."""
    return (np.arange(n_bins) + 0.5) * (32.0 / n_bins)


def kernel(distance: np.ndarray, n_tokens: int) -> np.ndarray:
    """Return the pTM kernel, with Boltz's clip of the length at 19."""
    d0 = 1.24 * (max(n_tokens, 19) - 15) ** (1.0 / 3.0) - 1.8
    return np.asarray(1.0 / (1.0 + (distance / d0) ** 2), dtype=np.float64)


def softmax(values: np.ndarray) -> np.ndarray:
    """Softmax over the last axis."""
    shifted = values - values.max(axis=-1, keepdims=True)
    weights = np.exp(shifted)
    return np.asarray(weights / weights.sum(axis=-1, keepdims=True), dtype=np.float64)


def expected_pae(logits: np.ndarray) -> np.ndarray:
    """Return the expected aligned error per residue pair, as Boltz aggregates it."""
    return np.asarray(softmax(logits) @ bin_centres(logits.shape[-1]), dtype=np.float64)


def iptm_from_logits(logits: np.ndarray, asym_id: np.ndarray) -> float:
    """Interface pTM from the logits: expected TM kernel over inter-chain pairs."""
    n_tokens = logits.shape[0]
    tm = softmax(logits) @ kernel(bin_centres(logits.shape[-1]), n_tokens)
    inter = asym_id[:, None] != asym_id[None, :]
    per_row = (tm * inter).sum(axis=-1) / (inter.sum(axis=-1) + 1e-5)
    return float(per_row.max())


def ptm_energy(logits: np.ndarray, asym_id: np.ndarray) -> float:
    """Return pTMEnergy (Nori et al. 2025, Eq. 8): minus the mean log-sum over inter-chain pairs."""
    n_tokens = logits.shape[0]
    log_g = np.log(kernel(bin_centres(logits.shape[-1]), n_tokens))
    inter = asym_id[:, None] != asym_id[None, :]
    shifted = logits[inter].astype(np.float64) + log_g
    peak = shifted.max(axis=-1, keepdims=True)
    log_sum = peak[:, 0] + np.log(np.exp(shifted - peak).sum(axis=-1))
    return float(-log_sum.mean())


def chain_runs(asym_id: np.ndarray) -> list[tuple[int, int]]:
    """(chain id, length) for each run of equal ids, in order."""
    runs: list[tuple[int, int]] = []
    for value in asym_id.tolist():
        if runs and runs[-1][0] == value:
            runs[-1] = (value, runs[-1][1] + 1)
        else:
            runs.append((value, 1))
    return runs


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


def run_boltz() -> tuple[int, float]:
    """Run Boltz through the wrapper, streaming its output; return status and seconds."""
    command = [
        str(VENV_BIN / "python"),
        str(WRAPPER_PATH),
        "predict",
        str(INPUT),
        "--out_dir",
        str(OUT_DIR),
        "--write_full_pae",
        "--output_format",
        "pdb",
        "--accelerator",
        "gpu",
        "--override",
    ]
    print("running:", " ".join(command), flush=True)
    started = time.monotonic()
    status = subprocess.run(command, check=False).returncode
    return status, time.monotonic() - started


def check_outputs(folder: Path) -> int:
    """Compare the saved logits with what Boltz itself wrote."""
    logits_file = next(folder.glob("pae_logits_*_model_0.npz"), None)
    if logits_file is None:
        print("No pae_logits file was written. The wrapper did not take effect.")
        return CHECK_FAILED
    saved = np.load(logits_file)
    logits, asym_id = saved["logits"], saved["asym_id"]
    boltz_pae = np.load(folder / f"pae_{folder.name}_model_0.npz")["pae"]
    confidence = json.loads((folder / f"confidence_{folder.name}_model_0.json").read_text())

    print("\nlogits shape:", logits.shape, " chains in token order:", chain_runs(asym_id))
    failures = 0

    expected = len(KRAS_G12D) + len(PEPTIDE)
    ok = logits.shape == (expected, expected, 64)
    print(f"  shape is ({expected}, {expected}, 64): {'PASS' if ok else 'FAIL'}")
    failures += not ok

    worst = float(np.abs(expected_pae(logits) - boltz_pae).max())
    ok = worst < PAE_TOLERANCE
    print(
        f"  expected PAE from logits vs Boltz's PAE file, worst gap {worst:.5f} A: "
        f"{'PASS' if ok else 'FAIL'}"
    )
    failures += not ok

    ours, theirs = iptm_from_logits(logits, asym_id), float(confidence["iptm"])
    ok = abs(ours - theirs) < IPTM_TOLERANCE
    print(f"  ipTM from logits {ours:.4f} vs Boltz's {theirs:.4f}: {'PASS' if ok else 'FAIL'}")
    failures += not ok

    if failures:
        print("\nThe logits do not reproduce Boltz's own numbers. Do not record a pTMEnergy.")
        return CHECK_FAILED
    print(
        f"\npTMEnergy = {ptm_energy(logits, asym_id):.4f}  (lower means more likely; "
        "only comparable within one model)"
    )
    print("Record in benchmarks/day1_gpu_benchmark.md: the three PASS lines and this value.")
    return 0


def main() -> int:
    """Write the wrapper, run Boltz through it, and check what it saved."""
    if not venv_ready():
        print("The Boltz environment is missing or cannot run. Run cell 2 in this")
        print("session first, with the accelerator already on, then run this cell.")
        return UNUSABLE_ENVIRONMENT
    if not gpu_visible():
        print("No GPU is visible. Turn the accelerator on and run cells 0 to 2 again.")
        return NO_GPU
    WORK.mkdir(parents=True, exist_ok=True)
    INPUT.write_text(YAML, encoding="utf-8")
    WRAPPER_PATH.write_text(WRAPPER, encoding="utf-8")
    status, seconds = run_boltz()
    if status:
        print(f"Boltz exited with status {status} after {seconds:.0f} s. Record it as a result.")
        return RUN_FAILED
    print(f"\nBoltz finished in {seconds:.0f} s (includes model loading).")
    folder = next((OUT_DIR / "boltz_results_smoke" / "predictions").glob("*"), None)
    if folder is None:
        print("No predictions folder was found.")
        return RUN_FAILED
    return check_outputs(folder)


if __name__ == "__main__":
    _status = main()
    if _status and "IPython" not in sys.modules:
        raise SystemExit(_status)

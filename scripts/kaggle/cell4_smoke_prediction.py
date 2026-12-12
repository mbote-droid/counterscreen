"""Cell 4 -- one real Boltz prediction: time, memory, outputs, pTMEnergy.

Cell 3 read Boltz's source. This cell runs it, which is the only way to settle
the questions that decide the project:

1. Does a prediction write a full PAE file, and does its size match the number
   of residues, with chains in the order given? (ipSAE needs both.)
2. Is anything called pTMEnergy emitted, or can it be built from what is?
   RH3 in amendment A14 depends on this and is dropped if it cannot.
3. Seconds per prediction and peak GPU memory, for the Day-1 budget.

The input is a plumbing test, not a result: KRAS G12D (169 residues) and an
arbitrary 10-residue peptide, with no MSA so it needs no network after the
weights download. Nothing from this cell is scored or reported as science.

The first run downloads model weights and is not timed. The second run is the
one timed. Accelerator **on**, in the same session as cell 2: changing the
accelerator restarts the session (`BUILD_JOURNAL.md` ISSUE-031).
"""

import json
import os
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path
from typing import override

UNUSABLE_ENVIRONMENT = 4  # same status cell 3 uses
NO_GPU = 5
PREDICTION_FAILED = 6

KRAS_G12D = (
    "MTEYKLVVVGADGVGKSALTIQLIQNHFVDEYDPTIEDSYRKQVVIDGETCLLDILDTAGQEEYSAMRDQYMRTGEGFLC"
    "VFAINNTKSFEDIHHYREQIKRVKDSEDVPMVLVGNKCDLPSRTVDTKQAQDLARSYGIPFIETSAKTRQRVEDAFYTLV"
    "REIRQYRLK"
)
PEPTIDE = "GADGVGKSAL"  # arbitrary; plumbing only

_WORKING = Path("/kaggle/working")
_BASE = _WORKING if _WORKING.is_dir() else Path.cwd()
VENV_BIN = _BASE / "boltz-venv" / "bin"
WORK = _BASE / "smoke"
INPUT = WORK / "smoke.yaml"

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

#: Runs in the Boltz environment. Prints what a prediction actually wrote.
INSPECT = r"""
import json, pathlib, sys
import numpy as np
out = pathlib.Path(sys.argv[1])
files = sorted(p for p in out.rglob("*") if p.is_file())
print("files written:")
for p in files:
    print(f"  {p.relative_to(out)}  ({p.stat().st_size} bytes)")
for p in files:
    if p.name.startswith("confidence_") and p.suffix == ".json":
        data = json.loads(p.read_text())
        print("\nconfidence keys:", sorted(data))
        for k, v in data.items():
            if not isinstance(v, (dict, list)):
                print(f"  {k} = {v}")
        break
for p in files:
    if p.suffix == ".npz" and "predictions" in p.parts:
        arrays = np.load(p)
        print(f"\n{p.name}:", {k: arrays[k].shape for k in arrays.files})
chains = {}
for p in files:
    if p.suffix == ".pdb":
        for line in p.read_text().splitlines():
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                chains[line[21]] = chains.get(line[21], 0) + 1
        print("\nchains in structure, in file order:", chains, "total", sum(chains.values()))
        break
"""


def venv_ready() -> bool:
    python = VENV_BIN / "python"
    if not (python.exists() and os.access(python, os.X_OK)):
        return False
    probe = subprocess.run([str(python), "--version"], capture_output=True, check=False)
    return probe.returncode == 0


def gpu_name() -> str | None:
    if shutil.which("nvidia-smi") is None:
        return None
    result = subprocess.run(
        ["nvidia-smi", "--query-gpu=name,memory.total", "--format=csv,noheader"],
        capture_output=True,
        text=True,
        check=False,
    )
    return result.stdout.strip() or None if result.returncode == 0 else None


class MemorySampler(threading.Thread):
    """Poll nvidia-smi while a prediction runs and keep the highest reading (MiB)."""

    def __init__(self) -> None:
        """Start with no reading and the stop flag clear."""
        super().__init__(daemon=True)
        self.peak = 0
        self._stop_event = threading.Event()

    @override
    def run(self) -> None:
        """Read GPU memory every two seconds until told to stop."""
        while not self._stop_event.is_set():
            result = subprocess.run(
                ["nvidia-smi", "--query-gpu=memory.used", "--format=csv,noheader,nounits"],
                capture_output=True,
                text=True,
                check=False,
            )
            for line in result.stdout.split():
                if line.isdigit():
                    self.peak = max(self.peak, int(line))
            self._stop_event.wait(2.0)

    def finish(self) -> int:
        """Stop sampling and return the peak memory seen, in MiB."""
        self._stop_event.set()
        self.join(timeout=10)
        return self.peak


def predict(out_dir: Path) -> tuple[int, float, int]:
    """Run one prediction streaming its output; return status, seconds, peak MiB."""
    command = [
        str(VENV_BIN / "boltz"),
        "predict",
        str(INPUT),
        "--out_dir",
        str(out_dir),
        "--write_full_pae",
        "--write_full_pde",
        "--output_format",
        "pdb",
        "--accelerator",
        "gpu",
        "--override",
    ]
    print("running:", " ".join(command), flush=True)
    sampler = MemorySampler()
    sampler.start()
    started = time.monotonic()
    status = subprocess.run(command, check=False).returncode
    seconds = time.monotonic() - started
    return status, seconds, sampler.finish()


def energy_in_source() -> None:
    """Where, if anywhere, does Boltz's own code mention energy or the PAE logits."""
    script = (
        "import boltz, pathlib\n"
        "root = pathlib.Path(boltz.__file__).parent\n"
        "for path in sorted(root.rglob('*.py')):\n"
        "    for number, line in enumerate(path.read_text(errors='replace').splitlines(), 1):\n"
        "        low = line.lower()\n"
        "        if 'ptmenergy' in low or 'ptm_energy' in low or 'pae_logits' in low:\n"
        "            print(f'{path.relative_to(root)}:{number}: {line.strip()}')\n"
    )
    print("\nsource lines naming pTMEnergy or the PAE logits:")
    subprocess.run([str(VENV_BIN / "python"), "-c", script], check=False)


def main() -> int:
    if not venv_ready():
        print("The Boltz environment is missing or cannot run. Run cell 2 in this")
        print("session first, with the accelerator already on, then run this cell.")
        return UNUSABLE_ENVIRONMENT
    gpu = gpu_name()
    if gpu is None:
        print("No GPU is visible. Turn the accelerator on, restart, and run cells 0")
        print("to 2 again before this cell. A CPU run would not give a usable timing.")
        return NO_GPU
    print("GPU:", gpu)
    WORK.mkdir(parents=True, exist_ok=True)
    INPUT.write_text(YAML, encoding="utf-8")
    print(f"input: {len(KRAS_G12D)} + {len(PEPTIDE)} = {len(KRAS_G12D) + len(PEPTIDE)} residues")

    energy_in_source()

    print("\n--- run 1 (downloads weights, not timed) ---", flush=True)
    status, seconds, _ = predict(WORK / "warmup")
    if status:
        print(f"Boltz exited with status {status} after {seconds:.0f} s. Record it as a result.")
        return PREDICTION_FAILED

    print("\n--- run 2 (timed) ---", flush=True)
    status, seconds, peak = predict(WORK / "timed")
    if status:
        print(f"Boltz exited with status {status} after {seconds:.0f} s. Record it as a result.")
        return PREDICTION_FAILED
    print(f"\nTIMED RUN: {seconds:.0f} s wall clock, peak GPU memory about {peak} MiB")
    print("(Wall clock includes model loading, so it is an upper bound on s/prediction.)")

    subprocess.run([str(VENV_BIN / "python"), "-c", INSPECT, str(WORK / "timed")], check=False)

    summary = {"gpu": gpu, "seconds": round(seconds), "peak_mib": peak}
    print("\nRecord in benchmarks/day1_gpu_benchmark.md:", json.dumps(summary))
    print("Also record: PAE file present, PAE size vs total residues, chain order,")
    print("and whether any pTMEnergy line appeared above.")
    return 0


if __name__ == "__main__":
    _status = main()
    if _status and "IPython" not in sys.modules:
        raise SystemExit(_status)

"""Cell 7 -- check that our ipSAE agrees with the author's script on real Boltz output.

``counterscreen.score.ipsae`` was written from a description of Dunbrack's
definition, tested against a slow version of that description, and never run
on a real prediction. This cell closes that gap. For every PAE file the earlier
cells saved it computes ipSAE two ways and prints both:

* ours: the function below, a copy of ``counterscreen.score.ipsae`` (a test
  keeps the copy identical to the package);
* the author's: ``ipsae.py`` from github.com/DunbrackLab/IPSAE, downloaded here
  and run unchanged on the same PAE file and structure.

It needs internet access in the notebook (cell 2 needed it too) and the PAE
and structure files from cells 4 to 6, so run those first in the same session.
No GPU is used, so the accelerator does not matter. If the download fails the
cell still prints our values and says the comparison could not be made.

What counts as agreement: the two numbers match to within 0.0001 for each
direction (A to B, B to A) and for the maximum. The script prints six decimals.
A swapped direction (our A to B equals their B to A) is reported separately,
because it would mean the two sides read the PAE matrix in opposite orientations.
"""

import hashlib
import subprocess
import sys
import urllib.request
from pathlib import Path

import numpy as np

UNUSABLE_ENVIRONMENT = 2
NO_FILES = 3
NO_REFERENCE = 4
DISAGREE = 5

_WORKING = Path("/kaggle/working")
_BASE = _WORKING if _WORKING.is_dir() else Path.cwd()
WORK = _BASE / "smoke"
REFERENCE_DIR = WORK / "ipsae_reference"
REFERENCE_URL = "https://raw.githubusercontent.com/DunbrackLab/IPSAE/main/ipsae.py"

#: Cutoffs given to the reference script: PAE, then distance. 10 is its Boltz/AF3 default.
PAE_CUTOFF = 10.0
DISTANCE_CUTOFF = 10.0

#: Largest accepted gap between our value and the script's, which prints six decimals.
TOLERANCE = 1e-4

#: Residues counted before d0 is computed, and the floor on d0 (as in counterscreen.score.ipsae).
MIN_RESIDUES = 26
MIN_D0 = 1.0


# --- ipSAE, identical to counterscreen.score.ipsae ------------------------------


def d0_for(n_residues: np.ndarray | int) -> np.ndarray:
    """Return the TM-score length scale for the number of passing partners."""
    length = np.maximum(np.asarray(n_residues, dtype=np.float64), MIN_RESIDUES)
    return np.maximum(MIN_D0, 1.24 * (length - 15.0) ** (1.0 / 3.0) - 1.8)


def ipsae_directional(
    pae: np.ndarray, chains: np.ndarray, from_chain: str, to_chain: str, cutoff: float
) -> float:
    """Return ipSAE for residues of from_chain scored against to_chain."""
    rows = np.flatnonzero(chains == from_chain)
    cols = np.flatnonzero(chains == to_chain)
    block = np.asarray(pae, dtype=np.float64)[np.ix_(rows, cols)]
    passing = block < cutoff
    counts = passing.sum(axis=1)
    d0 = d0_for(counts)[:, None]
    terms = np.where(passing, 1.0 / (1.0 + (block / d0) ** 2), 0.0)
    per_residue = np.where(counts > 0, terms.sum(axis=1) / np.maximum(counts, 1), 0.0)
    return float(per_residue.max())


# --- reading what the earlier cells saved ----------------------------------------


def chains_from_pdb(path: Path) -> np.ndarray:
    """Return one chain letter per residue, in file order, from the CA records."""
    letters = [
        line[21]
        for line in path.read_text().splitlines()
        if line.startswith("ATOM") and line[12:16].strip() == "CA"
    ]
    return np.asarray(letters)


def find_runs(root: Path) -> list[tuple[Path, Path]]:
    """Return (PAE file, structure file) for every Boltz prediction under root."""
    runs = []
    for pae in sorted(root.rglob("pae_*_model_0.npz")):
        if pae.name.startswith("pae_logits"):
            continue
        stem = pae.name[len("pae_") : -len("_model_0.npz")]
        structure = pae.parent / f"{stem}_model_0.pdb"
        if structure.is_file():
            runs.append((pae, structure))
    return runs


def parse_reference(text: str) -> dict[tuple[str, str, str], float]:
    """Read the script's chain-pair table into {(chain1, chain2, 'asym' or 'max'): ipSAE}."""
    header: list[str] | None = None
    table: dict[tuple[str, str, str], float] = {}
    for line in text.splitlines():
        fields = line.split()
        if not fields:
            continue
        if fields[0] == "Chn1":
            header = fields
            continue
        if header is not None and len(fields) >= len(header) - 1:
            row = dict(zip(header, fields, strict=False))
            table[(row["Chn1"], row["Chn2"], row["Type"])] = float(row["ipSAE"])
    return table


# --- getting and running the author's script --------------------------------------


def fetch_reference() -> Path | None:
    """Download ipsae.py; return its path, or None if the download failed."""
    REFERENCE_DIR.mkdir(parents=True, exist_ok=True)
    target = REFERENCE_DIR / "ipsae.py"
    try:
        with urllib.request.urlopen(REFERENCE_URL, timeout=60) as response:
            target.write_bytes(response.read())
    except OSError as error:
        print(f"could not download the reference script: {error}")
        return None
    digest = hashlib.sha256(target.read_bytes()).hexdigest()
    print(f"reference script: {REFERENCE_URL}\n  sha256 {digest}  ({target.stat().st_size} bytes)")
    return target


def run_reference(script: Path, pae: Path, structure: Path) -> dict[tuple[str, str, str], float]:
    """Run the author's script on one prediction and return its parsed table."""
    result = subprocess.run(
        [
            sys.executable,
            str(script),
            str(pae),
            str(structure),
            str(int(PAE_CUTOFF)),
            str(int(DISTANCE_CUTOFF)),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    if result.returncode:
        print(f"  reference script failed (status {result.returncode}):")
        print(result.stdout[-800:], result.stderr[-800:])
        return {}
    text = result.stdout
    for report in structure.parent.glob(
        f"{structure.stem}_{int(PAE_CUTOFF)}_{int(DISTANCE_CUTOFF)}.txt"
    ):
        text += "\n" + report.read_text()
    table = parse_reference(text)
    if not table:
        print("  could not find the chain-pair table in the script's output:")
        print(result.stdout[-800:])
    return table


# --- comparing ------------------------------------------------------------------


def compare(
    ours: tuple[float, float], theirs: dict[tuple[str, str, str], float], pair: tuple[str, str]
) -> tuple[str, float]:
    """Return a verdict and the largest gap for one prediction.

    ``ours`` is (pair[0] to pair[1], pair[1] to pair[0]). The verdict is "agree",
    "swapped" (the two directions match with the names exchanged) or "differ".
    """
    first, second = pair
    forward = theirs.get((first, second, "asym"))
    backward = theirs.get((second, first, "asym"))
    maximum = theirs.get((first, second, "max"))
    if maximum is None:
        maximum = theirs.get((second, first, "max"))
    if forward is None or backward is None or maximum is None:
        return "missing", float("nan")
    gaps = [abs(ours[0] - forward), abs(ours[1] - backward), abs(max(ours) - maximum)]
    if max(gaps) <= TOLERANCE:
        return "agree", max(gaps)
    if abs(ours[0] - backward) <= TOLERANCE and abs(ours[1] - forward) <= TOLERANCE:
        return "swapped", max(gaps)
    return "differ", max(gaps)


def describe(theirs: dict[tuple[str, str, str], float], pair: tuple[str, str]) -> str:
    """Format the script's three numbers for one prediction."""
    nan = float("nan")
    first, second = pair
    forward = theirs.get((first, second, "asym"), nan)
    backward = theirs.get((second, first, "asym"), nan)
    maximum = theirs.get((first, second, "max"), theirs.get((second, first, "max"), nan))
    return f"{forward:.4f}, {backward:.4f}, {maximum:.4f}"


def label_of(pae_file: Path) -> str:
    """Name a prediction by its run folder, for example ``noise/seed101``."""
    run = pae_file.parent.parent.parent
    return f"{run.parent.name}/{run.name}"


def main() -> int:
    """Compute ipSAE for every saved prediction, ours and the author's, and compare."""
    runs = find_runs(WORK)
    if not runs:
        print("No PAE files found. Run cells 4, 5 and 6 first, in this session.")
        return NO_FILES
    print(f"{len(runs)} predictions found under {WORK}\n")
    script = fetch_reference()
    verdicts: list[str] = []
    columns = f"{'prediction':<30}{'A to B':>8}{'B to A':>8}{'max':>8}"
    print(f"\n{columns}   reference (A to B, B to A, max)   verdict")
    for pae_file, structure in runs:
        pae = np.load(pae_file)["pae"]
        chains = chains_from_pdb(structure)
        letters = sorted(set(chains))
        if len(chains) != pae.shape[0] or len(letters) != 2:  # noqa: PLR2004
            print(f"{label_of(pae_file)}: unexpected shape {pae.shape}, chains {letters}")
            return UNUSABLE_ENVIRONMENT
        first, second = letters
        ours = (
            ipsae_directional(pae, chains, first, second, PAE_CUTOFF),
            ipsae_directional(pae, chains, second, first, PAE_CUTOFF),
        )
        line = f"{label_of(pae_file):<30}{ours[0]:>8.4f}{ours[1]:>8.4f}{max(ours):>8.4f}"
        if script is None:
            print(line + "   (no reference)")
            continue
        theirs = run_reference(script, pae_file, structure)
        verdict, gap = compare(ours, theirs, (first, second))
        verdicts.append(verdict)
        shown = describe(theirs, (first, second))
        print(f"{line}   {shown:<30}  {verdict} (largest gap {gap:.6f})")
    if script is None:
        print("\nThe comparison could not be made: the reference script was not downloaded.")
        print("Check that the notebook has internet access and run this cell again.")
        return NO_REFERENCE
    agree = verdicts.count("agree")
    print(f"\n{agree} of {len(verdicts)} predictions agree within {TOLERANCE}.")
    if agree == len(verdicts):
        print("Record in benchmarks/day1_gpu_benchmark.md: ipSAE agrees with the author's script")
        print("on real Boltz output. Paste this table.")
        return 0
    print(
        "Not all agree. Paste this whole output; do not use our ipSAE until the gap is explained."
    )
    return DISAGREE


if __name__ == "__main__":
    # A notebook renders `raise SystemExit` as a red traceback, which makes a
    # verdict look like a crash. Pasted into a cell this prints and stops; run
    # as a script it still exits with the status.
    _status = main()
    if _status and "IPython" not in sys.modules:
        raise SystemExit(_status)

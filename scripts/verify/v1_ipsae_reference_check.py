"""V1 -- ipSAE on saved ESMFold2 output, three ways.

For every saved fold it computes ipSAE for each ordered chain pair with:

* ours: ``counterscreen.score.ipsae``;
* the definition: a short pure-Python version below, written from the published
  definition only (a minimum d0 of 1, and no floor on the residue count);
* the authors' ``ipsae.py`` (github.com/DunbrackLab/IPSAE), downloaded, checked
  against a pinned SHA-256 and run unchanged.

The authors' script reads a PAE ``.npz`` only in the Boltz layout. The ESMFold2
PAE values are copied into that layout (one array named ``pae``) and not changed.

Input: a folder holding ``esm_orientation_<seed>.cif`` and
``esm_orientation_pae.npz`` (keys ``pae_<seed>``), as written by cell 11.
Output: a table per fold and pair, and ``v1_ipsae_check.json`` in the work folder.

Agreement: the three values match within 0.0001 for each direction and for the
maximum. Any disagreement, or any input that does not line up, stops the check.

Usage: ``python scripts/verify/v1_ipsae_reference_check.py <input folder> [work folder]``
"""

from __future__ import annotations

import hashlib
import json
import math
import subprocess
import sys
import urllib.request
from itertools import permutations
from pathlib import Path
from typing import Any

import numpy as np

from counterscreen.score.ipsae import ipsae_directional

NO_FILES = 3
NO_REFERENCE = 4
DISAGREE = 5
MISMATCH = 6

REFERENCE_URL = "https://raw.githubusercontent.com/DunbrackLab/IPSAE/main/ipsae.py"
REFERENCE_SHA256 = "10cf9b08c68c91e06cb28526cf2026f47a3980c9048fd3226d13e3304eaf1c27"
PAE_CUTOFF = 10
DISTANCE_CUTOFF = 10
TOLERANCE = 1e-4
MIN_D0 = 1.0


class Stop(Exception):  # noqa: N818 - a stop condition, not an error
    """Raised to end the check with an exit code and a message."""

    def __init__(self, status: int, message: str) -> None:
        """Keep the exit code with the message."""
        super().__init__(message)
        self.status = status


# --- from the definition ---------------------------------------------------------


def _d0(n_partners: int) -> float:
    """d0 = 1.24 (L - 15)^(1/3) - 1.8 with L the partner count; never below 1."""
    root = math.copysign(abs(n_partners - 15) ** (1.0 / 3.0), n_partners - 15)
    return max(MIN_D0, 1.24 * root - 1.8)


def ipsae_from_definition(
    pae: list[list[float]], chains: list[str], first: str, second: str, cutoff: float
) -> float:
    """Return the ipSAE of ``first`` residues against ``second``."""
    best = 0.0
    for i, chain_i in enumerate(chains):
        if chain_i != first:
            continue
        partners = [
            pae[i][j]
            for j, chain_j in enumerate(chains)
            if chain_j == second and pae[i][j] < cutoff
        ]
        if not partners:
            continue
        d0 = _d0(len(partners))
        score = sum(1.0 / (1.0 + (value / d0) ** 2) for value in partners) / len(partners)
        best = max(best, score)
    return best


# --- reading the saved files ------------------------------------------------------


def read_ca_chains(cif: Path) -> list[str]:
    """Chain id of every CA atom, in file order (the order of the PAE rows)."""
    fields: list[str] = []
    chains: list[str] = []
    for line in cif.read_text().splitlines():
        if line.startswith("_atom_site."):
            fields.append(line.strip().split(".", 1)[1])
            continue
        if not line.startswith(("ATOM", "HETATM")) or not fields:
            continue
        row = dict(zip(fields, line.split(), strict=False))
        if row.get("label_atom_id", row.get("auth_atom_id")) != "CA":
            continue
        label, auth = row.get("label_asym_id"), row.get("auth_asym_id")
        if label is not None and auth is not None and label != auth:
            message = f"{cif.name}: label_asym_id {label} differs from auth_asym_id {auth}"
            raise Stop(MISMATCH, message)
        chains.append(label or auth or "")
    if not chains or "" in chains:
        message = f"{cif.name}: no CA atoms with a chain id"
        raise Stop(MISMATCH, message)
    return chains


def find_folds(folder: Path) -> list[tuple[str, Path, np.ndarray]]:
    """Return (seed, structure, PAE) for each fold in the input folder."""
    pae_file = folder / "esm_orientation_pae.npz"
    if not pae_file.is_file():
        message = f"missing {pae_file}"
        raise Stop(NO_FILES, message)
    folds = []
    with np.load(pae_file) as stored:
        for key in sorted(stored.files):
            seed = key.removeprefix("pae_")
            structure = folder / f"esm_orientation_{seed}.cif"
            if not structure.is_file():
                message = f"missing {structure}"
                raise Stop(NO_FILES, message)
            folds.append((seed, structure, np.asarray(stored[key], dtype=np.float64)))
    if not folds:
        message = f"{pae_file} holds no arrays"
        raise Stop(NO_FILES, message)
    return folds


# --- the authors' script ----------------------------------------------------------


def fetch_reference(work: Path) -> Path:
    """Download ipsae.py and check it is the pinned file."""
    work.mkdir(parents=True, exist_ok=True)
    target = work / "ipsae.py"
    try:
        with urllib.request.urlopen(REFERENCE_URL, timeout=60) as response:
            target.write_bytes(response.read())
    except OSError as error:
        message = f"could not download the reference script: {error}"
        raise Stop(NO_REFERENCE, message) from error
    digest = hashlib.sha256(target.read_bytes()).hexdigest()
    print(f"reference script sha256 {digest}")
    if digest != REFERENCE_SHA256:
        message = (
            f"the script at {REFERENCE_URL} is not the pinned file "
            f"(expected {REFERENCE_SHA256}); review the change before using it"
        )
        raise Stop(NO_REFERENCE, message)
    return target


def parse_reference(text: str) -> dict[tuple[str, str, str], float]:
    """Read the script's chain-pair table into {(chain1, chain2, type): ipSAE}."""
    header: list[str] | None = None
    table: dict[tuple[str, str, str], float] = {}
    for line in text.splitlines():
        fields = line.split()
        if not fields:
            continue
        if fields[0] == "Chn1":
            header = fields
        elif header is not None and len(fields) >= len(header) - 1:
            row = dict(zip(header, fields, strict=False))
            table[(row["Chn1"], row["Chn2"], row["Type"])] = float(row["ipSAE"])
    return table


def run_reference(
    script: Path, pae: np.ndarray, structure: Path, seed: str
) -> dict[tuple[str, str, str], float]:
    """Run the authors' script on one fold, with the PAE in the Boltz npz layout."""
    folder = script.parent / f"fold_{seed}"
    folder.mkdir(exist_ok=True)
    copy = folder / structure.name
    copy.write_text(structure.read_text())
    npz = folder / f"pae_{structure.stem}.npz"
    np.savez(npz, pae=pae)
    result = subprocess.run(  # noqa: S603
        [sys.executable, str(script), str(npz), str(copy), str(PAE_CUTOFF), str(DISTANCE_CUTOFF)],
        capture_output=True,
        text=True,
        check=False,
    )
    if result.returncode:
        message = f"reference script failed on seed {seed}: {result.stderr[-400:]}"
        raise Stop(NO_REFERENCE, message)
    text = result.stdout
    for report in folder.glob(f"{copy.stem}_{PAE_CUTOFF}_{DISTANCE_CUTOFF}.txt"):
        text += "\n" + report.read_text()
    table = parse_reference(text)
    if not table:
        message = f"no chain-pair table in the script's output for seed {seed}"
        raise Stop(NO_REFERENCE, message)
    return table


# --- comparing --------------------------------------------------------------------


def compare_fold(
    pae: np.ndarray, chains: list[str], table: dict[tuple[str, str, str], float]
) -> list[dict[str, Any]]:
    """Three-way comparison for every ordered chain pair of one fold."""
    order = list(dict.fromkeys(chains))
    ids = np.asarray([order.index(chain) for chain in chains])
    rows = []
    matrix = pae.tolist()
    for first, second in permutations(order, 2):
        ours = ipsae_directional(
            pae, ids, order.index(first), order.index(second), float(PAE_CUTOFF)
        )
        definition = ipsae_from_definition(matrix, chains, first, second, float(PAE_CUTOFF))
        theirs = table.get((first, second, "asym"))
        if theirs is None:
            message = f"the authors' table has no row for {first} to {second}"
            raise Stop(MISMATCH, message)
        gap = max(abs(ours - theirs), abs(definition - theirs), abs(ours - definition))
        rows.append(
            {
                "from": first,
                "to": second,
                "ours": ours,
                "definition": definition,
                "authors": theirs,
                "largest_gap": gap,
                "agree": gap <= TOLERANCE,
            }
        )
    return rows


def run(folder: Path, work: Path) -> dict[str, Any]:
    """Check every fold; return the summary. Raises Stop on a problem."""
    folds = find_folds(folder)
    script = fetch_reference(work)
    summary: dict[str, Any] = {
        "reference_sha256": REFERENCE_SHA256,
        "tolerance": TOLERANCE,
        "folds": {},
    }
    for seed, structure, pae in folds:
        chains = read_ca_chains(structure)
        if pae.shape != (len(chains), len(chains)):
            message = (
                f"seed {seed}: PAE is {pae.shape} but the structure has {len(chains)} CA atoms"
            )
            raise Stop(MISMATCH, message)
        table = run_reference(script, pae, structure, seed)
        rows = compare_fold(pae, chains, table)
        summary["folds"][seed] = rows
        for row in rows:
            verdict = "agree" if row["agree"] else "DIFFER"
            print(
                f"seed {seed} {row['from']}->{row['to']}: ours {row['ours']:.6f} "
                f"definition {row['definition']:.6f} authors {row['authors']:.6f} "
                f"gap {row['largest_gap']:.2e} {verdict}"
            )
    summary["all_agree"] = all(r["agree"] for rows in summary["folds"].values() for r in rows)
    (work / "v1_ipsae_check.json").write_text(json.dumps(summary, indent=2))
    return summary


def main(argv: list[str]) -> int:
    """Run the check; return an exit code."""
    if len(argv) < 2:  # noqa: PLR2004
        print(__doc__)
        return NO_FILES
    folder = Path(argv[1])
    work = Path(argv[2]) if len(argv) > 2 else Path("v1_work")  # noqa: PLR2004
    try:
        summary = run(folder, work)
    except Stop as stop:
        print(f"STOPPED: {stop}")
        return stop.status
    if not summary["all_agree"]:
        print("DISAGREEMENT: find the cause before any other step.")
        return DISAGREE
    print("All three agree within the tolerance for every fold and pair.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))

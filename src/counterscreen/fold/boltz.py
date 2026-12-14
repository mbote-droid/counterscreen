"""Boltz-2 behind the common fold interface.

Runs ``boltz predict`` as a separate process in its own Python 3.12
environment (see `scripts/kaggle/README.md` for why), then reads what it wrote.
The adapter does three jobs and nothing else:

1. Build Boltz's YAML input: the target's chains first, in the order given,
   then the binder as the last chain. Boltz numbers tokens in that order, which
   cell 4 and cell 5 confirmed, so the chain order here is the row order of the
   PAE matrix.
2. Run Boltz with a fixed seed.
3. Read the confidence JSON, the full PAE matrix and the structure into a
   :class:`~counterscreen.fold.adapter.FoldResult`.

It does not choose targets, does not compute ipSAE (that is
:mod:`counterscreen.score.ipsae`) and does not write pTMEnergy's logits (that
needs the wrapper in `scripts/kaggle/cell5_ptmenergy.py`, DECISIONS.md D-8).
No MSA is used: every chain is written with ``msa: empty``, the setting the
the earlier runs used. Whether that is right for the real study is a separate
decision.

The process is run through an injected ``runner`` so the tests never need Boltz
or a GPU. The default runner calls ``subprocess.run``.
"""

import hashlib
import json
import subprocess
import time
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path

import numpy as np

from counterscreen.core.design import Design
from counterscreen.fold.adapter import (
    ConfidenceMetric,
    FoldError,
    FoldResult,
    confidence_from,
)

#: Takes the full command line and returns the process's exit status.
Runner = Callable[[Sequence[str]], int]

#: The binder is always the last chain, under this id.
BINDER_CHAIN = "Z"

#: Pinned: the wrapper in cell 5 refuses any other version, and output names below were
#: checked against this one.
BOLTZ_VERSION = "2.2.1"


def _subprocess_runner(command: Sequence[str]) -> int:
    # The command is our own fixed arguments plus the configured Boltz executable.
    return subprocess.run(list(command), check=False).returncode  # noqa: S603


def sha256_of(path: Path) -> str:
    """Return the SHA-256 of a file, read in blocks."""
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def build_yaml(chains: Mapping[str, str]) -> str:
    """Return Boltz's YAML for protein chains with no MSA, in the order given."""
    lines = ["version: 1", "sequences:"]
    for chain_id, sequence in chains.items():
        lines += [
            "  - protein:",
            f"      id: {chain_id}",
            f"      sequence: {sequence}",
            "      msa: empty",
        ]
    return "\n".join(lines) + "\n"


def read_pdb_atoms(path: Path) -> np.ndarray:
    """Return the ``(n_atoms, 3)`` coordinates of every ATOM record."""
    rows = [
        (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        for line in path.read_text().splitlines()
        if line.startswith("ATOM")
    ]
    if not rows:
        message = f"no ATOM records in {path}"
        raise FoldError(message)
    return np.asarray(rows, dtype=np.float64)


def _read_outputs(out_dir: Path, stem: str) -> tuple[dict[str, float], np.ndarray, np.ndarray]:
    """Read scores, the PAE matrix and the coordinates that Boltz wrote for ``stem``."""
    folder = out_dir / f"boltz_results_{stem}" / "predictions" / stem
    confidence_file = folder / f"confidence_{stem}_model_0.json"
    pae_file = folder / f"pae_{stem}_model_0.npz"
    structure_file = folder / f"{stem}_model_0.pdb"
    for needed in (confidence_file, pae_file, structure_file):
        if not needed.is_file():
            message = f"boltz did not write {needed.name} under {folder}"
            raise FoldError(message)
    raw = json.loads(confidence_file.read_text(encoding="utf-8"))
    scores = {
        key: float(value)
        for key, value in raw.items()
        if isinstance(value, int | float) and not isinstance(value, bool)
    }
    with np.load(pae_file) as archive:
        pae = np.asarray(archive["pae"], dtype=np.float64)
    return scores, pae, read_pdb_atoms(structure_file)


class BoltzAdapter:
    """Boltz-2 as a :class:`~counterscreen.fold.adapter.FoldAdapter`."""

    def __init__(
        self,
        targets: Mapping[str, Mapping[str, str]],
        weights: Path,
        work_dir: Path,
        boltz_command: Sequence[str] = ("boltz",),
        runner: Runner | None = None,
    ) -> None:
        """Set up with each target's chains (name to chain id to sequence).

        ``weights`` is the checkpoint file Boltz loads; its hash goes into every
        result. ``boltz_command`` is the executable, for example the path to
        ``boltz-venv/bin/boltz``.
        """
        for name, chains in targets.items():
            if not chains:
                message = f"target {name!r} has no chains"
                raise FoldError(message)
            if BINDER_CHAIN in chains:
                message = f"target {name!r} uses chain id {BINDER_CHAIN!r}, reserved for the binder"
                raise FoldError(message)
        self._targets = {name: dict(chains) for name, chains in targets.items()}
        self._weights = weights
        self._work = work_dir
        self._command = tuple(boltz_command)
        self._run = runner or _subprocess_runner
        self._weights_sha: str | None = None

    @property
    def name(self) -> str:
        """Adapter name, as registered."""
        return "boltz2"

    @property
    def emits(self) -> frozenset[ConfidenceMetric]:
        """What Boltz writes; ipSAE is derived from the matrix, not written."""
        return frozenset(
            {
                ConfidenceMetric.IPTM,
                ConfidenceMetric.PTM,
                ConfidenceMetric.PLDDT,
                ConfidenceMetric.PAE_MATRIX,
                ConfidenceMetric.CHAIN_ASSIGNMENTS,
            }
        )

    def predict(self, design: Design, target: str, seed: int, /) -> FoldResult:
        """Fold ``design`` against ``target`` at ``seed``. G0 is checked by ``fold``."""
        if target not in self._targets:
            message = f"unknown target {target!r}; have {sorted(self._targets)}"
            raise FoldError(message)
        chains = {**self._targets[target], BINDER_CHAIN: design.sequence}
        stem = f"{design.design_id}_{target}_s{seed}"
        out_dir = self._work / stem
        out_dir.mkdir(parents=True, exist_ok=True)
        yaml_path = out_dir / f"{stem}.yaml"
        yaml_path.write_text(build_yaml(chains), encoding="utf-8")
        command = [
            *self._command,
            "predict",
            str(yaml_path),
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
        started = time.monotonic()
        status = self._run(command)
        seconds = time.monotonic() - started
        if status != 0:
            message = f"boltz exited with status {status} for {stem}"
            raise FoldError(message)
        scores, pae, coordinates = _read_outputs(out_dir, stem)
        per_residue = tuple(
            chain_id for chain_id, sequence in chains.items() for _ in range(len(sequence))
        )
        return FoldResult(
            design_id=design.design_id,
            target=target,
            model=f"boltz-{BOLTZ_VERSION}",
            model_weights_sha256=self._weights_hash(),
            seed=seed,
            coordinates=coordinates,
            confidence=confidence_from(scores),
            chain_ids=tuple(chains),
            wall_time_s=seconds,
            has_pae_matrix=True,
            pae=pae,
            residue_chain_ids=per_residue,
        )

    def _weights_hash(self) -> str:
        if self._weights_sha is None:
            if not self._weights.is_file():
                message = f"weights file not found: {self._weights}"
                raise FoldError(message)
            self._weights_sha = sha256_of(self._weights)
        return self._weights_sha

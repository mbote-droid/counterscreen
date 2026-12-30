"""ipSAE: an interface score from the predicted aligned error (PAE) matrix.

Defined by Dunbrack 2025 (bioRxiv 2025.02.10.637595) and implemented in the
author's script ``ipsae.py`` (MIT licence). It shares no code with that script,
but it was written after reading it, so it is not independent of it. A second
version written from the published definition alone is in
``scripts/verify/v1_ipsae_reference_check.py``.

For an ordered pair of chains (A to B):

1. For each residue ``i`` in A, keep the residues ``j`` in B whose
   ``PAE[i, j]`` is below the cutoff. Call their number ``n0``.
2. Set ``d0 = 1.24 * (max(n0, 26) - 15) ** (1/3) - 1.8``, never below 1.
3. The residue's score is the mean of ``1 / (1 + (PAE[i, j] / d0) ** 2)`` over
   those residues ``j``. A residue with no partner below the cutoff scores 0.
4. ipSAE(A to B) is the largest residue score in A.

The two directions can differ. ``ipsae_max`` returns the larger one.

Points to know before using it:

* PAE is not symmetric. ``PAE[i, j]`` is the error at ``j`` when the structure
  is aligned on ``i``, so the row index is the aligned residue. Boltz writes the
  matrix in the same orientation.
* The cutoff is part of the score. The default of 10 angstroms is the value the
  script's README gives for AlphaFold3 and Boltz output; AlphaFold2 uses 15.
* The 26 and the floor of 1 follow the reference script's array version. They
  keep d0 positive when few residues pass the cutoff.
* Distance cutoffs matter for other scores in that script (pDockQ, LIS) but not
  for ipSAE, so no structure is needed.
"""

import numpy as np
from numpy.typing import NDArray

#: PAE cutoff in angstroms (the reference script's default for Boltz/AF3).
DEFAULT_PAE_CUTOFF = 10.0

#: The residue count is clamped to at least this value before d0 is computed.
MIN_RESIDUES = 26

#: d0 is never allowed below this value, in angstroms.
MIN_D0 = 1.0

#: PAE and chain arrays have this many dimensions / rows.
_MATRIX_DIMS = 2


def d0_for(n_residues: NDArray[np.integer] | int) -> NDArray[np.float64]:
    """Return the TM-score length scale for ``n_residues`` passing partners."""
    length = np.maximum(np.asarray(n_residues, dtype=np.float64), MIN_RESIDUES)
    return np.maximum(MIN_D0, 1.24 * (length - 15.0) ** (1.0 / 3.0) - 1.8)


def _check(pae: NDArray[np.floating], chains: NDArray[np.generic]) -> None:
    if pae.ndim != _MATRIX_DIMS or pae.shape[0] != pae.shape[1]:
        message = f"pae must be a square matrix, got shape {pae.shape}"
        raise ValueError(message)
    if chains.shape != (pae.shape[0],):
        message = f"chain ids must have shape ({pae.shape[0]},), got {chains.shape}"
        raise ValueError(message)
    if not np.isfinite(pae).all():
        message = "pae contains NaN or infinity"
        raise ValueError(message)
    if (pae < 0).any():
        message = "pae contains negative values"
        raise ValueError(message)


def ipsae_directional(
    pae: NDArray[np.floating],
    asym_id: NDArray[np.generic],
    from_chain: int,
    to_chain: int,
    cutoff: float = DEFAULT_PAE_CUTOFF,
) -> float:
    """Return ipSAE for residues of ``from_chain`` scored against ``to_chain``."""
    matrix = np.asarray(pae, dtype=np.float64)
    chains = np.asarray(asym_id)
    _check(matrix, chains)
    if cutoff <= 0:
        message = "cutoff must be positive"
        raise ValueError(message)
    rows = np.flatnonzero(chains == from_chain)
    cols = np.flatnonzero(chains == to_chain)
    if rows.size == 0 or cols.size == 0 or from_chain == to_chain:
        message = "from_chain and to_chain must be two different chains present in asym_id"
        raise ValueError(message)
    block = matrix[np.ix_(rows, cols)]
    passing = block < cutoff
    counts = passing.sum(axis=1)
    d0 = d0_for(counts)[:, None]
    terms = np.where(passing, 1.0 / (1.0 + (block / d0) ** 2), 0.0)
    per_residue = np.where(counts > 0, terms.sum(axis=1) / np.maximum(counts, 1), 0.0)
    return float(per_residue.max())


def ipsae_asym(
    pae: NDArray[np.floating],
    asym_id: NDArray[np.generic],
    chain_a: int,
    chain_b: int,
    cutoff: float = DEFAULT_PAE_CUTOFF,
) -> tuple[float, float]:
    """Return ``(A to B, B to A)``."""
    return (
        ipsae_directional(pae, asym_id, chain_a, chain_b, cutoff),
        ipsae_directional(pae, asym_id, chain_b, chain_a, cutoff),
    )


def ipsae_max(
    pae: NDArray[np.floating],
    asym_id: NDArray[np.generic],
    chain_a: int,
    chain_b: int,
    cutoff: float = DEFAULT_PAE_CUTOFF,
) -> float:
    """Return the larger of the two directions."""
    return max(ipsae_asym(pae, asym_id, chain_a, chain_b, cutoff))

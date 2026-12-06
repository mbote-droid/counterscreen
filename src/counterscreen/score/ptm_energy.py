"""pTMEnergy: an energy over a model's predicted-error distributions.

Defined by Nori et al. 2025 (arXiv:2505.21241, section 3.2, Eq. 7 and 8). The
model's PAE head outputs, for every residue pair (i, j), logits over B error
bins. Where the usual pTM and ipTM turn those logits into probabilities and
take an expected TM-score, pTMEnergy keeps them as unnormalised log weights:

    E = - (1 / |I|) * sum over inter-chain pairs (i, j) of
            log sum over bins b of  g(d_b) * exp(logit_ijb)

with the pTM kernel ``g(d) = 1 / (1 + (d / d0(N))^2)`` and
``d0(N) = 1.24 * (max(N, 19) - 15)^(1/3) - 1.8``. The clip at 19 matches
Boltz's own ``tm_function``, so the kernel is the one Boltz uses for its pTM.

Three things to know before using it.

**Lower energy means the model finds the complex more likely.** The paper
negates it for screening so that higher is better. This function returns the
energy as defined; negate it where a higher-is-better score is wanted.

**It is not invariant to the scale of the logits.** Adding a constant ``c`` to
every logit changes the result by ``-c``, because the softmax denominator is
deliberately left out. A value is therefore only comparable with another value
from the *same model*. That is acceptable here because the study ranks on a
margin, the target score minus the decoy score from the same model and seeds,
and never on a raw value across models.

**Boltz does not write these logits.** `scripts/kaggle/cell5_ptmenergy.py`
saves them without editing Boltz.
"""

import numpy as np
from numpy.typing import NDArray

#: Boltz's PAE head covers 0 to 32 angstroms.
PAE_RANGE = 32.0

#: Boltz clips the length at 19 so that d0 stays positive for short inputs.
MIN_LENGTH = 19

#: Logits are a square matrix over tokens with one value per error bin.
LOGIT_DIMENSIONS = 3


def bin_centres(n_bins: int) -> NDArray[np.float64]:
    """Centres of ``n_bins`` equal error bins covering 0 to 32 angstroms."""
    width = PAE_RANGE / n_bins
    return np.asarray((np.arange(n_bins) + 0.5) * width, dtype=np.float64)


def tm_kernel(distance: NDArray[np.float64], n_tokens: int) -> NDArray[np.float64]:
    """Return the pTM kernel ``g`` for a complex of ``n_tokens`` tokens."""
    d0 = 1.24 * (max(n_tokens, MIN_LENGTH) - 15) ** (1.0 / 3.0) - 1.8
    return np.asarray(1.0 / (1.0 + (distance / d0) ** 2), dtype=np.float64)


def ptm_energy(logits: NDArray[np.floating], asym_id: NDArray[np.integer]) -> float:
    """Return the pTMEnergy of one prediction.

    ``logits`` has shape ``(N, N, B)``: raw PAE-head logits, padding removed.
    ``asym_id`` has shape ``(N,)`` and gives each token's chain. Only pairs in
    different chains contribute.
    """
    values = np.asarray(logits, dtype=np.float64)
    chains = np.asarray(asym_id)
    if values.ndim != LOGIT_DIMENSIONS or values.shape[0] != values.shape[1]:
        message = f"logits must have shape (N, N, B), got {values.shape}"
        raise ValueError(message)
    n_tokens, _, n_bins = values.shape
    if chains.shape != (n_tokens,):
        message = f"asym_id must have shape ({n_tokens},), got {chains.shape}"
        raise ValueError(message)
    inter = chains[:, None] != chains[None, :]
    if not inter.any():
        message = "pTMEnergy needs at least two chains; this input has one"
        raise ValueError(message)
    log_g = np.log(tm_kernel(bin_centres(n_bins), n_tokens))
    shifted = values[inter] + log_g  # (pairs, B)
    peak = shifted.max(axis=-1, keepdims=True)
    log_sum = peak[:, 0] + np.log(np.exp(shifted - peak).sum(axis=-1))
    return float(-log_sum.mean())

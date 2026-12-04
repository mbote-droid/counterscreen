"""pTMEnergy against its definition, written out the slow way."""

import math

import numpy as np
import pytest

from counterscreen.score.ptm_energy import bin_centres, ptm_energy, tm_kernel

N_BINS = 64


def _slow(logits: np.ndarray, asym_id: np.ndarray) -> float:
    """Compute the paper's Eq. 8 with explicit loops and no vectorising."""
    n = len(asym_id)
    d0 = 1.24 * (max(n, 19) - 15) ** (1 / 3) - 1.8
    centres = [(k + 0.5) * 32.0 / logits.shape[-1] for k in range(logits.shape[-1])]
    total, count = 0.0, 0
    for i in range(n):
        for j in range(n):
            if asym_id[i] == asym_id[j]:
                continue
            inner = sum(
                (1.0 / (1.0 + (centres[b] / d0) ** 2)) * math.exp(logits[i, j, b])
                for b in range(logits.shape[-1])
            )
            total += math.log(inner)
            count += 1
    return -total / count


def _inputs(seed: int = 0, n: int = 24) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    asym = np.array([0] * (n - 5) + [1] * 5)
    return rng.normal(size=(n, n, N_BINS)), asym


def test_matches_the_definition_written_out_with_loops() -> None:
    logits, asym = _inputs()
    assert ptm_energy(logits, asym) == pytest.approx(_slow(logits, asym), rel=1e-9)


def test_adding_a_constant_to_every_logit_lowers_the_energy_by_that_constant() -> None:
    """The softmax denominator is left out on purpose, so the scale matters."""
    logits, asym = _inputs(1)
    assert ptm_energy(logits + 2.5, asym) == pytest.approx(ptm_energy(logits, asym) - 2.5)


def test_only_inter_chain_pairs_contribute() -> None:
    logits, asym = _inputs(2)
    changed = logits.copy()
    same_chain = asym[:, None] == asym[None, :]
    changed[same_chain] += 7.0
    assert ptm_energy(changed, asym) == pytest.approx(ptm_energy(logits, asym))


def test_mass_on_low_error_bins_gives_lower_energy_than_on_high_error_bins() -> None:
    n = 24
    asym = np.array([0] * (n - 5) + [1] * 5)
    low = np.full((n, n, N_BINS), -10.0)
    low[..., 0] = 10.0
    high = np.full((n, n, N_BINS), -10.0)
    high[..., -1] = 10.0
    assert ptm_energy(low, asym) < ptm_energy(high, asym)


def test_a_single_chain_is_refused() -> None:
    logits, _ = _inputs()
    with pytest.raises(ValueError, match="two chains"):
        ptm_energy(logits, np.zeros(logits.shape[0], dtype=int))


def test_wrong_shapes_are_refused() -> None:
    logits, asym = _inputs()
    with pytest.raises(ValueError, match="asym_id"):
        ptm_energy(logits, asym[:-1])
    with pytest.raises(ValueError, match="shape"):
        ptm_energy(logits[0], asym)


def test_the_kernel_is_one_at_zero_error_and_falls_with_error() -> None:
    kernel = tm_kernel(bin_centres(N_BINS), 100)
    assert 0.9 < kernel[0] <= 1.0
    assert np.all(np.diff(kernel) < 0)


def test_short_inputs_use_the_clipped_length() -> None:
    d = np.array([1.0, 5.0])
    np.testing.assert_allclose(tm_kernel(d, 5), tm_kernel(d, 19))

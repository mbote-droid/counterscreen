# mypy: disallow_any_decorated=false
# hypothesis types @given as Callable[..., None], which disallow_any_decorated
# rejects. Relaxing that one flag here keeps strict mode everywhere else.
"""ipSAE invariants, including flank padding (TRAPS.md T-04).

ipSAE keeps only residue pairs whose PAE is below the cutoff. Residues that
pass nothing add no partner and no score, so a chain padded with flexible
flanks must score exactly as before. These tests state that as a property.
"""

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from counterscreen.score.ipsae import ipsae_asym, ipsae_directional

CUTOFF = 10.0
# Sums over different column counts differ in the last bits, not in the score.
TOLERANCE = 1e-12
size = st.integers(min_value=2, max_value=14)
flank = st.integers(min_value=1, max_value=20)
seeds = st.integers(min_value=0, max_value=10_000)


def _complex(n_a: int, n_b: int, seed: int) -> tuple[np.ndarray, np.ndarray]:
    """Return a random asymmetric PAE matrix for two chains, and the chain ids."""
    rng = np.random.default_rng(seed)
    total = n_a + n_b
    pae = rng.uniform(0.2, 30.0, size=(total, total))
    ids = np.array([0] * n_a + [1] * n_b)
    return pae, ids


def _pad_chain_b(
    pae: np.ndarray, ids: np.ndarray, extra: int, seed: int
) -> tuple[np.ndarray, np.ndarray]:
    """Append ``extra`` residues to chain B whose PAE is above the cutoff everywhere."""
    rng = np.random.default_rng(seed)
    total = pae.shape[0]
    padded = rng.uniform(CUTOFF, 40.0, size=(total + extra, total + extra))
    padded[:total, :total] = pae
    return padded, np.concatenate([ids, np.full(extra, 1)])


@settings(max_examples=200, deadline=None)
@given(n_a=size, n_b=size, extra=flank, seed=seeds)
def test_flexible_flanks_do_not_change_either_direction(
    n_a: int, n_b: int, extra: int, seed: int
) -> None:
    pae, ids = _complex(n_a, n_b, seed)
    padded, padded_ids = _pad_chain_b(pae, ids, extra, seed + 1)
    assert ipsae_asym(padded, padded_ids, 0, 1, CUTOFF) == pytest.approx(
        ipsae_asym(pae, ids, 0, 1, CUTOFF), abs=TOLERANCE
    )


@settings(max_examples=200, deadline=None)
@given(n_a=size, n_b=size, extra=flank, seed=seeds)
def test_a_third_chain_does_not_change_a_chain_pair(
    n_a: int, n_b: int, extra: int, seed: int
) -> None:
    pae, ids = _complex(n_a, n_b, seed)
    rng = np.random.default_rng(seed + 2)
    total = pae.shape[0]
    bigger = rng.uniform(0.2, 30.0, size=(total + extra, total + extra))
    bigger[:total, :total] = pae
    bigger_ids = np.concatenate([ids, np.full(extra, 2)])
    assert ipsae_asym(bigger, bigger_ids, 0, 1, CUTOFF) == pytest.approx(
        ipsae_asym(pae, ids, 0, 1, CUTOFF), abs=TOLERANCE
    )


@settings(max_examples=200, deadline=None)
@given(n_a=size, n_b=size, seed=seeds)
def test_scores_stay_between_zero_and_one(n_a: int, n_b: int, seed: int) -> None:
    pae, ids = _complex(n_a, n_b, seed)
    for first, second in ((0, 1), (1, 0)):
        assert 0.0 <= ipsae_directional(pae, ids, first, second, CUTOFF) <= 1.0


@settings(max_examples=200, deadline=None)
@given(n_a=size, n_b=size, seed=seeds)
def test_chain_labels_do_not_matter(n_a: int, n_b: int, seed: int) -> None:
    pae, ids = _complex(n_a, n_b, seed)
    relabelled = np.where(ids == 0, 7, 3)
    assert ipsae_directional(pae, relabelled, 7, 3, CUTOFF) == pytest.approx(
        ipsae_directional(pae, ids, 0, 1, CUTOFF), abs=TOLERANCE
    )


@settings(max_examples=200, deadline=None)
@given(n_a=size, n_b=size, seed=seeds)
def test_reordering_residues_inside_a_chain_changes_nothing(n_a: int, n_b: int, seed: int) -> None:
    pae, ids = _complex(n_a, n_b, seed)
    order = np.random.default_rng(seed + 3).permutation(pae.shape[0])
    assert ipsae_directional(pae[np.ix_(order, order)], ids[order], 0, 1, CUTOFF) == pytest.approx(
        ipsae_directional(pae, ids, 0, 1, CUTOFF), abs=TOLERANCE
    )

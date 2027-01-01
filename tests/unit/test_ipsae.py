"""ipSAE against its definition, written out the slow way, plus invariants."""

import numpy as np
import pytest
from numpy.typing import NDArray

from counterscreen.score.ipsae import (
    d0_for,
    ipsae_asym,
    ipsae_directional,
    ipsae_max,
)


def _slow(pae: np.ndarray, asym: np.ndarray, a: int, b: int, cutoff: float) -> float:
    """Compute the definition with explicit loops and no numpy tricks."""
    best = 0.0
    for i in range(len(asym)):
        if asym[i] != a:
            continue
        partners = [j for j in range(len(asym)) if asym[j] == b and pae[i, j] < cutoff]
        if not partners:
            continue
        n0 = max(len(partners), 26)
        d0 = max(1.0, 1.24 * (n0 - 15) ** (1 / 3) - 1.8)
        score = sum(1 / (1 + (pae[i, j] / d0) ** 2) for j in partners) / len(partners)
        best = max(best, score)
    return best


def _random(seed: int, n_a: int = 40, n_b: int = 15) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    pae = rng.uniform(0, 31, size=(n_a + n_b, n_a + n_b))
    return pae, np.array([0] * n_a + [1] * n_b)


@pytest.mark.parametrize("seed", range(6))
@pytest.mark.parametrize("cutoff", [5.0, 10.0, 15.0])
def test_matches_the_loop_version(seed: int, cutoff: float) -> None:
    pae, asym = _random(seed)
    assert ipsae_directional(pae, asym, 0, 1, cutoff) == pytest.approx(
        _slow(pae, asym, 0, 1, cutoff), rel=1e-12
    )
    assert ipsae_directional(pae, asym, 1, 0, cutoff) == pytest.approx(
        _slow(pae, asym, 1, 0, cutoff), rel=1e-12
    )


def test_d0_values_worked_by_hand() -> None:
    # Below 26 residues the count is clamped to 26: 1.24 * 11 ** (1/3) - 1.8 = 0.958 -> floor 1.
    assert d0_for(3) == pytest.approx(1.0)
    assert d0_for(26) == pytest.approx(1.0)
    # 100 residues: 1.24 * 85 ** (1/3) - 1.8 = 3.652
    assert d0_for(100) == pytest.approx(1.24 * 85 ** (1 / 3) - 1.8)
    assert 3.65 < float(d0_for(100)) < 3.66


def test_zero_error_everywhere_scores_one() -> None:
    asym = np.array([0] * 30 + [1] * 10)
    assert ipsae_max(np.zeros((40, 40)), asym, 0, 1) == pytest.approx(1.0)


def test_nothing_below_the_cutoff_scores_zero() -> None:
    asym = np.array([0] * 30 + [1] * 10)
    assert ipsae_max(np.full((40, 40), 25.0), asym, 0, 1, cutoff=10.0) == 0.0


def test_one_residue_pair_worked_by_hand() -> None:
    # One residue in A sees one partner at PAE 2 A; everything else is above the cutoff.
    asym = np.array([0, 0, 1, 1])
    pae = np.full((4, 4), 30.0)
    pae[0, 2] = 2.0
    # n0 = 1 -> clamped to 26 -> d0 = 1.0; term = 1 / (1 + 4) = 0.2
    assert ipsae_directional(pae, asym, 0, 1, cutoff=10.0) == pytest.approx(0.2)
    # B to A: no entry in rows 2-3 is below the cutoff, so 0.
    assert ipsae_directional(pae, asym, 1, 0, cutoff=10.0) == 0.0
    assert ipsae_max(pae, asym, 0, 1, cutoff=10.0) == pytest.approx(0.2)


def test_direction_matters_and_max_is_the_larger() -> None:
    pae, asym = _random(3)
    # Make A to B much better than B to A.
    pae[np.ix_(asym == 0, asym == 1)] = 1.0
    forward, backward = ipsae_asym(pae, asym, 0, 1)
    assert forward > backward
    assert ipsae_max(pae, asym, 0, 1) == max(forward, backward)
    assert ipsae_max(pae, asym, 1, 0) == ipsae_max(pae, asym, 0, 1)


def test_lowering_errors_that_already_pass_never_lowers_the_score() -> None:
    # Only entries already below the cutoff are changed, so the same residues pass and d0
    # is unchanged; every term can only grow. (Lowering errors across the cutoff is not
    # safe: it adds partners and raises d0, and the score can fall.)
    pae, asym = _random(4)
    better = pae.copy()
    block = np.ix_(asym == 0, asym == 1)
    inside = better[block] < 10.0
    better[block] = np.where(inside, better[block] * 0.5, better[block])
    assert ipsae_directional(better, asym, 0, 1) >= ipsae_directional(pae, asym, 0, 1)


def test_lowering_errors_across_the_cutoff_can_lower_the_score() -> None:
    # One residue, one good partner (PAE 1) and one partner just above the cutoff (10.5).
    # Pulling the second under the cutoff adds a weaker partner to the average.
    asym = np.array([0, 1, 1])
    before = np.array([[0.0, 1.0, 10.5], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
    after = before.copy()
    after[0, 2] = 9.5
    assert ipsae_directional(after, asym, 0, 1) < ipsae_directional(before, asym, 0, 1)


def test_reordering_residues_within_a_chain_changes_nothing() -> None:
    pae, asym = _random(5)
    rng = np.random.default_rng(0)
    perm = np.concatenate([rng.permutation(40), 40 + rng.permutation(15)])
    assert ipsae_directional(pae[np.ix_(perm, perm)], asym[perm], 0, 1) == pytest.approx(
        ipsae_directional(pae, asym, 0, 1)
    )


def test_intra_chain_errors_do_not_matter() -> None:
    pae, asym = _random(6)
    changed = pae.copy()
    same = asym[:, None] == asym[None, :]
    changed[same] = 0.0
    assert ipsae_max(changed, asym, 0, 1) == pytest.approx(ipsae_max(pae, asym, 0, 1))


def test_chain_labels_do_not_need_to_be_zero_and_one() -> None:
    pae, asym = _random(7)
    relabelled = np.where(asym == 0, 7, 3)
    assert ipsae_max(pae, relabelled, 7, 3) == pytest.approx(ipsae_max(pae, asym, 0, 1))


def test_score_is_between_zero_and_one() -> None:
    for seed in range(20):
        pae, asym = _random(seed)
        value = ipsae_max(pae, asym, 0, 1)
        assert 0.0 <= value <= 1.0


@pytest.mark.parametrize(
    ("pae", "asym", "message"),
    [
        (np.zeros((3, 4)), np.array([0, 0, 1]), "square"),
        (np.zeros((3, 3)), np.array([0, 1]), "chain ids"),
        (np.array([[0.0, np.nan], [1.0, 0.0]]), np.array([0, 1]), "NaN"),
        (np.array([[0.0, -1.0], [1.0, 0.0]]), np.array([0, 1]), "negative"),
    ],
)
def test_bad_input_is_refused(
    pae: NDArray[np.float64], asym: NDArray[np.int_], message: str
) -> None:
    with pytest.raises(ValueError, match=message):
        ipsae_directional(pae, asym, 0, 1)


def test_same_chain_or_missing_chain_is_refused() -> None:
    pae, asym = _random(0)
    with pytest.raises(ValueError, match="two different chains"):
        ipsae_directional(pae, asym, 0, 0)
    with pytest.raises(ValueError, match="two different chains"):
        ipsae_directional(pae, asym, 0, 9)
    with pytest.raises(ValueError, match="cutoff"):
        ipsae_directional(pae, asym, 0, 1, cutoff=0.0)


def test_a_pae_value_exactly_at_the_cutoff_does_not_count() -> None:
    """The definition keeps values below the cutoff; the reference script uses a strict test."""
    pae = np.array([[0.0, 10.0], [10.0, 0.0]])
    ids = np.array([0, 1])
    assert ipsae_directional(pae, ids, 0, 1, 10.0) == 0.0
    assert ipsae_directional(pae, ids, 0, 1, 10.5) > 0.0

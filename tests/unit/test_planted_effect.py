"""A planted effect and a planted null, through the margin and the G4 noise gate.

The seed scores are built from a known true margin plus seed noise. The margin
must recover the planted size, and the gate must pass a real effect and reject
a null. The false-pass and detection rates are measured over many draws.

Expected values, for five seeds, noise SD s, and a floor equal to s:

* the margin mean has SD s * sqrt(2) / sqrt(5), about 0.63 s;
* the gate passes when the mean is above 2 s, which a null does with
  probability near 0.0007 (z = 3.2);
* a planted effect of 5 s passes with probability near 0.9999 (z = 4.7).

The limits below are looser than these values and were fixed before the run.
"""

import numpy as np
import pytest

from counterscreen.core.noise import NoiseFloor
from counterscreen.score.margins import ArmScores, CounterScreen, TargetRole

SEEDS = (101, 102, 103, 104, 105)
NOISE = 0.04
DRAWS = 4000
GATE_MULTIPLE = 2.0
FALSE_PASS_LIMIT = 0.01
DETECTION_FLOOR = 0.99


def _floor() -> NoiseFloor:
    return NoiseFloor(
        metric="ipsae", sd=NOISE, repeats=5, source="tests/unit/test_planted_effect.py"
    )


def _screen(rng: np.random.Generator, effect: float) -> CounterScreen:
    base = 0.5
    target = {seed: base + effect + rng.normal(0.0, NOISE) for seed in SEEDS}
    decoy = {seed: base + rng.normal(0.0, NOISE) for seed in SEEDS}
    return CounterScreen(
        design_id="planted",
        metric="ipsae",
        arms=(
            ArmScores.create("T+", TargetRole.TARGET, target),
            ArmScores.create("D1", TargetRole.MUTATION_DECOY, decoy),
        ),
    )


def test_the_planted_margin_is_recovered_on_average() -> None:
    rng = np.random.default_rng(11)
    effect = 0.2
    means = [_screen(rng, effect).m_mut().mean for _ in range(DRAWS)]
    standard_error = NOISE * np.sqrt(2.0) / np.sqrt(len(SEEDS)) / np.sqrt(DRAWS)
    assert float(np.mean(means)) == pytest.approx(effect, abs=5 * standard_error)


def test_a_planted_null_rarely_passes_the_gate() -> None:
    rng = np.random.default_rng(12)
    passes = sum(
        _screen(rng, 0.0).m_mut().exceeds_noise(GATE_MULTIPLE, _floor()) for _ in range(DRAWS)
    )
    assert passes / DRAWS <= FALSE_PASS_LIMIT


def test_a_planted_effect_of_five_noise_units_is_nearly_always_detected() -> None:
    rng = np.random.default_rng(13)
    passes = sum(
        _screen(rng, 5 * NOISE).m_mut().exceeds_noise(GATE_MULTIPLE, _floor()) for _ in range(DRAWS)
    )
    assert passes / DRAWS >= DETECTION_FLOOR


def test_a_planted_effect_in_the_wrong_direction_never_passes() -> None:
    rng = np.random.default_rng(14)
    passes = sum(
        _screen(rng, -5 * NOISE).m_mut().exceeds_noise(GATE_MULTIPLE, _floor())
        for _ in range(DRAWS)
    )
    assert passes == 0

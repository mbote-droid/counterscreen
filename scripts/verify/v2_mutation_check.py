"""V2 -- mutation check of the margin, noise gate and ipSAE code.

Each mutant is a deliberate one-line defect. The check copies the package and
the tests into a temporary folder, applies one defect, runs the tests that
cover that code, and records whether any test fails. A failing test kills the
mutant. A mutant that no test notices survives, and a survivor is a missing
test.

The mutation score is the fraction of mutants killed (``PROTOCOL.md`` section
12.4b, level 1). The table below lists the registered mutants first, then the
extra ones added for the margin, the noise gate and ipSAE.

Defects that the code cannot express, or that change nothing, are listed in
``NOT_RUN`` with the reason. They are not counted.

Usage: ``python scripts/verify/v2_mutation_check.py [output.json]``
"""

from __future__ import annotations

import dataclasses
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
MARGINS = "src/counterscreen/score/margins.py"
IPSAE = "src/counterscreen/score/ipsae.py"
NOISE = "src/counterscreen/core/noise.py"

MARGIN_TESTS = (
    "tests/unit/test_margins.py",
    "tests/unit/test_noise.py",
    "tests/unit/test_ranking.py",
    "tests/unit/test_planted_effect.py",
    "tests/property/test_margin_properties.py",
)
IPSAE_TESTS = (
    "tests/unit/test_ipsae.py",
    "tests/unit/test_v1_ipsae_check.py",
    "tests/property/test_ipsae_properties.py",
)

KILLED_EXIT_CODE = 1


class Stop(Exception):  # noqa: N818 - a stop condition, not an error
    """Raised to end the check with a message."""


@dataclasses.dataclass(frozen=True)
class Mutant:
    """One deliberate defect."""

    ident: str
    registered: bool
    path: str
    old: str
    new: str
    what: str
    tests: tuple[str, ...]


MUTANTS = (
    Mutant(
        "R1",
        True,
        MARGINS,
        "(seed, minuend.at(seed) - max(arm.at(seed) for arm in subtrahend))",
        "(seed, max(arm.at(seed) for arm in subtrahend) - minuend.at(seed))",
        "invert the sign of the margin",
        MARGIN_TESTS,
    ),
    Mutant(
        "R4",
        True,
        MARGINS,
        "            [self._single(TargetRole.MUTATION_DECOY)],\n",
        "            [self._single(TargetRole.PEPTIDE_FREE_DECOY)],\n",
        "swap D1 and D2 in M_mut",
        MARGIN_TESTS,
    ),
    Mutant(
        "M01",
        False,
        MARGINS,
        "        if len(seed_sets) != 1:",
        "        if False:",
        "accept arms scored at different seeds",
        MARGIN_TESTS,
    ),
    Mutant(
        "M02",
        False,
        MARGINS,
        "        degrees += freedom",
        "        degrees += 1",
        "pooled SD divides by the arm count, not the degrees of freedom",
        MARGIN_TESTS,
    ),
    Mutant(
        "M03",
        False,
        NOISE,
        "        return max(within_design_sd, self.sd)",
        "        return min(within_design_sd, self.sd)",
        "gate denominator takes the smaller of the two readings",
        MARGIN_TESTS,
    ),
    Mutant(
        "M04",
        False,
        MARGINS,
        "        return self.mean > sd_multiple * self.noise_denominator(floor)",
        "        return self.mean >= sd_multiple * self.noise_denominator(floor)",
        "gate passes a margin exactly on the limit",
        MARGIN_TESTS,
    ),
    Mutant(
        "M05",
        False,
        MARGINS,
        "        return self.mean > sd_multiple * self.noise_denominator(floor)",
        "        return abs(self.mean) > sd_multiple * self.noise_denominator(floor)",
        "gate is two-sided: a negative margin passes",
        MARGIN_TESTS,
    ),
    Mutant(
        "M06",
        False,
        MARGINS,
        "        return statistics.fmean(self.values)\n\n    @property\n"
        "    def sd(self) -> float:\n"
        '        """Standard deviation of the margin itself across seeds."""',
        "        return max(self.values)\n\n    @property\n"
        "    def sd(self) -> float:\n"
        '        """Standard deviation of the margin itself across seeds."""',
        "margin mean replaced by its maximum",
        MARGIN_TESTS,
    ),
    Mutant(
        "M07",
        False,
        MARGINS,
        "        return statistics.stdev(self.values)\n\n    def at(",
        "        return statistics.pstdev(self.values)\n\n    def at(",
        "arm SD uses the population formula",
        MARGIN_TESTS,
    ),
    Mutant(
        "M08",
        False,
        MARGINS,
        "(seed, minuend.at(seed) - max(arm.at(seed) for arm in subtrahend))",
        "(seed, minuend.at(seed) - min(arm.at(seed) for arm in subtrahend))",
        "variant margin uses the weakest decoy, not the strongest",
        MARGIN_TESTS,
    ),
    Mutant(
        "M09",
        False,
        MARGINS,
        "MIN_SEEDS = 2",
        "MIN_SEEDS = 1",
        "accept a single seed",
        MARGIN_TESTS,
    ),
    Mutant(
        "M10",
        False,
        MARGINS,
        "        if floor.metric != self.metric:",
        "        if False:",
        "judge a margin against a floor measured on another metric",
        MARGIN_TESTS,
    ),
    Mutant(
        "M11",
        False,
        MARGINS,
        "        if len(set(seeds)) != len(seeds):",
        "        if False:",
        "accept an arm that repeats a seed",
        MARGIN_TESTS,
    ),
    Mutant(
        "M12",
        False,
        MARGINS,
        "        if any(not math.isfinite(value) for _, value in self.scores):",
        "        if False:",
        "accept a non-finite confidence value",
        MARGIN_TESTS,
    ),
    Mutant(
        "M13",
        False,
        MARGINS,
        'method="inclusive"',
        'method="exclusive"',
        "quartiles use the exclusive method",
        MARGIN_TESTS,
    ),
    Mutant(
        "M14",
        False,
        NOISE,
        "        return TIE_TOLERANCE_SD_FRACTION * self.sd",
        "        return self.sd",
        "tie tolerance is the whole floor, not half",
        MARGIN_TESTS,
    ),
    Mutant(
        "I01",
        False,
        IPSAE,
        "    passing = block < cutoff",
        "    passing = block <= cutoff",
        "a PAE value exactly at the cutoff counts as passing",
        IPSAE_TESTS,
    ),
    Mutant(
        "I02",
        False,
        IPSAE,
        "MIN_RESIDUES = 26",
        "MIN_RESIDUES = 27",
        "floor of 27 on the residue count",
        IPSAE_TESTS,
    ),
    Mutant(
        "I03",
        False,
        IPSAE,
        "MIN_D0 = 1.0",
        "MIN_D0 = 0.5",
        "minimum d0 of 0.5",
        IPSAE_TESTS,
    ),
    Mutant(
        "I04",
        False,
        IPSAE,
        "1.24 * (length - 15.0) ** (1.0 / 3.0) - 1.8",
        "1.24 * (length - 15.0) ** (1.0 / 3.0) - 1.0",
        "wrong constant in d0",
        IPSAE_TESTS,
    ),
    Mutant(
        "I05",
        False,
        IPSAE,
        "    block = matrix[np.ix_(rows, cols)]",
        "    block = matrix[np.ix_(cols, rows)].T",
        "read the matrix transposed (direction swapped)",
        IPSAE_TESTS,
    ),
    Mutant(
        "I06",
        False,
        IPSAE,
        "    return float(per_residue.max())",
        "    return float(per_residue.mean())",
        "score is the mean over residues, not the best residue",
        IPSAE_TESTS,
    ),
    Mutant(
        "I07",
        False,
        IPSAE,
        "    return max(ipsae_asym(pae, asym_id, chain_a, chain_b, cutoff))",
        "    return min(ipsae_asym(pae, asym_id, chain_a, chain_b, cutoff))",
        "the combined score is the smaller direction",
        IPSAE_TESTS,
    ),
    Mutant(
        "I08",
        False,
        IPSAE,
        "terms.sum(axis=1) / np.maximum(counts, 1)",
        "terms.sum(axis=1) / block.shape[1]",
        "average over all partners, not only those below the cutoff",
        IPSAE_TESTS,
    ),
    Mutant(
        "I09",
        False,
        IPSAE,
        "1.0 / (1.0 + (block / d0) ** 2)",
        "1.0 / (1.0 + (block / d0) ** 1)",
        "wrong power in the TM-score term",
        IPSAE_TESTS,
    ),
    Mutant(
        "I10",
        False,
        IPSAE,
        "    if (pae < 0).any():",
        "    if False:",
        "accept a negative PAE value",
        IPSAE_TESTS,
    ),
    Mutant(
        "I11",
        False,
        IPSAE,
        "    if rows.size == 0 or cols.size == 0 or from_chain == to_chain:",
        "    if rows.size == 0 or cols.size == 0:",
        "accept the same chain on both sides",
        IPSAE_TESTS,
    ),
)

NOT_RUN = (
    (
        "R2",
        "pooled SD across designs instead of within",
        "not expressible: a CounterScreen holds one design, so the wrong sum cannot be written",
    ),
    (
        "R3",
        "skip gate G3",
        "outside the margin, noise and ipSAE code; belongs to the gate contract tests",
    ),
    (
        "R5",
        "crystal pose as a control seed",
        "outside this code; belongs to the control-panel provenance tests",
    ),
    (
        "R6",
        "write to results/raw from analyze",
        "outside this code; belongs to the immutability checks",
    ),
    (
        "R7",
        "bootstrap reported before the hierarchical model",
        "the statistics code is not written yet (V3)",
    ),
    (
        "P1",
        "pair margins by position instead of seed",
        "no effect: arms are sorted by seed and must share the same seeds, so position equals seed",
    ),
)


def prepare(folder: Path) -> None:
    """Copy the package, tests, verify scripts and project file into a scratch folder."""
    shutil.copytree(ROOT / "src", folder / "src", ignore=shutil.ignore_patterns("__pycache__"))
    shutil.copytree(ROOT / "tests", folder / "tests", ignore=shutil.ignore_patterns("__pycache__"))
    shutil.copytree(
        ROOT / "scripts" / "verify",
        folder / "scripts" / "verify",
        ignore=shutil.ignore_patterns("__pycache__"),
    )
    shutil.copy(ROOT / "pyproject.toml", folder / "pyproject.toml")


def apply(folder: Path, mutant: Mutant) -> None:
    """Apply one defect. The text to replace must occur exactly once."""
    target = folder / mutant.path
    text = target.read_text()
    found = text.count(mutant.old)
    if found != 1:
        message = f"{mutant.ident}: expected one match in {mutant.path}, found {found}"
        raise Stop(message)
    target.write_text(text.replace(mutant.old, mutant.new))


def run_tests(folder: Path, tests: tuple[str, ...]) -> subprocess.CompletedProcess[str]:
    """Run the covering tests in the scratch folder."""
    env = {**os.environ, "PYTHONPATH": str(folder / "src")}
    command = [sys.executable, "-m", "pytest", "-x", "-q", "-p", "no:cacheprovider", *tests]
    return subprocess.run(  # noqa: S603
        command, cwd=folder, env=env, capture_output=True, text=True, check=False
    )


def confirm_scratch_import(folder: Path) -> None:
    """Make sure the tests import the scratch copy and not the original package."""
    env = {**os.environ, "PYTHONPATH": str(folder / "src")}
    code = "import counterscreen, sys; print(counterscreen.__file__)"
    result = subprocess.run(  # noqa: S603
        [sys.executable, "-c", code],
        cwd=folder,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    path = Path(result.stdout.strip()).resolve()
    if folder.resolve() not in path.parents:
        message = f"tests would import {path}, not the scratch copy under {folder}"
        raise Stop(message)


def check_table() -> None:
    """Stop at once if any defect text does not match the source exactly once."""
    for mutant in MUTANTS:
        found = (ROOT / mutant.path).read_text().count(mutant.old)
        if found != 1:
            message = f"{mutant.ident}: expected one match in {mutant.path}, found {found}"
            raise Stop(message)


def check_all(only: set[str] | None = None) -> list[dict[str, Any]]:
    """Run every mutant. Return one record each."""
    check_table()
    records: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="v2_mutation_") as scratch:
        base = Path(scratch) / "base"
        base.mkdir()
        prepare(base)
        confirm_scratch_import(base)
        for tests in {MARGIN_TESTS, IPSAE_TESTS}:
            result = run_tests(base, tests)
            if result.returncode != 0:
                message = f"the tests fail before any defect is added:\n{result.stdout[-800:]}"
                raise Stop(message)
        print("unchanged code: all covering tests pass")
        for mutant in MUTANTS:
            if only and mutant.ident not in only:
                continue
            folder = Path(scratch) / mutant.ident
            folder.mkdir()
            prepare(folder)
            apply(folder, mutant)
            result = run_tests(folder, mutant.tests)
            if result.returncode == KILLED_EXIT_CODE:
                outcome = "killed"
            elif result.returncode == 0:
                outcome = "SURVIVED"
            else:
                outcome = "ERROR"
            failing = next(
                (line for line in result.stdout.splitlines() if line.startswith("FAILED")), ""
            )
            records.append(
                {
                    "id": mutant.ident,
                    "registered": mutant.registered,
                    "defect": mutant.what,
                    "outcome": outcome,
                    "first_failing_test": failing.removeprefix("FAILED ").split(" - ")[0],
                }
            )
            print(f"{mutant.ident:4} {outcome:8} {mutant.what}")
            shutil.rmtree(folder)
    return records


def main(argv: list[str]) -> int:
    """Run the check, print the score and write the record."""
    output = Path(argv[1]) if len(argv) > 1 else ROOT / "benchmarks" / "v2_mutation_check.json"
    try:
        records = check_all()
    except Stop as stop:
        print(f"STOPPED: {stop}")
        return 6
    killed = sum(r["outcome"] == "killed" for r in records)
    errors = [r["id"] for r in records if r["outcome"] == "ERROR"]
    survivors = [r["id"] for r in records if r["outcome"] == "SURVIVED"]
    score = killed / len(records)
    print(f"\nmutation score {killed}/{len(records)} = {score:.3f}")
    if survivors:
        print("survivors (missing tests): " + ", ".join(survivors))
    if errors:
        print("errors (not counted as kills): " + ", ".join(errors))
    output.parent.mkdir(parents=True, exist_ok=True)
    summary = {
        "score": score,
        "killed": killed,
        "total": len(records),
        "records": records,
        "not_run": [{"id": i, "defect": d, "reason": r} for i, d, r in NOT_RUN],
    }
    output.write_text(json.dumps(summary, indent=2) + "\n")
    return 0 if not survivors and not errors else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))

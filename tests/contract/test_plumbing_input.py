"""The plumbing input must be the real KRAS G12D, checked against UniProt.

An earlier version of these cells carried a KRAS sequence typed from memory,
and it differed from UniProt at six positions besides the intended G12D. The
fixture ``tests/data/uniprot_P01116.fasta`` is the UniProt record; this test
fails if any cell's copy drifts from it.
"""

import importlib.util
import pathlib
from typing import Any

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
FASTA = ROOT / "tests" / "data" / "uniprot_P01116.fasta"
CELLS = ("cell4_smoke_prediction", "cell5_ptmenergy")
CONSTRUCT_LENGTH = 169  # residues 1-169, the catalytic domain used in the cells
G12 = 12  # 1-based position of the mutated residue


def _uniprot() -> str:
    lines = FASTA.read_text().splitlines()
    assert lines[0].startswith(">sp|P01116|RASK_HUMAN"), "fixture is not the P01116 record"
    return "".join(lines[1:])


def _load(name: str) -> Any:
    path = ROOT / "scripts" / "kaggle" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_fixture_is_the_189_residue_uniprot_record_with_glycine_12() -> None:
    sequence = _uniprot()
    assert len(sequence) == 189
    assert sequence[G12 - 1] == "G"
    assert set(sequence) <= set("ACDEFGHIKLMNPQRSTVWY")


@pytest.mark.parametrize("cell", CELLS)
def test_each_cell_uses_uniprot_residues_1_to_169_with_only_g12d_changed(cell: str) -> None:
    reference = _uniprot()[:CONSTRUCT_LENGTH]
    expected = reference[: G12 - 1] + "D" + reference[G12:]
    assert _load(cell).KRAS_G12D == expected


def test_the_two_cells_that_carry_the_sequence_agree_with_each_other() -> None:
    assert _load(CELLS[0]).KRAS_G12D == _load(CELLS[1]).KRAS_G12D

"""The Boltz adapter with a stub in place of the Boltz process."""

import json
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import pytest

from counterscreen.core.design import Arm, Design, Gate
from counterscreen.fold.adapter import (
    ConfidenceMetric,
    FoldError,
    FoldResult,
    fold,
    objective_has_an_input,
)
from counterscreen.fold.boltz import (
    BINDER_CHAIN,
    BoltzAdapter,
    build_yaml,
    read_pdb_atoms,
    sha256_of,
)
from counterscreen.score.ipsae import ipsae_max

BINDER = "MKTAYIAKQRQISFVKSHFSRQ"
TARGETS = {"T1": {"A": "ACDEFGHIK", "B": "LMNPQ"}, "T2": {"A": "STVWY"}}


def _design(*, g0: bool = True) -> Design:
    design = Design.create(BINDER, Arm.M1, "rfdiffusion", 0)
    return design.stamp(Gate.G0, passed=True) if g0 else design


def _pdb_line(serial: int, x: float) -> str:
    return (
        f"ATOM  {serial:5d}  CA  ALA A{serial:4d}    "
        f"{x:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00  0.00           C"
    )


class FakeBoltz:
    """Writes the files Boltz would write, and records what it was asked."""

    def __init__(self, *, status: int = 0, skip: str | None = None) -> None:
        """Set the exit status to return and an output file to leave unwritten."""
        self.commands: list[list[str]] = []
        self.yaml_texts: list[str] = []
        self.status = status
        self.skip = skip

    def __call__(self, command: Sequence[str]) -> int:
        self.commands.append(list(command))
        if self.status:
            return self.status
        yaml_path = Path(command[command.index("predict") + 1])
        out_dir = Path(command[command.index("--out_dir") + 1])
        stem = yaml_path.stem
        text = yaml_path.read_text()
        self.yaml_texts.append(text)
        n = sum(len(line.split(": ")[1]) for line in text.splitlines() if "sequence:" in line)
        folder = out_dir / f"boltz_results_{stem}" / "predictions" / stem
        folder.mkdir(parents=True)
        files = {
            f"confidence_{stem}_model_0.json": json.dumps(
                {"ptm": 0.5, "iptm": 0.25, "confidence_score": 0.4, "chains_ptm": {"0": 0.9}}
            ),
            f"{stem}_model_0.pdb": "\n".join(_pdb_line(i + 1, float(i)) for i in range(3)),
        }
        for name, body in files.items():
            if name != self.skip:
                (folder / name).write_text(body)
        if f"pae_{stem}_model_0.npz" != self.skip:
            np.savez(folder / f"pae_{stem}_model_0.npz", pae=np.full((n, n), 3.0))
        return 0


@pytest.fixture
def weights(tmp_path: Path) -> Path:
    path = tmp_path / "weights.ckpt"
    path.write_bytes(b"not real weights")
    return path


def _adapter(tmp_path: Path, weights: Path, fake: FakeBoltz) -> BoltzAdapter:
    return BoltzAdapter(TARGETS, weights, tmp_path / "work", ("boltz",), fake)


def test_yaml_lists_chains_in_order_with_no_msa() -> None:
    text = build_yaml({"A": "AAA", "B": "CC", "Z": "GG"})
    assert [line.strip() for line in text.splitlines() if "id:" in line] == [
        "id: A",
        "id: B",
        "id: Z",
    ]
    assert text.count("msa: empty") == 3
    assert "sequence: CC" in text


def test_a_prediction_reads_back_every_output(tmp_path: Path, weights: Path) -> None:
    fake = FakeBoltz()
    result = _adapter(tmp_path, weights, fake).predict(_design(), "T1", 7)
    assert result.seed == 7
    assert result.target == "T1"
    assert result.chain_ids == ("A", "B", BINDER_CHAIN)
    n = 9 + 5 + len(BINDER)
    assert result.pae is not None
    assert result.pae.shape == (n, n)
    assert len(result.residue_chain_ids) == n
    assert result.residue_chain_ids[:9] == ("A",) * 9
    assert result.residue_chain_ids[-1] == BINDER_CHAIN
    assert result.value("iptm") == 0.25
    assert "chains_ptm" not in dict(result.confidence)  # nested values are not scalars
    assert result.model_weights_sha256 == sha256_of(weights)
    assert result.coordinates.shape == (3, 3)
    assert result.has_pae_matrix


def test_the_command_fixes_seed_and_writes_the_pae(tmp_path: Path, weights: Path) -> None:
    fake = FakeBoltz()
    _adapter(tmp_path, weights, fake).predict(_design(), "T2", 11)
    command = fake.commands[0]
    assert command[command.index("--seed") + 1] == "11"
    assert "--write_full_pae" in command
    assert command[command.index("--output_format") + 1] == "pdb"
    # The binder is written last, after the target's chains.
    ids = [line.strip() for line in fake.yaml_texts[0].splitlines() if "id:" in line]
    assert ids == ["id: A", f"id: {BINDER_CHAIN}"]


def test_the_result_feeds_ipsae(tmp_path: Path, weights: Path) -> None:
    result = _adapter(tmp_path, weights, FakeBoltz()).predict(_design(), "T2", 1)
    assert result.pae is not None
    chains = np.array([0 if c == "A" else 1 for c in result.residue_chain_ids])
    # PAE is 3 A everywhere; with 22 partners and d0 = 1 each term is 1 / (1 + 9) = 0.1
    assert ipsae_max(result.pae, chains, 0, 1) == pytest.approx(0.1)


def test_the_adapter_declares_what_it_emits() -> None:
    adapter = BoltzAdapter(TARGETS, Path("x"), Path("y"))
    assert adapter.name == "boltz2"
    assert ConfidenceMetric.IPSAE not in adapter.emits
    assert objective_has_an_input(adapter.emits)


def test_fold_runs_every_target_at_every_seed_and_pairs_the_seeds(
    tmp_path: Path, weights: Path
) -> None:
    fake = FakeBoltz()
    results = fold(_design(), ["T1", "T2"], [1, 2], _adapter(tmp_path, weights, fake))
    assert [(r.target, r.seed) for r in results] == [("T1", 1), ("T1", 2), ("T2", 1), ("T2", 2)]
    assert len(fake.commands) == 4


def test_g0_is_still_enforced_through_the_adapter(tmp_path: Path, weights: Path) -> None:
    fake = FakeBoltz()
    with pytest.raises(FoldError, match="G0"):
        fold(_design(g0=False), ["T1"], [1], _adapter(tmp_path, weights, fake))
    assert fake.commands == []


def test_a_failed_boltz_run_is_an_error_not_a_result(tmp_path: Path, weights: Path) -> None:
    with pytest.raises(FoldError, match="status 3"):
        _adapter(tmp_path, weights, FakeBoltz(status=3)).predict(_design(), "T1", 1)


@pytest.mark.parametrize("missing", ["pae", "confidence", "pdb"])
def test_a_missing_output_file_is_named(tmp_path: Path, weights: Path, missing: str) -> None:
    stem = f"{_design().design_id}_T2_s1"
    names = {
        "pae": f"pae_{stem}_model_0.npz",
        "confidence": f"confidence_{stem}_model_0.json",
        "pdb": f"{stem}_model_0.pdb",
    }
    fake = FakeBoltz(skip=names[missing])
    with pytest.raises(FoldError, match="did not write"):
        _adapter(tmp_path, weights, fake).predict(_design(), "T2", 1)


def test_unknown_target_and_reserved_chain_and_missing_weights(
    tmp_path: Path, weights: Path
) -> None:
    adapter = _adapter(tmp_path, weights, FakeBoltz())
    with pytest.raises(FoldError, match="unknown target"):
        adapter.predict(_design(), "nope", 1)
    with pytest.raises(FoldError, match="reserved"):
        BoltzAdapter({"T": {BINDER_CHAIN: "AAA"}}, weights, tmp_path)
    with pytest.raises(FoldError, match="no chains"):
        BoltzAdapter({"T": {}}, weights, tmp_path)
    missing = BoltzAdapter(TARGETS, tmp_path / "absent.ckpt", tmp_path / "w", runner=FakeBoltz())
    with pytest.raises(FoldError, match="weights file not found"):
        missing.predict(_design(), "T2", 1)


def test_pdb_reader_refuses_an_empty_structure(tmp_path: Path) -> None:
    empty = tmp_path / "e.pdb"
    empty.write_text("REMARK nothing\n")
    with pytest.raises(FoldError, match="no ATOM"):
        read_pdb_atoms(empty)


def _bare_result(pae: np.ndarray | None, rows: tuple[str, ...], *, flag: bool) -> FoldResult:
    return FoldResult(
        design_id="d",
        target="t",
        model="m",
        model_weights_sha256="x",
        seed=0,
        coordinates=np.zeros((1, 3)),
        confidence=(),
        chain_ids=("A", "Z"),
        wall_time_s=1.0,
        has_pae_matrix=flag,
        pae=pae,
        residue_chain_ids=rows,
    )


def test_a_result_with_a_pae_must_say_so_and_label_every_row() -> None:
    with pytest.raises(FoldError, match="one chain per row"):
        _bare_result(np.zeros((4, 4)), ("A",), flag=True)
    with pytest.raises(FoldError, match="must set has_pae_matrix"):
        _bare_result(np.zeros((2, 2)), ("A", "Z"), flag=False)
    with pytest.raises(FoldError, match="no pae matrix is attached"):
        _bare_result(None, (), flag=True)
    with pytest.raises(FoldError, match="square"):
        _bare_result(np.zeros((2, 3)), ("A", "Z"), flag=True)

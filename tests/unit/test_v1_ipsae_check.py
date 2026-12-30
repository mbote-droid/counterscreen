"""V1 check: the definition-only ipSAE, the file readers and the stop conditions."""

import importlib.util
import pathlib
from typing import Any

import numpy as np
import pytest

from counterscreen.score.ipsae import ipsae_directional

SCRIPT = (
    pathlib.Path(__file__).resolve().parents[2]
    / "scripts"
    / "verify"
    / "v1_ipsae_reference_check.py"
)
FIELDS = [
    "group_PDB",
    "id",
    "type_symbol",
    "label_atom_id",
    "label_alt_id",
    "label_comp_id",
    "label_asym_id",
    "label_entity_id",
    "label_seq_id",
    "pdbx_PDB_ins_code",
    "Cartn_x",
    "Cartn_y",
    "Cartn_z",
    "occupancy",
    "B_iso_or_equiv",
    "auth_seq_id",
    "auth_asym_id",
    "pdbx_PDB_model_num",
]
TABLE = """\
Chn1 Chn2  PAE Dist  Type   ipSAE    ipSAE_d0chn
A    B      10   10  asym   {ab:.6f} 0.1
B    A      10   10  asym   {ba:.6f} 0.1
A    B      10   10  max    {mx:.6f} 0.1
"""


def _load() -> Any:
    spec = importlib.util.spec_from_file_location("v1_check", SCRIPT)
    assert spec is not None
    assert spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


v1 = _load()


def _cif(path: pathlib.Path, sizes: dict[str, int], auth: dict[str, str] | None = None) -> None:
    lines = ["data_x", "loop_", *[f"_atom_site.{name}" for name in FIELDS]]
    count = 0
    for chain, size in sizes.items():
        for residue in range(size):
            for atom in ("N", "CA", "C", "CB"):
                count += 1
                other = (auth or {}).get(chain, chain)
                lines.append(
                    f"ATOM {count} C {atom} . ALA {chain} 1 {residue + 1} ? 1.0 2.0 3.0 "
                    f"1.00 50.0 {residue + 1} {other} 1"
                )
    path.write_text("\n".join(lines) + "\n")


def _pae(size: int, seed: int = 0) -> np.ndarray:
    return np.random.default_rng(seed).uniform(0.5, 25.0, size=(size, size))


@pytest.mark.parametrize("cutoff", [5.0, 10.0, 15.0])
def test_definition_matches_package(cutoff: float) -> None:
    chains = ["A"] * 10 + ["B"] * 40 + ["C"] * 30
    ids = np.asarray([{"A": 0, "B": 1, "C": 2}[c] for c in chains])
    pae = _pae(len(chains), 3)
    for first, second in [("A", "B"), ("B", "A"), ("C", "B"), ("B", "C")]:
        mine = v1.ipsae_from_definition(pae.tolist(), chains, first, second, cutoff)
        order = "ABC"
        theirs = ipsae_directional(pae, ids, order.index(first), order.index(second), cutoff)
        assert mine == pytest.approx(theirs, abs=1e-12)


def test_few_partners_gives_minimum_d0() -> None:
    # Up to 26 partners the formula is at or below 1, so d0 is exactly 1: no floor on
    # the residue count is needed to reproduce the package, which floors it at 26.
    for count in range(27):
        assert v1._d0(count) == 1.0
    assert v1._d0(27) > 1.0


def test_no_partner_below_cutoff_scores_zero() -> None:
    pae = [[30.0, 30.0], [30.0, 30.0]]
    assert v1.ipsae_from_definition(pae, ["A", "B"], "A", "B", 10.0) == 0.0


def test_read_ca_chains_in_file_order(tmp_path: pathlib.Path) -> None:
    _cif(tmp_path / "x.cif", {"A": 3, "B": 2})
    assert v1.read_ca_chains(tmp_path / "x.cif") == ["A", "A", "A", "B", "B"]


def test_chain_label_and_auth_mismatch_stops(tmp_path: pathlib.Path) -> None:
    _cif(tmp_path / "x.cif", {"A": 3}, auth={"A": "Z"})
    with pytest.raises(v1.Stop) as stop:
        v1.read_ca_chains(tmp_path / "x.cif")
    assert stop.value.status == v1.MISMATCH


def test_structure_without_atoms_stops(tmp_path: pathlib.Path) -> None:
    (tmp_path / "x.cif").write_text("data_x\n")
    with pytest.raises(v1.Stop):
        v1.read_ca_chains(tmp_path / "x.cif")


def test_parse_reference_reads_columns_by_name() -> None:
    table = v1.parse_reference(TABLE.format(ab=0.25, ba=0.4, mx=0.4))
    assert table[("A", "B", "asym")] == 0.25
    assert table[("B", "A", "asym")] == 0.4
    assert table[("A", "B", "max")] == 0.4


def _table_for(pae: np.ndarray, chains: list[str]) -> dict[tuple[str, str, str], float]:
    matrix = pae.tolist()
    return {
        ("A", "B", "asym"): v1.ipsae_from_definition(matrix, chains, "A", "B", 10.0),
        ("B", "A", "asym"): v1.ipsae_from_definition(matrix, chains, "B", "A", 10.0),
    }


def test_compare_fold_agrees_and_flags_a_difference() -> None:
    chains = ["A"] * 5 + ["B"] * 30
    pae = _pae(len(chains), 5)
    table = _table_for(pae, chains)
    assert all(row["agree"] for row in v1.compare_fold(pae, chains, table))
    table[("A", "B", "asym")] += 0.01
    rows = v1.compare_fold(pae, chains, table)
    assert not rows[0]["agree"]
    assert rows[0]["largest_gap"] == pytest.approx(0.01, abs=1e-9)


def test_compare_fold_stops_when_the_authors_table_misses_a_pair() -> None:
    chains = ["A"] * 5 + ["B"] * 30
    with pytest.raises(v1.Stop) as stop:
        v1.compare_fold(_pae(len(chains)), chains, {})
    assert stop.value.status == v1.MISMATCH


def _folder(tmp_path: pathlib.Path, pae_size: int) -> pathlib.Path:
    folder = tmp_path / "in"
    folder.mkdir()
    _cif(folder / "esm_orientation_101.cif", {"A": 5, "B": 30})
    np.savez(folder / "esm_orientation_pae.npz", pae_101=_pae(pae_size))
    return folder


def test_find_folds_reads_seed_names(tmp_path: pathlib.Path) -> None:
    folds = v1.find_folds(_folder(tmp_path, 35))
    assert [seed for seed, _, _ in folds] == ["101"]


def test_find_folds_stops_without_files(tmp_path: pathlib.Path) -> None:
    with pytest.raises(v1.Stop) as stop:
        v1.find_folds(tmp_path)
    assert stop.value.status == v1.NO_FILES
    (tmp_path / "a").mkdir()
    folder = _folder(tmp_path / "a", 35)
    (folder / "esm_orientation_101.cif").unlink()
    with pytest.raises(v1.Stop):
        v1.find_folds(folder)


def _patch_reference(monkeypatch: pytest.MonkeyPatch, shift: float) -> None:
    monkeypatch.setattr(v1, "fetch_reference", lambda work: work / "ipsae.py")

    def fake(
        _script: Any, pae: np.ndarray, _structure: Any, _seed: str
    ) -> dict[tuple[str, str, str], float]:
        chains = ["A"] * 5 + ["B"] * 30
        table = _table_for(pae, chains)
        table[("A", "B", "asym")] += shift
        return table

    monkeypatch.setattr(v1, "run_reference", fake)


def test_run_and_main_report_agreement(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    _patch_reference(monkeypatch, 0.0)
    work = tmp_path / "work"
    work.mkdir()
    assert v1.main(["x", str(_folder(tmp_path, 35)), str(work)]) == 0
    assert "All three agree" in capsys.readouterr().out
    assert (work / "v1_ipsae_check.json").is_file()


def test_main_returns_disagree(tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch) -> None:
    _patch_reference(monkeypatch, 0.05)
    work = tmp_path / "work"
    work.mkdir()
    assert v1.main(["x", str(_folder(tmp_path, 35)), str(work)]) == v1.DISAGREE


def test_main_stops_when_pae_and_structure_differ_in_size(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _patch_reference(monkeypatch, 0.0)
    work = tmp_path / "work"
    work.mkdir()
    assert v1.main(["x", str(_folder(tmp_path, 34)), str(work)]) == v1.MISMATCH


def test_main_without_arguments_prints_usage(capsys: pytest.CaptureFixture[str]) -> None:
    assert v1.main(["x"]) == v1.NO_FILES
    assert "Usage" in capsys.readouterr().out


def test_unpinned_reference_is_refused(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    class Reply:
        def __enter__(self) -> "Reply":
            return self

        def __exit__(self, *args: object) -> None:
            return None

        def read(self) -> bytes:
            return b"print('changed')"

    monkeypatch.setattr(v1.urllib.request, "urlopen", lambda *_args, **_kwargs: Reply())
    with pytest.raises(v1.Stop) as stop:
        v1.fetch_reference(tmp_path)
    assert stop.value.status == v1.NO_REFERENCE

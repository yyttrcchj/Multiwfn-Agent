"""Unit and integration tests for Mayer/Wiberg/Laplacian bond-order analysis."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from multiwfn_agent import bond_metrics as bm


def matrix_text(n: int, label: str = "Bond order matrix") -> str:
    lines = [f"*** {label} ***"]
    for start in range(1, n + 1, 5):
        stop = min(n, start + 4)
        lines.append("      " + "".join(f"{j:8d}      " for j in range(start, stop + 1)))
        for i in range(1, n + 1):
            values = [float(i + j) / 10 for j in range(start, stop + 1)]
            lines.append(f"{i:6d}" + "".join(f"{v:14.8f}" for v in values))
    return "\n".join(lines)


def test_parse_matrix_all_frames_and_labels():
    text = matrix_text(12, "Laplacian bond order matrix")
    parsed = bm.parse_bond_matrix(text, 12, "Laplacian bond order matrix")
    assert len(parsed) == 66
    assert parsed[(1, 2)] == pytest.approx(0.3)
    assert parsed[(7, 12)] == pytest.approx(1.9)


def test_parser_rejects_bad_dimension_nonfinite_and_asymmetry():
    with pytest.raises(ValueError, match="dimension"):
        bm.parse_bond_matrix(matrix_text(3), 4)
    with pytest.raises(ValueError, match="non-finite"):
        bm.parse_bond_matrix("*** Bond order matrix ***\n1 2\n1 nan\n2 0.0\n2 0.0", 2)
    with pytest.raises(ValueError, match="asymmetric"):
        bm.parse_bond_matrix("*** Bond order matrix ***\n1 2\n1 0.0 0.3\n2 0.1 0.0", 2)
    with pytest.raises(ValueError, match="missing matrix label"):
        bm.parse_bond_matrix("nothing", 2)


def test_normalize_bonds_canonicalizes_deduplicates_and_rejects():
    assert bm.normalize_bonds([(3, 1), (1, 3), (2, 4)], 5) == [[1, 3], [2, 4]]
    assert bm.normalize_bonds(None, 5) is None
    assert bm.normalize_bonds([], 5) == []
    for invalid in ([(1, 1)], [(0, 2)], [(1, 2.0)], [(True, 2)], [(1, 6)], "1,2", [(1, 2, 3)]):
        with pytest.raises(ValueError):
            bm.normalize_bonds(invalid, 5)


def test_menu_plan_matches_source():
    assert [response for _, response in bm._plan("mayer")] == ["9", "1", "y", "0", "q"]
    assert [response for _, response in bm._plan("wiberg")] == ["9", "3", "y", "0", "q"]
    assert [response for _, response in bm._plan("lbo")] == ["9", "8", "y", "0", "q"]


def test_rejects_invalid_threads_and_missing_input(tmp_path):
    with pytest.raises(ValueError, match="threads"):
        bm.analyze_bond_metrics("missing.molden", threads=0)
    with pytest.raises(FileNotFoundError):
        bm.analyze_bond_metrics(str(tmp_path / "missing.molden"))


def test_rejects_geometry_only(tmp_path):
    path = tmp_path / "geometry.xyz"
    path.write_text("2\nwater\nO 0 0 0\nH 0 0 1\n")
    with pytest.raises(ValueError, match="WAVEFUNCTION_REQUIRED"):
        bm.analyze_bond_metrics(str(path))


def test_real_nitroaniline_integration(tmp_path):
    root = Path(__file__).resolve().parents[1]
    source = root / "calculations/nitroaniline/orca/orca.molden"
    log = root / "calculations/nitroaniline/orca/orca.out"
    if not source.is_file():
        pytest.skip("accepted C2 case is unavailable")
    pairs = [(3, 11), (11, 12), (11, 13), (6, 14), (14, 15), (14, 16)]
    result = bm.analyze_bond_metrics(str(source), upstream_log=str(log), bonds=pairs,
                                     threads=2, output_dir=str(tmp_path))
    assert result["status"] == "success", result.get("error")
    assert result["input_metadata"]["method"] == "r2SCAN-3c"
    assert result["input_metadata"]["basis"] == "def2-mTZVPP"
    assert len(result["methods"]["mayer"]) == 120
    assert len(result["bonds"]) == 6
    amino = next(b for b in result["bonds"] if (b["atom_i"], b["atom_j"]) == (3, 11))
    assert amino["bond_order"]["mayer"] == pytest.approx(0.96859238, abs=1e-8)
    assert 0.8 < amino["bond_order"]["wiberg"] < 1.8
    assert amino["bond_order"]["lbo"] > 0
    for method in bm.METHODS:
        assert all(isinstance(v, float) and v == v for v in result["methods"][method].values())
    manifest = json.loads(Path(result["manifest_path"]).read_text())
    assert manifest["task"]["analysis"] == "bond_metrics"
    assert manifest["task"]["threads"] == 2
    assert len(manifest["artifacts"]) >= 7
    assert Path(result["execution"]["sessions"]["lbo"]["workdir"], "lbo_bndmat.txt").is_file()

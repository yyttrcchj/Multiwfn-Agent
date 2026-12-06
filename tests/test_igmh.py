"""Unit and integration tests for finite-molecule IGMH/IRI."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

from multiwfn_agent import igmh


def write_cube(path: Path, values, dimensions=(2, 1, 1), natoms=2) -> None:
    lines = ["test cube", "comment", f"{natoms} 0.0 0.0 0.0", f"{dimensions[0]} 0.5 0.0 0.0", f"{dimensions[1]} 0.0 0.5 0.0", f"{dimensions[2]} 0.0 0.0 0.5"]
    lines.extend(["1 1 0.0 0.0 0.0", "1 1 1.0 0.0 0.0"][:natoms])
    lines.extend(" ".join(f"{value:.12g}" for value in values[index:index + 6]) for index in range(0, len(values), 6))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


@pytest.fixture
def paired_cubes(tmp_path):
    sl2r = tmp_path / "sl2r.cub"
    dg = tmp_path / "dg.cub"
    write_cube(sl2r, [-0.02, 0.01, 0.06], dimensions=(3, 1, 1))
    write_cube(dg, [0.02, 0.00, 0.05], dimensions=(3, 1, 1))
    return sl2r, dg


def test_fragment_validation_rejects_ambiguity_overlap_bad_indices():
    with pytest.raises(ValueError, match="exactly two"):
        igmh.normalize_fragments(None, 10)
    assert igmh.normalize_fragments([[1, 2], [3, 4]], 4) == [[1, 2], [3, 4]]
    for bad in ([[1], [1]], [[0], [2]], [[1.0], [2]], [[True], [2]], [[1], [11]], [[], [2]], [[3, 1], [2]]):
        with pytest.raises(ValueError):
            igmh.normalize_fragments(bad, 10)


def test_atom_spec_uses_ranges_not_comma_indices():
    assert igmh._atom_spec(list(range(1, 14))) == "1-13"
    assert igmh._atom_spec(list(range(14, 27))) == "14-26"
    assert igmh._atom_spec([1, 2, 5, 7, 8]) == "1-2,5,7-8"
    plan = igmh._menu_plan("igmh", [list(range(1, 14)), list(range(14, 27))], {})
    assert plan[3][1] == "1-13"
    assert plan[4][1] == "14-26"


def test_menu_plans_match_fortran_order():
    groups = [[1, 2], [3, 4]]
    plan = igmh._menu_plan("igmh", groups, {"grid_quality": "low"})
    assert [answer for _, answer in plan] == ["20", "11", "2", "1-2", "3-4", "1", "3", "2", "0", "0", "q"]
    assert plan[-3:] == [("Post-processing menu", "0"), ("Visual study of weak interaction", "0"), ("Main function menu", "q")]
    iri = igmh._menu_plan("iri", [], {"grid_spacing_bohr": 0.25})
    assert [answer for _, answer in iri] == ["20", "4", "4", "0.25", "3", "2", "0", "0", "q"]


def test_parse_integrals_rejects_nonfinite():
    text = "Integral of delta-g over whole space: 0.1 a.u.\n Integral of delta-g_inter over whole space: 0.2 a.u.\n Integral of delta-g_intra over whole space: -0.1 a.u."
    assert igmh.parse_igmh_log(text) == {"integral_delta_g": 0.1, "integral_delta_g_inter": 0.2, "integral_delta_g_intra": -0.1}
    with pytest.raises(igmh.WeakInteractionError):
        igmh.parse_igmh_log("Integral of delta-g over whole space: NaN a.u.")


def test_cube_header_values_and_pair_summaries(paired_cubes):
    sl2r, dg = paired_cubes
    sl2r_meta = igmh._read_cube(sl2r)
    dg_meta = igmh._read_cube(dg)
    assert sl2r_meta["dimensions"] == [3, 1, 1]
    assert sl2r_meta["n_values"] == 3
    assert sl2r_meta["min"] == -0.02
    summary = igmh._igmh_summary(sl2r_meta, dg_meta, 0.01)
    assert summary["function"] == "delta_g_inter"
    assert summary["counts"] == {"all_grid_points": 3, "at_or_above_threshold": 2, "strong_attractive": 1, "moderate_attractive": 0, "weak_vdw": 0, "weak_repulsive": 0, "strong_repulsive": 1}
    assert summary["function_range_at_selected"] == [0.02, 0.05]
    assert summary["sign_lambda2_rho_range_at_selected"] == [-0.02, 0.06]
    assert summary["peaks"][0]["value"] == 0.05
    assert summary["peaks"][0]["grid_index"] == [2, 0, 0]
    assert summary["peaks"][0]["xyz_angstrom"] == [0.5292, 0.0, 0.0]
    assert summary["peaks"][1]["sign_lambda2_rho"] == -0.02
    assert "not connected regions" in summary["count_definition"]
    assert len(sl2r_meta["atoms"]) == 2  # metadata only, no values retained


def test_iri_summary_uses_density_window_and_minima(tmp_path):
    rho = tmp_path / "rho.cub"
    iri = tmp_path / "iri.cub"
    # -0.2 covalent; -0.02 weak attractive; 0.03 weak repulsive; -0.004 weak vdW; 0.0005 tail.
    write_cube(rho, [-0.2, -0.02, 0.03, -0.004, 0.0005], dimensions=(5, 1, 1))
    write_cube(iri, [1.2, 0.8, 0.9, 0.1, 0.05], dimensions=(5, 1, 1))
    summary = igmh._iri_summary(igmh._read_cube(rho), igmh._read_cube(iri))
    assert summary["function"] == "iri"
    assert summary["counts"] == {"all_grid_points": 5, "outside_density_window": 1, "covalent_region": 1, "weak_region": 3, "weak_attractive": 1, "weak_vdw": 1, "weak_repulsive": 1}
    assert summary["iri_minimum_per_bin"] == {"weak_attractive": 0.8, "weak_vdw": 0.1, "weak_repulsive": 0.9}
    # Interaction regions are IRI minima in the attractive weak bin, not the tail maximum.
    assert [peak["value"] for peak in summary["peaks"]] == [0.8]
    assert summary["peaks"][0]["sign_lambda2_rho"] == -0.02


def test_detect_grid_order_recovers_z_fastest(tmp_path):
    """A z-fastest cube (Multiwfn's writer) must be detected, not assumed.

    Anisotropic grid spacing is required: with equal spacings the six nestings
    are indistinguishable near the origin.
    """
    dims = (3, 4, 5)
    steps = (0.5, 0.7, 1.1)
    atoms = [(6, 0.0, 0.0, 0.0), (1, 0.5, 1.4, 3.3)]
    path = tmp_path / "zfast.cub"
    lines = ["t", "c", "2 0.0 0.0 0.0", f"{dims[0]} {steps[0]} 0.0 0.0", f"{dims[1]} 0.0 {steps[1]} 0.0", f"{dims[2]} 0.0 0.0 {steps[2]}"]
    lines.extend(f"{z} {z} {x} {y} {zz}" for z, x, y, zz in atoms)
    values = {}
    for i in range(dims[0]):
        for j in range(dims[1]):
            for k in range(dims[2]):
                xyz = (i * steps[0], j * steps[1], k * steps[2])
                values[(i, j, k)] = -sum(1.0 / (0.2 + math.dist(xyz, atom[1:])) for atom in atoms)
    flat = [values[(i, j, k)] for i in range(dims[0]) for j in range(dims[1]) for k in range(dims[2])]
    lines.extend(" ".join(f"{value:.12g}" for value in flat[index:index + 6]) for index in range(0, len(flat), 6))
    path.write_text("\n".join(lines) + "\n")
    cube = igmh._read_cube(path)
    detected = igmh.detect_grid_order(flat, cube)
    assert detected["fastest_axis"] == "z"
    assert detected["order"] == [0, 1, 2]
    assert detected["verified"] is True
    # A deliberately transposed reading must be measurably worse.
    assert detected["mean_distance_angstrom"] < 0.25


def test_cube_rejects_nonfinite_and_truncation(tmp_path):
    path = tmp_path / "bad.cub"
    write_cube(path, [0.1, math.nan])
    with pytest.raises(igmh.WeakInteractionError, match="nonfinite cube value"):
        igmh._read_cube(path)
    write_cube(path, [0.1])
    with pytest.raises(igmh.WeakInteractionError, match="grid size mismatch"):
        igmh._read_cube(path)
    path.write_text(path.read_text().replace("2 0.5 0.0 0.0", "0 0.5 0.0 0.0"))
    with pytest.raises(igmh.WeakInteractionError, match="invalid cube dimensions"):
        igmh._read_cube(path)


def test_pair_rejects_different_grids(tmp_path):
    first = tmp_path / "a.cub"
    second = tmp_path / "b.cub"
    write_cube(first, [0.1, 0.2])
    write_cube(second, [0.1, 0.2])
    second.write_text(second.read_text().replace("0.5 0.0 0.0", "0.6 0.0 0.0"))
    with pytest.raises(igmh.WeakInteractionError, match="headers/grids"):
        igmh._igmh_summary(igmh._read_cube(first), igmh._read_cube(second), 0.1)


def test_vmd_script_contains_cube_and_isovalues(tmp_path):
    script = tmp_path / "test.vmd"
    igmh._write_vmd_script(script, ["sl2r.cub", "dg_inter.cub"], [0.5, 0.02], "input.molden")
    text = script.read_text()
    assert "mol new sl2r.cub type cube" in text
    assert "mol new dg_inter.cub type cube" in text
    assert "mol representation Isosurface 0.02 0 0 0 1" in text
    assert "z varies fastest" in text


def test_result_is_strict_json_without_cube_values(monkeypatch, tmp_path):
    """Exercise orchestration with a fake executable; no scientific result is claimed."""
    source = tmp_path / "input.molden"
    source.write_text("[Molden Format]\n[Atoms] Angstrom\nH 1 1 0.0 0.0 0.0\n[GTO]\n")
    metadata = {"ok": True, "atom_count": 2, "has_orbitals": True, "periodic": False}
    monkeypatch.setattr(igmh, "inspect_wavefunction", lambda *args, **kwargs: metadata)

    def fake_process(command, workdir, log_path, plan, timeout, threads):
        write_cube(workdir / "sl2r.cub", [-0.02, 0.01])
        write_cube(workdir / "dg_inter.cub", [0.02, 0.03])
        (workdir / "output.txt").write_text("0 0 0 -0.02 0.02\n")
        (workdir / "multiwfn.log").write_text("Integral of delta-g over whole space: 0.1 a.u.\nIntegral of delta-g_inter over whole space: 0.05 a.u.\nIntegral of delta-g_intra over whole space: 0.05 a.u.\n")
        return [response for _, response in plan], 0.1

    monkeypatch.setattr(igmh, "_run_process", fake_process)
    monkeypatch.setattr(igmh, "resolve_binary", lambda: tmp_path / "fake_multiwfn")
    (tmp_path / "fake_multiwfn").write_bytes(b"test binary")
    monkeypatch.setattr(igmh, "build_version", lambda binary: {"version": "2026.12.3", "binary_sha256": igmh.sha256_file(binary), "build_fingerprint": "test-fingerprint"})
    result = igmh.analyze_igmh(source, [[1], [2]], params={"grid_quality": "low"}, output_dir=tmp_path / "runs")
    assert result["status"] == "success"
    assert result["counts"]["all_grid_points"] == 2
    assert result["integrals"]["integral_delta_g"] == 0.1
    assert all("values" not in cube for cube in result["cubes"])
    on_disk = json.loads((Path(result["workdir"]) / "result.json").read_text())
    assert json.dumps(on_disk, allow_nan=False)
    assert on_disk["manifest_path"].endswith("igmh_manifest.json")
    manifest = json.loads(Path(result["manifest_path"]).read_text())
    assert manifest["task"]["analysis"] == "igmh"
    assert manifest["task"]["parameters"]["fragments"] == [[1], [2]]
    assert manifest["task"]["units"]["dg_threshold"] == "atomic_units"
    assert manifest["task"]["menu_paths"]["responses"] == result["responses"]
    assert manifest["software"]["binary_sha256"] == result["version"]["binary_sha256"]
    assert manifest["software"]["build_fingerprint"] == "test-fingerprint"
    assert manifest["settings"]["content"]
    assert manifest["raw_output_paths"]["stdout"].endswith("multiwfn.log")
    assert manifest["reproducibility"]["task"] == manifest["task"]
    assert manifest["warnings"]
    from multiwfn_agent.provenance import verify_manifest
    verification = verify_manifest(result["manifest_path"])
    assert verification["ok"], verification["errors"]


def test_orchestration_validates_atom_indices(monkeypatch, tmp_path):
    source = tmp_path / "input.molden"
    source.write_text("[Molden Format]\n")
    monkeypatch.setattr(igmh, "inspect_wavefunction", lambda *args, **kwargs: {"ok": True, "atom_count": 1, "has_orbitals": True, "periodic": False})
    with pytest.raises(ValueError, match="exceeds atom count"):
        igmh.analyze_igmh(source, [[1], [2]], output_dir=tmp_path / "runs")


def test_iri_rejects_fragments(monkeypatch, tmp_path):
    source = tmp_path / "input.molden"
    source.write_text("[Molden Format]\n")
    monkeypatch.setattr(igmh, "inspect_wavefunction", lambda *args, **kwargs: {"ok": True, "atom_count": 2, "has_orbitals": True, "periodic": False})
    with pytest.raises(ValueError, match="does not accept fragments"):
        igmh.analyze_iri(source, [[1], [2]], output_dir=tmp_path / "runs")


def test_orchestration_rejects_periodic(monkeypatch, tmp_path):
    source = tmp_path / "input.molden"
    source.write_text("[Molden Format]\n")
    monkeypatch.setattr(igmh, "inspect_wavefunction", lambda *args, **kwargs: {"ok": True, "atom_count": 2, "has_orbitals": True, "periodic": True})
    with pytest.raises(ValueError, match="PERIODIC_UNSUPPORTED"):
        igmh.analyze_igmh(source, [[1], [2]], output_dir=tmp_path / "runs")

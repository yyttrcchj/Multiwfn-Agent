"""Tests for the Multiwfn ALIE surface-extrema driver (multiwfn_agent.alie).

The end-to-end tests drive a fake Multiwfn executable that reproduces the exact
prompt/state sequence of Multiwfn 2026.12.3's surface module (main 12 -> surface
definition 1 -> isovalue -> mapped function 2 -> ALIE 2 -> grid spacing 3 ->
start 0 -> post-processing 1/15/-1) and refuses any unexpected answer.  They
therefore test the recipe and the parser, not a numerical result.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from multiwfn_agent import alie

MOLDEN = """[Molden Format]
[Title]
test molecule
[Atoms] AU
H 1 1 0.000000 0.000000 0.000000
H 2 1 0.000000 0.000000 1.400000
[MO]
 Sym= A1
 Ene= -0.500000
 Spin= Alpha
 Occup= 2.000000
   1  0.500000
   2  0.500000
"""

SURFANALYSIS = """ Number of surface minima:     2
  #       a.u.         eV      kcal/mol           X/Y/Z coordinate(Angstrom)
*    1  0.25000000    6.802847   156.877369       0.000000   0.000000  -1.234567
     2  0.30000000    8.163416   188.252843       1.000000   0.000000   1.234567

 Number of surface maxima:     1
  #       a.u.         eV      kcal/mol           X/Y/Z coordinate(Angstrom)
*    1  0.40000000   10.884555   251.003791       0.000000   0.500000   0.000000
"""

# A fake Multiwfn that only accepts the documented ALIE answer sequence.
FAKE_DRIVER_TEMPLATE = r'''#!/usr/bin/env python3
import sys

def ask(expected, prompt):
    print(prompt, flush=True)
    line = sys.stdin.readline()
    if line.strip() != expected:
        sys.stderr.write("unexpected answer " + repr(line.strip()) + ", wanted " + repr(expected) + " at " + prompt + "\n")
        sys.exit(11)

def surface_menu():
    print("     ============= Quantitative Molecular Surface Analysis =============", flush=True)
    print("0 Start analysis now!", flush=True)
    print(" 1 Select the way to define surface, current: Electron density, iso: 0.00100", flush=True)
    print("2 Select mapped function, current: Average local ionization energy (ALIE)", flush=True)
    print(" 3 Spacing of grid points for generating molecular surface:  0.200000", flush=True)

print("Version 2026.12.3", flush=True)
ask("12", "Main function menu")
surface_menu()
ask("1", "Select the way to define surface, current: Electron density, iso: 0.00100")
ask("1", "How to define the surface to be analyzed?")
ask("0.001", "Input the isovalue for defining the isosurface, e.g. 0.5")
surface_menu()
ask("2", "2 Select mapped function, current: Average local ionization energy (ALIE)")
ask("2", "Select to real space function to be mapped")
surface_menu()
ask("3", " 3 Spacing of grid points for generating molecular surface:  0.200000")
ask("0.25", "Input a value (in Bohr), e.g. 0.2")
surface_menu()
ask("0", "0 Start analysis now!")
print(" Isosurface area:   100.00000 Bohr^2 (  27.99990 Angstrom^2)", flush=True)
print(" Minimal value:      6.80285 eV,   Maximal value:     10.88455 eV", flush=True)
print(" Overall surface area:     100.00000 Bohr^2 (  27.99990 Angstrom^2)", flush=True)
print(" Overall average value: 0.32000000 a.u. (  8.70764400 eV)", flush=True)
print(" Average value:  0.32000000 a.u. (  8.70764400 eV, 200.12345678 kcal/mol)", flush=True)
print(" Variance:    0.00040000 a.u.^2  (  0.29600000 eV^2,  1.5749E+02 kcal/mol^2)", flush=True)
print("Surface analysis finished!", flush=True)
print("                   ---------- Post-processing menu ----------", flush=True)
ask("1", "1 Export surface extrema as surfanalysis.txt in current folder")
open("surfanalysis.txt", "w").write(__SURFANALYSIS__)
print(" Results have been outputted to surfanalysis.txt in current folder", flush=True)
print("                   ---------- Post-processing menu ----------", flush=True)
answer = sys.stdin.readline().strip()
if answer == "15":
    print(" Number of pseudo-maxima:     0    Number of pseudo-minima:     0", flush=True)
    print(" Minimum   1  N_vert:   100,   4.500 Angstrom^2  Avg. value:    0.260000 a.u.", flush=True)
    print(" Maximum   1  N_vert:    50,   2.500 Angstrom^2  Avg. value:    0.380000 a.u.", flush=True)
    print(" Surface basins have been exported to surfbasin.pdb in current folder", flush=True)
    open("surfbasin.pdb", "w").write("REMARK fake basin map\nEND\n")
    print("                   ---------- Post-processing menu ----------", flush=True)
    answer = sys.stdin.readline().strip()
if answer != "-1":
    sys.stderr.write("unexpected post-processing answer %r\n" % answer)
    sys.exit(12)
surface_menu()
ask("-1", "0 Start analysis now!")
ask("q", "Main function menu")
'''

FAKE_DRIVER = FAKE_DRIVER_TEMPLATE.replace("__SURFANALYSIS__", repr(SURFANALYSIS))


@pytest.fixture
def fake_multiwfn(tmp_path):
    binary = tmp_path / "Multiwfn_fake"
    binary.write_text(FAKE_DRIVER)
    binary.chmod(0o755)
    wavefunction = tmp_path / "fake.molden"
    wavefunction.write_text(MOLDEN)
    return binary, wavefunction


def _terminated_log(tmp_path: Path) -> Path:
    log = tmp_path / "fake.out"
    log.write_text(
        "|  1> ! r2SCAN-3c\n"
        "Your calculation utilizes the basis: def2-mTZVPP\n"
        "Total Charge           Charge          ....    0\n"
        "Multiplicity           Mult            ....    1\n"
        "Number of atoms                                .... 2\n"
        "****ORCA TERMINATED NORMALLY****\n"
    )
    return log


# --------------------------------------------------------------------------- #
# Parsers
# --------------------------------------------------------------------------- #
def test_parse_surfanalysis_reads_values_positions_and_units():
    parsed = alie.parse_surfanalysis(SURFANALYSIS)
    assert parsed["minimum_count"] == 2 and parsed["maximum_count"] == 1
    assert parsed["mapped_function"] == "ALIE"
    first, second, maximum = parsed["extrema"]
    assert first["kind"] == "minimum" and first["global_extremum"] is True
    assert first["index"] == 1
    assert first["value_au"] == pytest.approx(0.25)
    assert first["value_eV"] == pytest.approx(6.802847)
    assert first["value_kcal_mol"] == pytest.approx(156.877369)
    assert first["coordinates_angstrom"] == [0.0, 0.0, pytest.approx(-1.234567)]
    # Bohr coordinates are derived, never invented: check the conversion.
    assert first["coordinates_bohr"][2] == pytest.approx(-1.234567 / alie.BOHR_TO_ANGSTROM)
    assert first["area"] is None and first["area_method"] is None
    assert second["global_extremum"] is False
    assert maximum["kind"] == "maximum" and maximum["index"] == 1


def test_parse_surfanalysis_rejects_truncated_table():
    truncated = SURFANALYSIS.replace(
        "*    1  0.40000000   10.884555   251.003791       0.000000   0.500000   0.000000\n", "")
    with pytest.raises(ValueError, match="does not match"):
        alie.parse_surfanalysis(truncated)
    with pytest.raises(ValueError, match="minima/maxima"):
        alie.parse_surfanalysis("no tables here\n")


def test_parse_basin_areas_and_statistics():
    stdout = (
        " Isosurface area:   100.00000 Bohr^2 (  27.99990 Angstrom^2)\n"
        " Minimal value:      6.80285 eV,   Maximal value:     10.88455 eV\n"
        " Overall average value: 0.32000000 a.u. (  8.70764400 eV)\n"
        " Minimum   1  N_vert:   100,   4.500 Angstrom^2  Avg. value:    0.260000 a.u.\n"
        " Maximum   2  N_vert:    50,   2.500 Angstrom^2  Avg. value:    0.380000 a.u.\n"
    )
    basins = alie.parse_basin_areas(stdout)
    assert basins[("minimum", 1)]["area"] == pytest.approx(4.5)
    assert basins[("minimum", 1)]["vertex_count"] == 100
    assert basins[("maximum", 2)]["area"] == pytest.approx(2.5)
    stats = alie.parse_surface_statistics(stdout)
    assert stats["area_bohr2"] == pytest.approx(100.0)
    assert stats["global_minimum_eV"] == pytest.approx(6.80285)
    assert stats["global_maximum_eV"] == pytest.approx(10.88455)
    assert stats["surface_average_eV"] == pytest.approx(8.707644)
    with pytest.raises(ValueError, match="isosurface area"):
        alie.parse_surface_statistics("Minimal value: 1 eV, Maximal value: 2 eV\n")


# --------------------------------------------------------------------------- #
# Recipe and parameters
# --------------------------------------------------------------------------- #
def test_plan_uses_alie_mapped_function_and_reapplies_grid_spacing():
    settings = alie.normalize_parameters(None)
    responses = [response for _, response in alie.build_plan(settings)]
    assert responses == ["12", "1", "1", "0.001", "2", "2", "3", "0.25", "0", "1", "15", "-1", "-1", "q"]
    # ALIE must be selected (menu 2 -> 2) before the spacing is re-applied,
    # because Multiwfn resets grdspc to 0.2 when the mapped function changes.
    assert responses.index("2") < responses.index("0.25")
    no_area = [r for _, r in alie.build_plan(alie.normalize_parameters({"compute_extrema_areas": False}))]
    assert "15" not in no_area and no_area[-3:] == ["-1", "-1", "q"]


def test_normalize_parameters_defaults_and_validation():
    settings = alie.normalize_parameters(None)
    assert settings["rho"] == alie.DEFAULT_RHO
    assert settings["grid_spacing_bohr"] == alie.DEFAULT_GRID_SPACING_BOHR
    assert settings["compute_extrema_areas"] is True
    assert alie.normalize_parameters({"surface_isovalue": 0.002})["rho"] == 0.002
    for bad in ({"rho": 0}, {"rho": -1}, {"grid_spacing_bohr": 0}, {"rho": "x"},
                {"rho": 0.001, "surface_isovalue": 0.002}, {"compute_extrema_areas": "yes"},
                {"rhow": 0.001}, {"rho": float("nan")}):
        with pytest.raises(ValueError):
            alie.normalize_parameters(bad)


# --------------------------------------------------------------------------- #
# End-to-end with a fake Multiwfn
# --------------------------------------------------------------------------- #
def test_analyze_alie_end_to_end(fake_multiwfn, tmp_path):
    binary, wavefunction = fake_multiwfn
    result = alie.analyze_alie(
        str(wavefunction),
        params={"binary": str(binary), "timeout": 60},
        threads=2,
        output_dir=str(tmp_path / "alie"),
    )
    assert result["status"] == "success", result.get("warnings")
    assert result["exit_code"] == 0
    assert result["version"] == "2026.12.3"
    assert result["transcript"]["responses_sent"] == len(result["transcript"]["responses"])
    assert result["transcript"]["success_markers_verified"] is True
    assert result["parameters"]["rho"] == 0.001
    assert result["parameters"]["grid_spacing_bohr"] == 0.25
    assert result["menu_path"]["mapped_function"] == 2

    assert len(result["extrema"]) == 3
    minimum = result["extrema"][0]
    assert minimum["kind"] == "minimum"
    assert minimum["value_eV"] == pytest.approx(6.802847)
    assert minimum["area"] == pytest.approx(4.5)
    assert "basin" in minimum["area_method"]
    maximum = result["extrema"][-1]
    assert maximum["kind"] == "maximum"
    assert maximum["area"] == pytest.approx(2.5)
    # The fake basin table has no row for minimum 2: its area must stay null and
    # the gap must be disclosed rather than silently filled.
    assert result["extrema"][1]["area"] is None
    assert any("no basin row" in warning for warning in result["warnings"])

    summary = result["summary"]
    assert summary["minimum_count"] == 2 and summary["maximum_count"] == 1
    assert summary["area_bohr2"] == pytest.approx(100.0)
    assert summary["basin_areas_sum_angstrom2"] == pytest.approx(7.0)

    workdir = Path(result["workdir"])
    for name in ("surfanalysis.txt", "stdout.txt", "stderr.txt", "settings.ini", "alie.json"):
        assert (workdir / name).is_file(), name
    assert "nthreads= 2" in (workdir / "settings.ini").read_text()
    manifest = json.loads((workdir / "manifest.json").read_text())
    assert manifest["analysis"] == "alie"
    assert manifest["result"]["status"] == "success"
    assert manifest["task"]["menu_paths"]["mapped_function"] == 2
    assert manifest["task"]["analysis"] == "alie"
    assert manifest["task"]["timeout"] == 60 and manifest["task"]["threads"] == 2
    assert manifest["settings"]["content"].count("nthreads= 2") == 1
    assert manifest["reproducibility"]["task"] == manifest["task"]
    assert manifest["environment"]["python"]
    assert manifest["input"]["sha256"] == result["input_sha256"]
    assert {item["doi"] for item in manifest["citations"]} >= {"10.1002/jcc.22885", "10.1063/5.0216272"}
    assert any(item["kind"] == "surface_extrema" for item in manifest["artifacts"])
    # Every recorded artifact must exist and hash-match the file on disk.
    for item in manifest["artifacts"]:
        assert Path(item["path"]).is_file()
        assert alie.sha256_file(item["path"]) == item["sha256"]
    saved = json.loads((workdir / "alie.json").read_text())
    assert saved["summary"]["minimum_count"] == 2


def test_analyze_alie_without_area_option(fake_multiwfn, tmp_path):
    binary, wavefunction = fake_multiwfn
    result = alie.analyze_alie(
        str(wavefunction),
        params={"binary": str(binary), "compute_extrema_areas": False, "timeout": 60},
        threads=1,
        output_dir=str(tmp_path / "alie"),
    )
    assert result["status"] == "success", result.get("warnings")
    assert all(item["area"] is None for item in result["extrema"])
    assert result["summary"]["basin_areas_sum_angstrom2"] is None


def test_unterminated_upstream_log_is_refused(fake_multiwfn, tmp_path):
    binary, wavefunction = fake_multiwfn
    log = tmp_path / "running.out"
    log.write_text("|  1> ! r2SCAN-3c\nTotal Charge           Charge          ....    0\n")
    result = alie.analyze_alie(
        str(wavefunction),
        upstream_log=str(log),
        params={"binary": str(binary), "timeout": 30},
        output_dir=str(tmp_path / "alie"),
    )
    assert result["status"] == "error"
    assert any("not normally terminated" in error for error in result["errors"])
    assert "command" not in result  # Multiwfn was never started
    workdir = Path(result["workdir"])
    assert not (workdir / "stdout.txt").exists()
    assert (workdir / "alie.json").is_file()
    manifest = json.loads((workdir / "manifest.json").read_text())
    assert manifest["result"]["status"] == "error"


def test_unrecognized_upstream_log_is_refused(fake_multiwfn, tmp_path):
    binary, wavefunction = fake_multiwfn
    log = tmp_path / "notes.txt"
    log.write_text("this is not an engine log\n")
    result = alie.analyze_alie(
        str(wavefunction), upstream_log=str(log),
        params={"binary": str(binary), "timeout": 30}, output_dir=str(tmp_path / "alie"))
    assert result["status"] == "error"
    assert any("not a recognized" in error for error in result["errors"])


def test_bad_arguments_and_geometry_only_input(tmp_path):
    with pytest.raises(FileNotFoundError):
        alie.analyze_alie(str(tmp_path / "missing.molden"))
    wavefunction = tmp_path / "fake.molden"
    wavefunction.write_text(MOLDEN)
    with pytest.raises(ValueError):
        alie.analyze_alie(str(wavefunction), threads=0)
    with pytest.raises(ValueError):
        alie.analyze_alie(str(wavefunction), params={"nonsense": 1})
    xyz = tmp_path / "geom.xyz"
    xyz.write_text("2\n\nH 0 0 0\nH 0 0 1\n")
    result = alie.analyze_alie(str(xyz), output_dir=str(tmp_path / "alie"))
    assert result["status"] == "error"
    assert result["validation"]["ok"] is False


def test_unexpected_answers_fail_closed(fake_multiwfn, tmp_path):
    binary, wavefunction = fake_multiwfn
    # A binary that reports the wrong release must be rejected, not parsed.
    binary.write_text("#!/usr/bin/env python3\nprint('Version 2019.1.1')\nprint('Main function menu')\n")
    binary.chmod(0o755)
    result = alie.analyze_alie(
        str(wavefunction), params={"binary": str(binary), "timeout": 20},
        output_dir=str(tmp_path / "alie"))
    assert result["status"] == "error"
    assert any("unsupported Multiwfn version" in warning for warning in result["warnings"])

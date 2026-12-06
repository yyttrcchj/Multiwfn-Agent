"""Tests for multiwfn_agent.reactivity (ORCA/Multiwfn bond dual descriptor).

Pure helpers are unit-tested directly. ``run_bdd_workflow`` is exercised end to
end with an injected fake ``run`` callable that simulates Multiwfn generating the
three ORCA inputs, ORCA writing energies/wavefunctions, and Multiwfn writing
BDD.txt -- so the full pipeline is covered without launching ORCA or Multiwfn.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from multiwfn_agent import reactivity
from multiwfn_agent.reactivity import BDDError


# --------------------------------------------------------------------------- #
# Pure helpers                                                                 #
# --------------------------------------------------------------------------- #
def test_derive_states_neutral_and_charged():
    assert reactivity.derive_states(0, 1) == {"N": (0, 1), "N+1": (-1, 2), "N-1": (1, 2)}
    assert reactivity.derive_states(1, 2) == {"N": (1, 2), "N+1": (0, 1), "N-1": (2, 1)}
    assert reactivity.derive_states(-1, 1) == {"N": (-1, 1), "N+1": (-2, 2), "N-1": (0, 2)}


def test_derive_states_rejects_unsupported():
    with pytest.raises(BDDError):
        reactivity.derive_states(0, 3)


def test_parse_orca_geometry(tmp_path):
    inp = tmp_path / "N.inp"
    inp.write_text(
        "! B3LYP 6-31G*\n"
        "%pal nprocs 4 end\n"
        "* xyz 0 1\n"
        "  C   0.000000000000   0.000000000000   0.000000000000\n"
        "  N   1.300000000000   0.000000000000   0.000000000000\n"
        "  O   2.500000000000   0.000000000000   0.000000000000\n"
        "*\n"
    )
    atoms = reactivity.parse_orca_geometry(inp)
    assert [a["element"] for a in atoms] == ["C", "N", "O"]
    assert [a["index"] for a in atoms] == [1, 2, 3]
    assert atoms[1]["x"] == pytest.approx(1.30)


def test_parse_orca_geometry_rejects_empty(tmp_path):
    inp = tmp_path / "bad.inp"
    inp.write_text("! no geometry here\n")
    with pytest.raises(BDDError):
        reactivity.parse_orca_geometry(inp)


def test_parse_bdd_entries_formats():
    text = (
        "   1( C )    2( N ):   -0.150000\n"
        "   2(N )    3( O ):    0.220000\n"
        "   3( O )    4( H ):    1.500000E-02\n"
    )
    entries = reactivity.parse_bdd_entries(text)
    assert len(entries) == 3
    assert entries[0] == {"i": 1, "elem_i": "C", "j": 2, "elem_j": "N", "bdd": -0.15}
    assert entries[2]["bdd"] == pytest.approx(0.015)


def test_parse_bdd_entries_rejects_garbage():
    with pytest.raises(BDDError):
        reactivity.parse_bdd_entries("no bdd data here\n")


CDFT_SAMPLE = """ Hirshfeld charges, condensed Fukui functions and condensed dual descriptors
 Units used below are "e" (elementary charge)
     Atom     q(N)    q(N+1)   q(N-1)     f-       f+       f0      CDD
     1(C )  -0.1000  -0.1500   0.0200   0.1200   0.0500   0.0850  -0.0700
     2(N )   0.2000   0.1000   0.3000   0.1000   0.1000   0.1000   0.0000
     3(O )  -0.3000  -0.4500  -0.2000   0.1000   0.1500   0.1250   0.0500
     4(H )   0.1000   0.0500   0.1500   0.0500   0.0500   0.0500   0.0000

 Condensed local electrophilicity/nucleophilicity index (e*eV)
     Atom              Electrophilicity          Nucleophilicity
     1(C )                  0.05084                  0.14077
"""


def test_parse_cdft_entries_reads_fukui_table_only():
    atoms = reactivity.parse_cdft_entries(CDFT_SAMPLE)
    assert [a["index"] for a in atoms] == [1, 2, 3, 4]
    assert atoms[0]["element"] == "C"
    assert atoms[0]["f_minus"] == pytest.approx(0.12)
    assert atoms[0]["f_plus"] == pytest.approx(0.05)
    assert atoms[0]["cdd"] == pytest.approx(-0.07)
    assert atoms[2]["cdd"] == pytest.approx(0.05)


def test_parse_cdft_entries_rejects_garbage():
    with pytest.raises(BDDError):
        reactivity.parse_cdft_entries("nothing to parse\n")


def test_rank_atoms_dual_descriptor():
    atoms = reactivity.parse_cdft_entries(CDFT_SAMPLE)
    ranking = reactivity.rank_atoms(atoms, top_n=2)
    # most negative CDD = most nucleophilic atom
    assert ranking["highest_nucleophilic_atom"]["index"] == 1
    assert ranking["highest_nucleophilic_atom"]["cdd"] == pytest.approx(-0.07)
    # most positive CDD = most electrophilic atom
    assert ranking["highest_electrophilic_atom"]["index"] == 3
    assert ranking["highest_electrophilic_atom"]["cdd"] == pytest.approx(0.05)
    assert all(a["cdd"] <= 0 for a in ranking["nucleophilic_atoms"])



def _tetra_atoms():
    return [
        {"index": 1, "element": "C", "x": 0.0, "y": 0.0, "z": 0.0},
        {"index": 2, "element": "N", "x": 1.30, "y": 0.0, "z": 0.0},
        {"index": 3, "element": "O", "x": 2.50, "y": 0.0, "z": 0.0},
        {"index": 4, "element": "H", "x": -1.0, "y": 0.0, "z": 0.0},
    ]


def test_filter_direct_bonds_drops_nonbonded_and_hh():
    atoms = _tetra_atoms()
    entries = [
        {"i": 1, "elem_i": "C", "j": 2, "elem_j": "N", "bdd": -0.15},   # bonded
        {"i": 2, "elem_i": "N", "j": 3, "elem_j": "O", "bdd": 0.22},    # bonded
        {"i": 1, "elem_i": "C", "j": 4, "elem_j": "H", "bdd": 0.01},    # bonded (H)
        {"i": 1, "elem_i": "C", "j": 3, "elem_j": "O", "bdd": 0.90},    # 2.5 A -> nonbonded
    ]
    bonds = reactivity.filter_direct_bonds(atoms, entries)
    pairs = {(b["i"], b["j"]) for b in bonds}
    assert (1, 2) in pairs and (2, 3) in pairs and (1, 4) in pairs
    assert (1, 3) not in pairs  # nonbonded C-O must be filtered out
    # sorted by BDD ascending
    assert bonds[0]["bdd"] == -0.15


def test_filter_direct_bonds_rejects_all_filtered():
    atoms = _tetra_atoms()
    entries = [{"i": 1, "elem_i": "C", "j": 3, "elem_j": "O", "bdd": 0.9}]
    with pytest.raises(BDDError):
        reactivity.filter_direct_bonds(atoms, entries)


def test_rank_bonds_sign_convention_and_h_splitting():
    bonds = [
        {"i": 1, "elem_i": "C", "j": 2, "elem_j": "N", "distance": 1.3, "bdd": -0.15},
        {"i": 2, "elem_i": "N", "j": 3, "elem_j": "O", "distance": 1.2, "bdd": 0.22},
        {"i": 1, "elem_i": "C", "j": 4, "elem_j": "H", "distance": 1.0, "bdd": 0.01},
    ]
    ranking = reactivity.rank_bonds(bonds, top_n=5)
    # most negative BDD == most nucleophilic
    assert ranking["highest_nucleophilic"]["j"] == 2 and ranking["highest_nucleophilic"]["bdd"] == -0.15
    # most positive BDD == most electrophilic (H excluded from heavy-atom ranking)
    assert ranking["highest_electrophilic"]["j"] == 3 and ranking["highest_electrophilic"]["bdd"] == 0.22
    assert all(b["elem_i"] != "H" and b["elem_j"] != "H" for b in ranking["electrophilic_bonds"])
    assert len(ranking["hydrogen_contacts"]) == 1


def test_rank_bonds_sign_filtering_excludes_wrong_sign():
    # Only one positive heavy-atom bond exists; the electrophilic list must not
    # pad itself with negative-BDD bonds just to reach top_n.
    bonds = [
        {"i": 1, "elem_i": "C", "j": 2, "elem_j": "C", "distance": 1.4, "bdd": -0.08},
        {"i": 2, "elem_i": "C", "j": 3, "elem_j": "C", "distance": 1.4, "bdd": -0.07},
        {"i": 3, "elem_i": "C", "j": 4, "elem_j": "N", "distance": 1.4, "bdd": 0.06},
    ]
    ranking = reactivity.rank_bonds(bonds, top_n=5)
    assert len(ranking["electrophilic_bonds"]) == 1
    assert ranking["electrophilic_bonds"][0]["bdd"] == pytest.approx(0.06)
    assert len(ranking["nucleophilic_bonds"]) == 2
    assert all(b["bdd"] < 0 for b in ranking["nucleophilic_bonds"])


def test_patch_orca_input_text_updates_and_validates():
    text = "! B3LYP 6-31G*\n%pal nprocs 1 end\n%maxcore 100\n* xyz 0 1\nC 0 0 0\n*\n"
    patched = reactivity.patch_orca_input_text(text, 12, 2000, 0, 1)
    assert "%pal nprocs 12 end" in patched
    assert "%maxcore 2000" in patched


def test_patch_orca_input_text_state_mismatch_raises():
    text = "%pal nprocs 1 end\n%maxcore 100\n* xyz 0 1\nC 0 0 0\n*\n"
    with pytest.raises(BDDError):
        reactivity.patch_orca_input_text(text, 12, 2000, -1, 2)


# --------------------------------------------------------------------------- #
# Fake ORCA/Multiwfn runner for the integration test                           #
# --------------------------------------------------------------------------- #
GEOM_LINES = [
    "C  0.000000000000  0.000000000000  0.000000000000",
    "N  1.300000000000  0.000000000000  0.000000000000",
    "O  2.500000000000  0.000000000000  0.000000000000",
    "H -1.000000000000  0.000000000000  0.000000000000",
]
STATE_CHARGES = {"N": (0, 1), "N+1": (-1, 2), "N-1": (1, 2)}
FAKE_BDD_TEXT = (
    "   1( C )    2( N ):   -0.150000\n"
    "   2( N )    3( O ):    0.220000\n"
    "   1( C )    4( H ):    0.010000\n"
    "   1( C )    3( O ):    0.900000\n"   # nonbonded, must be filtered
)


def make_fake_run():
    def fake_run(command, cwd, log_path, env=None, input_text=None):
        cwd = Path(cwd)
        log_path = Path(log_path)
        prog = Path(command[0]).name
        if "orca" in prog.lower():
            state = Path(command[1]).stem
            energy = {"N": -100.0, "N+1": -99.5, "N-1": -99.7}.get(state, -100.0)
            log_path.write_text(
                "ORCA fake\nFINAL SINGLE POINT ENERGY  %0.12f\nORCA TERMINATED NORMALLY\n" % energy
            )
            (cwd / f"{state}.wfn").write_text("fake wfn\n")
            return
        # multiwfn
        text = input_text or ""
        if text.startswith("22\n-2"):
            for state, (charge, mult) in STATE_CHARGES.items():
                body = "\n".join(GEOM_LINES)
                (cwd / f"{state}.inp").write_text(
                    f"! B3LYP 6-31G*\n%pal nprocs 1 end\n%maxcore 100\n* xyz {charge} {mult}\n{body}\n*\n"
                )
        elif text.startswith("22\n10"):
            (cwd / "BDD.txt").write_text(FAKE_BDD_TEXT)
            (cwd / "BDD_sorted.txt").write_text(FAKE_BDD_TEXT)
        elif text.startswith("22\n2"):
            (cwd / "CDFT.txt").write_text(CDFT_SAMPLE)
    return fake_run


@pytest.fixture
def fake_binaries(tmp_path):
    multiwfn = tmp_path / "Multiwfn_fake"
    multiwfn.write_text("#!/bin/bash\nexit 0\n")
    multiwfn.chmod(0o755)
    orca = tmp_path / "orca_fake"
    orca.write_text("#!/bin/bash\nexit 0\n")
    orca.chmod(0o755)
    mpi_bin = tmp_path / "mpi" / "bin"
    mpi_bin.mkdir(parents=True)
    mpi_lib = tmp_path / "mpi" / "lib"
    mpi_lib.mkdir(parents=True)
    return multiwfn, orca, mpi_bin, mpi_lib


def test_run_bdd_workflow_end_to_end(fake_binaries, tmp_path):
    multiwfn, orca, mpi_bin, mpi_lib = fake_binaries
    structure = tmp_path / "mol.xyz"
    structure.write_text(
        "4\nfake\n" + "\n".join(line.replace("  ", " ") for line in GEOM_LINES) + "\n"
    )
    workdir = tmp_path / "bdd_run"
    result = reactivity.run_bdd_workflow(
        structure,
        workdir,
        method="B3LYP/6-31G*",  # composite form must normalize to "B3LYP 6-31G*"
        nprocs=12,
        maxcore=2000,
        multiwfn=multiwfn,
        orca=orca,
        mpi_bin=mpi_bin,
        mpi_lib=mpi_lib,
        run=make_fake_run(),
    )
    assert result["status"] == "success", result.get("error")
    assert result["energies_hartree"]["N"] == pytest.approx(-100.0)
    assert result["energies_hartree"]["N+1"] == pytest.approx(-99.5)
    assert result["energies_hartree"]["N-1"] == pytest.approx(-99.7)
    # nonbonded C-O filtered from the direct-bond set
    pairs = {(b["i"], b["j"]) for b in result["bonds"]}
    assert (1, 3) not in pairs
    # nucleophilic = most negative (C-N), electrophilic = most positive (N-O)
    assert result["highest_nucleophilic"]["bdd"] == pytest.approx(-0.15)
    assert result["highest_electrophilic"]["bdd"] == pytest.approx(0.22)
    assert result["highest_electrophilic"]["elem_j"] == "O"
    # atom-condensed Fukui / dual descriptor from CDFT.txt is exposed too
    assert result["n_atoms_condensed"] == 4
    assert result["highest_nucleophilic_atom"]["index"] == 1
    assert result["highest_nucleophilic_atom"]["cdd"] == pytest.approx(-0.07)
    assert result["highest_electrophilic_atom"]["index"] == 3
    # expected output files + manifest exist
    for name in (
        "BDD.txt", "BDD_sorted.txt", "CDFT.txt", "BDD_direct_bonds.txt",
        "analysis_summary.txt", "structure.xyz", "bdd_manifest.json",
    ):
        assert (workdir / name).is_file(), name
    manifest = json.loads((workdir / "bdd_manifest.json").read_text())
    assert manifest["analysis"] == "bdd"
    assert manifest["method"] == "B3LYP 6-31G*"
    assert manifest["energies_hartree"]["N"] == pytest.approx(-100.0)
    assert manifest["artifacts"]
    # A standards-compliant provenance manifest (analysis 'bdd') is also emitted
    # and must pass the shared verify_manifest.
    if result.get("provenance_manifest_path"):
        from multiwfn_agent import provenance
        report = provenance.verify_manifest(result["provenance_manifest_path"])
        assert report["ok"], report["errors"]


def test_run_bdd_workflow_refuses_nonempty_workdir(fake_binaries, tmp_path):
    multiwfn, orca, mpi_bin, mpi_lib = fake_binaries
    structure = tmp_path / "mol.xyz"
    structure.write_text("1\nx\nH 0 0 0\n")
    workdir = tmp_path / "used"
    workdir.mkdir()
    (workdir / "leftover.txt").write_text("do not overwrite me\n")
    with pytest.raises(BDDError):
        reactivity.run_bdd_workflow(
            structure, workdir, multiwfn=multiwfn, orca=orca,
            mpi_bin=mpi_bin, mpi_lib=mpi_lib, run=make_fake_run(),
        )


def test_run_bdd_workflow_errors_when_orca_not_normal(fake_binaries, tmp_path):
    multiwfn, orca, mpi_bin, mpi_lib = fake_binaries
    structure = tmp_path / "mol.xyz"
    structure.write_text("4\nfake\n" + "\n".join(GEOM_LINES) + "\n")

    def bad_run(command, cwd, log_path, env=None, input_text=None):
        base = make_fake_run()
        prog = Path(command[0]).name
        if "orca" in prog.lower():
            Path(log_path).write_text("SCF NOT CONVERGED\n")  # no TERMINATED NORMALLY
            return
        base(command, cwd, log_path, env=env, input_text=input_text)

    result = reactivity.run_bdd_workflow(
        structure, tmp_path / "run", multiwfn=multiwfn, orca=orca,
        mpi_bin=mpi_bin, mpi_lib=mpi_lib, run=bad_run,
    )
    assert result["status"] == "error"
    assert "terminate normally" in result["error"].lower()

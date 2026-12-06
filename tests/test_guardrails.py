"""Wavefunction preflight and scientific policy tests (stdlib unittest)."""
from __future__ import annotations

import hashlib
import json
import math
import tempfile
import unittest
from pathlib import Path

from multiwfn_agent.guardrails import inspect_wavefunction, validate_input

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples" / "vendor"


class GuardrailsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.co = EXAMPLES / "CO.fch"

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, name, content):
        path = self.dir / name
        path.write_text(content, encoding="utf-8")
        return path

    def test_supported_real_headers(self):
        co = inspect_wavefunction(self.co)
        self.assertTrue(co["ok"], co["errors"])
        self.assertEqual(co["atom_count"], 2)
        self.assertEqual(co["elements"], ["C", "O"])
        self.assertEqual(co["charge"], 0)
        self.assertEqual(co["multiplicity"], 1)
        self.assertEqual(co["method"], "b3lyp")
        self.assertEqual(co["basis"], "cc-pvtz")
        self.assertTrue(co["has_orbitals"])
        self.assertFalse(co["has_ecp"])
        wfn = inspect_wavefunction(EXAMPLES / "PhenolDimer.wfn")
        self.assertTrue(wfn["ok"])
        self.assertEqual(wfn["atom_count"], 26)
        self.assertEqual(wfn["elements"][:2], ["C", "C"])
        self.assertIsNone(wfn["method"])
        molden = inspect_wavefunction(EXAMPLES / "CDA/COBH3_ORCA/CO.molden")
        self.assertTrue(molden["ok"])
        self.assertEqual(molden["atom_count"], 2)
        self.assertEqual(molden["coordinates_unit"], "bohr")
        wfx = inspect_wavefunction(EXAMPLES / "Pt_lanl2.wfx")
        self.assertTrue(wfx["ok"], wfx["errors"])
        self.assertEqual(wfx["elements"], ["Pt"])
        self.assertEqual(wfx["multiplicity"], 3)
        self.assertEqual(wfx["basis"], "lanl2dz")
        self.assertIsNone(wfx["method"])  # element is not a method
        self.assertTrue(wfx["has_ecp"])

    def test_geometry_only_is_rejected(self):
        for suffix in (".xyz", ".pdb"):
            path = self.write("geometry" + suffix, "2\nmolecule\nC 0 0 0\nO 0 0 1\n")
            md = inspect_wavefunction(path)
            self.assertFalse(md["ok"])
            self.assertEqual(md["error_code"], "WAVEFUNCTION_REQUIRED")
            result = validate_input(path, "esp", {})
            self.assertFalse(result["ok"])
            self.assertIn("WAVEFUNCTION_REQUIRED", result["error_codes"])
            self.assertTrue(any("wavefunction" in error for error in result["errors"]))

    def test_empty_truncated_unsupported_unreadable(self):
        empty = self.write("empty.fchk", "")
        self.assertEqual(inspect_wavefunction(empty)["error_code"], "EMPTY")
        truncated = self.write("short.fchk", self.co.read_text()[:1000])
        self.assertFalse(inspect_wavefunction(truncated)["ok"])
        unsupported = self.write("input.txt", self.co.read_text())
        self.assertEqual(inspect_wavefunction(unsupported)["error_code"], "UNSUPPORTED_FORMAT")
        self.assertEqual(inspect_wavefunction(self.dir / "absent.fchk")["error_code"], "UNREADABLE")
        binary = self.dir / "binary.fchk"
        binary.write_bytes(b"\x00\xff")
        self.assertFalse(inspect_wavefunction(binary)["ok"])

    def test_truncated_molden_and_wfn(self):
        molden = (EXAMPLES / "CDA/COBH3_ORCA/CO.molden").read_text()
        path = self.write("no_orbitals.molden", molden.split("[MO]")[0])
        self.assertFalse(inspect_wavefunction(path)["ok"])
        wfn = (EXAMPLES / "PhenolDimer.wfn").read_text()
        path = self.write("no_mo.wfn", wfn.split("MO ")[0])
        md = inspect_wavefunction(path)
        self.assertFalse(md["ok"])
        self.assertFalse(md["has_orbitals"])
        self.assertFalse(validate_input(path, "adch", {})["ok"])

    def test_unknown_provenance_warns_but_does_not_block(self):
        path = self.write("unknown.wfn", " title\nGAUSSIAN 1 MOL ORBITALS 1 PRIMITIVES 1 NUCLEI\n H 1 (CENTRE 1) 0 0 0 CHARGE = 1.0\nMO 1 MO 0.0 OCC NO = 1.0 ORB. ENERGY = -0.5\n 1.0\n")
        result = validate_input(path, "adch", {})
        self.assertTrue(result["ok"], result["errors"])
        self.assertEqual(result["metadata"]["provenance_status"], "unverified")
        self.assertTrue(any("missing method" in w for w in result["warnings"]))
        self.assertTrue(any("missing basis" in w for w in result["warnings"]))
        approved = validate_input(path, "adch", {}, allow_unverified=True)
        self.assertTrue(approved["ok"])
        self.assertTrue(approved["policy"]["allow_unverified"])
        self.assertTrue(approved["warnings"])

    def test_semiempirical_policy(self):
        text = self.co.read_text().replace("b3lyp/cc-pvtz opted", "GFN2-xTB/def2-SVP")
        path = self.write("xtb.fchk", text)
        md = inspect_wavefunction(path)
        self.assertEqual(md["capability"], "screening")
        screening = validate_input(path, "aim", {"claim_use": "screening"})
        self.assertTrue(screening["ok"])
        quantitative = validate_input(path, "aim", {"claim_use": "quantitative"})
        self.assertFalse(quantitative["ok"])
        self.assertIn("QUANTITATIVE_METHOD_UNSUPPORTED", quantitative["error_codes"])
        override = validate_input(path, "aim", {}, policy={"allow_approximate": True})
        self.assertTrue(override["ok"])
        self.assertTrue(any("screening-only" in w for w in override["warnings"]))

    def test_open_shell_and_heavy_atom_warnings(self):
        result = validate_input(EXAMPLES / "Pt_lanl2.wfx", "aim", {})
        self.assertTrue(result["ok"])
        self.assertTrue(any("open-shell" in w for w in result["warnings"]))
        self.assertTrue(any("ECP/heavy" in w for w in result["warnings"]))

    def test_parameters(self):
        invalid_values = (0, -1, float("nan"), float("inf"), "bad", True)
        for key in ("grid_spacing_bohr", "surface_isovalue", "timeout", "threads"):
            for value in invalid_values:
                result = validate_input(self.co, "esp", {key: value})
                self.assertFalse(result["ok"], (key, value, result))
        result = validate_input(self.co, "esp", {"threads": 1.5})
        self.assertFalse(result["ok"])
        self.assertTrue(validate_input(self.co, "esp", {"grid_spacing_bohr": 0.05, "surface_isovalue": 0.001, "timeout": 30, "threads": 1})["ok"])

    def test_atom_pairs_and_targets(self):
        for pairs in ([[1, 1]], [[0, 2]], [[1, 3]], [[1, 2], [2, 1]], [[1, 2], [1, 2]], [["1", "x"]], "1,2"):
            result = validate_input(self.co, "aim", {"atom_pairs": pairs})
            self.assertFalse(result["ok"], pairs)
        self.assertTrue(validate_input(self.co, "aim", {"target": {"i": 1, "j": 2}})["ok"])
        self.assertTrue(validate_input(self.co, "aim", {"target": [1, 2]})["ok"])
        self.assertFalse(validate_input(self.co, "aim", {"target": [1]})["ok"])
        targeted = validate_input(self.co, "aim", {"atom_pairs": [[1, 2]]})
        self.assertIn("UNSUPPORTED_PARAMETER_VALUE", targeted["error_codes"])
        result = validate_input(self.co, "aim", {"reporting": "bond-specific"})
        self.assertFalse(result["ok"])
        self.assertTrue(any("explicit target" in e for e in result["errors"]))
        result = validate_input(self.co, "aim", {"target": [1, 2, 3]})
        self.assertFalse(result["ok"])

    def test_pbc_nonfinite_and_electron_consistency(self):
        # Gaussian fchk stores scalar values inline in the field itself.
        # Replacing that full scalar with 1 must be detected as PBC.
        pbc_text = self.co.read_text().replace("Number of translation vectors              I                0", "Number of translation vectors              I                1")
        pbc_md = inspect_wavefunction(self.write("real_pbc.fchk", pbc_text))
        self.assertTrue(pbc_md["periodic"])
        self.assertIn("PBC_UNSUPPORTED", validate_input(self.dir / "real_pbc.fchk", "esp", {})["error_codes"])
        self.assertFalse(inspect_wavefunction(self.co)["periodic"])
        text = self.co.read_text().replace("Number of atoms                            I                2", "Number of atoms                            I                3")
        result = validate_input(self.write("mismatch.fchk", text), "adch", {})
        self.assertFalse(result["ok"])
        text = self.co.read_text().replace("  6.00000000E+00  8.00000000E+00", "  NaN  8.00000000E+00", 1)
        md = inspect_wavefunction(self.write("nan.fchk", text))
        self.assertFalse(md["ok"])
        metadata = dict(inspect_wavefunction(self.co))
        metadata["periodic"] = True
        self.assertIn("PBC_UNSUPPORTED", validate_input(self.co, "esp", {}, metadata=metadata)["error_codes"])
        metadata = dict(metadata)
        metadata.update(periodic=False, alpha_electrons=8)
        self.assertTrue(any("inconsistent" in e for e in validate_input(self.co, "esp", {}, metadata=metadata)["errors"]))

    def test_all_electron_molden_passes_validation(self):
        # Regression for the electron_count typing defect: an accepted Molden must
        # validate and stay eligible for replay (verifier #319).
        molden = EXAMPLES / "CDA/COBH3_ORCA/CO.molden"
        md = inspect_wavefunction(molden)
        self.assertIsInstance(md["electron_count"], int)
        self.assertEqual(md["electron_count"], 14)
        result = validate_input(molden, "aim", {})
        self.assertTrue(result["ok"], result["errors"])
        self.assertEqual(result["error_codes"], [])

    def test_integral_float_electron_count_metadata_is_tolerated(self):
        metadata = dict(inspect_wavefunction(self.co))
        metadata["electron_count"] = float(metadata["electron_count"])
        result = validate_input(self.co, "esp", {}, metadata=metadata)
        self.assertTrue(result["ok"], result["errors"])
        self.assertFalse(any("invalid electron_count" in e for e in result["errors"]))

    def test_input_sha256_matches(self):
        result = validate_input(self.co, "esp", {})
        self.assertEqual(result["input_sha256"], hashlib.sha256(self.co.read_bytes()).hexdigest())

    def test_result_is_json_serializable(self):
        result = validate_input(self.co, "esp", {"grid_spacing_bohr": 0.05})
        json.dumps(result, allow_nan=False)


FIXTURES = ROOT / "verification" / "fixtures" / "xtb_molden_valence_only"


def fixture_distances():
    """Recompute interatomic distances from the fixture's own declared numbers."""
    coordinates = []
    for line in (FIXTURES / "molden.input").read_text(encoding="utf-8").splitlines():
        fields = line.split()
        if len(fields) == 6 and fields[0] in {"O", "H"}:
            coordinates.append([float(x) for x in fields[3:6]])
    return [
        math.dist(a, b)
        for index, a in enumerate(coordinates)
        for b in coordinates[index + 1:]
    ]


class MoldenExportIntegrityTests(unittest.TestCase):
    """Real xTB GFN2 export: foreign extension, valence-only counts, JSON sidecar."""

    def setUp(self):
        self.molden = FIXTURES / "molden.input"
        self.sidecar = FIXTURES / "xtbout.json"
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def copied(self, suffix=".molden", sidecar=True):
        target = self.dir / ("export" + suffix)
        target.write_text(self.molden.read_text(encoding="utf-8"), encoding="utf-8")
        if sidecar:
            (self.dir / "export.json").write_text(self.sidecar.read_text(encoding="utf-8"), encoding="utf-8")
        return target

    def test_foreign_extension_is_quarantined_not_guessed(self):
        md = inspect_wavefunction(self.molden, sidecar=self.sidecar)
        self.assertFalse(md["ok"])
        self.assertEqual(md["error_code"], "UNKNOWN_EXTENSION_MOLDEN_CONTENT")
        self.assertEqual(md["format"], "molden")
        self.assertTrue(md["extension_mismatch"])
        # Quarantine reporting still shows the real, unmodified header facts.
        self.assertEqual(md["atom_count"], 3)
        self.assertEqual(md["elements"], ["O", "H", "H"])
        self.assertEqual(md["coordinates_unit"], "bohr")
        self.assertEqual(md["orbital_count"], 6)
        self.assertEqual(md["electron_count"], 8)
        self.assertEqual(md["capability"], "screening")
        self.assertEqual(md["integrity_status"], "consistent")
        result = validate_input(self.molden, "aim", {}, sidecar=self.sidecar)
        self.assertFalse(result["ok"])
        self.assertIn("UNKNOWN_EXTENSION_MOLDEN_CONTENT", result["error_codes"])
        self.assertTrue(any("rename to .molden" in item for item in result["suggestions"]))

    def test_valence_only_export_passes_because_counts_agree(self):
        path = self.copied()
        md = inspect_wavefunction(path)
        self.assertTrue(md["ok"], md["errors"])
        self.assertEqual(md["electron_count"], 8)  # GFN2-xTB freezes O 1s: 8 valence
        self.assertEqual(md["orbital_count"], 6)
        self.assertEqual(md["integrity_status"], "consistent")
        self.assertEqual(md["sidecar"]["fields"]["electron_count"], 8)
        self.assertEqual(md["capability"], "screening")  # from the declared sidecar method
        screening = validate_input(path, "aim", {"claim_use": "screening"})
        self.assertTrue(screening["ok"], screening["errors"])
        quantitative = validate_input(path, "aim", {"claim_use": "quantitative"})
        self.assertIn("QUANTITATIVE_METHOD_UNSUPPORTED", quantitative["error_codes"])

    def test_sidecar_disagreement_marks_export_suspect(self):
        path = self.copied()
        data = json.loads(self.sidecar.read_text(encoding="utf-8"))
        data["number of electrons"] = 10
        (self.dir / "export.json").write_text(json.dumps(data), encoding="utf-8")
        md = inspect_wavefunction(path)
        self.assertFalse(md["ok"])
        self.assertEqual(md["error_code"], "WAVEFUNCTION_INTEGRITY_SUSPECT")
        self.assertTrue(md["electron_count_suspect"])
        self.assertEqual(md["integrity_status"], "suspect")
        self.assertFalse(validate_input(path, "aim", {"claim_use": "screening"})["ok"])
        data.pop("number of electrons")
        data["number of molecular orbitals"] = 7
        (self.dir / "export.json").write_text(json.dumps(data), encoding="utf-8")
        md = inspect_wavefunction(path)
        self.assertTrue(md["orbital_count_suspect"])
        self.assertEqual(md["integrity_status"], "suspect")

    def test_absent_or_broken_sidecar_invents_nothing(self):
        path = self.copied(sidecar=False)
        md = inspect_wavefunction(path)
        self.assertTrue(md["ok"], md["errors"])
        self.assertIsNone(md["sidecar"])
        self.assertFalse(md.get("electron_count_suspect"))
        # Without a declared method the export stays unverified, not quantitative.
        self.assertEqual(md["capability"], "unverified")
        self.assertTrue(any("missing method" in w for w in validate_input(path, "aim", {})["warnings"]))
        (self.dir / "export.json").write_text("not json", encoding="utf-8")
        broken = inspect_wavefunction(path)
        self.assertTrue(broken["ok"], broken["errors"])
        self.assertIn("error", broken["sidecar"])
        self.assertEqual(broken["integrity_status"], "consistent")
        self.assertTrue(any("unreadable" in w for w in validate_input(path, "aim", {})["warnings"]))

    def test_coordinates_are_never_converted_or_guessed(self):
        md = inspect_wavefunction(FIXTURES / "molden.input", sidecar=self.sidecar)
        expected = fixture_distances()
        self.assertAlmostEqual(md["interatomic_distance_range_declared_unit"][0], min(expected), places=6)
        self.assertAlmostEqual(md["interatomic_distance_range_declared_unit"][1], max(expected), places=6)
        self.assertEqual(md["coordinates_unit"], "bohr")
        # A declared-AU export with 1.459-scale numbers is legitimate; no verdict.
        self.assertNotIn("unit_mismatch_suspect", md)
        self.assertFalse(any("angstrom" in str(key).lower() and "unit" in str(key) for key in md))

    def test_below_neutral_count_is_disclosed_but_never_an_error(self):
        path = self.copied()
        data = json.loads(self.sidecar.read_text(encoding="utf-8"))
        data["charge"] = 0
        (self.dir / "export.json").write_text(json.dumps(data), encoding="utf-8")
        md = inspect_wavefunction(path)
        self.assertTrue(md["ok"], md["errors"])
        self.assertTrue(md["electron_count_review"])
        self.assertEqual(md["integrity_status"], "consistent")
        warnings = validate_input(path, "aim", {"claim_use": "screening"})["warnings"]
        self.assertTrue(any("below the neutral all-electron count" in w for w in warnings))


LOGS = ROOT / "verification" / "fixtures" / "upstream_logs"


class UpstreamLogProvenanceTests(unittest.TestCase):
    """Explicit engine-log evidence: ORCA .out / Gaussian .log pairing."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.orca_molden = LOGS / "orca_water.molden"
        self.orca_log = LOGS / "orca_water.out"
        self.gaussian_fchk = LOGS / "gaussian_water.fchk"
        self.gaussian_log = LOGS / "gaussian_water.out"

    def tearDown(self):
        self.tmp.cleanup()

    def mutated_log(self, name, text):
        path = self.dir / name
        path.write_text(text, encoding="utf-8")
        return path

    def test_orca_log_verifies_empty_title_molden(self):
        # Our real ORCA export has an empty [Title]; only the paid-for log proves
        # method/basis, and nothing is invented without it.
        without = inspect_wavefunction(self.orca_molden)
        self.assertTrue(without["ok"])
        self.assertEqual(without["provenance_status"], "unverified")
        self.assertEqual(without["capability"], "unverified")
        self.assertIsNone(without["upstream_log"])
        md = inspect_wavefunction(self.orca_molden, upstream_log=self.orca_log)
        self.assertTrue(md["ok"], md["errors"])
        self.assertEqual(md["method"], "r2SCAN-3c")
        self.assertEqual(md["basis"], "def2-SVP")
        self.assertEqual(md["charge"], 0)
        self.assertEqual(md["multiplicity"], 1)
        self.assertEqual(md["provenance_status"], "verified")
        self.assertEqual(md["provenance_source"], "upstream_log")
        self.assertEqual(md["capability"], "quantitative")
        record = md["upstream_log"]
        self.assertEqual(record["format"], "orca")
        self.assertTrue(record["termination_verified"])
        self.assertEqual(record["atom_count"], 3)
        self.assertEqual(record["job_type"], "opt")
        self.assertEqual(len(record["sha256"]), 64)
        result = validate_input(self.orca_molden, "aim", {}, upstream_log=self.orca_log)
        self.assertTrue(result["ok"], result["errors"])
        self.assertTrue(any("verified from an explicit upstream orca log" in w for w in result["warnings"]))
        self.assertFalse(any("missing method" in w for w in result["warnings"]))

    def test_gaussian_log_verifies_fchk_provenance(self):
        md = inspect_wavefunction(self.gaussian_fchk, upstream_log=self.gaussian_log)
        self.assertTrue(md["ok"], md["errors"])
        self.assertEqual(md["method"].lower(), "b3lyp")
        self.assertEqual(md["basis"], "6-31G(d)")
        self.assertEqual(md["upstream_log"]["format"], "gaussian")
        self.assertTrue(md["upstream_log"]["termination_verified"])
        self.assertIn("B3LYP/6-31G(d)", md["upstream_log"]["route"])

    def test_unrecognized_or_unreadable_log_invents_nothing(self):
        junk = self.mutated_log("junk.out", "hello world\n")
        md = inspect_wavefunction(self.orca_molden, upstream_log=junk)
        self.assertTrue(md["ok"], md["errors"])
        self.assertIsNone(md["upstream_log"]["format"])
        self.assertEqual(md["capability"], "unverified")
        self.assertIsNone(md["method"])
        self.assertTrue(any("not a recognized" in w for w in md["parse_warnings"]))
        md = inspect_wavefunction(self.orca_molden, upstream_log=self.dir / "absent.out")
        self.assertTrue(md["ok"])
        self.assertIn("error", md["upstream_log"])
        self.assertEqual(md["capability"], "unverified")

    def test_mismatched_log_is_rejected_as_provenance(self):
        # CO.fch is a 2-atom carbon monoxide; a 3-atom water log cannot describe it.
        md = inspect_wavefunction(EXAMPLES / "CO.fch", upstream_log=self.orca_log)
        self.assertFalse(md["ok"])
        self.assertEqual(md["error_code"], "UPSTREAM_LOG_MISMATCH")
        self.assertTrue(md["upstream_mismatch"])
        result = validate_input(EXAMPLES / "CO.fch", "adch", {}, upstream_log=self.orca_log)
        self.assertFalse(result["ok"])
        self.assertIn("UPSTREAM_LOG_MISMATCH", result["error_codes"])

    def test_charge_mismatch_is_rejected_and_absent_charge_is_filled(self):
        text = self.orca_log.read_text(encoding="utf-8").replace(
            "Total Charge           Charge          ....    0",
            "Total Charge           Charge          ....    1",
        )
        # gaussian_water.fchk declares charge 0, so a log saying 1 must be rejected.
        md = inspect_wavefunction(self.gaussian_fchk, upstream_log=self.mutated_log("charged.out", text))
        self.assertTrue(md["upstream_mismatch"])
        self.assertEqual(md["error_code"], "UPSTREAM_LOG_MISMATCH")
        # The ORCA Molden declares no charge at all, so it may be filled from the
        # explicit log and is marked as log-derived.
        md = inspect_wavefunction(self.orca_molden, upstream_log=self.mutated_log("charged2.out", text))
        self.assertTrue(md["ok"], md["errors"])
        self.assertEqual(md["charge"], 1)
        self.assertEqual(md["provenance_source"], "upstream_log")

    def test_unterminated_job_grants_no_capability(self):
        text = self.orca_log.read_text(encoding="utf-8")
        cut = text.split("****ORCA TERMINATED NORMALLY****")[0]
        md = inspect_wavefunction(self.orca_molden, upstream_log=self.mutated_log("running.out", cut))
        self.assertTrue(md["ok"], md["errors"])
        self.assertFalse(md["upstream_log"]["termination_verified"])
        self.assertEqual(md["upstream_log"]["termination"], "unterminated")
        self.assertEqual(md["capability"], "unverified")
        self.assertIsNone(md["method"])
        self.assertTrue(any("no normal-termination marker" in w for w in md["parse_warnings"]))

    def test_semiempirical_log_is_screening_never_quantitative(self):
        text = self.orca_log.read_text(encoding="utf-8").replace("! r2SCAN-3c Opt", "! GFN2-xTB Opt")
        path = self.mutated_log("xtb.out", text)
        md = inspect_wavefunction(self.orca_molden, upstream_log=path)
        self.assertEqual(md["upstream_log"]["method_class"], "semiempirical")
        self.assertEqual(md["capability"], "screening")
        self.assertTrue(any("semiempirical" in w for w in md["upstream_log"]["warnings"]))
        screening = validate_input(self.orca_molden, "aim", {"claim_use": "screening"}, upstream_log=path)
        self.assertTrue(screening["ok"], screening["errors"])
        quantitative = validate_input(self.orca_molden, "aim", {"claim_use": "quantitative"}, upstream_log=path)
        self.assertIn("QUANTITATIVE_METHOD_UNSUPPORTED", quantitative["error_codes"])

    def test_method_conflict_is_disclosed_not_resolved(self):
        text = self.gaussian_log.read_text(encoding="utf-8").replace("#p B3LYP/6-31G(d) Opt Freq", "#p PBE0/def2-TZVP Opt Freq")
        md = inspect_wavefunction(self.gaussian_fchk, upstream_log=self.mutated_log("conflict.log", text))
        self.assertTrue(md["ok"], md["errors"])
        self.assertTrue(md.get("upstream_conflict"))
        # Both values are kept: the header value is not overwritten by the log.
        self.assertEqual(md["method"].lower(), "b3lyp")
        self.assertEqual(md["upstream_log"]["method"], "PBE0")
        self.assertTrue(any("upstream log method" in w and "disagrees" in w for w in md["parse_warnings"]))
        warnings = validate_input(self.gaussian_fchk, "aim", {}, upstream_log=self.mutated_log("conflict2.log", text))["warnings"]
        self.assertTrue(any("disagree on method/basis" in w for w in warnings))

    def test_geometry_binding_is_required_for_capability(self):
        # Perturb the FINAL geometry block: the last block wins, so binding fails.
        text = self.orca_log.read_text(encoding="utf-8")
        tampered = text + (
            "\nCARTESIAN COORDINATES (ANGSTROEM)\n"
            "---------------------------------\n"
            "  O      0.010000    0.000000    0.011413\n"
            "  H      0.772152    0.000000    0.580176\n"
            "  H     -0.772152    0.000000    0.580176\n"
        )
        md = inspect_wavefunction(self.orca_molden, upstream_log=self.mutated_log("shifted.out", tampered))
        binding = md["geometry_binding"]
        self.assertEqual(binding["status"], "fail")
        self.assertTrue(md["upstream_mismatch"])
        self.assertEqual(md["error_code"], "UPSTREAM_LOG_MISMATCH")
        self.assertEqual(md["capability"], "unverified")
        self.assertIsNone(md["method"])
        self.assertTrue(any("does not bind" in w for w in md["parse_warnings"]))

    def test_rigid_transform_binds_by_distance_spectrum_only(self):
        import math as _math

        from multiwfn_agent.guardrails import _bind_geometry

        geometry = {
            "unit": "angstrom",
            "elements": ["O", "H", "H"],
            "coordinates": [0.0, 0.0, 0.0, 0.772152, 0.0, 0.580176, -0.772152, 0.0, 0.580176],
            "source": "test",
        }
        # Rotate 90 degrees about y: distances are unchanged, coordinates are not.
        rotated = []
        for index in range(0, 9, 3):
            x, y, z = geometry["coordinates"][index:index + 3]
            rotated.extend([z, y, -x])
        md = {"elements": ["O", "H", "H"], "coordinates_unit": "angstrom", "coordinates": rotated}
        binding = _bind_geometry(md, {"final_geometry": geometry})
        self.assertEqual(binding["status"], "pass")
        self.assertEqual(binding["mode"], "distance_spectrum")
        self.assertAlmostEqual(binding["max_deviation_angstrom"], 0.0, places=12)
        self.assertGreater(binding["direct_max_deviation_angstrom"], 1e-3)
        # A different conformer must still fail.
        stretched = list(geometry["coordinates"])
        stretched[3] += 0.02
        md_stretched = {"elements": ["O", "H", "H"], "coordinates_unit": "angstrom", "coordinates": stretched}
        self.assertEqual(_bind_geometry(md_stretched, {"final_geometry": geometry})["status"], "fail")
        # Bohr input is converted with the exact CODATA factor before comparing.
        md_bohr = {"elements": ["O", "H", "H"], "coordinates_unit": "bohr",
                   "coordinates": [value / 0.529177210903 for value in geometry["coordinates"]]}
        bohr_binding = _bind_geometry(md_bohr, {"final_geometry": geometry})
        self.assertEqual(bohr_binding["status"], "pass")
        self.assertEqual(bohr_binding["mode"], "direct")

    def test_conversion_provenance_is_required_for_orca(self):
        path = self.dir / "no_record.molden"
        path.write_text(self.orca_molden.read_text(encoding="utf-8"), encoding="utf-8")
        log = self.dir / "no_record.out"
        log.write_text(self.orca_log.read_text(encoding="utf-8"), encoding="utf-8")
        md = inspect_wavefunction(path, upstream_log=log)
        self.assertEqual(md["geometry_binding"]["status"], "pass")
        self.assertEqual(md["conversion"]["status"], "missing")
        self.assertEqual(md["capability"], "unverified")
        self.assertIsNone(md["method"])
        self.assertTrue(any("conversion provenance is missing" in w for w in md["parse_warnings"]))
        # A record that hashes other files proves nothing about this export.
        (self.dir / "conversion.sha256").write_text(
            "0" * 64 + "  orca.gbw\n" + "1" * 64 + "  orca.molden\n", encoding="utf-8"
        )
        md = inspect_wavefunction(path, upstream_log=log)
        self.assertEqual(md["conversion"]["status"], "mismatch")
        self.assertEqual(md["capability"], "unverified")

    def test_conversion_without_source_wavefunction_is_partial(self):
        path = self.dir / "partial.molden"
        path.write_text(self.orca_molden.read_text(encoding="utf-8"), encoding="utf-8")
        log = self.dir / "partial.out"
        log.write_text(self.orca_log.read_text(encoding="utf-8"), encoding="utf-8")
        from multiwfn_agent.provenance import sha256_file

        (self.dir / "conversion.sha256").write_text(f"{sha256_file(path)}  partial.molden\n", encoding="utf-8")
        md = inspect_wavefunction(path, upstream_log=log)
        self.assertEqual(md["conversion"]["status"], "partial")
        self.assertEqual(md["capability"], "unverified")
        self.assertTrue(any(".gbw" in w for w in md["parse_warnings"]))

    def test_gbw_requires_conversion_but_log_is_recorded(self):
        md = inspect_wavefunction(ROOT / "calculations/orca/orca.gbw", upstream_log=self.orca_log)
        self.assertFalse(md["ok"])
        self.assertEqual(md["error_code"], "UNSUPPORTED_FORMAT")
        self.assertEqual(md["capability"], "unverified")
        self.assertTrue(any("orca_2mkl" in item for item in md["suggestions"]))
        self.assertEqual(md["upstream_log"]["format"], "orca")
        self.assertEqual(md["upstream_log"]["method"], "r2SCAN-3c")


if __name__ == "__main__":
    unittest.main()


def test_molden_pseudo_ecp_and_orca_unconverged_opt(tmp_path):
    """Molden [Pseudo] sections must set has_ecp=True and ORCA unconverged Opt logs must emit a warning."""
    from multiwfn_agent import guardrails
    molden = tmp_path / "ecp.molden"
    molden.write_text(
        "[Molden Format]\n[Title]\n Molden file created by orca_2mkl\n[Atoms] AU\n"
        "I 1 53 0.0 0.0 0.0\nI 2 53 0.0 0.0 5.2\n[Pseudo]\nI 1 25\nI 2 25\n"
        "[GTO]\n1 0\ns 1 1.0\n 1.0 1.0\n\n[MO]\nSym= 1a\nEne= -0.5\nSpin= Alpha\nOccup= 2.0\n1 1.0\n",
        encoding="utf-8",
    )
    info = guardrails.inspect_wavefunction(str(molden))
    assert info["has_ecp"] is True

    orca_log = tmp_path / "unconv.out"
    orca_log.write_text(
        "Program Version 6.1.1\n| 1> ! r2SCAN-3c Opt\nTotal Charge Charge .... 0\nMultiplicity Mult .... 1\n"
        "Number of atoms .... 2\nECP PARAMETER INFORMATION\nTHE OPTIMIZATION DID NOT CONVERGE\n"
        "****ORCA TERMINATED NORMALLY****\n",
        encoding="utf-8",
    )
    parsed = guardrails.inspect_wavefunction(str(molden), upstream_log=str(orca_log))['upstream_log']
    assert parsed.get("has_ecp") is True
    assert parsed.get("optimization_converged") is False
    assert any("did not converge" in w.lower() for w in parsed.get("warnings", []))

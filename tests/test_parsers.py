"""Parser regression tests using excerpts from real Multiwfn 2026.12.3 output."""

from __future__ import annotations

import json
import math
import tempfile
import unittest
from pathlib import Path

from multiwfn_agent.parsers import parse, parse_adch, parse_aim, parse_esp


ADCH_CO = """
       ---------- Atomic dipole moment corrected (ADC) charges ----------
 Atom:    1C   Corrected charge:   -0.023672  Before:    0.083965
 Atom:    2O   Corrected charge:    0.023671  Before:   -0.083967
 Summing up all corrected charges:  -0.0000013
 Final atomic charges:
 Atom    1(C ):    -0.02367132
 Atom    2(O ):     0.02367132
"""

ADCH_NAN = ADCH_CO.replace("-0.02367132", "NaN").replace("0.02367132", "NaN")

AIM_SUMMARY = """
Summary of found CPs:
 Index            XYZ Coordinate (Bohr)            Type
     1   -7.09046040   -3.78052674    1.13453687   (3,-1)
     2   -3.61503014   -3.01021073    2.83267688   (3,-1)
 The number of critical points of each type:
 (3,-3):     0,   (3,-1):     2,   (3,+1):     0,   (3,+3):     0
"""

CPPROP = """
 ----------------   CP     1,     Type (3,-1)   ----------------
 Position (Bohr):       -7.090460402024   -3.780526740233    1.134536873063
 Position (Angstrom):   -3.752110059561   -2.000568596140    0.600371058154
 Density of all electrons:  0.2793729325E+00
 Laplacian of electron density: -0.9765900276E+00
 Connected atoms:    12(H )   --     4(C )
"""

CPSTXT = """2
     1   -7.090460   -3.780527    1.134537      2
     2   -3.615030   -3.010211    2.832677      2
"""

ESP_CO = """
 The number of surface minima:     2
   #       a.u.         eV      kcal/mol           X/Y/Z coordinate(Angstrom)
*    1 -0.02117582   -0.576223  -13.288039       0.017284   0.019196  -2.610971
     2 -0.00987685   -0.268763   -6.197822       0.036594   0.033875   2.178328

 The number of surface maxima:    19
     1  0.01795062    0.488461   11.264195      -1.847507   0.016513  -0.366958
 Overall surface area:         193.33558 Bohr^2  (  54.13948 Angstrom^2)
"""


class AdchTests(unittest.TestCase):
    def test_final_normalized_charges_are_canonical(self):
        result = parse_adch(ADCH_CO)
        self.assertEqual(result["status"], "success")
        atoms = result["summary"]["atoms"]
        self.assertEqual(len(atoms), 2)
        self.assertEqual(atoms[0]["element"], "C")
        self.assertEqual(atoms[0]["charge"], -0.02367132)
        self.assertEqual(atoms[0]["adch_charge"], -0.023672)
        self.assertEqual(atoms[0]["before_correction"], 0.083965)
        self.assertEqual(result["summary"]["sum"], 0.0)
        self.assertTrue(result["summary"]["sum_valid"])

    def test_nonfinite_final_charge_is_error_not_success(self):
        result = parse_adch(ADCH_NAN)
        self.assertEqual(result["status"], "error")
        self.assertTrue(all(atom["charge"] is None for atom in result["summary"]["atoms"]))
        self.assertFalse(result["summary"]["sum_valid"])
        json.dumps(result, allow_nan=False)

    def test_repeated_tables_preserve_occurrences(self):
        result = parse_adch(ADCH_CO + "\n" + ADCH_CO)
        self.assertEqual(result["summary"]["corrected_atom_count"], 4)
        self.assertEqual(result["summary"]["final_atom_count"], 4)

    def test_truncated_table_is_never_success(self):
        truncated = ADCH_CO.split("Summing up all corrected charges:")[0]
        result = parse_adch(truncated)
        self.assertEqual(result["status"], "partial")
        self.assertFalse(result["summary"]["complete"])
        self.assertIn("ADCH corrected-charge sum terminator", result["missing_fields"])

    def test_independent_net_charge_and_atom_count_validation(self):
        wrong = parse_adch(ADCH_CO, metadata={"charge": 1, "num_atoms": 2})
        self.assertEqual(wrong["status"], "partial")
        self.assertFalse(wrong["summary"]["net_charge_valid"])
        short = parse_adch(ADCH_CO, metadata={"charge": 0, "num_atoms": 3})
        self.assertEqual(short["status"], "partial")
        self.assertFalse(short["summary"]["atom_count_valid"])
        good = parse_adch(ADCH_CO, metadata={"charge": 0, "num_atoms": 2})
        self.assertEqual(good["status"], "success")

    def test_26_atom_rounding_accumulation_is_not_an_error(self):
        """Phenol-sized tables: 6-decimal per-atom rounding sums to a value that
        differs from Multiwfn's full-precision reported sum by a few 1e-6."""
        rows = "\n".join(
            f" Atom: {i:4d}C   Corrected charge:    0.000001  Before:    0.000000"
            for i in range(1, 27)
        )
        final = "\n".join(f" Atom {i:4d}(C ):     0.00000000" for i in range(1, 27))
        text = (
            "       ---------- Atomic dipole moment corrected (ADC) charges ----------\n"
            f"{rows}\n Summing up all corrected charges:   0.0000313\n"
            f" Final atomic charges:\n{final}\n"
        )
        result = parse_adch(text)
        self.assertEqual(result["summary"]["corrected_atom_count"], 26)
        self.assertTrue(result["summary"]["sum_valid"])
        self.assertGreater(result["summary"]["corrected_sum_tolerance"], 1.0e-6)
        self.assertEqual(result["status"], "success")

    def test_real_charge_sum_mismatch_still_fails(self):
        rows = "\n".join(
            f" Atom: {i:4d}C   Corrected charge:    0.000001  Before:    0.000000"
            for i in range(1, 27)
        )
        final = "\n".join(f" Atom {i:4d}(C ):     0.00000000" for i in range(1, 27))
        text = (
            "       ---------- Atomic dipole moment corrected (ADC) charges ----------\n"
            f"{rows}\n Summing up all corrected charges:   0.0100000\n"
            f" Final atomic charges:\n{final}\n"
        )
        result = parse_adch(text)
        self.assertFalse(result["summary"]["sum_valid"])
        self.assertEqual(result["status"], "partial")

    def test_missing_table_is_explicit(self):
        result = parse("adch", "unrelated output", "")
        self.assertEqual(result["status"], "missing")
        self.assertIn("ADCH corrected-charge table", result["missing_fields"])


class AimTests(unittest.TestCase):
    def test_bare_summary_never_fabricates_properties(self):
        result = parse_aim(AIM_SUMMARY)
        self.assertEqual(result["status"], "partial")
        cps = result["summary"]["critical_points"]
        self.assertEqual(len(cps), 2)
        self.assertEqual(cps[0]["type"], "(3,-1)")
        self.assertIsNone(cps[0]["rho"])
        self.assertIsNone(cps[0]["laplacian"])
        self.assertIsNone(cps[0]["atom_pair"])

    def test_cpprop_enriches_exact_golden_cp(self):
        with tempfile.TemporaryDirectory() as workdir:
            Path(workdir, "CPprop.txt").write_text(CPPROP)
            Path(workdir, "CPs.txt").write_text(CPSTXT)
            result = parse_aim(AIM_SUMMARY, workdir)
            cp = result["summary"]["critical_points"][0]
            self.assertEqual(cp["rho"], 0.2793729325)
            self.assertEqual(cp["laplacian"], -0.9765900276)
            self.assertEqual(cp["atom_pair"], [12, 4])
            self.assertEqual(cp["coordinates_bohr"], [-7.090460402024, -3.780526740233, 1.134536873063])
            self.assertIn("stdout:Summary of found CPs", cp["sources"])
            self.assertIn("CPprop.txt", [source["name"] for source in result["sources"]])

    def test_cps_txt_legacy_types_without_fake_density(self):
        with tempfile.TemporaryDirectory() as workdir:
            Path(workdir, "CPs.txt").write_text(CPSTXT)
            result = parse_aim("", workdir)
            cp = result["summary"]["critical_points"][0]
            self.assertEqual(cp["type"], "(3,-1)")
            self.assertEqual(cp["legacy_type"], 2)
            self.assertIsNone(cp["rho"])

    def test_atom_pair_is_required_only_for_bond_cps(self):
        summary = """
Summary of found CPs:
 Index            XYZ Coordinate (Bohr)            Type
     1    0.00000000    0.00000000    0.00000000   (3,-3)
     2    0.00000000    0.00000000    1.40000000   (3,-1)
     3    0.00000000    0.00000000    1.80000000   (3,+1)
"""
        result = parse_aim(summary)
        self.assertEqual(result["status"], "partial")
        pair_warnings = [w for w in result["warnings"] if "atom_pair" in w]
        self.assertEqual(len(pair_warnings), 1)
        self.assertIn("1/1 (3,-1) CPs", pair_warnings[0])
        self.assertNotIn("3/3 (3,-1)", pair_warnings[0])

    def test_no_cp_message(self):
        result = parse_aim(" No CP has been found\n")
        self.assertEqual(result["status"], "missing")
        self.assertEqual(result["summary"]["count"], 0)

    def test_nonfinite_cpprop_density_is_null(self):
        text = CPPROP.replace("0.2793729325E+00", "NaN")
        with tempfile.TemporaryDirectory() as workdir:
            Path(workdir, "CPprop.txt").write_text(text)
            result = parse_aim(AIM_SUMMARY, workdir)
            self.assertIsNone(result["summary"]["critical_points"][0]["rho"])
            self.assertTrue(any("Non-finite" in warning for warning in result["warnings"]))


class EspTests(unittest.TestCase):
    def test_real_co_extrema_and_unit_conversion(self):
        result = parse_esp(ESP_CO)
        self.assertEqual(result["status"], "success")
        minima = [row for row in result["summary"]["extrema"] if row["kind"] == "minimum"]
        self.assertEqual(len(minima), 2)
        row = minima[0]
        self.assertEqual(row["value_kcal_mol"], -13.288039)
        self.assertEqual(row["value_au"], -0.02117582)
        self.assertAlmostEqual(row["coordinates_bohr"][2], -2.610971 / 0.529177210903)
        self.assertEqual(row["coordinates_angstrom"], [0.017284, 0.019196, -2.610971])
        self.assertIsNone(row["area_angstrom2"])
        self.assertEqual(result["summary"]["surface_area_angstrom2"], 54.13948)
        json.dumps(result, allow_nan=False)

    def test_duplicate_export_is_not_second_extremum(self):
        pdb = """REMARK   Unit of B-factor field (i.e. ESP) is kcal/mol
REMARK   Carbon: Surface maximum    Oxygen: surface minimum
HETATM    1  C   MOL A   1      -1.848   0.017  -0.367  1.00 11.26          C
HETATM    1  O   MOL A   1       0.017   0.019  -2.611  1.00 -13.29          O
END
"""
        with tempfile.TemporaryDirectory() as workdir:
            Path(workdir, "surfanalysis.pdb").write_text(pdb)
            result = parse_esp(ESP_CO, workdir)
        self.assertEqual(result["summary"]["count"], 3)
        self.assertTrue(all(row["provenance"].startswith("stdout") for row in result["summary"]["extrema"]))

    def test_distinct_same_index_extrema_not_merged(self):
        second = """\n The number of surface minima: 1\n 1 -0.00987685 -0.268763 -6.197822 0.036594 0.033875 2.178328\n"""
        result = parse_esp(ESP_CO + second)
        self.assertEqual(result["summary"]["minimum_count"], 2)

    def test_pdb_ev_is_normalized(self):
        pdb = """REMARK   Unit of B-factor field (i.e. ESP) is eV
HETATM    1  O   MOL A   1       0.017   0.019  -2.611  1.00 -0.58          O
END
"""
        with tempfile.TemporaryDirectory() as workdir:
            Path(workdir, "surfanalysis.pdb").write_text(pdb)
            row = parse_esp("", workdir)["summary"]["extrema"][0]
        self.assertAlmostEqual(row["value_kcal_mol"], -0.58 * (627.51 / 27.2113838))

    def test_option14_region_area_is_attached_by_kind_and_value(self):
        blocks = """
 Select type of surface extreme, 1=minimum  2=maximum
 Input index of the surface extreme, e.g. 3
 Value of this surface minimum:   -0.021176 a.u.

 Input criterion of determining the region, e.g. 0.05
 Number of surface vertices in selected surface region:       791
 Area of selected surface region:     9.498 Angstrom^2
 Average value of selected surface region:    -0.01117 a.u.
"""
        result = parse_esp(ESP_CO + blocks)
        row = [r for r in result["summary"]["extrema"] if r["kind"] == "minimum"][0]
        self.assertEqual(row["area_angstrom2"], 9.498)
        self.assertEqual(row["region_vertices"], 791)
        self.assertAlmostEqual(row["region_average_value_au"], -0.01117)
        self.assertIn("region around a surface extreme", row["area_provenance"])

    def test_ambiguous_region_area_is_not_assigned(self):
        duplicated = ESP_CO.replace("     2 -0.00987685", "     2 -0.02117582")
        blocks = """
 Value of this surface minimum:   -0.021176 a.u.
 Area of selected surface region:     9.498 Angstrom^2
"""
        result = parse_esp(duplicated + blocks)
        self.assertTrue(all(r["area_angstrom2"] is None for r in result["summary"]["extrema"]))
        self.assertTrue(any("Could not uniquely attribute" in w for w in result["warnings"]))

    def test_global_surface_extrema_are_reported_with_precision_note(self):
        text = ESP_CO + """
 Global surface minimum: -0.021176 a.u. at   0.017284   0.019196  -2.610971 Ang
 Global surface maximum:  0.018006 a.u. at   0.388354   1.808549  -0.420919 Ang
"""
        result = parse_esp(text)
        global_min = result["summary"]["global_extrema"]["minimum"]
        self.assertEqual(global_min["value_au"], -0.021176)
        self.assertEqual(global_min["coordinates_angstrom"], [0.017284, 0.019196, -2.610971])
        self.assertAlmostEqual(global_min["value_kcal_mol"], -0.021176 * 627.51)
        self.assertIn("6 decimals", global_min["precision_note"])

    def test_missing_surface_explicit(self):
        result = parse("esp", "garbage", "")
        self.assertEqual(result["status"], "missing")
        self.assertTrue(result["warnings"])


class DispatchTests(unittest.TestCase):
    def test_unknown_analysis_is_typed_error(self):
        result = parse("unknown", "", "")
        self.assertEqual(result["status"], "error")
        self.assertIn("Unsupported analysis", result["warnings"][0])

    def test_none_and_malformed_never_raise(self):
        for analysis in ("adch", "aim", "esp", None):
            result = parse(analysis, None, None)
            json.dumps(result, allow_nan=False)
            self.assertIn("status", result)


if __name__ == "__main__":
    unittest.main()

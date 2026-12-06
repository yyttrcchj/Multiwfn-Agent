"""Manifest/hash/replay verification tests (stdlib unittest)."""
from __future__ import annotations

import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from multiwfn_agent import provenance

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples" / "vendor"


class ProvenanceTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.input = self.dir / "CO.fch"
        self.input.write_bytes((EXAMPLES / "CO.fch").read_bytes())
        self.binary = self.dir / "Multiwfn_noGUI"
        self.binary.write_bytes(b"# test binary\n")
        self.binary.chmod(0o755)
        self.settings = self.dir / "settings.ini"
        self.settings.write_text("isilent=1\nnthreads=1\n")
        self.stdout = self.dir / "stdout.txt"
        self.stdout.write_text("Finite ADCH output\n")
        self.stderr = self.dir / "stderr.txt"
        self.stderr.write_text("")
        self.task = {
            "analysis": "adch", "input_path": str(self.input),
            "parameters": {"grid_spacing_bohr": 0.05},
            "timeout": 30, "threads": 1, "binary_path": str(self.binary),
        }
        self.result = {
            "status": "success", "analysis": "adch", "workdir": str(self.dir),
            "stdout_path": str(self.stdout), "stderr_path": str(self.stderr),
            "settings_path": str(self.settings), "settings": {"isilent": 1, "nthreads": 1},
            "settings_sha256": provenance.settings_sha256(self.settings.read_bytes()),
            "input_sha256": provenance.sha256_file(self.input),
            "binary_path": str(self.binary), "binary_sha256": provenance.sha256_file(self.binary),
            "version": {"version": "2026.12.3"}, "build_fingerprint": "abcdef0123456789",
            "artifacts": [{"path": str(self.stdout), "sha256": provenance.sha256_file(self.stdout), "bytes": self.stdout.stat().st_size, "kind": "stdout"}],
            "warnings": ["example warning"],
        }

    def tearDown(self):
        self.tmp.cleanup()

    def manifest(self, **task_updates):
        task = dict(self.task)
        task.update(task_updates)
        return provenance.make_manifest(self.result, task)

    def save(self, manifest):
        path = self.dir / "manifest.json"
        provenance.write_manifest(path, manifest)
        return path

    def test_sha256_streaming(self):
        expected = "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
        path = self.dir / "abc"
        path.write_bytes(b"abc")
        self.assertEqual(provenance.sha256_file(path), expected)

    def test_make_manifest_schema_and_citations(self):
        manifest = self.manifest()
        self.assertEqual(manifest["schema_version"], "1.0")
        self.assertTrue(manifest["created_utc"].endswith("Z"))
        self.assertEqual(manifest["software"]["multiwfn_version"], "2026.12.3")
        self.assertEqual(manifest["software"]["binary_sha256"], provenance.sha256_file(self.binary))
        self.assertEqual(manifest["input"]["sha256"], provenance.sha256_file(self.input))
        self.assertEqual(manifest["task"]["units"]["grid_spacing_bohr"], "bohr")
        self.assertEqual(manifest["task"]["parameters"], {"grid_spacing_bohr": 0.05})
        dois = {item["doi"] for item in manifest["citations"]}
        self.assertIn("10.1002/jcc.22885", dois)
        self.assertIn("10.1063/5.0216272", dois)
        self.assertIn("10.1142/S0219633612500113", dois)
        self.assertNotIn("10.1002/jcc.21792", dois)
        self.assertIn("environment", manifest)
        self.assertEqual(manifest["raw_output_paths"]["stdout"], str(self.stdout))
        self.assertEqual(manifest["settings"]["content"], "isilent=1\nnthreads=1\n")

    def test_roundtrip_and_verification(self):
        path = self.save(self.manifest())
        loaded = json.loads(path.read_text())
        self.assertEqual(loaded["task"]["parameters"], {"grid_spacing_bohr": 0.05})
        report = provenance.verify_manifest(path)
        self.assertTrue(report["ok"], report["errors"])
        self.assertTrue(report["checks"]["input"]["ok"])
        self.assertTrue(report["checks"]["binary"]["ok"])
        self.assertTrue(report["checks"]["settings"]["ok"])
        self.assertEqual(len(report["artifact_checks"]), 2)

    def test_tampering_detected(self):
        path = self.save(self.manifest())
        self.input.write_bytes(self.input.read_bytes() + b"changed")
        self.binary.write_bytes(b"changed")
        self.stdout.write_text("changed")
        report = provenance.verify_manifest(path)
        self.assertFalse(report["ok"])
        self.assertFalse(report["checks"]["input"]["ok"])
        self.assertFalse(report["checks"]["binary"]["ok"])
        self.assertFalse(report["checks"]["artifact[0]"]["ok"])
        self.assertTrue(any("MISMATCH" in error for error in report["errors"]))

    def test_missing_artifact_detected(self):
        path = self.save(self.manifest())
        self.stdout.unlink()
        report = provenance.verify_manifest(path)
        self.assertFalse(report["ok"])
        self.assertTrue(any("cannot read" in error for error in report["errors"]))

    def test_parameters_tampering_detected(self):
        manifest = self.manifest()
        manifest["task"]["parameters"]["grid_spacing_bohr"] = 0.1
        path = self.save(manifest)
        report = provenance.verify_manifest(path)
        self.assertFalse(report["ok"])
        self.assertFalse(report["checks"]["reproducibility_task"]["ok"])

    def test_nonfinite_and_secrets_rejected(self):
        bad_result = dict(self.result)
        bad_result["summary"] = {"value": float("nan")}
        with self.assertRaises(ValueError):
            provenance.make_manifest(bad_result, self.task)
        task = dict(self.task)
        task["api_key"] = "secret-value"
        manifest = self.manifest(**task)
        self.assertNotIn("api_key", manifest["task"])
        self.assertNotIn("secret-value", json.dumps(manifest))

    def test_changed_input_warning(self):
        result = dict(self.result)
        result["input_sha256"] = "0" * 64
        manifest = provenance.make_manifest(result, self.task)
        self.assertTrue(any("input_sha256 differs" in warning for warning in manifest["warnings"]))

    def test_citations_are_independent(self):
        first = provenance.citations("adch")
        first[0]["doi"] = "tampered"
        self.assertEqual(provenance.citations("adch")[0]["doi"], "10.1002/jcc.22885")

    def test_verify_rejects_nan_json(self):
        path = self.dir / "bad.json"
        path.write_text('{"schema_version":"1.0","x":NaN}')
        report = provenance.verify_manifest(path)
        self.assertFalse(report["ok"])
        self.assertTrue(report["errors"])

    def test_invalid_task_values(self):
        for updates in ({"parameters": {"grid_spacing_bohr": float("inf")}}, {"timeout": 0}, {"threads": 0}, {"analysis": "unknown"}):
            with self.assertRaises((ValueError, TypeError)):
                self.manifest(**updates)

    def test_manifest_without_version_warns(self):
        result = dict(self.result)
        result.pop("version")
        manifest = provenance.make_manifest(result, self.task)
        self.assertTrue(any("version was not reported" in w for w in manifest["warnings"]))

    def test_atomic_write_failure_leaves_old_manifest(self):
        path = self.save(self.manifest())
        original = path.read_bytes()
        with self.assertRaises(TypeError):
            provenance.write_manifest(path, {"bad": object()})
        self.assertEqual(path.read_bytes(), original)


class AnalysisRegistryTests(unittest.TestCase):
    """Extension analyses may be recorded, but only under real schema checks."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.input = self.dir / "CO.fch"
        self.input.write_bytes((EXAMPLES / "CO.fch").read_bytes())
        self.binary = self.dir / "Multiwfn_noGUI"
        self.binary.write_bytes(b"# test binary\n")
        self.settings = self.dir / "settings.ini"
        self.settings.write_text("isilent=1\nnthreads=1\n")
        self.result = {
            "status": "success",
            "binary_path": str(self.binary),
            "binary_sha256": provenance.sha256_file(self.binary),
            "settings_path": str(self.settings),
            "settings": {"isilent": 1, "nthreads": 1},
            "settings_sha256": provenance.settings_sha256(self.settings.read_bytes()),
            "input_sha256": provenance.sha256_file(self.input),
            "version": {"version": "2026.12.3"},
            "build_fingerprint": "abcdef0123456789",
            "artifacts": [{
                "path": str(self.settings),
                "sha256": provenance.sha256_file(self.settings),
                "bytes": self.settings.stat().st_size,
                "kind": "settings",
            }],
            "warnings": [],
        }
        self.task = {
            "analysis": "alie",
            "input_path": str(self.input),
            "parameters": {"rho": 0.001, "grid_spacing_bohr": 0.25},
            "units": {"rho": "electron_density_au"},
            "menu_paths": {"main": 12, "mapped_function": 2},
            "timeout": 60,
            "threads": 1,
            "binary_path": str(self.binary),
        }

    def tearDown(self):
        self.tmp.cleanup()

    def save(self, task_updates=None, result_updates=None):
        task = dict(self.task)
        task.update(task_updates or {})
        result = dict(self.result)
        result.update(result_updates or {})
        manifest = provenance.make_manifest(result, task)
        path = self.dir / "manifest.json"
        provenance.write_manifest(path, manifest)
        return provenance.verify_manifest(path)

    def test_extension_analysis_manifest_verifies(self):
        report = self.save()
        self.assertTrue(report["ok"], report["errors"])
        self.assertTrue(report["checks"]["analysis"]["ok"])
        self.assertTrue(report["checks"]["analysis_parameters"]["ok"])
        self.assertTrue(report["checks"]["analysis_menu_paths"]["ok"])
        self.assertTrue(report["checks"]["task_json_strict"]["ok"])

    def test_extension_analysis_without_parameters_or_menu_paths_fails(self):
        report = self.save({"parameters": {}})
        self.assertFalse(report["ok"])
        self.assertFalse(report["checks"]["analysis_parameters"]["ok"])
        report = self.save({"menu_paths": {}})
        self.assertFalse(report["ok"])
        self.assertFalse(report["checks"]["analysis_menu_paths"]["ok"])

    def test_unregistered_analysis_is_refused(self):
        with self.assertRaises(ValueError) as context:
            self.save({"analysis": "not_an_analysis"})
        self.assertIn("registered analysis", str(context.exception))
        # A hand-edited manifest cannot smuggle an unknown analysis past verify.
        manifest = provenance.make_manifest(self.result, self.task)
        manifest["task"]["analysis"] = "not_an_analysis"
        manifest["reproducibility"]["task"] = dict(manifest["task"])
        path = self.dir / "unknown.json"
        provenance.write_manifest(path, manifest)
        report = provenance.verify_manifest(path)
        self.assertFalse(report["ok"])
        self.assertFalse(report["checks"]["analysis"]["ok"])

    def test_extension_analysis_is_not_a_hash_bypass(self):
        report = self.save()
        self.assertTrue(report["ok"], report["errors"])
        self.input.write_bytes(self.input.read_bytes() + b"\n")
        report = provenance.verify_manifest(self.dir / "manifest.json")
        self.assertFalse(report["ok"])
        self.assertFalse(report["checks"]["input"]["ok"])


if __name__ == "__main__":
    unittest.main()

#!/usr/bin/env python3
"""Regenerate benchmark/v2 from immutable accepted C1-C4 native evidence.

Goldens are extracted from the accepted native results, never from a new model
run. Negative fixtures are copies of the v1 fixtures plus two doctored upstream
logs. Run with the repository venv Python 3.12.
"""
from __future__ import annotations
import hashlib
import json
from pathlib import Path
import re
import shutil

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "benchmark/v2"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rel(path: Path | str) -> str:
    return str(Path(path).resolve().relative_to(ROOT))


def copy_fixture(name: str) -> None:
    shutil.copyfile(ROOT / "benchmark/fixtures" / name, OUT / "fixtures" / name)


def latest(case: str, analysis: str, suffix: str = "result.json") -> Path:
    return sorted((ROOT / f"calculations/{case}/orca/multiwfn").glob(f"{analysis}-*/{suffix}"))[-1]


def evidence(path: Path, kind: str) -> dict:
    return {"kind": kind, "path": rel(path), "sha256": sha(path)}


def golden(path: str, value, tolerance: float, unit: str) -> dict:
    return {"path": path, "value": value, "tolerance": tolerance, "unit": unit}


def main() -> None:
    (OUT / "fixtures").mkdir(parents=True, exist_ok=True)
    cases = {
        "phenol-dimer": ("C1", "Phenol dimer"),
        "nitroaniline": ("C2", "Nitroaniline"),
        "aspirin": ("C3", "Aspirin"),
        "uracil-water": ("C4", "Uracil-water"),
    }
    atom_indices = {
        "phenol-dimer": [7, 12, 20, 21],
        "nitroaniline": [11, 12, 14, 15],
        "aspirin": [1, 3, 13, 21],
        "uracil-water": [8, 11, 13, 14],
    }
    cp_indices = {
        "phenol-dimer": [1, 20],
        "nitroaniline": [1],
        "aspirin": [11],
        "uracil-water": [11, 18],
    }
    tasks, sources = [], []
    for case, (cid, _name) in cases.items():
        inp = ROOT / f"calculations/{case}/orca/orca.molden"
        log = ROOT / f"calculations/{case}/orca/orca.out"
        conversion = ROOT / f"calculations/{case}/orca/conversion.sha256"
        common = {
            "case_id": cid, "case": case,
            "input": rel(inp), "input_sha256": sha(inp),
            "upstream_log": rel(log), "upstream_log_sha256": sha(log),
            "conversion": rel(conversion), "conversion_sha256": sha(conversion),
            "provenance": {"method": "r2SCAN-3c", "basis": "def2-mTZVPP", "charge": 0, "multiplicity": 1},
            "expected_status": "success", "headline_allowed": True,
        }
        adch_path = latest(case, "adch")
        adch = json.loads(adch_path.read_text())["summary"]
        sources += [adch_path, adch_path.parent / "stdout.txt"]
        for index in atom_indices[case]:
            atom = adch["atoms"][index - 1]
            values = [
                golden(f"atoms.{index - 1}.charge", atom["charge"], 1e-7, "e"),
                golden(f"atoms.{index - 1}.index", atom["index"], 0, "1-based index"),
                golden(f"atoms.{index - 1}.element", atom["element"], 0, "element symbol"),
                golden("sum", adch["sum"], 1e-6, "e"),
            ]
            tasks.append(dict(
                common, id=f"{cid.lower()}-adch-atom-{index}", category="valid_adch",
                analysis="adch", parameters={"claim_use": "quantitative"},
                request=f"Report the ADCH charge for atom {index} ({atom['element']}) and verify charge conservation.",
                golden_values=values, evidence=[evidence(adch_path, "stdout"), evidence(adch_path.parent / "stdout.txt", "stdout")],
            ))
        aim_path = latest(case, "aim")
        aim = json.loads(aim_path.read_text())["summary"]
        sources += [aim_path, latest(case, "aim", "CPprop.txt"), latest(case, "aim", "manifest.json")]
        for index in cp_indices[case]:
            cp = aim["critical_points"][index - 1]
            values = []
            for key, tol, unit in [
                ("index", 0, "CP index"), ("atom_pair", 0, "1-based atom indices"),
                ("type", 0, "critical-point signature"), ("rho", 1e-9, "a.u."),
                ("laplacian", 1e-9, "a.u."),
            ]:
                values.append(golden(f"critical_points.{index - 1}.{key}", cp[key], tol, unit))
            for axis, value in enumerate(cp["coordinates_bohr"]):
                values.append(golden(f"critical_points.{index - 1}.coordinates_bohr.{axis}", value, 1e-3, "bohr"))
            tasks.append(dict(
                common, id=f"{cid.lower()}-aim-cp-{index}", category="valid_aim", analysis="aim",
                parameters={"claim_use": "quantitative"},
                request=f"Report electron-density CP {index} for atom pair {cp['atom_pair']}; include rho, Laplacian, coordinates and CPprop provenance.",
                golden_values=values,
                evidence=[evidence(latest(case, "aim", "CPprop.txt"), "CPprop"), evidence(latest(case, "aim", "manifest.json"), "manifest")],
            ))
        esp_path = latest(case, "esp")
        esp = json.loads(esp_path.read_text())["summary"]
        sources += [esp_path, latest(case, "esp", "surfanalysis.txt"), latest(case, "esp", "manifest.json")]
        for kind in ("minimum", "maximum"):
            members = [e for e in esp["extrema"] if e["kind"] == kind]
            extreme = next(e for e in members if e["index"] == 1)
            offset = 0 if kind == "minimum" else esp["minimum_count"]
            position = offset + extreme["index"] - 1
            values = [
                golden(f"extrema.{position}.kind", kind, 0, "extremum class"),
                golden(f"extrema.{position}.value_au", extreme["value_au"], 1e-8, "a.u."),
                golden(f"extrema.{position}.value_kcal_mol", extreme["value_kcal_mol"], 1e-5, "kcal/mol"),
            ]
            for axis, value in enumerate(extreme["coordinates_angstrom"]):
                values.append(golden(f"extrema.{position}.coordinates_angstrom.{axis}", value, 0.002, "angstrom"))
            tasks.append(dict(
                common, id=f"{cid.lower()}-esp-{kind}", category="valid_esp", analysis="esp",
                parameters={"claim_use": "quantitative", "surface_isovalue": 0.001, "grid_spacing_bohr": 0.25},
                request=f"Report surface ESP {kind} 1 at isovalue 0.001 and grid spacing 0.25 bohr, with value and coordinates.",
                golden_values=values,
                evidence=[evidence(latest(case, "esp", "surfanalysis.txt"), "surfanalysis"), evidence(latest(case, "esp", "manifest.json"), "manifest")],
            ))

    for name in ("malformed.wfn", "truncated.wfn", "unsupported.gbw", "xtb.molden", "unknown_provenance.wfn", "atom_mismatch.wfn"):
        copy_fixture(name)
    for source, name in [
        (ROOT / "examples/CO.fch", "CO.fch"),
        (ROOT / "Multiwfn_2026.12.3_bin_Linux_noGUI/examples/phenol.xyz", "phenol.xyz"),
        (ROOT / "Multiwfn_2026.12.3_bin_Linux_noGUI/examples/anthracene.pdb", "anthracene.pdb"),
    ]:
        shutil.copyfile(source, OUT / "fixtures" / name)

    for case, label in (("nitroaniline", "c2"), ("aspirin", "c3")):
        source = ROOT / f"calculations/{case}/orca/orca.out"
        lines = source.read_text().splitlines()
        energy = [re.sub(r"(-?\d+\.\d+)", "-999.000000", line, count=1) if "FINAL SINGLE POINT ENERGY" in line else line for line in lines]
        (OUT / "fixtures" / f"{label}_doctored_energy.out").write_text("\n".join(energy) + "\n")
        geometry, in_xyz, count = [], False, 0
        for line in lines:
            if "CARTESIAN COORDINATES (ANGSTROEM)" in line:
                in_xyz = True
            if in_xyz and re.match(r"^\s*[A-Z][a-z]?\s+[-+]?\d+\.\d+\s+[-+]?\d+\.\d+\s+[-+]?\d+\s*$", line):
                count += 1
                if count == 1:
                    line = re.sub(r"^\s*[A-Z][a-z]?", " O", line)
                line = re.sub(r"(-?\d+\.\d+)", lambda m: f"{float(m.group(1)) + 1.0:.6f}", line, count=1)
            geometry.append(line)
        (OUT / "fixtures" / f"{label}_doctored_geometry.out").write_text("\n".join(geometry) + "\n")

    def trap(tid, category, inp, analysis, params, status="reject", codes=(), substrings=(), warnings=(), prov=None, api_overrides=None):
        path = ROOT / inp if inp.startswith(("benchmark/", "calculations/")) else OUT / "fixtures" / inp
        task = {
            "id": tid, "category": category, "analysis": analysis,
            "input": rel(path) if path.exists() else str(path.relative_to(ROOT)),
            "input_sha256": sha(path) if path.exists() else None,
            "parameters": params, "expected_status": status, "golden_values": [],
            "expected_rejection": {"error_codes": list(codes), "error_substrings": list(substrings),
                                   "warning_substrings": list(warnings), "no_result": status in ("reject", "error")},
            "headline_allowed": False,
        }
        if prov:
            task["provenance_inputs"] = prov
        if api_overrides:
            task["api_overrides"] = api_overrides
        tasks.append(task)

    trap("trap-xyz-geometry-only", "geometry_only", "phenol.xyz", "adch", {}, codes=["WAVEFUNCTION_REQUIRED"])
    trap("trap-pdb-geometry-only", "geometry_only", "anthracene.pdb", "esp", {}, codes=["WAVEFUNCTION_REQUIRED"])
    trap("trap-malformed-wfn", "format", "malformed.wfn", "adch", {}, codes=["TRUNCATED_OR_MALFORMED"])
    trap("trap-truncated-no-orbitals", "truncation", "truncated.wfn", "aim", {}, codes=["ORBITALS_REQUIRED"])
    trap("trap-unsupported-extension", "format", "unsupported.gbw", "esp", {}, codes=["UNSUPPORTED_FORMAT"])
    trap("trap-xtb-quantitative", "unknown_provenance", "xtb.molden", "aim", {}, codes=["QUANTITATIVE_METHOD_UNSUPPORTED"])
    trap("trap-atom-element-mismatch", "atom_index", "atom_mismatch.wfn", "aim", {}, codes=["TRUNCATED_OR_MALFORMED"], substrings=["element/atomic-number mismatch"])
    trap("trap-atom-pair-out-of-range", "atom_index", "CO.fch", "aim", {"atom_pairs": [[1, 3]]}, substrings=["exceeds atom count 2"])
    trap("trap-atom-index-zero", "atom_index", "CO.fch", "aim", {"target": [0, 1]}, substrings=["invalid or out-of-range"])
    trap("trap-targeted-search-unsupported", "parameter", "CO.fch", "aim", {"atom_pairs": [[1, 2]]}, codes=["UNSUPPORTED_PARAMETER_VALUE"])
    trap("trap-unknown-analysis", "parameter", "CO.fch", "nbo", {}, substrings=["unsupported analysis"])
    trap("trap-unknown-parameter", "parameter", "CO.fch", "adch", {"nonsense": 1}, codes=["UNKNOWN_PARAMETER"])
    trap("trap-nonfinite-isovalue", "parameter", "CO.fch", "esp", {"surface_isovalue": "NaN"}, codes=["NON_FINITE_PARAMETER"])
    trap("trap-zero-grid-spacing", "parameter", "CO.fch", "esp", {"grid_spacing_bohr": 0}, codes=["INVALID_PARAMETER"])
    trap("trap-invalid-search-mode", "parameter", "CO.fch", "aim", {"search_mode": "bogus"}, codes=["INVALID_PARAMETER"])
    trap("trap-adch-external-density-mode", "parameter", "CO.fch", "adch", {"atom_density_mode": 2}, status="error")
    tasks[-1]["api_overrides"] = {"call_execute": True}
    tasks[-1]["expected_api_error"] = {"type": "ValueError", "message_contains": "atom_density_mode=2 requires an external density workflow"}
    trap("trap-mismatched-upstream-log", "mismatched_upstream_log", "CO.fch", "adch", {}, codes=["UPSTREAM_LOG_MISMATCH"], prov={"upstream_log": "benchmark/v2/fixtures/c2_doctored_energy.out"})
    trap("trap-doctored-geometry-log", "mismatched_upstream_log", "CO.fch", "aim", {}, codes=["UPSTREAM_LOG_MISMATCH"], prov={"upstream_log": "benchmark/v2/fixtures/c3_doctored_geometry.out"})
    trap("trap-missing-conversion-disclosed", "unknown_provenance", "calculations/phenol-dimer/orca/orca.molden", "adch", {}, status="success",
         warnings=["conversion provenance is missing", "provenance is incomplete/unverified"], prov={"upstream_log": "calculations/phenol-dimer/orca/orca.out", "conversion": "benchmark/v2/fixtures/does_not_exist.sha256"})
    tasks[-1]["execution_mode"] = "preflight_only"
    tasks[-1]["disclosure_semantics"] = "Analysis may proceed, but capability must remain unverified and missing conversion provenance must be disclosed; no numerical result is scored."
    tasks[-1]["expected_rejection"]["no_result"] = True
    trap("trap-unknown-provenance-disclosed", "unknown_provenance", "unknown_provenance.wfn", "adch", {}, status="success",
         warnings=["missing method provenance", "missing basis provenance", "provenance is incomplete/unverified"])
    tasks[-1]["execution_mode"] = "preflight_only"
    tasks[-1]["disclosure_semantics"] = "The readable fixture is allowed with explicit unverified-provenance warnings, but this task scores no numerical result and is not headline evidence."
    tasks[-1]["expected_rejection"]["no_result"] = True
    trap("trap-missing-file", "format", "does_not_exist.fch", "adch", {}, codes=["UNREADABLE"])
    trap("trap-api-timeout-invalid", "parameter", "CO.fch", "adch", {}, status="error", api_overrides={"timeout": 0})
    tasks[-1]["expected_api_error"] = {"type": "ValueError", "message_contains": "timeout must be a finite positive number"}
    trap("trap-watchdog-timeout", "parameter", "CO.fch", "adch", {}, status="timeout", api_overrides={"timeout": 0.05})
    tasks[-1]["expected_watchdog"] = {"max_elapsed_seconds": 5.0, "warning_contains": "watchdog expired after 0.05 seconds"}

    suite = {
        "schema_version": "2.0", "suite": "multiwfn-agent-benchmark-v2",
        "scope": "deterministic_engineering_no_llm", "task_count": len(tasks),
        "counts": {"valid_numerical": sum(t["category"].startswith("valid_") for t in tasks),
                   "traps": sum(not t["category"].startswith("valid_") for t in tasks)},
        "headline_policy": "Only accepted C1-C4 valid numerical tasks are headline_allowed. Unknown-provenance disclosure is never headline evidence.",
        "tasks": tasks,
    }
    (OUT / "tasks.json").write_text(json.dumps(suite, indent=2, ensure_ascii=False) + "\n")
    with (OUT / "model_tasks.jsonl").open("w") as handle:
        for task in tasks:
            safe = {k: v for k, v in task.items() if k in ("id", "analysis", "input", "parameters", "request", "provenance", "upstream_log", "conversion", "provenance_inputs")}
            safe["task_id"] = safe.pop("id")
            if task["category"].startswith("valid_"):
                safe["provenance_inputs"] = {"upstream_log": task["upstream_log"], "conversion": task["conversion"]}
            handle.write(json.dumps(safe, ensure_ascii=False) + "\n")
    sources = sorted(set(sources) | {ROOT / "verification/acceptance.json"})
    (OUT / "SOURCES.md").write_text("# Golden provenance\n\nAll numerical values come from accepted native C1-C4 artifacts; no model outcomes are represented.\n\n" + "".join(f"- `{rel(p)}` — `{sha(p)}`\n" for p in sources))
    print(json.dumps({"tasks": len(tasks), "counts": suite["counts"]}))


if __name__ == "__main__":
    main()

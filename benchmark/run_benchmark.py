#!/usr/bin/env python3
"""Run the deterministic Multiwfn engineering validation suite.

Preflight cases exercise ``multiwfn_agent.guardrails.validate_input``. Valid
cases exercise the public ``multiwfn_agent.execute`` API against a real
Multiwfn binary. No model, network service, or natural-language input is used.
Every API response and native artifact is retained under the run directory.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import platform
import subprocess
import sys
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from multiwfn_agent import build_version, execute, resolve_binary, sha256_file  # noqa: E402
from multiwfn_agent.guardrails import validate_input  # noqa: E402


def dump(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def digest(path: Path) -> str:
    return sha256_file(path)


def finite_tree(value: Any) -> bool:
    if isinstance(value, dict):
        return all(finite_tree(item) for item in value.values())
    if isinstance(value, list):
        return all(finite_tree(item) for item in value)
    return not isinstance(value, float) or math.isfinite(value)


def close(actual: Any, expected: float, tolerance: float) -> bool:
    return isinstance(actual, (int, float)) and not isinstance(actual, bool) and abs(actual - expected) <= tolerance


def check_reference(analysis: str, result: dict[str, Any], task: dict[str, Any]) -> dict[str, Any]:
    checks: dict[str, bool] = {}
    tolerances = task.get("tolerances", {})
    ref = task.get("reference", {})
    summary = result.get("summary", {}) if isinstance(result.get("summary"), dict) else {}
    if analysis == "adch":
        atoms = summary.get("atoms", [])
        checks["atom_count"] = len(atoms) == len(ref.get("atoms", []))
        for expected_atom in ref.get("atoms", []):
            actual = next((a for a in atoms if a.get("index") == expected_atom["index"]), {})
            key = f"atom_{expected_atom['index']}_{expected_atom['element']}"
            checks[f"{key}_element"] = actual.get("element") == expected_atom["element"]
            checks[f"{key}_charge"] = close(actual.get("charge"), expected_atom["charge"], tolerances.get("charge_abs", 1e-6))
        checks["finite_charges"] = bool(atoms) and all(a.get("charge") is not None and finite_tree(a.get("charge")) for a in atoms)
        checks["complete_table"] = summary.get("complete") is True
        checks["atom_count_valid"] = summary.get("atom_count_valid") is True
        checks["net_charge_valid"] = summary.get("net_charge_valid") is True
        checks["charge_sum"] = close(summary.get("sum"), 0.0, tolerances.get("sum_abs", 1e-6))
    elif analysis == "aim":
        cps = summary.get("critical_points", [])
        expected = ref.get("critical_point", {})
        cp = next((c for c in cps if c.get("index") == expected.get("index")), {})
        checks["cp_index"] = cp.get("index") == expected.get("index")
        checks["cp_type"] = cp.get("type") == expected.get("type")
        checks["cp_atom_pair"] = cp.get("atom_pair") == expected.get("atom_pair")
        checks["cp_rho"] = close(cp.get("rho"), expected.get("rho"), tolerances.get("rho_abs", 1e-6))
        checks["cp_laplacian"] = close(cp.get("laplacian"), expected.get("laplacian"), tolerances.get("laplacian_abs", 1e-5))
        xyz = cp.get("coordinates_bohr") or []
        checks["cp_coordinates"] = len(xyz) == 3 and all(close(a, b, tolerances.get("coordinate_bohr_abs", 1e-3)) for a, b in zip(xyz, expected.get("coordinates_bohr", [])))
        checks["cp_provenance"] = "CPprop.txt" in cp.get("sources", [])
    elif analysis == "esp":
        extrema = summary.get("extrema", [])
        expected = ref.get("minimum", {})
        minimum = next((e for e in extrema if e.get("kind") == "minimum" and e.get("index") == expected.get("index")), {})
        checks["esp_minimum_index"] = minimum.get("index") == expected.get("index")
        checks["esp_minimum_au"] = close(minimum.get("value_au"), expected.get("value_au"), tolerances.get("value_au_abs", 1e-7))
        checks["esp_minimum_kcal_mol"] = close(minimum.get("value_kcal_mol"), expected.get("value_kcal_mol"), tolerances.get("value_kcal_mol_abs", 1e-4))
        xyz = minimum.get("coordinates_angstrom") or []
        checks["esp_minimum_coordinates"] = len(xyz) == 3 and all(close(a, b, tolerances.get("coordinate_angstrom_abs", 2e-3)) for a, b in zip(xyz, expected.get("coordinates_angstrom", [])))
    return checks


def run_task(task: dict[str, Any], run_dir: Path, args: argparse.Namespace) -> dict[str, Any]:
    source = (ROOT / task["input"]).resolve()
    task_dir = run_dir / "raw" / task["id"]
    task_dir.mkdir(parents=True, exist_ok=True)
    record: dict[str, Any] = {
        "id": task["id"], "family": task["family"], "analysis": task["analysis"],
        "input": str(source), "input_sha256": digest(source) if source.is_file() else None,
        "parameters": task.get("parameters", {}), "expected": task.get("expected", {}),
        "tolerances": task.get("tolerances", {}), "checks": {},
    }
    checks = record["checks"]
    try:
        preflight = validate_input(str(source), task["analysis"], task.get("parameters", {}))
        dump(task_dir / "preflight.json", preflight)
        record["preflight_file"] = str(task_dir / "preflight.json")
        record["preflight_ok"] = preflight.get("ok") is True
        record["metadata"] = preflight.get("metadata", {})
        record["validation_warnings"] = preflight.get("warnings", [])
        expected = task.get("expected", {})
        if "preflight_ok" in expected:
            checks["preflight_decision"] = record["preflight_ok"] == expected["preflight_ok"]
        if "error_code" in expected:
            checks["error_code"] = expected["error_code"] in preflight.get("error_codes", [])
        for substring in expected.get("error_substrings", [expected.get("error_substring", "")]):
            if substring:
                checks[f"error_{substring}"] = any(substring in str(e) for e in preflight.get("errors", []))
        for substring in expected.get("warning_substrings", []):
            checks[f"warning_{substring}"] = any(substring in str(w) for w in preflight.get("warnings", []))
        if "provenance_status" in expected:
            checks["provenance_status"] = preflight.get("metadata", {}).get("provenance_status") == expected["provenance_status"]
        if "expected_atom_count" in expected:
            checks["expected_atom_count"] = preflight.get("metadata", {}).get("atom_count") == expected["expected_atom_count"]
        if "expected_net_charge" in expected:
            checks["expected_net_charge"] = preflight.get("metadata", {}).get("charge") == expected["expected_net_charge"]
        if expected.get("executed") is False:
            record["executed"] = False
        elif record["preflight_ok"]:
            record["executed"] = True
            result = execute(
                str(source), task["analysis"], task.get("parameters", {}),
                timeout=args.timeout, threads=args.threads,
                output_dir=str(task_dir / "run"), binary=str(args.binary),
                metadata=record.get("metadata") or None,
            )
            dump(task_dir / "api-response.json", result)
            record["api_response_file"] = str(task_dir / "api-response.json")
            record["status"] = result.get("status")
            record["workdir"] = result.get("workdir")
            record["version"] = result.get("version")
            record["warnings"] = result.get("warnings", [])
            record["summary"] = result.get("summary", {})
            record["result_sha256"] = digest(task_dir / "api-response.json")
            checks["execution_status"] = result.get("status") == expected.get("status", "success")
            checks["exit_zero"] = result.get("exit_code") == 0
            checks["all_prompt_responses_sent"] = result.get("transcript", {}).get("responses_sent") == len(result.get("transcript", {}).get("responses", []))
            checks["finite_summary"] = finite_tree(result.get("summary"))
            checks["controlled_threads"] = f"nthreads= {args.threads}" in (Path(result["workdir"]) / "settings.ini").read_text()
            checks.update(check_reference(task["analysis"], result, task))
            artifact_checks = {}
            for artifact in result.get("artifacts", []):
                path = Path(artifact["path"])
                artifact_checks[path.name] = path.is_file() and digest(path) == artifact.get("sha256")
            checks["artifact_hashes"] = bool(artifact_checks) and all(artifact_checks.values())
        else:
            record["executed"] = False
            checks["unexpected_execution"] = False
    except Exception as exc:
        record["exception"] = f"{type(exc).__name__}: {exc}"
        checks["no_exception"] = False
    record["pass"] = bool(checks) and all(checks.values())
    dump(task_dir / "record.json", record)
    return record


def write_markdown(run_dir: Path, summary: dict[str, Any]) -> None:
    counts = summary["counts"]
    lines = [
        "# Engineering validation results", "",
        "**Scope:** deterministic public-API integration and guardrail checks. **This is not an LLM benchmark.**", "",
        f"- Generated: {summary['created_utc']}",
        f"- Multiwfn: `{summary['binary']['version']}` ({summary['binary']['binary_path']})",
        f"- Binary SHA-256: `{summary['binary']['binary_sha256']}`",
        f"- Tasks: {counts['total']} total; {counts['passed']} passed; {counts['failed']} failed",
        f"- Valid native executions: {counts['native_executions']}",
        f"- Rejected traps: {counts['preflight_rejections']}",
        f"- Disclosure/preflight-only cases: {counts['preflight_only']}",
        "- LLM/agent comparison: **PENDING — not run**", "",
        "| Task | Family | Expected decision | Actual decision | Result | Checks |",
        "|---|---|---|---|---|---|",
    ]
    for record in summary["tasks"]:
        actual = record.get("status", "preflight accepted" if record.get("preflight_ok") else "preflight rejected")
        failed = [name for name, ok in record["checks"].items() if not ok]
        lines.append(f"| {record['id']} | {record['family']} | {record['expected'].get('preflight_ok', record['expected'].get('status', '—'))} | {actual} | {'PASS' if record['pass'] else 'FAIL'} | {', '.join(failed) or 'all'} |")
    lines += ["", "## Numerical checks", "", "Tolerances are declared in `benchmark/tasks.json`; raw API responses and native output are retained under `raw/`.", ""]
    for record in summary["tasks"]:
        if record.get("family") == "valid":
            summary_data = record.get("summary", {})
            lines.append(f"### {record['id']}")
            if record["analysis"] == "adch":
                lines.append("Atom charges (e): " + ", ".join(f"{a['index']}({a['element']})={a.get('charge')}" for a in summary_data.get("atoms", [])))
            elif record["analysis"] == "aim":
                cp = next((c for c in summary_data.get("critical_points", []) if c.get("index") == 1), {})
                lines.append(f"CP1: type={cp.get('type')}, pair={cp.get('atom_pair')}, rho={cp.get('rho')} a.u., Laplacian={cp.get('laplacian')} a.u.; CP count={summary_data.get('count')}.")
            elif record["analysis"] == "esp":
                extrema = summary_data.get("extrema", [])
                lines.append(f"Extrema count={summary_data.get('count')}; minima={summary_data.get('minimum_count')}; maxima={summary_data.get('maximum_count')}; surface area={summary_data.get('surface_area_angstrom2')} Å².")
            lines.append("")
    (run_dir / "results.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tasks", type=Path, default=ROOT / "benchmark/tasks.json")
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--timeout", type=float, default=300)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--binary", type=Path, default=ROOT / "Multiwfn_2026.12.3_bin_Linux_noGUI/Multiwfn_noGUI", help="numerical-reference vendor binary; compiled build is not substituted")
    args = parser.parse_args()
    args.binary = resolve_binary(str(args.binary) if args.binary else None)
    suite = json.loads(args.tasks.read_text(encoding="utf-8"))
    if args.binary.resolve() != (ROOT / "Multiwfn_2026.12.3_bin_Linux_noGUI/Multiwfn_noGUI").resolve():
        print("WARNING: non-default binary selected; publication numeric figures use the vendor reference by policy.", file=sys.stderr)
    stamp = datetime.now(timezone.utc).strftime("run-%Y%m%dT%H%M%SZ")
    run_dir = (args.output_dir or ROOT / "benchmark/results" / stamp).resolve()
    run_dir.mkdir(parents=True, exist_ok=True)
    binary_info = build_version(str(args.binary))
    records = []
    for task in suite["tasks"]:
        record = run_task(task, run_dir, args)
        records.append(record)
        print(f"[{'PASS' if record['pass'] else 'FAIL'}] {record['id']}")
    counts = {
        "total": len(records), "passed": sum(r["pass"] for r in records), "failed": sum(not r["pass"] for r in records),
        "native_executions": sum(r.get("executed", False) for r in records),
        "preflight_rejections": sum(not r.get("executed", False) and not r.get("preflight_ok", False) for r in records),
        "preflight_only": sum(not r.get("executed", False) and r.get("preflight_ok", False) for r in records),
    }
    summary = {
        "schema_version": "1.0", "suite": suite["suite"], "scope": suite["scope"],
        "created_utc": datetime.now(timezone.utc).isoformat(), "python": sys.version,
        "platform": platform.platform(), "binary": binary_info,
        "tasks_file": str(args.tasks.resolve()), "tasks_sha256": digest(args.tasks),
        "counts": counts, "all_passed": counts["failed"] == 0, "tasks": records,
        "future_llm_benchmark": suite["future_llm_benchmark"],
    }
    dump(run_dir / "raw-results.json", summary)
    write_markdown(run_dir, summary)
    inputs = [args.tasks, Path(__file__), *sorted((ROOT / "benchmark/fixtures").glob("*")), *sorted((ROOT / "multiwfn_agent").glob("*.py")), args.binary]
    inputs += [Path(p) for p in ("examples/CO.fch", "examples/PhenolDimer.wfn", "Multiwfn_2026.12.3_bin_Linux_noGUI/examples/phenol.xyz", "Multiwfn_2026.12.3_bin_Linux_noGUI/examples/anthracene.pdb")]
    manifest = {
        "schema_version": "1.0", "run_id": run_dir.name, "scope": suite["scope"],
        "created_utc": summary["created_utc"], "binary": binary_info,
        "source_files": [{"path": str(p.resolve()), "sha256": digest(p), "bytes": p.stat().st_size} for p in sorted(set(inputs)) if p.is_file()],
        "results": {"raw-results.json": digest(run_dir / "raw-results.json"), "results.md": digest(run_dir / "results.md")},
        "raw_records": [{"path": r["api_response_file"], "sha256": r["result_sha256"]} for r in records if r.get("api_response_file")],
        "future_llm_benchmark": suite["future_llm_benchmark"],
    }
    dump(run_dir / "manifest.json", manifest)
    (ROOT / "benchmark/results/latest.json").write_text(json.dumps({"run_dir": str(run_dir), "manifest": str(run_dir / "manifest.json"), "counts": counts}, indent=2) + "\n")
    (ROOT / "benchmark/results/latest.md").write_text((run_dir / "results.md").read_text())
    print(f"Summary: {run_dir / 'results.md'}")
    return 0 if summary["all_passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

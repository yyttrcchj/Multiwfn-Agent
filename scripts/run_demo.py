#!/usr/bin/env python3
"""Run the installed waveledger CLI on the bundled small examples.

This is an integration smoke test, not a physics validation or an LLM
benchmark.  A failed/skipped analysis is recorded, never converted to a pass.
No project Python modules are imported: the same entry point a user invokes is
exercised.  Results go under ./demo_runs by default.
"""
from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any


CASES = (
    {
        "name": "adch_co",
        "analysis": "adch",
        "input": "CO.fch",
        "params": {},
        "purpose": "ADCH native output and finite-charge checks",
    },
    {
        "name": "aim_phenol_dimer",
        "analysis": "aim",
        "input": "PhenolDimer.wfn",
        "params": {},
        "purpose": "AIM critical-point search and topology parsing",
    },
    {
        "name": "esp_co",
        "analysis": "esp",
        "input": "CO.fch",
        "params": {"surface_isovalue": 0.001},
        "purpose": "surface ESP extrema at rho=0.001 e/bohr^3",
    },
)


def _number_tree_is_finite(value: Any) -> bool:
    if isinstance(value, dict):
        return all(_number_tree_is_finite(v) for v in value.values())
    if isinstance(value, list):
        return all(_number_tree_is_finite(v) for v in value)
    if isinstance(value, float):
        return math.isfinite(value)
    return True


def _load_json(path: Path) -> dict[str, Any]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        return {"_read_error": str(exc)}
    return data if isinstance(data, dict) else {"_read_error": "JSON root is not an object"}


def _compact_result(result: dict[str, Any], case_name: str) -> dict[str, Any]:
    """Keep handles and checks in the summary, not thousand-line raw output."""
    summary = result.get("summary")
    compact_summary: Any
    if isinstance(summary, dict):
        compact_summary = {
            key: summary[key]
            for key in (
                "status", "warnings", "charge_sum", "sum", "total_charge",
                "bcp_count", "critical_point_count", "minima", "maxima",
                "surface_minima", "surface_maxima", "missing_fields",
            )
            if key in summary
        }
        checks_keys = {
            "adch_co": ("sum", "final_atom_count", "nonfinite_count", "sum_valid"),
            "aim_phenol_dimer": ("count", "type_counts"),
            "esp_co": ("count", "minimum_count", "maximum_count"),
        }[case_name]
        for key in checks_keys:
            if key in summary:
                compact_summary[key] = summary[key]
        # Parsers may add fields over time; retain counts for useful diagnostics.
        compact_summary["keys"] = sorted(summary)
    else:
        compact_summary = summary
    artifacts = result.get("artifacts", [])
    if isinstance(artifacts, list):
        compact_artifacts = [
            {key: item.get(key) for key in ("path", "sha256", "bytes", "kind")}
            for item in artifacts if isinstance(item, dict)
        ]
    else:
        compact_artifacts = artifacts
    return {
        "status": result.get("status"),
        "analysis": result.get("analysis"),
        "workdir": result.get("workdir"),
        "exit_code": result.get("exit_code"),
        "elapsed_seconds": result.get("elapsed_seconds"),
        "warnings": result.get("warnings", []),
        "summary": compact_summary,
        "artifacts": compact_artifacts,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("demo_runs"))
    parser.add_argument("--binary", type=Path, help="optional Multiwfn noGUI executable")
    parser.add_argument(
        "--cli",
        default=os.environ.get("WAVELEDGER_CLI", os.environ.get("MULTIWFN_AGENT_CLI", "waveledger")),
    )
    parser.add_argument("--python", default=sys.executable,
                        help="Python used for 'python -m multiwfn_agent' CLI mode")
    parser.add_argument("--timeout", type=int, default=300,
                        help="per-analysis execution timeout in seconds")
    parser.add_argument("--allow-unverified", action="store_true",
                        help="forward explicit provenance-policy override to every run")
    parser.add_argument("--keep-going", action="store_true",
                        help="deprecated: all analyses always run and failures are recorded")
    args = parser.parse_args(argv)

    root = Path(__file__).resolve().parents[1]
    examples = root / "examples"
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    run_dir = output_dir / datetime.now(timezone.utc).strftime("run-%Y%m%dT%H%M%SZ")
    run_dir.mkdir(parents=True, exist_ok=True)

    if args.cli == "-m":
        cli_command = [str(Path(args.python).resolve()), "-m", "multiwfn_agent"]
        cli_display = f"{args.python} -m multiwfn_agent"
    else:
        executable = shutil.which(args.cli)
        if executable is None and Path(args.cli).is_file():
            executable = str(Path(args.cli).resolve())
        cli_command = [executable or args.cli]
        cli_display = args.cli
    try:
        doctor = subprocess.run(
            cli_command + ["doctor"], text=True, capture_output=True, timeout=60,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        print(f"Cannot run CLI doctor: {exc}", file=sys.stderr)
        return 2
    (run_dir / "doctor.stdout.txt").write_text(doctor.stdout, encoding="utf-8")
    (run_dir / "doctor.stderr.txt").write_text(doctor.stderr, encoding="utf-8")
    print(f"CLI: {cli_display}; doctor exit={doctor.returncode}; logs: {run_dir}")

    records: list[dict[str, Any]] = []
    for case in CASES:
        input_path = examples / case["input"]
        case_dir = run_dir / case["name"]
        case_dir.mkdir(parents=True, exist_ok=True)
        record: dict[str, Any] = {
            **case,
            "input": str(input_path),
            "command": None,
            "cli_returncode": None,
            "result_file": None,
            "manifest_file": None,
            "status": "skipped",
            "checks": {},
            "error": None,
        }
        if not input_path.is_file():
            record["error"] = "bundled example is missing"
            records.append(record)
            print(f"[skipped] {case['name']}: {record['error']}")
            continue

        command = cli_command + [
            "run", str(input_path), "--analysis", case["analysis"],
            "--params", json.dumps(case["params"], separators=(",", ":")),
            "--timeout", str(args.timeout),
            "--output-dir", str(case_dir), "--json",
        ]
        if args.binary is not None:
            command += ["--binary", str(args.binary.resolve())]
        if args.allow_unverified:
            command.append("--allow-unverified")
        record["command"] = command
        record["cwd"] = str(root)
        record["environment_overrides"] = {
            "MULTIWFN_BINARY": str(args.binary.resolve()) if args.binary else None,
            "PYTHONPATH": os.environ.get("PYTHONPATH"),
        }
        record["cli_returncode"] = None
        try:
            completed = subprocess.run(
                command, text=True, capture_output=True, timeout=args.timeout + 90,
                cwd=root,
            )
            record["cli_returncode"] = completed.returncode
            (case_dir / "cli.stdout.txt").write_text(completed.stdout, encoding="utf-8")
            (case_dir / "cli.stderr.txt").write_text(completed.stderr, encoding="utf-8")
        except subprocess.TimeoutExpired as exc:
            (case_dir / "cli.stdout.txt").write_text(exc.stdout or "", encoding="utf-8")
            (case_dir / "cli.stderr.txt").write_text(exc.stderr or "", encoding="utf-8")
            record["status"] = "timeout"
            record["error"] = "CLI exceeded demo watchdog timeout"
            records.append(record)
            print(f"[timeout] {case['name']}")
            continue
        except OSError as exc:
            record["status"] = "skipped"
            record["error"] = f"cannot launch CLI: {exc}"
            records.append(record)
            print(f"[skipped] {case['name']}: {record['error']}")
            continue

        candidates = sorted(case_dir.glob("*/result.json")) or sorted(case_dir.glob("result.json"))
        result_path = candidates[0] if candidates else None
        record["result_file"] = str(result_path) if result_path else None
        result = _load_json(result_path) if result_path else {}
        if result_path:
            manifest_path = result_path.with_name("manifest.json")
            if manifest_path.is_file():
                record["manifest_file"] = str(manifest_path)
        record["result"] = _compact_result(result, case["name"])
        if result_path is None or "_read_error" in result:
            record["status"] = "error"
            record["error"] = result.get("_read_error", "CLI produced no result.json")
        else:
            status = result.get("status")
            record["status"] = status if status in {"success", "error", "timeout"} else "error"
            record["checks"] = {
                "cli_returncode_zero": completed.returncode == 0,
                "runner_status_success": status == "success",
                "finite_numbers": _number_tree_is_finite(result.get("summary")),
                "manifest_written": record["manifest_file"] is not None,
            }
            # Exit status is evidence, not a scientific correctness claim.
            record["checks"]["all_automated_checks"] = all(record["checks"].values())
            if status != "success":
                record["error"] = "analysis did not report success; inspect warnings/raw logs"
        records.append(record)
        print(f"[{record['status']}] {case['name']}; checks={record['checks']}")

    counts = Counter(record["status"] for record in records)
    all_pass = bool(records) and all(
        record["status"] == "success" and record["checks"].get("all_automated_checks")
        for record in records
    )
    summary = {
        "schema_version": "1.0",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "installed CLI integration smoke test; not quantitative validation or an LLM benchmark",
        "all_automated_checks_passed": all_pass,
        "counts": dict(sorted(counts.items())),
        "doctor_returncode": doctor.returncode,
        "cli": cli_display,
        "cases": records,
        "remaining_validation": [
            "compare parsed values with independently reviewed native Multiwfn output",
            "validate ADCH finite values after resolving native normalization failures",
            "exercise replay/verify and trap cases in tests and the benchmark suite",
        ],
    }
    summary_path = run_dir / "validation_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"Summary: {summary_path}")
    print(f"status counts: {dict(counts)}; all automated checks passed: {all_pass}")
    return 0 if all_pass and doctor.returncode == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())

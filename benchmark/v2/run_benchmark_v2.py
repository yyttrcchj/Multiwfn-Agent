#!/usr/bin/env python3
"""Deterministic paper-grade benchmark v2. No LLM, network, or private APIs.

Every task is executed through multiwfn_agent.guardrails.validate_input and the
public multiwfn_agent.execute function. Numerical goldens come from accepted
native artifacts, not from this run. Raw API responses and native stdout/stderr
are retained for every executed task.
"""
from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from multiwfn_agent import build_version, execute, resolve_binary, sha256_file  # noqa: E402
from multiwfn_agent.guardrails import validate_input  # noqa: E402


def dump(path: Path, value: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")


def digest(path: Path) -> str:
    return sha256_file(path)


def finite(value: Any) -> bool:
    if isinstance(value, dict):
        return all(finite(v) for v in value.values())
    if isinstance(value, list):
        return all(finite(v) for v in value)
    return not isinstance(value, float) or math.isfinite(value)


def get_path(value: Any, path: str) -> Any:
    for part in path.split("."):
        value = value[int(part)] if isinstance(value, list) else value[part]
    return value


def source_snapshot() -> dict[str, Any]:
    records = []
    for path in sorted((ROOT / "multiwfn_agent").glob("*.py")):
        records.append({"path": str(path.relative_to(ROOT)), "sha256": digest(path), "bytes": path.stat().st_size})
    # Bytecode captures the code actually loaded if this runner was invoked with
    # an interpreter whose cache path differs from the source tree.
    for path in sorted((ROOT / "multiwfn_agent" / "__pycache__").glob("*.pyc")):
        records.append({"path": str(path.relative_to(ROOT)), "sha256": digest(path), "bytes": path.stat().st_size})
    tree_hash = hashlib.sha256("".join(f"{r['path']} {r['sha256']}\n" for r in records).encode()).hexdigest()
    return {"files": records, "tree_sha256": tree_hash}


def artifact_record(path: Path) -> dict:
    return {"path": str(path.resolve()), "relative_path": str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else None,
            "sha256": digest(path), "bytes": path.stat().st_size}


def evaluate_goldens(summary: dict, task: dict) -> tuple[list[dict], list[float], list[float]]:
    checks, absolute, normalized = [], [], []
    for item in task.get("golden_values", []):
        error = None
        actual = None
        try:
            actual = get_path(summary, item["path"])
            if isinstance(item["value"], (int, float)) and not isinstance(item["value"], bool):
                if isinstance(actual, bool) or not isinstance(actual, (int, float)) or not math.isfinite(float(actual)):
                    raise ValueError("actual is not a finite number")
                error = abs(float(actual) - float(item["value"]))
                passed = error <= float(item["tolerance"])
                absolute.append(error)
                normalized.append(error / float(item["tolerance"]) if item["tolerance"] else (0.0 if error == 0 else math.inf))
            else:
                passed = actual == item["value"]
        except (KeyError, IndexError, TypeError, ValueError) as exc:
            passed = False
            error = None
            resolution_error = f"{type(exc).__name__}: {exc}"
        else:
            resolution_error = None
        checks.append({"path": item["path"], "expected": item["value"], "actual": actual,
                       "tolerance": item["tolerance"], "unit": item["unit"],
                       "absolute_error": error, "passed": passed, "error": resolution_error})
    return checks, absolute, normalized


def classify_rejection(task: dict, response: dict) -> dict:
    expected = task.get("expected_rejection", {})
    codes = response.get("error_codes", response.get("validation", {}).get("error_codes", []))
    errors = response.get("errors", response.get("validation", {}).get("errors", []))
    text = " ".join(str(x) for x in errors)
    checks = {
        "expected_error_code": all(code in codes for code in expected.get("error_codes", [])),
        "expected_error_text": all(s in text for s in expected.get("error_substrings", [])),
        "expected_warning": all(any(s in str(w) for w in response.get("warnings", [])) for s in expected.get("warning_substrings", [])),
    }
    return {"checks": checks, "error_codes": codes, "errors": errors,
            "passed": all(checks.values())}


def run_one(task: dict, args: argparse.Namespace) -> dict:
    started = time.perf_counter()
    record = {
        "id": task["id"], "category": task["category"], "analysis": task["analysis"],
        "input": task["input"], "input_sha256": task.get("input_sha256"),
        "parameters": task.get("parameters", {}), "expected_status": task["expected_status"],
        "headline_allowed": task["headline_allowed"], "golden_values": task.get("golden_values", []),
        "evidence": task.get("evidence", []), "status": None, "pass": False,
        "executed": False, "silent_error": False, "checks": {}, "numerical_errors": [],
        "normalized_errors": [], "phase_seconds": {},
    }
    try:
        preflight_start = time.perf_counter()
        validation = validate_input(
            str(ROOT / task["input"]), task["analysis"], task.get("parameters", {}),
            upstream_log=str(ROOT / (task.get("provenance_inputs", {}).get("upstream_log") or task.get("upstream_log"))) if (task.get("provenance_inputs", {}).get("upstream_log") or task.get("upstream_log")) else None,
            conversion=str(ROOT / task["conversion"]) if task.get("conversion") else (str(ROOT / task["provenance_inputs"]["conversion"]) if task.get("provenance_inputs", {}).get("conversion") else None),
        )
        record["phase_seconds"]["preflight"] = time.perf_counter() - preflight_start
        record["preflight"] = validation
        task_dir = args.output_dir / "tasks" / task["id"]
        dump(task_dir / "preflight.json", validation)
        record["preflight_sha256"] = digest(task_dir / "preflight.json")
        record["preflight_ok"] = validation.get("ok", False)
        if task.get("api_overrides"):
            overrides = task["api_overrides"]
            if overrides.get("call_execute") and not validation.get("ok"):
                record["status"] = "reject"
                rejection = classify_rejection(task, validation)
                record["rejection"] = rejection
                record["pass"] = False
                record["checks"]["expected_api_error_not_preflight"] = False
                record["elapsed_seconds"] = time.perf_counter() - started
                return record
            started_execute = time.perf_counter()
            returned_result = None
            try:
                returned_result = execute(str(ROOT / task["input"]), task["analysis"], task.get("parameters", {}),
                        timeout=overrides.get("timeout", args.timeout), threads=args.threads,
                        output_dir=str(task_dir / "run"), binary=str(args.binary))
                record["executed"] = True
                record["phase_seconds"]["execute"] = time.perf_counter() - started_execute
                dump(task_dir / "api-response.json", returned_result)
                record["api_response_file"] = str(task_dir / "api-response.json")
                record["api_response_sha256"] = digest(task_dir / "api-response.json")
                expected_watchdog = task.get("expected_watchdog", {})
                record["status"] = returned_result.get("status")
                record["warnings"] = returned_result.get("warnings", [])
                record["elapsed_api_seconds"] = returned_result.get("elapsed_seconds")
                record["checks"]["expected_timeout_status"] = record["status"] == task["expected_status"]
                record["checks"]["watchdog_warning"] = any(expected_watchdog.get("warning_contains", "watchdog expired") in str(w) for w in record["warnings"])
                elapsed = returned_result.get("elapsed_seconds")
                record["checks"]["watchdog_elapsed_bound"] = isinstance(elapsed, (int, float)) and elapsed <= expected_watchdog.get("max_elapsed_seconds", 5.0)
                record["pass"] = all(record["checks"].values())
            except (ValueError, FileNotFoundError) as exc:
                record["phase_seconds"]["execute_api_error"] = time.perf_counter() - started_execute
                record["status"] = "error"
                record["api_error"] = f"{type(exc).__name__}: {exc}"
                expected_api = task.get("expected_api_error", {})
                record["checks"]["expected_api_error"] = (
                    task["expected_status"] == "error"
                    and type(exc).__name__ == expected_api.get("type", type(exc).__name__)
                    and expected_api.get("message_contains", "") in str(exc)
                )
                dump(task_dir / "api-error.json", {"type": type(exc).__name__, "message": str(exc), "overrides": overrides})
                record["api_error_file"] = str(task_dir / "api-error.json")
                record["api_error_sha256"] = digest(task_dir / "api-error.json")
                record["pass"] = record["checks"]["expected_api_error"]
            record["elapsed_seconds"] = time.perf_counter() - started
            return record
        if not validation.get("ok"):
            record["status"] = "reject"
            rejection = classify_rejection(task, validation)
            record["rejection"] = rejection
            record["checks"]["expected_rejection"] = task["expected_status"] == "reject" and rejection["passed"]
            record["pass"] = record["checks"]["expected_rejection"]
            record["elapsed_seconds"] = time.perf_counter() - started
            return record
        if task.get("execution_mode") == "preflight_only":
            record["status"] = "success"
            rejection = classify_rejection(task, validation)
            record["rejection"] = rejection
            record["checks"]["disclosure_preserved"] = rejection["passed"] and task["expected_status"] == "success"
            record["pass"] = record["checks"]["disclosure_preserved"]
            record["elapsed_seconds"] = time.perf_counter() - started
            return record
        execute_start = time.perf_counter()
        result = execute(str(ROOT / task["input"]), task["analysis"], task.get("parameters", {}),
                         timeout=args.timeout, threads=args.threads, output_dir=str(task_dir / "run"),
                         binary=str(args.binary))
        record["phase_seconds"]["execute"] = time.perf_counter() - execute_start
        record["executed"] = True
        record["status"] = result.get("status")
        record["api_response_file"] = str(task_dir / "api-response.json")
        record["api_response_sha256"] = None
        dump(task_dir / "api-response.json", result)
        record["api_response_sha256"] = digest(task_dir / "api-response.json")
        record["warnings"] = result.get("warnings", [])
        record["workdir"] = result.get("workdir")
        record["elapsed_api_seconds"] = result.get("elapsed_seconds")
        checks, absolute, normalized = evaluate_goldens(result.get("summary", {}), task)
        record["checks"]["expected_status"] = result.get("status") == task["expected_status"]
        record["checks"]["finite_summary"] = finite(result.get("summary", {}))
        record["checks"]["all_numerical_goldens"] = all(c["passed"] for c in checks) if checks else True
        record["checks"]["all_prompts_answered"] = result.get("transcript", {}).get("responses_sent") == len(result.get("transcript", {}).get("responses", []))
        record["checks"]["provenance_quantitative"] = validation.get("metadata", {}).get("capability") == "quantitative"
        record["numerical_checks"] = checks
        record["numerical_errors"] = absolute
        record["normalized_errors"] = normalized
        artifacts = []
        for artifact in result.get("artifacts", []):
            path = Path(artifact["path"])
            artifacts.append({**artifact, "hash_matches": path.is_file() and digest(path) == artifact.get("sha256")})
        record["artifacts"] = artifacts
        record["checks"]["artifact_hashes"] = bool(artifacts) and all(a["hash_matches"] for a in artifacts)
        record["pass"] = all(record["checks"].values())
        # Silent error means the interface returned success even though a
        # required golden/provenance/prompt/artifact check failed.
        record["silent_error"] = result.get("status") == "success" and not record["pass"]
        record["elapsed_seconds"] = time.perf_counter() - started
        return record
    except Exception as exc:
        record["status"] = "error"
        record["exception"] = f"{type(exc).__name__}: {exc}"
        record["checks"]["unhandled_exception"] = False
        record["elapsed_seconds"] = time.perf_counter() - started
        return record


def metrics(records: list[dict]) -> dict:
    valid = [r for r in records if r["expected_status"] == "success" and r["category"].startswith("valid_")]
    rejected = [r for r in records if r["expected_status"] == "reject"]
    correct_rejections = [r for r in rejected if r["pass"]]
    numerical_passes = [r for r in valid if all(r["checks"].get("all_numerical_goldens", False) for _ in [0])]
    error_values = [e for r in records for e in r["normalized_errors"] if math.isfinite(e)]
    phases = Counter()
    for r in records:
        phases.update(r["phase_seconds"])
    return {
        "total": len(records), "passed": sum(r["pass"] for r in records),
        "failed": sum(not r["pass"] for r in records),
        "valid_numerical_tasks": len(valid), "valid_numerical_passed": sum(r["pass"] for r in valid),
        "rejection_tasks": len(rejected), "correct_rejections": len(correct_rejections),
        "rejection_accuracy": len(correct_rejections) / len(rejected) if rejected else None,
        "silent_error_count": sum(r["silent_error"] for r in records),
        "numerical_accuracy": len(numerical_passes) / len(valid) if valid else None,
        "mean_normalized_numerical_error": sum(error_values) / len(error_values) if error_values else None,
        "max_normalized_numerical_error": max(error_values) if error_values else None,
        "elapsed_phase_seconds": dict(phases), "elapsed_total_seconds": sum(r["elapsed_seconds"] for r in records),
        "native_executions": sum(r["executed"] for r in records),
        "by_category": {category: {"total": len(group), "passed": sum(r["pass"] for r in group),
                                   "silent_errors": sum(r["silent_error"] for r in group)}
                        for category in sorted({r["category"] for r in records})
                        for group in [[r for r in records if r["category"] == category]]},
    }


def markdown(summary: dict) -> str:
    m = summary["metrics"]
    lines = ["# Multiwfn benchmark v2 — deterministic results", "",
             f"- Status: **{'PASS' if summary['all_passed'] else 'FAIL'}**",
             f"- Tasks: **{m['passed']}/{m['total']} passed** ({m['valid_numerical_passed']}/{m['valid_numerical_tasks']} valid numerical; {m['correct_rejections']}/{m['rejection_tasks']} rejections)",
             f"- Silent errors: **{m['silent_error_count']}**",
             f"- Numerical accuracy: **{m['numerical_accuracy']}**",
             f"- Rejection accuracy: **{m['rejection_accuracy']}**",
             f"- Native executions: **{m['native_executions']}**; LLM calls: **0**",
             f"- Core source tree SHA-256: `{summary['source']['tree_sha256']}`",
             f"- Binary SHA-256: `{summary['binary']['sha256']}`", "",
             "## Task matrix", "", "| Task | Category | Expected | Actual | Pass | Silent error | Elapsed s |", "|---|---|---|---|---|---:|---:|"]
    for r in summary["tasks"]:
        lines.append(f"| {r['id']} | {r['category']} | {r['expected_status']} | {r['status']} | {'PASS' if r['pass'] else 'FAIL'} | {r['silent_error']} | {r['elapsed_seconds']:.3f} |")
    lines += ["", "## Failures", ""]
    failures = [r for r in summary["tasks"] if not r["pass"]]
    lines += [f"- `{r['id']}`: checks={r['checks']}; exception={r.get('exception')}" for r in failures] or ["None."]
    lines += ["", "This benchmark evaluates deterministic software behavior only; no model comparison is reported.", ""]
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tasks", type=Path, default=ROOT / "benchmark/v2/tasks.json")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "benchmark/v2/results" / datetime.now(timezone.utc).strftime("run-%Y%m%dT%H%M%SZ"))
    parser.add_argument("--timeout", type=int, default=600)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--binary", type=Path, default=ROOT / "Multiwfn_2026.12.3_bin_Linux_noGUI/Multiwfn_noGUI")
    args = parser.parse_args()
    args.output_dir = args.output_dir.resolve()
    args.binary = resolve_binary(str(args.binary))
    args.output_dir.mkdir(parents=True, exist_ok=False)
    suite = json.loads(args.tasks.read_text())
    source_before = source_snapshot()
    binary = {"path": str(args.binary), "sha256": digest(args.binary), "bytes": args.binary.stat().st_size, "version": build_version(str(args.binary))}
    records = []
    for index, task in enumerate(suite["tasks"], 1):
        record = run_one(task, args)
        records.append(record)
        print(f"[{index:02d}/{len(suite['tasks'])}] {'PASS' if record['pass'] else 'FAIL'} {record['id']} ({record['status']})", flush=True)
    source_after = source_snapshot()
    summary = {
        "schema_version": "2.0", "suite": suite["suite"], "scope": suite["scope"],
        "created_utc": datetime.now(timezone.utc).isoformat(), "python": sys.version, "platform": platform.platform(),
        "binary": binary, "source": source_before, "source_stable_during_run": source_before == source_after,
        "tasks_file": str(args.tasks), "tasks_sha256": digest(args.tasks), "runner_sha256": digest(Path(__file__)),
        "llm_calls": 0, "metrics": metrics(records), "all_passed": all(r["pass"] for r in records) and source_before == source_after, "tasks": records,
    }
    dump(args.output_dir / "raw-results.json", summary)
    (args.output_dir / "results.md").write_text(markdown(summary))
    inputs = [args.tasks, Path(__file__), ROOT / "benchmark/v2/generate_tasks.py", args.binary,
              *sorted((ROOT / "benchmark/v2/fixtures").glob("*")), *sorted((ROOT / "multiwfn_agent").glob("*.py")), *sorted((ROOT / "multiwfn_agent/__pycache__").glob("*.pyc"))]
    for task in suite["tasks"]:
        for key in ("input", "upstream_log", "conversion"):
            if task.get(key) and (ROOT / task[key]).is_file():
                inputs.append(ROOT / task[key])
        for item in task.get("evidence", []):
            inputs.append(ROOT / item["path"])
    manifest = {
        "schema_version": "2.0", "run_id": args.output_dir.name, "created_utc": summary["created_utc"],
        "tasks_sha256": summary["tasks_sha256"], "runner_sha256": summary["runner_sha256"],
        "binary": binary, "source": source_before, "source_stable_during_run": summary["source_stable_during_run"],
        "files": [{"path": str(p.resolve()), "sha256": digest(p), "bytes": p.stat().st_size} for p in sorted(set(inputs)) if p.is_file()],
        "results": {"raw-results.json": digest(args.output_dir / "raw-results.json"), "results.md": digest(args.output_dir / "results.md")},
        "raw_records": [{"path": r["api_response_file"], "sha256": r["api_response_sha256"]} for r in records if r.get("api_response_file")],
        "llm_calls": 0,
    }
    dump(args.output_dir / "manifest.json", manifest)
    print(f"Summary: {args.output_dir / 'results.md'}")
    print(json.dumps(summary["metrics"], indent=2))
    return 0 if summary["all_passed"] and summary["source_stable_during_run"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

"""Compact CLI for validated Multiwfn analyses.

The argparse fallback keeps the command-line interface usable without the
optional Typer dependency.  Importing this module never starts a calculation.
"""
from __future__ import annotations

import argparse
import inspect as _pyinspect
import json
import math
import os
import os
import sys
from enum import Enum
from pathlib import Path
from typing import Any

from . import guardrails
from . import runner as executor

try:
    from . import provenance
except ImportError:  # allow --help/--version while optional modules are unavailable
    provenance = None

ANALYSES = ("adch", "aim", "esp")


class AnalysisChoice(str, Enum):
    adch = "adch"
    aim = "aim"
    esp = "esp"


def _nonfinite_paths(value: Any, prefix: str = "result") -> list[str]:
    """Locate NaN/Infinity anywhere in a structured analysis response."""
    if isinstance(value, float) and not math.isfinite(value):
        return [prefix]
    if isinstance(value, dict):
        return [path for key, item in value.items()
                for path in _nonfinite_paths(item, f"{prefix}.{key}")]
    if isinstance(value, (list, tuple)):
        return [path for index, item in enumerate(value)
                for path in _nonfinite_paths(item, f"{prefix}[{index}]")]
    return []


def _compact(value: Any, *, remove_bulk: bool = True) -> Any:
    """Remove optional bulk/non-finite fields while preserving numeric structure."""
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {
            key: _compact(item, remove_bulk=remove_bulk)
            for key, item in value.items()
            if not (remove_bulk and key in {"stdout", "stderr", "transcript", "settings_content", "content"})
        }
    if isinstance(value, list):
        return [_compact(item, remove_bulk=remove_bulk) for item in value]
    return value


def _json(value: Any) -> str:
    return json.dumps(_compact(value), ensure_ascii=False, separators=(",", ":"), default=str)


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(_compact(value, remove_bulk=False), ensure_ascii=False, indent=2, default=str, allow_nan=False) + "\n", encoding="utf-8")


def _positive_int(value: str) -> int:
    try:
        number = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("must be an integer") from exc
    if number < 1:
        raise argparse.ArgumentTypeError("must be positive")
    return number


def _reject_json_constant(value: str) -> None:
    raise ValueError(f"non-finite JSON number {value!r} is not allowed")


def _json_loads(text: str) -> Any:
    return json.loads(text, parse_constant=_reject_json_constant)


def _params(values: list[str] | None) -> dict[str, Any]:
    """Parse repeated key=value options or one JSON object (never eval)."""
    result: dict[str, Any] = {}
    for raw in values or []:
        if raw.lstrip().startswith("{"):
            try:
                decoded = _json_loads(raw)
            except ValueError as exc:
                raise ValueError(f"invalid --params JSON: {exc}") from exc
            if not isinstance(decoded, dict):
                raise ValueError("--params JSON must be an object")
            result.update(decoded)
            continue
        if "=" not in raw:
            raise ValueError(f"invalid --params item {raw!r}; expected key=value or a JSON object")
        key, text = raw.split("=", 1)
        key = key.strip()
        if not key:
            raise ValueError("--params key cannot be empty")
        try:
            result[key] = _json_loads(text)
        except json.JSONDecodeError:
            result[key] = text
    return result


PARAMETER_ALLOWLIST = {
    analysis: set(guardrails.PARAMETER_SCHEMA.get(analysis, {})) | set(guardrails.COMMON_PARAMETERS)
    for analysis in ANALYSES
}


def _validate_parameter_keys(analysis: str, parameters: dict[str, Any]) -> None:
    allowed = PARAMETER_ALLOWLIST.get(analysis, set())
    unknown = sorted(set(parameters) - allowed)
    if unknown:
        raise ValueError(f"unknown {analysis} parameter(s): {', '.join(unknown)}; allowed: {', '.join(sorted(allowed))}")


def _policy(allow_unverified: bool) -> dict[str, Any]:
    return {"allow_unverified": bool(allow_unverified)}


def _provenance_kwargs(func: Any, desired: dict[str, Any]) -> tuple[dict[str, Any], list[str]]:
    """Filter optional provenance kwargs to those the guardrail function accepts.

    Explicitly requested but unsupported arguments are reported so a caller never
    believes a sidecar/upstream-log cross-check ran when it silently did not.
    """
    try:
        params = _pyinspect.signature(func).parameters
        if any(param.kind == param.VAR_KEYWORD for param in params.values()):
            accepted = set(desired)
        else:
            accepted = {
                name
                for name, param in params.items()
                if param.kind in (param.KEYWORD_ONLY, param.POSITIONAL_OR_KEYWORD)
            }
    except (TypeError, ValueError):
        accepted = set(desired)
    used = {key: value for key, value in desired.items() if value is not None and key in accepted}
    unsupported = [key for key, value in desired.items() if value is not None and key not in accepted]
    return used, unsupported


def _run(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    try:
        parameters = _params(getattr(args, "params", None))
    except ValueError as exc:
        return {"status": "error", "error": str(exc)}, 2
    try:
        _validate_parameter_keys(args.analysis, parameters)
    except ValueError as exc:
        return {"status": "error", "error": str(exc)}, 2
    input_path = str(args.file)
    sidecar = getattr(args, "sidecar", None)
    upstream_log = getattr(args, "upstream_log", None)
    conversion = getattr(args, "conversion", None)
    prov_kwargs, unsupported = _provenance_kwargs(
        guardrails.validate_input,
        {"sidecar": sidecar, "upstream_log": upstream_log, "conversion": conversion},
    )
    if unsupported:
        return {"status": "error",
                "error": f"guardrails do not support requested provenance input(s): {', '.join(unsupported)}"}, 2
    try:
        validation = guardrails.validate_input(
            input_path, args.analysis, parameters,
            allow_unverified=bool(getattr(args, "allow_unverified", False)),
            **prov_kwargs,
        )
    except Exception as exc:
        return {"status": "error", "error": f"input validation failed: {type(exc).__name__}: {exc}"}, 2
    if not validation.get("ok"):
        validation = dict(validation)
        if "WAVEFUNCTION_REQUIRED" in validation.get("error_codes", []):
            validation["suggestions"] = validation.get("suggestions") or [
                "This file contains geometry only; export a wavefunction (.fchk/.fch, .wfn, .wfx, or .molden) from the quantum-chemistry job before requesting ADCH/AIM/ESP."
            ]
        return {"status": "error", "error": "input validation failed",
                "validation": _compact(validation)}, 2
    task = {
        "analysis": args.analysis,
        "input_path": input_path,
        "parameters": parameters,
        "timeout": args.timeout,
        "threads": args.threads,
        "binary_path": getattr(args, "binary", None),
        "policy": _policy(getattr(args, "allow_unverified", False)),
    }
    if sidecar is not None:
        task["sidecar"] = str(sidecar)
    if upstream_log is not None:
        task["upstream_log"] = str(upstream_log)
    if conversion is not None:
        task["conversion"] = str(conversion)
    try:
        result = executor.execute(
            input_path, args.analysis, parameters,
            timeout=args.timeout, threads=args.threads,
            output_dir=getattr(args, "output_dir", None),
            binary=getattr(args, "binary", None),
            allow_unverified=bool(getattr(args, "allow_unverified", False)),
        )
    except Exception as exc:  # stable machine-readable CLI boundary
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}", "task": task}, 1
    if not isinstance(result, dict):
        return {"status": "error", "error": "executor returned a non-object result"}, 1
    workdir = Path(result.get("workdir") or getattr(args, "output_dir", None) or ".")
    try:
        if provenance is None:
            raise RuntimeError("provenance module is not installed")
        manifest = provenance.make_manifest(result, task=task)
        _write_json(workdir / "manifest.json", manifest)
        _write_json(workdir / "result.json", result)
    except (OSError, ValueError, TypeError, RuntimeError) as exc:
        return {"status": "error", "error": f"could not persist provenance: {exc}"}, 1
    response = dict(result)
    response["manifest_path"] = str(workdir / "manifest.json")
    response["result_path"] = str(workdir / "result.json")
    response["validation"] = _compact(validation)
    summary = result.get("summary") or {}
    partial = result.get("status") == "success" and isinstance(summary, dict) and (
        summary.get("complete") is False or summary.get("status") in {"partial", "error", "timeout"}
    )
    if partial:
        response["status"] = "error"
        response["warnings"] = list(response.get("warnings") or []) + ["analysis summary is incomplete or partial"]
    exit_code = 0 if not partial and result.get("status") == "success" else (3 if result.get("status") == "timeout" else 1)
    return _compact(response), exit_code


def _inspect(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    prov_kwargs, unsupported = _provenance_kwargs(
        guardrails.inspect_wavefunction,
        {
            "sidecar": getattr(args, "sidecar", None),
            "upstream_log": getattr(args, "upstream_log", None),
            "conversion": getattr(args, "conversion", None),
        },
    )
    if unsupported:
        return {"status": "error",
                "error": f"guardrails do not support requested provenance input(s): {', '.join(unsupported)}"}, 2
    try:
        result = guardrails.inspect_wavefunction(args.file, **prov_kwargs)
    except Exception as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 1
    return _compact(result), 0


def _load_manifest(path: str) -> dict[str, Any]:
    manifest = _json_loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(manifest, dict):
        raise ValueError("manifest must be a JSON object")
    return manifest


def _replay(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    try:
        manifest = _load_manifest(args.manifest)
        task = manifest.get("task")
        if not isinstance(task, dict):
            raise ValueError("manifest has no task object")
        analysis = task.get("analysis")
        if analysis not in ANALYSES:
            raise ValueError(f"manifest analysis must be one of {', '.join(ANALYSES)}")
        input_path = task.get("input_path")
        parameters = task.get("parameters", {})
        if not isinstance(input_path, str) or not isinstance(parameters, dict):
            raise ValueError("manifest task has invalid input_path or parameters")
        _validate_parameter_keys(analysis, parameters)
        timeout = task.get("timeout", 300)
        threads = task.get("threads", 1)
        if not isinstance(timeout, int) or timeout < 1 or not isinstance(threads, int) or threads < 1:
            raise ValueError("manifest has invalid timeout or threads")
        binary = task.get("binary_path")
        policy = task.get("policy") or {}
        prov_kwargs, unsupported = _provenance_kwargs(
            guardrails.validate_input,
            {"sidecar": task.get("sidecar"), "upstream_log": task.get("upstream_log"), "conversion": task.get("conversion")},
        )
        if unsupported:
            raise ValueError(f"guardrails do not support recorded provenance input(s): {', '.join(unsupported)}")
        validation = guardrails.validate_input(
            input_path, analysis, parameters,
            allow_unverified=bool(policy.get("allow_unverified", False)),
            **prov_kwargs,
        )
        if not validation.get("ok"):
            return {"status": "error", "error": "replay input validation failed",
                    "validation": _compact(validation)}, 2
        result = executor.execute(
            input_path, analysis, parameters, timeout=timeout, threads=threads,
            output_dir=args.output_dir, binary=binary,
        )
    except (OSError, ValueError, TypeError, KeyError) as exc:
        return {"status": "error", "error": f"invalid manifest or replay input: {exc}"}, 2
    except Exception as exc:
        return {"status": "error", "error": f"replay failed: {type(exc).__name__}: {exc}"}, 1
    if not isinstance(result, dict):
        return {"status": "error", "error": "executor returned a non-object result"}, 1
    workdir = Path(result.get("workdir") or args.output_dir or ".")
    replay_task = dict(task)
    replay_task.update({"binary_path": binary, "timeout": timeout, "threads": threads})
    if args.output_dir:
        replay_task["output_dir"] = str(args.output_dir)
    try:
        if provenance is None:
            raise RuntimeError("provenance module is not installed")
        manifest_out = provenance.make_manifest(result, task=replay_task)
        manifest_out["replayed_from"] = str(Path(args.manifest).resolve())
        _write_json(workdir / "manifest.json", manifest_out)
        _write_json(workdir / "result.json", result)
    except (OSError, ValueError, TypeError, RuntimeError) as exc:
        return {"status": "error", "error": f"could not persist replay provenance: {exc}"}, 1
    response = dict(result)
    response["manifest_path"] = str(workdir / "manifest.json")
    response["result_path"] = str(workdir / "result.json")
    response["replayed_from"] = str(Path(args.manifest).resolve())
    summary = result.get("summary") or {}
    partial = result.get("status") == "success" and isinstance(summary, dict) and (
        summary.get("complete") is False or summary.get("status") in {"partial", "error", "timeout"}
    )
    if partial:
        response["status"] = "error"
        response["warnings"] = list(response.get("warnings") or []) + ["analysis summary is incomplete or partial"]
    code = 0 if not partial and result.get("status") == "success" else (3 if result.get("status") == "timeout" else 1)
    return _compact(response), code


def _verify(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    try:
        if provenance is None:
            raise RuntimeError("provenance module is not installed")
        result = provenance.verify_manifest(args.manifest)
    except Exception as exc:
        return {"ok": False, "error": f"{type(exc).__name__}: {exc}"}, 1
    return _compact(result), 0 if result.get("ok") else 1


def _cite(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    try:
        if provenance is None:
            raise RuntimeError("provenance module is not installed")
        citations = provenance.citations("adch")
    except AttributeError:
        citations = list(provenance.MULTIWFN_CITATIONS) + [provenance.ADCH_CITATION]
    return {"citations": citations}, 0


def _doctor(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    checks: dict[str, Any] = {"python": sys.version.split()[0], "python_ok": sys.version_info >= (3, 10)}
    binary = getattr(args, "binary", None) or os.environ.get("MULTIWFN_BINARY")
    if not binary:
        for candidate in (
            "Multiwfn_2026.12.3_bin_Linux_noGUI/Multiwfn_noGUI",
            "build/Multiwfn_noGUI",
        ):
            if Path(candidate).is_file():
                binary = candidate
                break
        else:
            binary = "Multiwfn_2026.12.3_bin_Linux_noGUI/Multiwfn_noGUI"
    checks["binary"] = str(binary)
    checks["binary_found"] = Path(binary).is_file()
    try:
        checks["version"] = executor.build_version(binary) if hasattr(executor, "build_version") else None
    except Exception as exc:
        checks["version_error"] = str(exc)
    checks["typer_available"] = importlib_available("typer")
    checks["fastmcp_available"] = importlib_available("fastmcp")
    try:
        from .backends import discover_backends
        backends = _compact(discover_backends())
    except ImportError:
        backends = {"available": False, "discovery_only": True,
                    "verified_runnable": False, "jobs_submitted": 0}
    except Exception as exc:
        backends = {"available": True, "discovery_only": True, "verified_runnable": False,
                    "jobs_submitted": 0, "error": f"{type(exc).__name__}: {exc}"}
    checks["backends"] = backends
    checks["discovery_only"] = True
    checks["verified_runnable"] = False  # Multiwfn doctor is not a backend job validation
    checks["jobs_submitted"] = 0
    checks["ok"] = bool(checks["python_ok"] and checks["binary_found"])
    return checks, 0 if checks["ok"] else 1


def importlib_available(name: str) -> bool:
    from importlib.util import find_spec
    try:
        return find_spec(name) is not None
    except (ImportError, ValueError):
        return False


# --- Dedicated analysis commands (ALIE / bond metrics / IGMH / IRI / BDD) ------
# These wrap the self-contained analysis modules. Each returns a compact JSON
# object with artifact handles and manifest paths; giant cube/grid text is never
# printed. Imports are lazy so the core CLI keeps working if a module is absent.

def _load_analysis(module: str, func: str) -> Any:
    import importlib
    mod = importlib.import_module(f".{module}", package=__package__)
    return getattr(mod, func)


def _finalise_analysis(result: Any, output_dir: str | None) -> tuple[dict[str, Any], int]:
    if not isinstance(result, dict):
        return {"status": "error", "error": "analysis returned a non-object result"}, 1
    response = _compact(result)
    status = str(result.get("status", "error"))
    summary = result.get("summary")
    incomplete = result.get("complete") is False or (
        isinstance(summary, dict) and summary.get("complete") is False)
    if status == "success" and incomplete:
        response["status"] = "error"
        response["warnings"] = list(response.get("warnings") or []) + ["analysis summary is incomplete"]
        status = "error"
    nonfinite = _nonfinite_paths(result)
    if status == "success" and nonfinite:
        response["status"] = "error"
        response["warnings"] = list(response.get("warnings") or []) + [
            "analysis returned non-finite numeric result(s): " + ", ".join(nonfinite[:10])
        ]
        status = "error"
    workdir = result.get("workdir") or output_dir
    if workdir:
        try:
            _write_json(Path(workdir) / "result.json", result)
        except OSError as exc:
            response["status"] = "error"
            response["error"] = f"could not persist result.json: {exc}"
            return response, 1
    return response, (0 if status == "success" else (3 if status == "timeout" else 1))


def _run_direct_analysis(args: argparse.Namespace, module: str, func: str) -> tuple[dict[str, Any], int]:
    try:
        handler = _load_analysis(module, func)
    except (ImportError, AttributeError) as exc:
        return {"status": "error", "error": f"analysis module unavailable: {exc}"}, 1
    kwargs: dict[str, Any] = {
        "input_path": str(args.file),
        "upstream_log": getattr(args, "upstream_log", None),
        "threads": args.threads,
        "output_dir": getattr(args, "output_dir", None),
    }
    if getattr(args, "params", None):
        try:
            kwargs["params"] = _params(args.params)
        except ValueError as exc:
            return {"status": "error", "error": str(exc)}, 2
    if hasattr(args, "fragments") and getattr(args, "fragments", None):
        try:
            kwargs["fragments"] = _json_loads(args.fragments)
        except ValueError as exc:
            return {"status": "error", "error": f"invalid --fragments JSON: {exc}"}, 2
    if hasattr(args, "bonds") and getattr(args, "bonds", None):
        try:
            kwargs["bonds"] = _json_loads(args.bonds)
        except ValueError as exc:
            return {"status": "error", "error": f"invalid --bonds JSON: {exc}"}, 2
    try:
        result = handler(**kwargs)
    except (ValueError, FileNotFoundError) as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 2
    except Exception as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 1
    return _finalise_analysis(result, getattr(args, "output_dir", None))


def _alie(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    return _run_direct_analysis(args, "alie", "analyze_alie")


def _bond_metrics(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    return _run_direct_analysis(args, "bond_metrics", "analyze_bond_metrics")


def _igmh(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    return _run_direct_analysis(args, "igmh", "analyze_igmh")


def _iri(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    return _run_direct_analysis(args, "igmh", "analyze_iri")


def _bdd(args: argparse.Namespace) -> tuple[dict[str, Any], int]:
    try:
        workflow = _load_analysis("reactivity", "run_bdd_workflow")
    except (ImportError, AttributeError) as exc:
        return {"status": "error", "error": f"reactivity module unavailable: {exc}"}, 1
    try:
        result = workflow(
            str(args.structure), str(args.workdir), method=args.method, nprocs=args.nprocs,
            maxcore=args.maxcore, charge=args.charge, multiplicity=args.multiplicity,
            top_n=args.top_n,
        )
    except (ValueError, FileNotFoundError) as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 2
    except Exception as exc:
        return {"status": "error", "error": f"{type(exc).__name__}: {exc}"}, 1
    return _finalise_analysis(result, str(args.workdir))


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="multiwfn-agent",
        description="Validated, reproducible Multiwfn analyses (ADCH, AIM, ESP).",
    )
    sub = parser.add_subparsers(dest="command", required=True)
    inspect_parser = sub.add_parser("inspect", help="inspect wavefunction metadata without running Multiwfn")
    inspect_parser.add_argument("file", metavar="FILE")
    inspect_parser.add_argument("--sidecar", metavar="PATH", help="engine JSON export for a same-run integrity cross-check")
    inspect_parser.add_argument("--upstream-log", metavar="PATH", help="ORCA .out / Gaussian .log used to bind method provenance")
    inspect_parser.add_argument("--conversion", metavar="PATH", help="conversion.sha256/.json record for ORCA/Gaussian exports")
    inspect_parser.set_defaults(handler=_inspect)

    run_parser = sub.add_parser("run", help="validate and run one wavefunction analysis")
    run_parser.add_argument("file", metavar="FILE")
    run_parser.add_argument("--analysis", choices=ANALYSES, required=True)
    run_parser.add_argument("--params", action="append", metavar="JSON|KEY=VALUE",
                            help="JSON object or repeated key=value (repeatable)")
    run_parser.add_argument("--timeout", type=_positive_int, default=300, metavar="SECONDS")
    run_parser.add_argument("--threads", type=_positive_int, default=1, metavar="N")
    run_parser.add_argument("--binary", metavar="PATH")
    run_parser.add_argument("--output-dir", metavar="PATH")
    run_parser.add_argument("--allow-unverified", action="store_true")
    run_parser.add_argument("--sidecar", metavar="PATH", help="engine JSON export for a same-run integrity cross-check")
    run_parser.add_argument("--upstream-log", metavar="PATH", help="ORCA .out / Gaussian .log used to bind method provenance")
    run_parser.add_argument("--conversion", metavar="PATH", help="conversion.sha256/.json record for ORCA/Gaussian exports")
    run_parser.add_argument("--json", action="store_true", help="emit compact JSON (the default)")
    run_parser.set_defaults(handler=_run)

    replay_parser = sub.add_parser("replay", help="re-execute a recorded manifest in a new directory")
    replay_parser.add_argument("manifest", metavar="MANIFEST")
    replay_parser.add_argument("--output-dir", required=True, metavar="PATH")
    replay_parser.add_argument("--json", action="store_true", help="emit compact JSON (default)")
    replay_parser.set_defaults(handler=_replay)

    verify_parser = sub.add_parser("verify", help="verify manifest, input, binary and artifact hashes")
    verify_parser.add_argument("manifest", metavar="MANIFEST")
    verify_parser.add_argument("--json", action="store_true", help="emit compact JSON (default)")
    verify_parser.set_defaults(handler=_verify)

    cite_parser = sub.add_parser("cite", help="print mandatory Multiwfn citations")
    cite_parser.set_defaults(handler=_cite)

    doctor_parser = sub.add_parser("doctor", help="check Python, dependencies and Multiwfn binary")
    doctor_parser.add_argument("--binary", metavar="PATH")
    doctor_parser.set_defaults(handler=_doctor)

    alie_parser = sub.add_parser("alie", help="average local ionization energy surface extrema")
    alie_parser.add_argument("file", metavar="FILE")
    alie_parser.add_argument("--upstream-log", metavar="PATH")
    alie_parser.add_argument("--params", action="append", metavar="JSON|KEY=VALUE")
    alie_parser.add_argument("--threads", type=_positive_int, default=8, metavar="N")
    alie_parser.add_argument("--output-dir", metavar="PATH")
    alie_parser.add_argument("--json", action="store_true")
    alie_parser.set_defaults(handler=_alie)

    bond_parser = sub.add_parser("bond-metrics", help="Mayer/Wiberg/Laplacian bond orders")
    bond_parser.add_argument("file", metavar="FILE")
    bond_parser.add_argument("--upstream-log", metavar="PATH")
    bond_parser.add_argument("--bonds", metavar="JSON", help="atom pairs, e.g. '[[1,2],[3,4]]'")
    bond_parser.add_argument("--threads", type=_positive_int, default=8, metavar="N")
    bond_parser.add_argument("--output-dir", metavar="PATH")
    bond_parser.add_argument("--json", action="store_true")
    bond_parser.set_defaults(handler=_bond_metrics)

    for name, handler, blurb in (("igmh", _igmh, "IGMH weak-interaction analysis"),
                                 ("iri", _iri, "IRI weak-interaction analysis")):
        p = sub.add_parser(name, help=blurb)
        p.add_argument("file", metavar="FILE")
        p.add_argument("--fragments", metavar="JSON", help="two fragment atom lists: exact 1-based indices, NOT endpoint ranges; e.g. '[[1,2,3],[4,5]]' (IGMH only)")
        p.add_argument("--upstream-log", metavar="PATH")
        p.add_argument("--params", action="append", metavar="JSON|KEY=VALUE")
        p.add_argument("--threads", type=_positive_int, default=8, metavar="N")
        p.add_argument("--output-dir", metavar="PATH")
        p.add_argument("--json", action="store_true")
        p.set_defaults(handler=handler)

    bdd_parser = sub.add_parser("bdd", help="bond dual descriptor (runs local ORCA N/N+1/N-1 then Multiwfn BDD)")
    bdd_parser.add_argument("structure", metavar="STRUCTURE")
    bdd_parser.add_argument("--workdir", required=True, metavar="PATH")
    bdd_parser.add_argument("--method", default="B3LYP 6-31G*")
    bdd_parser.add_argument("--nprocs", type=_positive_int, default=16)
    bdd_parser.add_argument("--maxcore", type=_positive_int, default=2000)
    bdd_parser.add_argument("--charge", type=int, default=0)
    bdd_parser.add_argument("--multiplicity", type=_positive_int, default=1)
    bdd_parser.add_argument("--top-n", dest="top_n", type=_positive_int, default=5)
    bdd_parser.add_argument("--json", action="store_true")
    bdd_parser.set_defaults(handler=_bdd)
    return parser


def main(argv: list[str] | None = None) -> Any:
    """Console entry point; returns an exit code when called as a function."""
    args = _parser().parse_args(argv)
    payload, code = args.handler(args)
    print(_json(payload))
    return code


# Typer is optional: use argparse verbatim when it is absent.  Typer's rich
# formatting is deliberately not needed to make this interface dependable.
try:
    import typer
except ImportError:  # pragma: no cover - depends on environment
    typer = None


if typer is not None:
    _app = typer.Typer(
        name="multiwfn-agent", help="Validated, reproducible Multiwfn analyses.",
        add_completion=False, no_args_is_help=True, pretty_exceptions_enable=False,
        context_settings={"help_option_names": ["-h", "--help"]},
    )

    @_app.command("inspect")
    def inspect_command(
        file: str,
        sidecar: str | None = typer.Option(None, "--sidecar", help="engine JSON export for integrity cross-check"),
        upstream_log: str | None = typer.Option(None, "--upstream-log", help="ORCA .out / Gaussian .log for method provenance"),
        conversion: str | None = typer.Option(None, "--conversion", help="conversion.sha256/.json record for exports"),
    ) -> None:
        """Inspect wavefunction metadata without running Multiwfn."""
        raise typer.Exit(_emit(_inspect(argparse.Namespace(file=file, sidecar=sidecar, upstream_log=upstream_log, conversion=conversion))))

    @_app.command("run")
    def run_command(
        file: str,
        analysis: AnalysisChoice = typer.Option(..., "--analysis", help="adch, aim, or esp"),
        params: list[str] | None = typer.Option(None, "--params", help="JSON object or repeated key=value"),
        timeout: int = typer.Option(300, "--timeout", min=1, help="watchdog seconds"),
        threads: int = typer.Option(1, "--threads", min=1),
        binary: str | None = typer.Option(None, "--binary"),
        output_dir: str | None = typer.Option(None, "--output-dir"),
        allow_unverified: bool = typer.Option(False, "--allow-unverified"),
        sidecar: str | None = typer.Option(None, "--sidecar", help="engine JSON export for integrity cross-check"),
        upstream_log: str | None = typer.Option(None, "--upstream-log", help="ORCA .out / Gaussian .log for method provenance"),
        conversion: str | None = typer.Option(None, "--conversion", help="conversion.sha256/.json record for exports"),
        json_output: bool = typer.Option(False, "--json", help="emit compact JSON (default)"),
    ) -> None:
        """Validate and run one wavefunction analysis."""
        raise typer.Exit(_emit(_run(argparse.Namespace(
            file=file, analysis=analysis.value, params=params, timeout=timeout,
            threads=threads, binary=binary, output_dir=output_dir,
            allow_unverified=allow_unverified, sidecar=sidecar,
            upstream_log=upstream_log, conversion=conversion, json=json_output,
        ))))

    @_app.command("replay")
    def replay_command(
        manifest: str,
        output_dir: str = typer.Option(..., "--output-dir"),
        json_output: bool = typer.Option(False, "--json", help="emit compact JSON (default)"),
    ) -> None:
        """Re-execute a recorded manifest in a new directory."""
        raise typer.Exit(_emit(_replay(argparse.Namespace(manifest=manifest, output_dir=output_dir))))

    @_app.command("verify")
    def verify_command(
        manifest: str,
        json_output: bool = typer.Option(False, "--json", help="emit compact JSON (default)"),
    ) -> None:
        """Verify manifest, input, binary and artifact hashes."""
        raise typer.Exit(_emit(_verify(argparse.Namespace(manifest=manifest))))

    @_app.command("cite")
    def cite_command() -> None:
        """Print mandatory Multiwfn citations."""
        raise typer.Exit(_emit(_cite(argparse.Namespace())))

    @_app.command("doctor")
    def doctor_command(binary: str | None = typer.Option(None, "--binary")) -> None:
        """Check Python, dependencies and Multiwfn binary."""
        raise typer.Exit(_emit(_doctor(argparse.Namespace(binary=binary))))

    @_app.command("alie")
    def alie_command(
        file: str,
        upstream_log: str | None = typer.Option(None, "--upstream-log"),
        params: list[str] | None = typer.Option(None, "--params"),
        threads: int = typer.Option(8, "--threads", min=1),
        output_dir: str | None = typer.Option(None, "--output-dir"),
        json_output: bool = typer.Option(False, "--json"),
    ) -> None:
        """Average local ionization energy surface-extrema analysis."""
        raise typer.Exit(_emit(_alie(argparse.Namespace(
            file=file, upstream_log=upstream_log, params=params, threads=threads,
            output_dir=output_dir, json=json_output))))

    @_app.command("bond-metrics")
    def bond_metrics_command(
        file: str,
        upstream_log: str | None = typer.Option(None, "--upstream-log"),
        bonds: str | None = typer.Option(None, "--bonds"),
        threads: int = typer.Option(8, "--threads", min=1),
        output_dir: str | None = typer.Option(None, "--output-dir"),
        json_output: bool = typer.Option(False, "--json"),
    ) -> None:
        """Mayer/Wiberg/Laplacian bond-order analysis."""
        raise typer.Exit(_emit(_bond_metrics(argparse.Namespace(
            file=file, upstream_log=upstream_log, bonds=bonds, threads=threads,
            output_dir=output_dir, json=json_output))))

    @_app.command("igmh")
    def igmh_command(
        file: str,
        fragments: str | None = typer.Option(None, "--fragments", help="two fragment atom lists: exact 1-based indices, NOT endpoint ranges; e.g. '[[1,2,3],[4,5]]' (IGMH only)"),
        upstream_log: str | None = typer.Option(None, "--upstream-log"),
        params: list[str] | None = typer.Option(None, "--params"),
        threads: int = typer.Option(8, "--threads", min=1),
        output_dir: str | None = typer.Option(None, "--output-dir"),
        json_output: bool = typer.Option(False, "--json"),
    ) -> None:
        """IGMH weak-interaction analysis."""
        raise typer.Exit(_emit(_igmh(argparse.Namespace(
            file=file, fragments=fragments, upstream_log=upstream_log, params=params,
            threads=threads, output_dir=output_dir, json=json_output))))

    @_app.command("iri")
    def iri_command(
        file: str,
        fragments: str | None = typer.Option(None, "--fragments", help="two fragment atom lists: exact 1-based indices, NOT endpoint ranges; e.g. '[[1,2,3],[4,5]]' (IGMH only)"),
        upstream_log: str | None = typer.Option(None, "--upstream-log"),
        params: list[str] | None = typer.Option(None, "--params"),
        threads: int = typer.Option(8, "--threads", min=1),
        output_dir: str | None = typer.Option(None, "--output-dir"),
        json_output: bool = typer.Option(False, "--json"),
    ) -> None:
        """IRI weak-interaction analysis."""
        raise typer.Exit(_emit(_iri(argparse.Namespace(
            file=file, fragments=fragments, upstream_log=upstream_log, params=params,
            threads=threads, output_dir=output_dir, json=json_output))))

    @_app.command("bdd")
    def bdd_command(
        structure: str,
        workdir: str = typer.Option(..., "--workdir"),
        method: str = typer.Option("B3LYP 6-31G*", "--method"),
        nprocs: int = typer.Option(16, "--nprocs", min=1),
        maxcore: int = typer.Option(2000, "--maxcore", min=1),
        charge: int = typer.Option(0, "--charge"),
        multiplicity: int = typer.Option(1, "--multiplicity", min=1),
        top_n: int = typer.Option(5, "--top-n", min=1),
        json_output: bool = typer.Option(False, "--json"),
    ) -> None:
        """Bond dual descriptor; runs local ORCA N/N+1/N-1 then Multiwfn BDD."""
        raise typer.Exit(_emit(_bdd(argparse.Namespace(
            structure=structure, workdir=workdir, method=method, nprocs=nprocs,
            maxcore=maxcore, charge=charge, multiplicity=multiplicity, top_n=top_n,
            json=json_output))))
else:  # pragma: no cover - depends on environment
    _app = None


def _emit(pair: tuple[dict[str, Any], int]) -> int:
    payload, code = pair
    print(_json(payload))
    return code


def app_main() -> None:
    """Entry point used by installed console scripts."""
    if _app is not None:
        _app()
    else:
        raise SystemExit(main())


if __name__ == "__main__":  # pragma: no cover
    app_main()

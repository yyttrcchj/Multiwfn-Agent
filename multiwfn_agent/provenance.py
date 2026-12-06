"""Deterministic, file-backed provenance for reproducible Multiwfn analyses.

Manifests contain no credentials and no guessed scientific provenance. They
record both the requested task and the files actually produced, allowing a
later verifier to distinguish an intact result from a missing/changed input,
binary, settings file or artifact.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import platform
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping

SCHEMA_VERSION = "1.0"

# Analyses a manifest may declare. Core ADCH/AIM/ESP are implemented here; the
# extension analyses are owned by their own modules, so this registry records
# only what a verifier can demand of *any* manifest for that analysis: a real
# menu path, analysis-specific parameters, and strict JSON. It is not a bypass:
# every hash/artifact/task check below still applies to all analyses.
ANALYSIS_REGISTRY: dict[str, dict[str, Any]] = {
    "adch": {"owner": "guardrails", "default_menu_paths": {"main": 7, "population": 11, "atom_density": 1}},
    "aim": {"owner": "guardrails", "default_menu_paths": {"main": 2, "topology": -11, "function": 1, "search": 3}},
    "esp": {"owner": "guardrails", "default_menu_paths": {"main": 12, "surface": 0}},
    "alie": {"owner": "alie", "parameters_required": True},
    "bdd": {"owner": "bdd", "parameters_required": True},
    "bond_metrics": {"owner": "bondmetrics", "parameters_required": True},
    "igmh": {"owner": "igmh", "parameters_required": True},
    "iri": {"owner": "igmh", "parameters_required": True},
}
VALIDATED_ANALYSES = frozenset(ANALYSIS_REGISTRY)

MULTIWFN_CITATIONS = [
    {
        "key": "multiwfn_2012",
        "authors": "Tian Lu and Feiwu Chen",
        "title": "Multiwfn: A multifunctional wavefunction analyzer",
        "journal": "Journal of Computational Chemistry",
        "volume": "33",
        "pages": "580-592",
        "year": 2012,
        "doi": "10.1002/jcc.22885",
        "url": "https://doi.org/10.1002/jcc.22885",
        "mandatory": True,
    },
    {
        "key": "multiwfn_2024",
        "authors": "Tian Lu",
        "title": "Multiwfn",
        "journal": "Journal of Chemical Physics",
        "volume": "161",
        "pages": "082503",
        "year": 2024,
        "doi": "10.1063/5.0216272",
        "url": "https://doi.org/10.1063/5.0216272",
        "mandatory": True,
    },
]

ADCH_CITATION = {
    "key": "adch_2012",
    "authors": "Tian Lu and Feiwu Chen",
    "title": "Atomic dipole moment corrected Hirshfeld population method",
    "journal": "Journal of Theoretical and Computational Chemistry",
    "volume": "11",
    "pages": "163",
    "year": 2012,
    # Confirmed against Crossref and population.f90's printed citation. The
    # initially suggested 10.1002/jcc.21792 could not be confirmed and is not
    # silently substituted into the manifest.
    "doi": "10.1142/S0219633612500113",
    "url": "https://doi.org/10.1142/S0219633612500113",
    "mandatory": False,
    "source": "Multiwfn population.f90 (ADCH menu) and Crossref title lookup",
}

ESP_SURFACE_CITATION = {
    "key": "quantitative_surface_2012",
    "authors": "Tian Lu and Feiwu Chen",
    "title": "Quantitative analysis of molecular surface based on improved Marching Tetrahedra algorithm",
    "journal": "Journal of Molecular Graphics and Modelling",
    "volume": "38",
    "pages": "314-323",
    "year": 2012,
    "doi": "10.1016/j.jmgm.2012.07.004",
    "url": "https://doi.org/10.1016/j.jmgm.2012.07.004",
    "mandatory": False,
    "source": "Multiwfn vendor citation guide",
}

ESP_EVALUATION_CITATION = {
    "key": "esp_evaluation_2021",
    "title": "Efficient evaluation of electrostatic potential with computerized optimized code",
    "journal": "Physical Chemistry Chemical Physics",
    "volume": "23",
    "pages": "20323-20328",
    "year": 2021,
    "authors": "Jun Zhang and Tian Lu",
    "doi": "10.1039/D1CP02805G",
    "url": "https://doi.org/10.1039/D1CP02805G",
    "mandatory": False,
    "source": "Multiwfn vendor citation guide; bibliographic fields confirmed by Crossref",
}

_METHOD_REFERENCES = {"adch": ADCH_CITATION}

_UNITS = {
    "grid_spacing_bohr": "bohr",
    "surface_isovalue": "electron_density_au",
    "timeout": "seconds",
    "threads": "count",
    "atom_pairs": "1-based atom indices",
    "target": "1-based atom indices",
    "isovalue": "electron_density_au",
    "rho": "electron_density_au",
    "esp": "atomic_units",
    "esp_kcal_mol": "kcal/mol",
}


def sha256_file(path: str | os.PathLike[str]) -> str:
    """Return the streaming SHA-256 of a file (or raise a normal OSError)."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _canonical_bytes(value: Any) -> bytes:
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def settings_sha256(settings: Mapping[str, Any] | str | bytes) -> str:
    """Hash exact settings, canonicalizing mappings but preserving file bytes."""
    if isinstance(settings, bytes):
        return _sha256_bytes(settings)
    if isinstance(settings, str):
        return _sha256_bytes(settings.encode("utf-8"))
    return _sha256_bytes(_canonical_bytes(dict(settings)))


def _json_safe(value: Any, location: str = "$") -> Any:
    """Convert to strict JSON data, rejecting non-finite floats and secrets."""
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError(f"non-finite number at {location} cannot be recorded in provenance")
        return value
    if isinstance(value, Mapping):
        out = {}
        for key, item in value.items():
            if not isinstance(key, str):
                raise ValueError(f"non-string mapping key at {location}")
            lowered = key.lower()
            if any(word in lowered for word in ("api_key", "apikey", "password", "secret", "token", "credential")):
                continue
            out[key] = _json_safe(item, f"{location}.{key}")
        return out
    if isinstance(value, (list, tuple)):
        return [_json_safe(item, f"{location}[{index}]") for index, item in enumerate(value)]
    if value is None or isinstance(value, (str, int, bool)):
        return value
    if isinstance(value, Path):
        return str(value)
    raise TypeError(f"unsupported provenance value at {location}: {type(value).__name__}")


def _artifact(path: str | os.PathLike[str], kind: str | None = None) -> dict[str, Any]:
    p = Path(path)
    return {
        "path": str(p.resolve()),
        "sha256": sha256_file(p),
        "bytes": p.stat().st_size,
        "kind": kind or p.suffix.lstrip("."),
    }


def _environment() -> dict[str, Any]:
    keys = (
        "OMP_NUM_THREADS", "OMP_STACKSIZE", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
        "MULTIWFN_BINARY", "PYTHONHASHSEED", "LC_ALL", "LANG", "TZ",
    )
    return {
        "python": sys.version.split()[0],
        "python_executable": sys.executable,
        "platform": platform.platform(),
        "machine": platform.machine(),
        "processor": platform.processor(),
        "cwd": os.getcwd(),
        "environment_variables": {key: os.environ[key] for key in keys if key in os.environ},
    }


def citations(analysis: str | None = None) -> list[dict[str, Any]]:
    """Return independent copies of mandatory and applicable method citations."""
    records = [dict(item) for item in MULTIWFN_CITATIONS]
    if analysis and analysis.lower() in _METHOD_REFERENCES:
        records.append(dict(_METHOD_REFERENCES[analysis.lower()]))
    if analysis and analysis.lower() == "esp":
        records.extend(dict(item) for item in (ESP_SURFACE_CITATION, ESP_EVALUATION_CITATION))
    return records


def _input_record(result: Mapping[str, Any], task: Mapping[str, Any]) -> dict[str, Any]:
    input_path = task.get("input_path") or result.get("input_path")
    if not input_path:
        raise ValueError("manifest requires task.input_path or result.input_path")
    path = Path(input_path)
    if not path.is_file():
        raise FileNotFoundError(f"manifest input file not found: {path}")
    record = _artifact(path, path.suffix.lower().lstrip("."))
    metadata = result.get("input_metadata") or task.get("metadata")
    if metadata is None:
        try:
            from .guardrails import inspect_wavefunction
            metadata = inspect_wavefunction(path)
        except (ImportError, OSError, ValueError):
            metadata = {}
    record["metadata"] = _json_safe(metadata)
    return record


def make_manifest(result: Mapping[str, Any], task: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Create a schema-1.0 provenance manifest from an execution result.

    ``task`` must include ``analysis``, ``input_path`` and exact ``parameters``;
    timeout/threads/binary_path should be included when known. The result's
    observed input/binary/settings hashes are authoritative and disagreement
    with the requested task is recorded as a warning.
    """
    if not isinstance(result, Mapping):
        raise TypeError("result must be a mapping")
    requested = dict(task or {})
    analysis = str(requested.get("analysis") or result.get("analysis") or "").lower()
    if analysis not in VALIDATED_ANALYSES:
        raise ValueError(f"manifest requires a registered analysis: {', '.join(sorted(VALIDATED_ANALYSES))}")
    parameters = requested.get("parameters", {})
    if not isinstance(parameters, Mapping):
        raise TypeError("task.parameters must be a mapping")
    parameters = _json_safe(parameters, "task.parameters")
    units = {key: unit for key, unit in _UNITS.items() if key in parameters}
    units.update(_json_safe(requested.get("units") or {}, "task.units"))
    timeout = requested.get("timeout", 300)
    threads = requested.get("threads", 1)
    if isinstance(timeout, bool) or not isinstance(timeout, (int, float)) or not math.isfinite(timeout) or timeout <= 0:
        raise ValueError("task.timeout must be finite and positive")
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError("task.threads must be a positive integer")

    input_record = _input_record(result, requested)
    input_hash = input_record["sha256"]
    warnings = [str(item) for item in result.get("warnings") or []]
    if result.get("input_sha256") and result["input_sha256"] != input_hash:
        warnings.append("result input_sha256 differs from current input file; input may have changed after execution")
    binary_path = result.get("binary_path") or requested.get("binary_path")
    if not binary_path:
        raise ValueError("manifest requires result.binary_path or task.binary_path")
    binary_record = _artifact(binary_path, "binary")
    if result.get("binary_sha256") and result["binary_sha256"] != binary_record["sha256"]:
        warnings.append("result binary_sha256 differs from current binary; executable may have changed after execution")
    version = result.get("version") or {}
    if isinstance(version, Mapping):
        version_string = version.get("version")
        build_fingerprint = result.get("build_fingerprint") or version.get("build_fingerprint")
    else:
        version_string = str(version)
        build_fingerprint = result.get("build_fingerprint")

    settings_path = result.get("settings_path")
    settings_content = result.get("settings")
    settings_record: dict[str, Any] | None = None
    if settings_path:
        settings_record = _artifact(settings_path, "settings")
        try:
            settings_record["content"] = Path(settings_path).read_text(encoding="utf-8")
        except UnicodeError:
            settings_record["content_encoding"] = "base64"
            import base64
            settings_record["content"] = base64.b64encode(Path(settings_path).read_bytes()).decode("ascii")
    elif settings_content is not None:
        settings_record = {"path": None, "sha256": settings_sha256(settings_content), "content": _json_safe(settings_content)}
    observed_settings_hash = result.get("settings_sha256")
    if not observed_settings_hash and settings_record:
        observed_settings_hash = settings_record["sha256"]
    if observed_settings_hash and settings_record and observed_settings_hash != settings_record["sha256"]:
        warnings.append("result settings_sha256 differs from current settings file; settings may have changed after execution")

    artifacts: list[dict[str, Any]] = []
    seen: set[str] = set()
    raw_artifacts = result.get("artifacts") or []
    for item in raw_artifacts:
        if isinstance(item, Mapping) and item.get("path"):
            try:
                record = _artifact(item["path"], item.get("kind"))
            except OSError:
                warnings.append(f"artifact is missing or unreadable: {item.get('path')}")
                continue
            if item.get("sha256") and item["sha256"] != record["sha256"]:
                warnings.append(f"artifact hash changed since execution: {record['path']}")
            if record["path"] not in seen:
                artifacts.append(record)
                seen.add(record["path"])
    # stdout/stderr may not be included in a minimal executor's artifact list.
    for key, kind in (("stdout_path", "stdout"), ("stderr_path", "stderr")):
        path = result.get(key)
        if path and str(Path(path).resolve()) not in seen:
            try:
                record = _artifact(path, kind)
            except OSError:
                warnings.append(f"raw output is missing or unreadable: {path}")
            else:
                artifacts.append(record)
                seen.add(record["path"])

    raw_output_paths = {
        "stdout": result.get("stdout_path"),
        "stderr": result.get("stderr_path"),
        "workdir": result.get("workdir"),
    }
    if raw_output_paths["workdir"]:
        for name in ("transcript.raw", "stdout.txt", "stderr.txt"):
            candidate = Path(raw_output_paths["workdir"]) / name
            if candidate.is_file() and str(candidate.resolve()) not in seen:
                artifacts.append(_artifact(candidate, "raw_output"))
                seen.add(str(candidate.resolve()))
    result_record = _json_safe(dict(result), "result")
    if not result.get("version"):
        warnings.append("Multiwfn version was not reported by the executor")

    normalized_task = {
        "analysis": analysis,
        "input_path": input_record["path"],
        "parameters": parameters,
        "units": units,
        "menu_paths": _json_safe(requested.get("menu_paths") or _default_menu_paths(analysis)),
        "timeout": timeout,
        "threads": threads,
        "binary_path": str(Path(binary_path).resolve()),
        "policy": _json_safe(requested.get("policy") or {}, "task.policy"),
    }
    for key in ("claim_use", "state_index", "orbital_index", "spin_treatment", "solvent", "dispersion"):
        if key in requested:
            normalized_task[key] = _json_safe(requested[key], f"task.{key}")
    if settings_path:
        normalized_task["settings_path"] = str(Path(settings_path).resolve())

    manifest = {
        "schema_version": SCHEMA_VERSION,
        "created_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "software": {
            "name": "Multiwfn",
            "multiwfn_version": version_string,
            "build_fingerprint": build_fingerprint,
            "binary_path": binary_record["path"],
            "binary_sha256": binary_record["sha256"],
            "binary_bytes": binary_record["bytes"],
        },
        "input": input_record,
        "task": normalized_task,
        "settings_sha256": observed_settings_hash,
        "settings": settings_record,
        "environment": _environment(),
        "artifacts": artifacts,
        "warnings": list(dict.fromkeys(warnings)),
        "citations": citations(analysis),
        "raw_output_paths": raw_output_paths,
        "result": result_record,
        "reproducibility": {
            "task": normalized_task,
            "settings_sha256": observed_settings_hash,
            "command_template": ["{binary}", "{input}"],
            "replay_note": "Re-execute with task.parameters, task.menu_paths, task.timeout and task.threads; verify input, binary, settings and artifact hashes. Wall-clock elapsed time and workdir are not expected to match.",
        },
    }
    return _json_safe(manifest)


def _default_menu_paths(analysis: str) -> dict[str, Any]:
    return dict(ANALYSIS_REGISTRY.get(analysis, {}).get("default_menu_paths") or {})


def write_manifest(path: str | os.PathLike[str], manifest: Mapping[str, Any]) -> None:
    """Atomically write a strict JSON manifest (no NaN/Infinity)."""
    if not isinstance(manifest, Mapping):
        raise TypeError("manifest must be a mapping")
    data = json.dumps(_json_safe(manifest), ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False) + "\n"
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=destination.name + ".", suffix=".tmp", dir=str(destination.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, destination)
    except Exception:
        try:
            os.unlink(temporary)
        except OSError:
            pass
        raise


def _load_manifest(path: str | os.PathLike[str]) -> dict[str, Any]:
    def reject_constant(value: str) -> Any:
        raise ValueError(f"non-finite JSON constant {value}")

    with open(path, encoding="utf-8") as handle:
        manifest = json.load(handle, parse_constant=reject_constant)
    if not isinstance(manifest, dict):
        raise ValueError("manifest root must be an object")
    return manifest


def verify_manifest(path: str | os.PathLike[str]) -> dict[str, Any]:
    """Verify stored hashes and replay metadata without executing Multiwfn.

    Returns ``ok``, structured ``checks``, ``errors`` and ``warnings``. A
    missing artifact is an error, not a silently skipped check. The verifier
    checks the recorded parameters for exact task/reproducibility agreement and
    strict finite JSON, but does not claim numerical convergence or scientific
    correctness of an analysis.
    """
    errors: list[str] = []
    warnings: list[str] = []
    checks: dict[str, Any] = {}
    try:
        manifest = _load_manifest(path)
    except (OSError, ValueError, TypeError) as exc:
        return {"ok": False, "checks": checks, "errors": [f"cannot read manifest: {exc}"], "warnings": warnings}

    def check(name: str, condition: bool, detail: str) -> None:
        checks[name] = {"ok": bool(condition), "detail": detail}
        if not condition:
            errors.append(f"{name}: {detail}")

    schema_ok = manifest.get("schema_version") == SCHEMA_VERSION
    check("schema_version", schema_ok, f"expected {SCHEMA_VERSION}, found {manifest.get('schema_version')!r}")
    created = manifest.get("created_utc")
    try:
        valid_time = bool(created and datetime.fromisoformat(str(created).replace("Z", "+00:00")).tzinfo)
    except ValueError:
        valid_time = False
    check("utc_timestamp", valid_time, "created_utc must be an ISO-8601 timestamp with timezone")

    def verify_record(name: str, record: Any) -> None:
        if not isinstance(record, Mapping):
            check(name, False, "missing hash record")
            return
        raw_path = record.get("path")
        expected = record.get("sha256")
        if not raw_path or not isinstance(expected, str) or len(expected) != 64:
            check(name, False, "record lacks path or valid SHA-256")
            return
        try:
            actual = sha256_file(raw_path)
            size = Path(raw_path).stat().st_size
        except OSError as exc:
            check(name, False, f"cannot read {raw_path}: {exc}")
            return
        digest_ok = actual == expected
        size_ok = "bytes" not in record or record["bytes"] == size
        check(name, digest_ok and size_ok, f"{raw_path}: sha256={'match' if digest_ok else 'MISMATCH'}, bytes={'match' if size_ok else 'MISMATCH'}")

    verify_record("input", manifest.get("input"))
    software = manifest.get("software") if isinstance(manifest.get("software"), Mapping) else {}
    binary_record = {key: software.get(key) for key in ("path", "sha256", "bytes")}
    binary_record["path"] = software.get("binary_path")
    binary_record["sha256"] = software.get("binary_sha256")
    binary_record["bytes"] = software.get("binary_bytes")
    verify_record("binary", binary_record)
    check("multiwfn_version", bool(software.get("multiwfn_version")), "Multiwfn version is present")
    check("build_fingerprint", bool(software.get("build_fingerprint")), "build fingerprint is present")

    settings = manifest.get("settings")
    if isinstance(settings, Mapping) and settings.get("path"):
        verify_record("settings", settings)
    elif isinstance(settings, Mapping) and settings.get("content") is not None:
        expected = manifest.get("settings_sha256")
        try:
            actual = settings_sha256(settings["content"])
        except (TypeError, ValueError) as exc:
            actual = None
            errors.append(f"settings: invalid content: {exc}")
        check("settings", actual == expected, "inline settings content matches settings_sha256")
    else:
        check("settings", False, "no settings file/content recorded")
    if manifest.get("settings_sha256") and isinstance(settings, Mapping) and settings.get("sha256"):
        check("settings_sha256", manifest["settings_sha256"] == settings["sha256"], "manifest and settings record hashes agree")

    artifacts = manifest.get("artifacts")
    artifact_results = []
    if not isinstance(artifacts, list):
        check("artifacts", False, "artifacts must be a list")
    else:
        for index, record in enumerate(artifacts):
            name = f"artifact[{index}]"
            verify_record(name, record)
            if isinstance(record, Mapping):
                artifact_results.append({"path": record.get("path"), "ok": checks.get(name, {}).get("ok", False)})
        check("artifacts_present", bool(artifacts), "at least one artifact is recorded")

    task = manifest.get("task")
    task_ok = isinstance(task, Mapping)
    check("task", task_ok, "task object exists")
    if task_ok:
        analysis_name = task.get("analysis")
        registered = isinstance(analysis_name, str) and analysis_name in ANALYSIS_REGISTRY
        check("analysis", registered, f"registered analysis recorded (known: {', '.join(sorted(VALIDATED_ANALYSES))})")
        check("parameters", isinstance(task.get("parameters"), Mapping), "exact parameters object recorded")
        check("units", isinstance(task.get("units"), Mapping), "parameter units recorded")
        check("menu_paths", isinstance(task.get("menu_paths"), Mapping), "menu paths recorded")
        try:
            json.dumps(task, allow_nan=False)
            task_strict = True
        except (TypeError, ValueError):
            task_strict = False
        check("task_json_strict", task_strict, "task is strict JSON (no NaN/Infinity, no non-string keys)")
        if registered and ANALYSIS_REGISTRY[analysis_name].get("parameters_required"):
            params = task.get("parameters")
            menu = task.get("menu_paths")
            check(
                "analysis_parameters",
                isinstance(params, Mapping) and all(isinstance(key, str) for key in params) and bool(params),
                "analysis-specific parameters recorded for replay",
            )
            check(
                "analysis_menu_paths",
                isinstance(menu, Mapping) and bool(menu) and all(isinstance(key, str) for key in menu),
                "analysis menu path recorded (no default is invented for extension analyses)",
            )
        timeout = task.get("timeout")
        threads = task.get("threads")
        timeout_ok = isinstance(timeout, (int, float)) and not isinstance(timeout, bool) and math.isfinite(timeout) and timeout > 0
        threads_ok = isinstance(threads, int) and not isinstance(threads, bool) and threads > 0
        check("execution_parameters", timeout_ok and threads_ok, "timeout/threads finite positive values")
        check("input_link", task.get("input_path") == (manifest.get("input") or {}).get("path"), "task input matches input record")
        check("binary_link", task.get("binary_path") == software.get("binary_path"), "task binary matches software record")
        reproducibility = manifest.get("reproducibility")
        if isinstance(reproducibility, Mapping):
            repeated = reproducibility.get("task")
            check("reproducibility_task", repeated == task, "reproducibility task exactly matches task")
            check("reproducibility_settings", reproducibility.get("settings_sha256") == manifest.get("settings_sha256"), "reproducibility settings hash matches")
        else:
            check("reproducibility", False, "reproducibility object missing")
    citations_list = manifest.get("citations")
    citation_ok = isinstance(citations_list, list) and {item.get("doi") for item in citations_list if isinstance(item, Mapping)} >= {"10.1002/jcc.22885", "10.1063/5.0216272"}
    check("mandatory_citations", citation_ok, "both mandatory Multiwfn citations present")
    if task_ok and task.get("analysis") == "adch":
        check("adch_citation", any(isinstance(item, Mapping) and item.get("key") == "adch_2012" for item in citations_list or []), "ADCH method citation present")
    check("environment", isinstance(manifest.get("environment"), Mapping), "environment snapshot present")
    check("raw_output_paths", isinstance(manifest.get("raw_output_paths"), Mapping), "raw output paths recorded")
    check("warnings", isinstance(manifest.get("warnings"), list), "warnings list recorded")
    if manifest.get("warnings"):
        warnings.extend(str(item) for item in manifest["warnings"])
    return {
        "ok": not errors,
        "checks": checks,
        "errors": errors,
        "warnings": list(dict.fromkeys(warnings)),
        "artifact_checks": artifact_results,
        "manifest_path": str(Path(path).resolve()),
        "note": "Hash/metadata verification only; no numerical re-execution or scientific convergence claim is implied.",
    }

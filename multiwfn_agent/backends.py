"""Discover existing site chemistry scripts and plan jobs without submitting them.

The user-provided PBS scripts are the source of truth for submission.  This module
never invokes qsub or an electronic-structure program.  Discovery is intentionally
conservative: an executable on disk is *found*, not proven runnable on a compute
node, and version strings read from binaries are not a successful engine run or a
license check.
"""
from __future__ import annotations

import datetime
import hashlib
import json
import os
import re
import shutil
import socket
import stat
from pathlib import Path
from typing import Any

SCHEMA_VERSION = "1.0"
DEFAULT_SCRIPTS = {
    "orca": Path("/home/dell/script/orca.sh"),
    "gaussian": Path("/home/dell/script/gaussian.pbs"),
    "xtb": Path("/home/dell/script/xtb.sh"),
}
SCRIPT_ENV = {"orca": "ORCA_SCRIPT", "gaussian": "Gaussian_SCRIPT", "xtb": "XTB_SCRIPT"}
DEFAULT_BINARIES = {
    "orca": "/home/dell/software/orca/orca611/orca",
    "gaussian": "/home/dell/software/Gaussian/g16/g16",
    "xtb": "/home/dell/software/xtb-dist/bin/xtb",
}
PATH_BINARY = {"orca": "orca", "gaussian": "g16", "xtb": "xtb"}
INPUT_SUFFIXES = {
    "orca": {".inp"},
    "gaussian": {".gjf", ".com"},
    "xtb": {".xyz", ".mol", ".sdf", ".pdb", ".gen", ".vasp", ".poscar", ".coord", ""},
}
XTB_PARAMETER_DIR = Path("/home/dell/software/xtb-dist/share/xtb")
SCRATCH_HELPER = Path("/home/dell/script/dft_scratch.sh")
MAX_STATIC_SCAN_BYTES = 160 * 1024 * 1024
# One live job per workdir.  ORCA/Gaussian/xTB all write engine state under fixed
# names in the PBS workdir, so a second concurrent run reads half-written files and
# aborts (site incident 2026-12-06: 5964-5969 collided and died in GUESS).  Planning
# therefore refuses a workdir that already holds engine run products or a live claim.
WORKDIR_LOCK_NAME = ".multiwfn_agent_job.lock"
STALE_RUN_PRODUCTS: dict[str, tuple[str, ...]] = {
    "orca": (
        "orca.out", "orca.gbw", "orca.opt", "orca.xyz", "orca_trj.xyz", "orca.densities",
        "orca.densitiesinfo", "orca.property.txt", "orca.molden", "orca.molden.input",
        "orca.bibtex", "orca.engrad", "orca.chg", "orca.pot", "orca.alpha", "orca.beta",
        "orca.pc", "orca.scfp", "orca.scfr", "orca.*.tmp", "orca.*.tmp.*",
    ),
    "gaussian": (
        "*.chk", "*.rwf", "*.log", "*.out", "*.scr", "fort.7", "fort.8", "fort.9",
        "*.inp.mat", "*.d2e", "*.int", "*.skr",
    ),
    "xtb": (
        "xtb.out", "xtbrestart", "xtb.restart", "xtbmdrestart", "xtbtopo.mol",
        "xtbopt.xyz", "xtbout.json", "molden.input", "charges", "wbo",
        "*.xtb.out", "*.xtb.json", "*.xtbout.json", "*.xtbrestart", "*.xtbmdrestart",
    ),
}


def _sha256(path: Path) -> str | None:
    digest = hashlib.sha256()
    try:
        with path.open("rb") as handle:
            for block in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(block)
    except OSError:
        return None
    return digest.hexdigest()


def _which(name: str) -> str | None:
    return shutil.which(name)


def _executable(path: str | Path | None) -> bool:
    if not path:
        return False
    try:
        return Path(path).is_file() and os.access(path, os.X_OK)
    except OSError:
        return False


def _path_info(path: str | Path | None) -> dict[str, Any]:
    candidate = Path(path) if path else None
    found = bool(candidate and candidate.is_file())
    executable = _executable(candidate)
    info: dict[str, Any] = {
        "path": str(candidate.resolve()) if candidate else None,
        "found": found,
        "executable": executable,
    }
    if found:
        try:
            info["bytes"] = candidate.stat().st_size
        except OSError:
            pass
        info["sha256"] = _sha256(candidate)
    return info


def _static_binary_metadata(path: Path | None) -> dict[str, Any]:
    """Read only embedded identity strings; never execute a chemistry engine."""
    result: dict[str, Any] = {
        "product": None, "version": None, "commit": None,
        "version_source": None, "version_error": None,
    }
    if path is None or not path.is_file() or not os.access(path, os.R_OK):
        result["version_error"] = "binary absent or unreadable; version not probed"
        return result
    # Stream a bounded prefix with overlap so banners spanning reads match.
    size = path.stat().st_size
    prefix = min(size, MAX_STATIC_SCAN_BYTES)
    overlap = b""
    matched = None
    saw_xtb_banner = False
    patterns = (
        ("orca", re.compile(rb"Program Version\s+(\d+\.\d+(?:\.\d+)?)", re.I)),
        ("xtb", re.compile(rb"xtb version\s+(\d+\.\d+\.\d+)\s*\(([0-9a-f]+)\)", re.I)),
        ("xtb_json_banner", re.compile(rb'"xtb version"\s*:\s*"(\d+\.\d+\.\d+)\s*\(([0-9a-f]+)\)', re.I)),
    )
    try:
        with path.open("rb") as handle:
            offset = 0
            while offset < prefix:
                block = handle.read(min(1024 * 1024, prefix - offset))
                if not block:
                    break
                window = overlap + block
                saw_xtb_banner = saw_xtb_banner or bool(re.search(rb"xtb version", window, re.I))
                for product, pattern in patterns:
                    match = pattern.search(window)
                    if match:
                        matched = {"product": "xtb" if product.startswith("xtb") else product,
                                   "version": match.group(1).decode("ascii", "replace"),
                                   "version_source": "embedded_binary_strings"}
                        if product.startswith("xtb"):
                            matched["commit"] = match.group(2).decode("ascii", "replace")
                        break
                if matched:
                    break
                offset += len(block)
                overlap = window[-512:]
    except OSError as exc:
        result["version_error"] = f"cannot read binary strings: {exc}"
        return result
    if matched:
        result.update(matched)
        return result
    # xTB's format string may be stored without its runtime interpolation.
    if saw_xtb_banner:
        result["product"] = "xtb"
        result["version_error"] = "version banner contains a format string; exact version not determined statically"
    elif path.name.lower().startswith("g16"):
        result["product"] = "Gaussian 16"
        # A g16 executable name and Gaussian 16 banners establish the product
        # family, but not the exact revision/patch level.
        result["version_source"] = "executable_name_and_embedded_product_strings"
        result["version_error"] = "exact Gaussian revision/patch level not determined statically"
    else:
        result["version_error"] = "no recognized version banner in bounded static scan"
    return result


def _script_info(backend: str) -> tuple[dict[str, Any], list[str]]:
    override = os.environ.get(SCRIPT_ENV[backend])
    configured = Path(override).expanduser() if override else DEFAULT_SCRIPTS[backend]
    info = _path_info(configured)
    warnings: list[str] = []
    shebang = None
    try:
        if configured.is_file():
            with configured.open("rb") as handle:
                first_line = handle.readline(512).decode("utf-8", "replace").strip()
            if first_line.startswith("#!"):
                shebang = first_line
            if "PBS" not in configured.read_text(encoding="utf-8", errors="replace"):
                warnings.append("script has no recognizable PBS directives; submission semantics are unverified")
    except OSError as exc:
        warnings.append(f"could not inspect script: {exc}")
    info.update({
        "configured_path": str(configured),
        "override": bool(override),
        "override_env": SCRIPT_ENV[backend],
        "interpreter": shebang or "unknown",
        "sha256": _sha256(configured) if configured.is_file() else None,
    })
    if override:
        warnings.append("script override supplied; invocation conventions must be checked against the default site script")
    return info, warnings


def _scheduler_info() -> dict[str, Any]:
    qsub = _which("qsub")
    return {"name": "PBS/Torque", "qsub": _path_info(qsub), "server_name": None}


def _script_semantics(backend: str) -> dict[str, Any]:
    common = {
        "interpreter": "bash",
        "scheduler": "PBS/Torque qsub",
        "working_directory": "cd \"$PBS_O_WORKDIR\"",
        "resources": {"nodes": 1, "ppn": 64, "walltime": "2400:00:00", "merge_output": True},
        "module_loads": [],
        "scratch": {
            "helper": str(SCRATCH_HELPER), "base": "DFT_SCRATCH_BASE or /dev/shm",
            "exports": ["TMPDIR", "TEMP", "TMP", "GAUSS_SCRDIR"],
            "required_mb": 16384 if backend == "orca" else 32768 if backend == "gaussian" else None,
            "cleanup": "EXIT trap removes only /dev/shm/* or /scratch/* paths",
        },
    }
    if backend == "orca":
        common.update({
            "environment": {"PATH_append": "/home/dell/software/openmpi/bin",
                            "LD_LIBRARY_PATH_append": "/home/dell/software/openmpi/lib",
                            "PATH_prepend": "/home/dell/software/orca/orca611"},
            "engine_command": "/home/dell/software/orca/orca611/orca orca.inp > orca.out",
            "input_argument": None, "input_filename": "orca.inp",
            "output_conventions": {"engine_stdout": "orca.out", "scheduler_log": {"value": None, "established": False, "note": "Unknown until submission; verify scheduler output after job creation"}},
            "notes": ["NP is calculated from PBS_NODEFILE but not used; the engine command is serial."],
        })
    elif backend == "gaussian":
        common.update({
            "environment": {"inherits_submission_environment": True, "requires_PATH": "g16"},
            "engine_command": "g16 < <unique .gjf/.com> > <same-stem>.out",
            "input_filename": "exactly one .gjf or .com in workdir",
            "output_conventions": {"engine_stdout": "<input-stem>.out", "scheduler_log": {"value": None, "established": False, "note": "Unknown until submission; verify scheduler output after job creation"}},
            "notes": ["Script checks command -v g16 but does not load Gaussian modules itself.",
                      "Do not add a second .gjf/.com file to the workdir."],
        })
    else:
        common.update({
            "scratch": None,
            "environment": {"XTBPATH": str(XTB_PARAMETER_DIR),
                            "OMP_NUM_THREADS": "PBS_NP, else inherited OMP_NUM_THREADS, else 1"},
            "engine_command": "$XTB_EXE $INPUT_FILE $OPTIONS > $OUTPUT_FILE 2>&1",
            "input_argument": "XTB_INPUT env, first positional argument, coord, or exactly one geometry",
            "input_filename": "XTB_INPUT selects the geometry",
            "output_conventions": {"engine_stdout": "<stem>.xtb.out (xtb.out for coord/extensionless)",
                                   "scheduler_log": {"value": None, "established": False, "note": "Unknown until submission; verify scheduler output after job creation"}},
            "options": ["positional arguments", "XTB_OPTIONS_STRING whitespace-split (not shell quoting)"],
            "notes": ["set -euo pipefail; missing executable/parameter directory/geometry is fatal.",
                      "The printed xTB 6.7.1 banner is a script label, not independently verified provenance."],
        })
    return common


def _requirements(backend: str) -> list[dict[str, Any]]:
    requirements: list[dict[str, Any]] = [
        {"name": "engine_binary", "path": DEFAULT_BINARIES[backend], "kind": "file", "required": True},
    ]
    # Only ORCA and Gaussian source the shared scratch helper in the user's
    # scripts.  xTB deliberately has no scratch initialization or requirement.
    if backend in {"orca", "gaussian"}:
        requirements.append({"name": "scratch_helper", "path": str(SCRATCH_HELPER), "kind": "file", "required": True})
    if backend == "orca":
        requirements.append({"name": "openmpi_library_directory", "path": "/home/dell/software/openmpi/lib",
                             "kind": "directory", "required": True})
    elif backend == "xtb":
        requirements.append({"name": "xtb_parameter_directory", "path": str(XTB_PARAMETER_DIR),
                             "kind": "directory", "required": True})
    return requirements


def discover_backends() -> dict[str, Any]:
    """Return discovery evidence only; no engine or scheduler job is started."""
    backends: dict[str, Any] = {}
    for backend in DEFAULT_SCRIPTS:
        script, warnings = _script_info(backend)
        binary_path = DEFAULT_BINARIES[backend]
        path_binary = _which(PATH_BINARY[backend])
        # ORCA is intentionally outside PATH in the default environment; its
        # site script adds the installation directory before invoking it.
        if path_binary and Path(path_binary).resolve() != Path(binary_path):
            warnings.append(f"PATH {PATH_BINARY[backend]} is {path_binary}, different from site script binary {binary_path}")
        binary = _path_info(binary_path)
        identity = _static_binary_metadata(Path(binary["path"]) if binary["found"] else None)
        software: dict[str, Any] = {
            "path": binary["path"], "found": binary["found"], "executable": binary["executable"],
            "sha256": binary.get("sha256"), "bytes": binary.get("bytes"),
            "path_binary": path_binary, **identity,
            "verified_runnable": False,
            "verification": "static discovery only; no engine calculation, compute-node probe, or license check performed",
        }
        requirement_results = []
        for requirement in _requirements(backend):
            check = dict(requirement)
            path = Path(requirement["path"])
            check["found"] = path.is_dir() if requirement["kind"] == "directory" else path.is_file()
            check["readable"] = os.access(path, os.R_OK)
            requirement_results.append(check)
        scheduler = _scheduler_info()
        reasons = []
        if not script["found"]:
            reasons.append("submission script not found")
        elif not script["executable"]:
            reasons.append("submission script is not executable")
        if not software["found"]:
            reasons.append("engine binary not found")
        elif not software["executable"]:
            reasons.append("engine binary is not executable")
        missing = [item["name"] for item in requirement_results if not item["found"]]
        if missing:
            reasons.append("missing requirements: " + ", ".join(missing))
        if not scheduler["qsub"]["found"]:
            reasons.append("qsub not found in PATH")
        if script["override"]:
            reasons.append("script override has unknown semantics; planning blocked until manually validated")
        if not software["found"]:
            warnings.append("engine version unknown: binary not found")
        elif software["version"] is None:
            warnings.append("engine version unknown: " + (software["version_error"] or "not determined"))
        warnings.extend([
            "found/executable does not mean verified runnable on a PBS compute node",
            "license/server availability and scientific convergence have not been checked",
        ])
        if backend == "gaussian":
            warnings.append("no module load command is present in the default script; Gaussian relies on inherited PATH")
        if backend == "orca":
            warnings.append("ORCA default script uses a serial engine invocation despite requesting 64 cores")
        backends[backend] = {
            "backend": backend, "script": script, "software": software,
            "scheduler": scheduler, "requirements": requirement_results,
            "semantics": ({"status": "unknown", "reason": "script override requires manual semantic validation"}
                          if script["override"] else _script_semantics(backend)),
            "environment_observed": {
                "XTBPATH": os.environ.get("XTBPATH"),
                "g16root": os.environ.get("g16root"),
                "GAUSS_EXEDIR": os.environ.get("GAUSS_EXEDIR"),
                "GAUSS_SCRDIR": os.environ.get("GAUSS_SCRDIR"),
            },
            "output_conventions": _script_semantics(backend)["output_conventions"],
            "readiness": {
                "state": "ready_to_plan" if not reasons else "missing",
                "verified_runnable": False,
                "reasons": reasons,
                "warnings": sorted(set(warnings)),
            },
            "warnings": sorted(set(warnings)),
        }
    return {"schema_version": SCHEMA_VERSION, "discovery_only": True, "jobs_submitted": 0,
            "verified_runnable": False, "backends": backends}


def _int_param(params: dict[str, Any], key: str, default: int, minimum: int, maximum: int,
               errors: list[str]) -> int:
    value = params.get(key, default)
    if isinstance(value, bool) or not isinstance(value, int) or not minimum <= value <= maximum:
        errors.append(f"{key} must be an integer in [{minimum}, {maximum}]")
        return default
    return value


def _prospective_gaussian_inputs(work_path: Path, input_path: Path) -> list[str]:
    """Names the Gaussian script would discover after staging this input."""
    return sorted({path.name for pattern in ("*.gjf", "*.com") for path in work_path.glob(pattern)} | {input_path.name})


def workdir_lock_path(workdir: str | Path) -> Path:
    """Path of the one-live-job-per-workdir claim file (never created here)."""
    return Path(workdir).expanduser() / WORKDIR_LOCK_NAME


def _read_lock(path: Path) -> dict[str, Any] | None:
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {"unreadable": True, "path": str(path),
                "note": "lock file exists but is not valid JSON; treat the workdir as claimed"}
    if not isinstance(payload, dict):
        return {"unreadable": True, "path": str(path),
                "note": "lock file exists but is not a JSON object; treat the workdir as claimed"}
    payload["path"] = str(path)
    return payload


def run_products(backend: str, workdir: str | Path) -> list[str]:
    """Engine output names already present in a workdir, sorted.

    Fixed-name engine state (ORCA's ``orca.gbw``/``orca.out``, xTB's ``xtbrestart``,
    Gaussian's ``*.chk``) is common to every run in that directory, so a second
    concurrent job corrupts the first.  Detection is by name/glob only; file
    contents are never modified.
    """
    key = backend.lower()
    patterns = STALE_RUN_PRODUCTS.get(key, ())
    work_path = Path(workdir).expanduser()
    if not work_path.is_dir():
        return []
    found: set[str] = set()
    for pattern in patterns:
        if any(char in pattern for char in "*?["):
            found.update(path.name for path in work_path.glob(pattern) if path.is_file())
        else:
            candidate = work_path / pattern
            if candidate.is_file():
                found.add(candidate.name)
    return sorted(found)


def inspect_workdir_state(backend: str, workdir: str | Path) -> dict[str, Any]:
    """Report the workdir claim and any pre-existing engine products.

    Read-only: no lock is created, no file is moved or deleted.  ``safe_to_plan`` is
    true only when there is no claim and no run product, which is the precondition
    for a single clean job in that directory.
    """
    work_path = Path(workdir).expanduser()
    lock_file = workdir_lock_path(work_path)
    lock = _read_lock(lock_file) if lock_file.is_file() else None
    products = run_products(backend, work_path)
    return {
        "backend": backend.lower(),
        "workdir": str(work_path.resolve()) if work_path.exists() else str(work_path),
        "exists": work_path.is_dir(),
        "lock": lock,
        "lock_path": str(lock_file),
        "run_products": products,
        "safe_to_plan": work_path.is_dir() and lock is None and not products,
    }


def acquire_workdir_lock(workdir: str | Path, backend: str, *, owner: str | None = None,
                         input_sha256: str | None = None,
                         submission_command: str | None = None) -> dict[str, Any]:
    """Atomically claim a workdir for one job; returns ``acquired`` plus the claim.

    The claim is created with ``O_CREAT|O_EXCL`` so two processes cannot both win.
    This function never submits a job: the caller acquires, then submits, then
    releases with :func:`release_workdir_lock` after the engine and scheduler are done.
    """
    work_path = Path(workdir).expanduser()
    lock_file = workdir_lock_path(work_path)
    record = {
        "schema_version": SCHEMA_VERSION,
        "backend": backend.lower(),
        "owner": owner or os.environ.get("USER") or "unknown",
        "pid": os.getpid(),
        "hostname": socket.gethostname(),
        "created_at_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "input_sha256": input_sha256,
        "submission_command": submission_command,
    }
    payload = json.dumps(record, indent=2, sort_keys=True) + "\n"
    try:
        descriptor = os.open(lock_file, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o644)
    except FileExistsError:
        return {"acquired": False, "path": str(lock_file), "lock": _read_lock(lock_file),
                "reason": "workdir already claimed by another job; release it only after that job ends"}
    except OSError as exc:
        return {"acquired": False, "path": str(lock_file), "lock": None,
                "reason": f"cannot create lock file: {exc.strerror or exc}"}
    with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
        handle.write(payload)
    return {"acquired": True, "path": str(lock_file), "lock": _read_lock(lock_file), "reason": None}


def release_workdir_lock(workdir: str | Path, *, owner: str | dict[str, Any] | None = None,
                         force: bool = False) -> dict[str, Any]:
    """Release a workdir claim.

    Without ``force`` the caller must name the owning ``owner`` string (or pass the
    lock record itself), so a job cannot silently release somebody else's claim.
    """
    work_path = Path(workdir).expanduser()
    lock_file = workdir_lock_path(work_path)
    lock = _read_lock(lock_file) if lock_file.is_file() else None
    if lock is None:
        return {"released": False, "path": str(lock_file), "lock": None, "reason": "no lock file present"}
    requested = owner.get("owner") if isinstance(owner, dict) else owner
    if not force and requested != lock.get("owner"):
        return {"released": False, "path": str(lock_file), "lock": lock,
                "reason": "lock is held by another owner; pass force=True only after confirming that job ended"}
    try:
        lock_file.unlink()
    except OSError as exc:
        return {"released": False, "path": str(lock_file), "lock": lock,
                "reason": f"cannot remove lock file: {exc.strerror or exc}"}
    return {"released": True, "path": str(lock_file), "lock": lock, "reason": None}


def quarantine_run_products(backend: str, workdir: str | Path, destination: str | Path) -> dict[str, Any]:
    """Move (never delete) existing engine products aside so the workdir can be replanned.

    This is the sanctioned recovery path after a collision: the moved files stay
    readable for provenance, and the emptied directory may be planned again.
    """
    work_path = Path(workdir).expanduser()
    dest_path = Path(destination).expanduser()
    names = run_products(backend, work_path)
    if not names:
        return {"moved": [], "destination": str(dest_path), "workdir": str(work_path), "errors": []}
    dest_path.mkdir(parents=True, exist_ok=True)
    moved: list[str] = []
    errors: list[str] = []
    for name in names:
        try:
            shutil.move(str(work_path / name), str(dest_path / name))
            moved.append(name)
        except OSError as exc:
            errors.append(f"{name}: {exc.strerror or exc}")
    return {"moved": moved, "destination": str(dest_path), "workdir": str(work_path), "errors": errors}


def plan_backend_job(backend: str, input_file: str, workdir: str, params: dict[str, Any] | None = None) -> dict[str, Any]:
    """Plan submission through the existing PBS script; never execute or submit.

    Scheduling parameters only override corresponding ``qsub`` options; they do
    not rewrite the user's scripts.  Environment entries returned here are data,
    not an assertion that they have been exported or that a job has run.
    """
    params = dict(params or {})
    warnings: list[str] = []
    errors: list[str] = []
    key = backend.lower()
    discovery = discover_backends()
    info = discovery["backends"].get(key)
    input_path = Path(input_file).expanduser()
    work_path = Path(workdir).expanduser()
    if info is None:
        errors.append(f"unknown backend {backend!r}; expected orca, gaussian, or xtb")
        info = {}
    if not input_path.is_file():
        errors.append("input file does not exist or is not a regular file")
    if input_path.suffix.lower() not in INPUT_SUFFIXES.get(key, set()):
        errors.append(f"unsupported input suffix {input_path.suffix!r} for {key}")
    if not work_path.is_dir():
        errors.append("workdir does not exist or is not a directory")
    elif not os.access(work_path, os.W_OK):
        errors.append("workdir is not writable")
    workdir_state = inspect_workdir_state(key, work_path)
    if workdir_state["lock"] is not None:
        claim = workdir_state["lock"]
        holder = claim.get("owner") or "unknown owner"
        backend_of_claim = claim.get("backend") or "unknown backend"
        errors.append(
            f"workdir already claimed by one live job (owner={holder}, backend={backend_of_claim}); "
            "one job per workdir is mandatory - release the claim only after that job ends")
    if workdir_state["run_products"]:
        errors.append(
            "workdir already contains engine run products ("
            + ", ".join(workdir_state["run_products"])
            + "); a second run in the same directory can corrupt them - use a fresh workdir "
              "or quarantine_run_products() first")
    if info and info["readiness"]["state"] != "ready_to_plan":
        errors.extend(info["readiness"]["reasons"])
    allowed = {"nodes", "ppn", "walltime", "job_name", "scheduler", "script", "dry_run"}
    unknown = sorted(set(params) - allowed)
    if unknown:
        errors.append("unsupported planning parameters: " + ", ".join(unknown))
    nodes = _int_param(params, "nodes", 1, 1, 1, errors)
    ppn = _int_param(params, "ppn", 64, 1, 192, errors)
    walltime = params.get("walltime", "2400:00:00")
    if (not isinstance(walltime, str) or not re.fullmatch(r"\d{1,4}:\d{2}:\d{2}", walltime)
            or any(int(part) > limit for part, limit in zip(walltime.split(":"), (9999, 59, 59)))):
        errors.append("walltime must have HH:MM:SS form")
    job_name = params.get("job_name", key)
    if not isinstance(job_name, str) or not re.fullmatch(r"[A-Za-z0-9_.-]{1,128}", job_name):
        errors.append("job_name may contain only letters, digits, underscore, dot, and hyphen")
    script = params.get("script") or (info.get("script", {}).get("path") if info else None)
    if script is not None and not _executable(script):
        errors.append("selected script is not an executable regular file")
    if script is not None and Path(script).resolve() != Path(DEFAULT_SCRIPTS.get(key, "/nonexistent")).resolve():
        errors.append("script override has unknown semantics; planning blocked until manually validated")
    dry_run = params.get("dry_run", False)
    if not isinstance(dry_run, bool):
        errors.append("dry_run must be boolean")
    warnings.extend(info.get("readiness", {}).get("warnings", []))
    scheduler = params.get("scheduler", "qsub")
    if scheduler != "qsub":
        errors.append("only the site's existing qsub/PBS submission path is supported")
    # Site testing showed qsub -v PATH does not override PBS_O_PATH; -V is
    # required to preserve the tested Gaussian/engine environment.
    argv = ["qsub", "-V", "-N", job_name, "-l", f"nodes={nodes}:ppn={ppn}", "-l", f"walltime={walltime}"]
    environment: dict[str, str] = {}
    preparation: list[str] = []
    if not errors:
        preparation.append(
            f"Acquire the one-job workdir claim before qsub ({WORKDIR_LOCK_NAME}) and release it only "
            "after the job and any conversion finish; never run two jobs in one workdir.")
        if key == "orca":
            expected_name = "orca.inp"
            preparation.append(f"Stage the approved ORCA input as {work_path / expected_name}; the script ignores arguments.")
        elif key == "gaussian":
            expected_name = input_path.name
            preparation.append("Ensure exactly one .gjf/.com file is present in the PBS workdir; use a fresh isolated workdir.")
        else:
            expected_name = input_path.name
            environment["XTB_INPUT"] = input_path.name
            argv.extend(["-v", f"XTB_INPUT={input_path.name}"])
            preparation.append("Keep XTB_INPUT as the basename relative to the PBS workdir; pass geometry and options via the existing script.")
        if input_path.resolve() != (work_path / expected_name).resolve():
            preparation.append(f"Copy, do not move, {input_path} to {work_path / expected_name} before submission.")
    argv.append(str(script))
    if errors:
        preparation.append("Do not submit until validation_errors are resolved.")
    if key == "gaussian" and work_path.is_dir():
        actual_inputs = {path.name for pattern in ("*.gjf", "*.com") for path in work_path.glob(pattern)}
        staged_inputs = actual_inputs | {input_path.name}
        if len(staged_inputs) > 1:
            errors.append("Gaussian workdir would contain multiple .gjf/.com inputs after staging; use a fresh isolated workdir")
    if key == "gaussian" and info:
        warnings.append("Gaussian compute-node PATH must contain g16; -V preserves the submitting environment (qsub -v PATH alone is insufficient on this site)")
    if key == "orca" and info:
        warnings.append("ORCA's script uses a serial invocation despite requesting 64 cores; no MPI launcher is used")
    if key == "xtb" and info:
        warnings.extend(["XTB_OPTIONS_STRING is whitespace-split; do not use it for arguments containing spaces",
                         "Use a fresh xTB workdir or explicit XTB_INPUT; generated .mol files can otherwise create geometry ambiguity"])
    output_file = None
    if not errors:
        preparation.append(
            f"Acquire the one-job workdir claim before qsub ({WORKDIR_LOCK_NAME}) and release it only "
            "after the job and any conversion finish; never run two jobs in one workdir.")
        if key == "orca":
            output_file = str(work_path / "orca.out")
        elif key == "gaussian":
            selected_name = Path(_prospective_gaussian_inputs(work_path, input_path)[0])
            output_file = str(work_path / (selected_name.stem + ".out"))
        else:
            stem = input_path.stem
            output_file = str(work_path / ("xtb.out" if input_path.name == "coord" or not stem else stem + ".xtb.out"))
    readiness = {
        "state": "blocked" if errors else "planned_not_submitted",
        "verified_runnable": False,
        "submitted": False,
        "reasons": errors,
    }
    return {
        "schema_version": SCHEMA_VERSION, "backend": key,
        "input_file": str(input_path.resolve()), "workdir": str(work_path.resolve()),
        "script": str(Path(script).resolve()) if script else None,
        "binary": info.get("software", {}).get("path"), "version": info.get("software", {}).get("version"),
        "version_source": info.get("software", {}).get("version_source"),
        "params": params, "validation_errors": errors, "warnings": sorted(set(warnings)),
        "readiness": readiness,
        "workdir_state": workdir_state,
        "submission": {"cwd": str(work_path.resolve()), "argv": argv,
                       "command": " ".join(argv), "env": environment,
                       "uses_existing_script": True, "preserve_environment": True, "dry_run": dry_run,
                       "requires_workdir_lock": True, "workdir_lock_path": str(workdir_lock_path(work_path))},
        "expected_outputs": {"engine_stdout": output_file, "scheduler_log": {"value": None, "established": False, "note": "Unknown until submission; verify scheduler output after job creation"}, "scheduler_log_established": False},
        "preparation": preparation,
        "notes": ["Planning only: no files were copied, no engine was run, and no PBS job was submitted.",
                  "dry_run is recorded planning metadata, not a qsub --dry-run claim; the existing PBS scripts have no such guard."],
    }


if __name__ == "__main__":  # small dependency-free inspection entry point
    print(json.dumps(discover_backends(), indent=2, ensure_ascii=False))

"""Prompt-driven Multiwfn ALIE (average local ionization energy) surface analysis.

Public API::

    analyze_alie(input_path, upstream_log=None, params=None,
                 threads=8, output_dir=None) -> dict

Why a separate driver
---------------------
:mod:`multiwfn_agent.runner` implements a frozen v1 recipe set (ADCH/AIM/ESP)
and its menu plans are prompt-gated and version-checked.  Multiwfn's ALIE
mapped-function selection (surface option 2 -> 2) is not part of that set, so
this module reuses the *proven* PTY prompt/state-machine pattern and the
provenance/guardrail helpers instead of editing the runner.

Scientific defaults
-------------------
* isosurface: electron density, rho = 0.001 electron/bohr^3 (vdW surface);
* grid spacing: 0.25 Bohr.

Selecting ALIE in Multiwfn silently resets the grid spacing to 0.2 Bohr, so the
spacing is re-applied *after* the mapped function is chosen.

Per-extremum area
-----------------
``surfanalysis.txt`` contains only value/position for each extremum, no area.
Post-processing option 15 (basin-like partition) attributes every surface
triangle to the extremum reached by steepest ascent and prints an area per
basin.  That basin area is what ``area`` records (``area_method`` says so), and
it is *not* the area of a connected region above a threshold (option 14) nor a
reaction cross-section.
"""
from __future__ import annotations

import argparse
import errno
import json
import math
import os
import pty
import re
import select
import shutil
import signal
import subprocess
import time
import uuid
from pathlib import Path
from typing import Any

from . import guardrails
from .provenance import ESP_SURFACE_CITATION, citations, sha256_file, write_manifest
from .runner import build_version, fingerprint, resolve_binary

BOHR_TO_ANGSTROM = 0.529177210903
DEFAULT_RHO = 0.001
DEFAULT_GRID_SPACING_BOHR = 0.25
EXPECTED_VERSION = "2026.12.3"

MENU_PATH: dict[str, Any] = {
    "main": 12,                      # Quantitative molecular surface analysis
    "surface_definition": 1,         # 1 = isosurface of electron density
    "isovalue": DEFAULT_RHO,
    "mapped_function_menu": 2,       # select mapped function
    "mapped_function": 2,            # Average local ionization energy (ALIE)
    "grid_spacing": DEFAULT_GRID_SPACING_BOHR,
    "start": 0,
    "post_processing_export_extrema": 1,   # surfanalysis.txt
    "post_processing_basin_area": 15,      # per-extremum basin area
}

_NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?"
_EXTREME = re.compile(
    rf"^\s*(\*)?\s*(\d+)\s+({_NUMBER})\s+({_NUMBER})\s+({_NUMBER})"
    rf"\s+({_NUMBER})\s+({_NUMBER})\s+({_NUMBER})\s*$"
)
_BASIN = re.compile(
    rf"^\s*(Minimum|Maximum)\s*(\d+)\s+N_vert:\s*(\d+)\s*,\s*({_NUMBER})\s*Angstrom\^2"
    rf"\s+Avg\. value:\s*({_NUMBER})\s*a\.u\."
)
_SURFACE_MENU = "Quantitative Molecular Surface Analysis"
_POST_MENU = "Post-processing menu"

_ALLOWED_PARAMS = {
    "rho", "surface_isovalue", "grid_spacing_bohr", "timeout", "binary",
    "compute_extrema_areas", "conversion", "claim_use", "allow_approximate",
}

LIMITATIONS = [
    "ALIE is a local electron-binding energy on the chosen rho isosurface; it is not an atomic charge, a bond order, a reaction rate, or a whole-molecule IP.",
    "Per-extremum area is Multiwfn's basin area (post-processing option 15): triangles whose three vertices do not share one basin are excluded, so basin areas do not sum exactly to the total isosurface area.",
    "Multiwfn's basin partition walks uphill in |value|, so it terminates only at surface maxima. ALIE is positive everywhere, so ALIE minima (the chemically interesting easily-ionized sites) have no basin area: their `area` is null. A connected-region area around a minimum would need post-processing option 14 with an explicit criterion, which is a modelling choice this driver does not make.",
    "No grid-spacing or isovalue convergence study is performed; extremum values, positions and counts depend on both, and on the quality of the upstream wavefunction (virtual orbitals are required).",
    "Extrema on the rho=0.001 envelope can sit above bonds or lone pairs; assigning them to atoms or to sigma/pi character requires a separate analysis.",
]


# --------------------------------------------------------------------------- #
# Parameter handling
# --------------------------------------------------------------------------- #
def _positive(params: dict[str, Any], key: str, default: float) -> float:
    value = params.get(key, default)
    if isinstance(value, bool):
        raise ValueError(f"{key} must be a finite positive number")
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{key} must be a finite positive number") from exc
    if not math.isfinite(result) or result <= 0:
        raise ValueError(f"{key} must be a finite positive number")
    return result


def normalize_parameters(params: dict[str, Any] | None) -> dict[str, Any]:
    """Validate caller parameters and return the exact effective settings."""
    if params is None:
        params = {}
    if not isinstance(params, dict):
        raise ValueError("params must be a dictionary")
    unknown = set(params) - _ALLOWED_PARAMS
    if unknown:
        raise ValueError(f"unknown ALIE parameters: {', '.join(sorted(unknown))}")
    rho = _positive(params, "rho", DEFAULT_RHO)
    if "surface_isovalue" in params:
        alias = _positive(params, "surface_isovalue", rho)
        if "rho" in params and alias != rho:
            raise ValueError("rho and surface_isovalue disagree")
        rho = alias
    spacing = _positive(params, "grid_spacing_bohr", DEFAULT_GRID_SPACING_BOHR)
    timeout = _positive(params, "timeout", 300)
    for key in ("compute_extrema_areas", "allow_approximate"):
        if key in params and not isinstance(params[key], bool):
            raise ValueError(f"{key} must be boolean")
    if params.get("conversion") is not None and not isinstance(params["conversion"], (str, os.PathLike)):
        raise ValueError("conversion must be a path")
    if params.get("binary") is not None and not isinstance(params["binary"], (str, os.PathLike)):
        raise ValueError("binary must be a path")
    return {
        "rho": rho,
        "grid_spacing_bohr": spacing,
        "timeout": timeout,
        "compute_extrema_areas": params.get("compute_extrema_areas", True),
        "conversion": str(params["conversion"]) if params.get("conversion") else None,
        "binary": str(params["binary"]) if params.get("binary") else None,
    }


def build_plan(settings: dict[str, Any]) -> list[tuple[str, str]]:
    """Return the ordered (expected prompt, response) recipe for one run."""
    steps: list[tuple[str, str]] = [
        ("Main function menu", "12"),
        # Surface definition: electron-density isosurface at the requested rho.
        (_SURFACE_MENU, "1"),
        ("How to define the surface to be analyzed?", "1"),
        ("Input the isovalue for defining the isosurface", f"{settings['rho']:g}"),
        # Mapped function: ALIE (this resets Multiwfn's internal grid spacing).
        (_SURFACE_MENU, "2"),
        ("Select to real space function to be mapped", "2"),
        # Re-apply the requested grid spacing after the ALIE reset.
        (_SURFACE_MENU, "3"),
        ("Input a value (in Bohr), e.g. 0.2", f"{settings['grid_spacing_bohr']:g}"),
        (_SURFACE_MENU, "0"),
        # Post-processing: export extrema, optionally compute basin areas.
        (_POST_MENU, "1"),
    ]
    if settings["compute_extrema_areas"]:
        steps.append(("Results have been outputted to surfanalysis.txt", "15"))
    steps.extend([
        (_POST_MENU, "-1"),
        (_SURFACE_MENU, "-1"),
        ("Main function menu", "q"),
    ])
    return steps


# --------------------------------------------------------------------------- #
# Parsers (pure; no filesystem or subprocess access)
# --------------------------------------------------------------------------- #
def parse_surfanalysis(text: str) -> dict[str, Any]:
    """Parse Multiwfn's ``surfanalysis.txt`` extrema tables.

    Values are read in the units Multiwfn prints: a.u., eV, kcal/mol and
    Angstrom.  Bohr coordinates are derived with the CODATA Bohr radius; the
    Angstrom triple is kept verbatim so it matches the file.
    """
    extrema: list[dict[str, Any]] = []
    kind: str | None = None
    for line in text.splitlines():
        count = re.search(r"Number of surface (minima|maxima):\s*(\d+)", line)
        if count:
            kind = "minimum" if count.group(1) == "minima" else "maximum"
            continue
        match = _EXTREME.match(line)
        if not match or kind is None:
            continue
        star, index, au, ev, kcal, x, y, z = match.groups()
        values = [float(v.replace("D", "E").replace("d", "e")) for v in (au, ev, kcal, x, y, z)]
        if not all(math.isfinite(v) for v in values):
            raise ValueError("non-finite ALIE extremum value in surfanalysis.txt")
        angstrom = values[3:]
        extrema.append({
            "index": int(index),
            "global_extremum": bool(star),
            "kind": kind,
            "value_au": values[0],
            "value_eV": values[1],
            "value_kcal_mol": values[2],
            "coordinates_angstrom": angstrom,
            "coordinates_bohr": [v / BOHR_TO_ANGSTROM for v in angstrom],
            "area": None,
            "area_unit": "angstrom^2",
            "area_method": None,
        })
    declared_min = re.search(r"Number of surface minima:\s*(\d+)", text)
    declared_max = re.search(r"Number of surface maxima:\s*(\d+)", text)
    if declared_min is None or declared_max is None:
        raise ValueError("surfanalysis.txt has no minima/maxima section header")
    minima = sum(item["kind"] == "minimum" for item in extrema)
    maxima = sum(item["kind"] == "maximum" for item in extrema)
    if minima != int(declared_min.group(1)) or maxima != int(declared_max.group(1)):
        raise ValueError(
            "surfanalysis.txt extrema count does not match its declared counts "
            f"(parsed {minima}/{maxima}, declared {declared_min.group(1)}/{declared_max.group(1)})"
        )
    return {
        "extrema": extrema,
        "minimum_count": minima,
        "maximum_count": maxima,
        "mapped_function": "ALIE",
    }


def parse_basin_areas(stdout: str) -> dict[tuple[str, int], dict[str, Any]]:
    """Parse the option-15 basin table: per-extremum area and average value."""
    areas: dict[tuple[str, int], dict[str, Any]] = {}
    for line in stdout.splitlines():
        match = _BASIN.match(line)
        if not match:
            continue
        kind = "minimum" if match.group(1).lower() == "minimum" else "maximum"
        area = float(match.group(4))
        average = float(match.group(5))
        if not (math.isfinite(area) and math.isfinite(average)):
            raise ValueError("non-finite basin area in Multiwfn output")
        areas[(kind, int(match.group(2)))] = {
            "area": area,
            "vertex_count": int(match.group(3)),
            "basin_average_au": average,
        }
    return areas


def parse_surface_statistics(stdout: str) -> dict[str, Any]:
    """Extract global surface area and the global ALIE minimum/maximum/average."""
    area = re.search(
        r"Isosurface area:\s*(\S+)\s+Bohr\^2\s+\(\s*(\S+)\s+Angstrom\^2\)", stdout)
    if area is None:
        raise ValueError("Multiwfn stdout has no isosurface area line")
    extremes = re.search(r"Minimal value:\s*(\S+)\s+eV,\s+Maximal value:\s*(\S+)\s+eV", stdout)
    # Multiwfn prints 'Overall average value:' for ESP and 'Average value:' for
    # ALIE; both carry (a.u., eV[, kcal/mol]).
    average = re.search(
        r"(?:overall )?average value:\s*(\S+)\s+a\.u\.\s*\(\s*(\S+)\s+eV", stdout, re.I)
    variance = re.search(
        r"variance:\s*(\S+)\s+a\.u\.\^2\s+\(\s*(\S+)\s+eV\^2", stdout, re.I)
    values = {
        "area_bohr2": float(area.group(1)),
        "area_angstrom2": float(area.group(2)),
        "global_minimum_eV": float(extremes.group(1)) if extremes else None,
        "global_maximum_eV": float(extremes.group(2)) if extremes else None,
        "surface_average_au": float(average.group(1)) if average else None,
        "surface_average_eV": float(average.group(2)) if average else None,
        "surface_variance_eV2": float(variance.group(2)) if variance else None,
    }
    for key, value in values.items():
        if isinstance(value, float) and not math.isfinite(value):
            raise ValueError(f"non-finite {key} in Multiwfn output")
    return values


# --------------------------------------------------------------------------- #
# Execution
# --------------------------------------------------------------------------- #
def _environment() -> dict[str, Any]:
    """Minimal environment snapshot for the manifest (no credentials)."""
    import platform
    import sys

    keys = ("OMP_NUM_THREADS", "OMP_STACKSIZE", "MKL_NUM_THREADS", "MULTIWFN_BINARY", "LC_ALL", "LANG")
    return {
        "python": sys.version.split()[0],
        "python_executable": sys.executable,
        "platform": platform.platform(),
        "machine": platform.machine(),
        "cwd": os.getcwd(),
        "environment_variables": {key: os.environ[key] for key in keys if key in os.environ},
    }


def _normalise(text: str) -> str:
    text = re.sub(r"\x1b(?:\[[0-?]*[ -/]*[@-~]|\][^\x07]*(?:\x07|\x1b\\))", "", text)
    return re.sub(r"\s+", " ", text.replace("\r", ""))


def _run_pty(
    source: Path,
    workdir: Path,
    settings: dict[str, Any],
    threads: int,
) -> dict[str, Any]:
    """Run the ALIE recipe with the prompt/state-gated PTY driver."""
    executable = resolve_binary(settings.get("binary"))
    copied = workdir / source.name
    shutil.copy2(source, copied)
    settings_text = (
        "; Generated by multiwfn_agent.alie; deterministic per-run settings\n"
        f"  nthreads= {threads} // Parallel thread count\n"
        "  isilent= 1 // Never open interactive plotting windows\n"
    )
    (workdir / "settings.ini").write_text(settings_text, encoding="utf-8")

    plan = build_plan(settings)
    plan_index = 0
    last_response = ""
    search_from = 0
    stdout_bytes = bytearray()
    stderr_bytes = bytearray()
    warnings: list[str] = []
    timed_out = False
    status = "error"
    exit_code: int | None = None
    proc: subprocess.Popen | None = None
    master: int | None = None
    started = time.monotonic()
    deadline = started + settings["timeout"]
    last_output_at = started
    command = [str(executable), str(copied)]
    env = os.environ.copy()
    env.update({
        "OMP_NUM_THREADS": str(threads),
        "OMP_STACKSIZE": "256M",
        "MKL_NUM_THREADS": str(threads),
        "LC_ALL": "C",
        "LANG": "C",
        "TERM": "xterm",
    })
    env.pop("Multiwfnpath", None)
    try:
        master, slave = pty.openpty()
        try:
            proc = subprocess.Popen(
                command, cwd=workdir, env=env, stdin=slave, stdout=slave,
                stderr=subprocess.PIPE, start_new_session=True, close_fds=True,
            )
        finally:
            os.close(slave)
        os.set_blocking(master, False)
        stderr_fd = proc.stderr.fileno()
        os.set_blocking(stderr_fd, False)
        with (workdir / "stdout.txt").open("wb") as live_out, (workdir / "stderr.txt").open("wb") as live_err:
            while True:
                now = time.monotonic()
                if now >= deadline:
                    timed_out = True
                    break
                readable, _, _ = select.select([master, stderr_fd], [], [], min(0.1, deadline - now))
                changed = False
                if master in readable:
                    try:
                        chunk = os.read(master, 65536)
                    except OSError as exc:
                        if exc.errno != errno.EIO:
                            raise
                        chunk = b""
                    if chunk:
                        last_output_at = time.monotonic()
                        stdout_bytes.extend(chunk)
                        live_out.write(chunk)
                        live_out.flush()
                        changed = True
                    elif proc.poll() is not None:
                        break
                if stderr_fd in readable:
                    chunk = os.read(stderr_fd, 65536)
                    if chunk:
                        last_output_at = time.monotonic()
                        stderr_bytes.extend(chunk)
                        live_err.write(chunk)
                        live_err.flush()
                        changed = True
                text = stdout_bytes.decode("utf-8", errors="replace")
                banner = re.search(r"Version\s+(\d{4}\.\d+\.\d+)", text, re.I)
                if banner and banner.group(1) != EXPECTED_VERSION:
                    raise RuntimeError(
                        f"unsupported Multiwfn version {banner.group(1)}; expected {EXPECTED_VERSION}")
                if not changed:
                    # A quiet interval means Fortran reached its READ statement.
                    if plan_index < len(plan) and time.monotonic() - last_output_at >= 0.08:
                        marker, response = plan[plan_index]
                        normalised = _normalise(text)
                        position = normalised.find(_normalise(marker), search_from)
                        if position >= 0:
                            os.write(master, (response + "\n").encode("ascii"))
                            plan_index += 1
                            last_response = response
                            search_from = position + len(_normalise(marker))
                            last_output_at = time.monotonic()
                    continue
                if plan_index < len(plan):
                    marker, response = plan[plan_index]
                    normalised = _normalise(text)
                    position = normalised.find(_normalise(marker), search_from)
                    if position >= 0:
                        os.write(master, (response + "\n").encode("ascii"))
                        plan_index += 1
                        last_response = response
                        search_from = position + len(_normalise(marker))
        if timed_out:
            status = "timeout"
            warnings.append(
                f"watchdog expired after {settings['timeout']:g} s at prompt step {plan_index}/{len(plan)}")
        else:
            exit_code = proc.wait(timeout=5)
            text = stdout_bytes.decode("utf-8", errors="replace")
            normalised = _normalise(text)
            surf_path = workdir / "surfanalysis.txt"
            exported = (
                "Surface analysis finished!" in normalised
                and "Average local ionization energy (ALIE)" in normalised
                and "Results have been outputted to surfanalysis.txt" in normalised
                and surf_path.is_file() and surf_path.stat().st_size > 0
            )
            if exit_code == 0 and plan_index == len(plan) and exported:
                status = "success"
            else:
                warnings.append(
                    f"completion check failed: exit_code={exit_code}, prompts={plan_index}/{len(plan)}, "
                    f"extrema_export={exported}")
    except Exception as exc:  # operational failure: keep raw evidence
        warnings.append(f"{type(exc).__name__}: {exc}")
    finally:
        if proc is not None:
            if proc.poll() is None:
                try:
                    os.killpg(proc.pid, signal.SIGTERM)
                    proc.wait(timeout=2)
                except (ProcessLookupError, subprocess.TimeoutExpired):
                    try:
                        os.killpg(proc.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    proc.wait(timeout=5)
            if proc.stderr:
                try:
                    stderr_bytes.extend(proc.stderr.read() or b"")
                except OSError:
                    pass
                proc.stderr.close()
        if master is not None:
            os.close(master)
        (workdir / "stdout.txt").write_bytes(stdout_bytes)
        (workdir / "stderr.txt").write_bytes(stderr_bytes)

    stdout = stdout_bytes.decode("utf-8", errors="replace")
    banner = re.search(r"Version\s+(\d{4}\.\d+\.\d+)", stdout, re.I)
    version = banner.group(1) if banner else "unknown"
    binary_sha = build_version(str(executable))["binary_sha256"]
    return {
        "status": status,
        "exit_code": exit_code,
        "command": command,
        "stdout_path": str(workdir / "stdout.txt"),
        "stderr_path": str(workdir / "stderr.txt"),
        "version": version,
        "binary_path": str(executable),
        "binary_sha256": binary_sha,
        "build_fingerprint": fingerprint(f"{version}:{binary_sha}"),
        "settings_path": str(workdir / "settings.ini"),
        "settings_sha256": sha256_file(workdir / "settings.ini"),
        "input_sha256": sha256_file(copied),
        "elapsed_seconds": round(time.monotonic() - started, 6),
        "transcript": {
            "driver": "alie-pty-prompt-state-machine-v1",
            "responses": [response for _, response in plan],
            "responses_sent": plan_index,
            "last_response": last_response,
            "success_markers_verified": status == "success",
        },
        "warnings": warnings,
        "_stdout_text": stdout,
    }


# --------------------------------------------------------------------------- #
# Public API
# --------------------------------------------------------------------------- #
def analyze_alie(
    input_path: str,
    upstream_log: str | None = None,
    params: dict[str, Any] | None = None,
    threads: int = 8,
    output_dir: str | None = None,
) -> dict[str, Any]:
    """Run a Multiwfn ALIE surface-extrema analysis and record provenance.

    ``input_path`` must be a wavefunction with occupied *and* virtual orbitals
    (ALIE needs the virtual space).  When ``upstream_log`` is given it must be
    an ORCA/Gaussian log that is normally terminated and geometrically bound to
    this wavefunction; otherwise the analysis is refused.

    Returns a JSON-safe dict with ``status`` in ``success``/``error``/``timeout``,
    the parsed ``extrema`` (value_eV, value_kcal_mol, coordinates, kind, area),
    global surface statistics, artifact hashes and manifest path.
    """
    started = time.monotonic()
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError("threads must be a positive integer")
    settings = normalize_parameters(params)
    source = Path(input_path).expanduser().resolve()
    if not source.is_file():
        raise FileNotFoundError(f"input wavefunction not found: {source}")

    # Reuse the established surface validator. ALIE shares the two scientific
    # knobs it checks (rho, grid spacing); the frozen v1 API has no 'alie'
    # label, so the ESP surface path is used and that choice is recorded.
    validation = guardrails.validate_input(
        source,
        "esp",
        {
            "grid_spacing_bohr": settings["grid_spacing_bohr"],
            "surface_isovalue": settings["rho"],
            "timeout": settings["timeout"],
            "threads": threads,
            "claim_use": (params or {}).get("claim_use", "quantitative"),
            "allow_approximate": (params or {}).get("allow_approximate", False),
        },
        upstream_log=upstream_log,
        conversion=settings["conversion"],
    )
    metadata = validation.pop("metadata", {}) or {}
    upstream = metadata.get("upstream_log") or {}
    warnings = [str(item) for item in validation.get("warnings") or []]
    errors = [str(item) for item in validation.get("errors") or []]

    if upstream_log is not None:
        if not upstream.get("format"):
            errors.append(
                "supplied upstream log is unreadable or not a recognized ORCA/Gaussian output; "
                "refusing to run with unverified provenance")
        elif not upstream.get("termination_verified"):
            errors.append("supplied upstream log is not normally terminated; ALIE analysis is refused")

    base = Path(output_dir or (Path.cwd() / "runs" / "alie")).expanduser().resolve()
    workdir = base / f"alie-{time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())}-{uuid.uuid4().hex[:10]}"
    workdir.mkdir(parents=True, exist_ok=False)

    result: dict[str, Any] = {
        "analysis": "alie",
        "status": "error",
        "workdir": str(workdir),
        "input_path": str(source),
        "input_metadata": metadata,
        "upstream_log_path": str(upstream_log) if upstream_log else None,
        "upstream_log": upstream,
        "parameters": {key: value for key, value in settings.items() if key != "binary"},
        "threads": threads,
        "menu_path": {**MENU_PATH,
                      "isovalue": settings["rho"],
                      "grid_spacing": settings["grid_spacing_bohr"]},
        "validation": {
            "validator": "guardrails.validate_input",
            "analysis_label_used": "esp",
            "note": "ALIE shares the ESP surface validator's rho/grid-spacing checks; the v1 API has no 'alie' label.",
            "ok": bool(validation.get("ok")) and not errors,
        },
        "warnings": warnings,
        "limitations": LIMITATIONS,
    }

    if errors:
        result["errors"] = errors
    else:
        run = _run_pty(source, workdir, settings, threads)
        stdout_text = run.pop("_stdout_text")
        result.update(run)
        if run["status"] == "success":
            try:
                extrema = parse_surfanalysis(
                    (workdir / "surfanalysis.txt").read_text(encoding="utf-8", errors="replace"))
                statistics = parse_surface_statistics(stdout_text)
            except ValueError as exc:
                result["status"] = "error"
                result["warnings"].append(f"parsing failed: {exc}")
            else:
                if settings["compute_extrema_areas"]:
                    basins = parse_basin_areas(stdout_text)
                    missing = 0
                    for item in extrema["extrema"]:
                        basin = basins.get((item["kind"], item["index"]))
                        if basin is None:
                            missing += 1
                            continue
                        item["area"] = basin["area"]
                        item["area_method"] = "basin area (Multiwfn post-processing option 15)"
                        item["basin_vertex_count"] = basin["vertex_count"]
                        item["basin_average_au"] = basin["basin_average_au"]
                    if missing:
                        result["warnings"].append(
                            f"{missing} of {len(extrema['extrema'])} extrema have no basin row; area left null. "
                            "Multiwfn's option-15 partition walks uphill in |value| and therefore terminates at "
                            "maxima, so minima of an all-positive mapped function such as ALIE get no basin "
                            "area; a connected-region area around a minimum needs post-processing option 14 "
                            "with an explicit criterion, which this driver does not automate.")
                statistics["basin_areas_sum_angstrom2"] = (
                    sum(item["area"] for item in extrema["extrema"] if item["area"] is not None)
                    if settings["compute_extrema_areas"] else None)
                result["extrema"] = extrema["extrema"]
                result["summary"] = {
                    **statistics,
                    "minimum_count": extrema["minimum_count"],
                    "maximum_count": extrema["maximum_count"],
                    "mapped_function": "ALIE",
                    "rho": settings["rho"],
                    "grid_spacing_bohr": settings["grid_spacing_bohr"],
                }

    result["elapsed_seconds"] = round(time.monotonic() - started, 6)
    result["json_path"] = str(workdir / "alie.json")
    result["manifest_path"] = str(workdir / "manifest.json")
    (workdir / "alie.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    artifacts: list[dict[str, Any]] = []
    for path in sorted(workdir.iterdir()):
        if not path.is_file() or path.name == "manifest.json":
            continue
        kind = "analysis_output"
        if path.name == source.name:
            kind = "input"
        elif path.name == "surfanalysis.txt":
            kind = "surface_extrema"
        elif path.name in {"surfbasin.pdb", "selsurf.pqr"}:
            kind = "surface_region"
        elif path.name in {"stdout.txt", "stderr.txt"}:
            kind = path.stem
        elif path.name == "settings.ini":
            kind = "settings"
        elif path.name == "alie.json":
            kind = "parsed_result"
        artifacts.append({"path": str(path), "sha256": sha256_file(path),
                          "bytes": path.stat().st_size, "kind": kind})
    result["artifacts"] = artifacts
    # alie.json is written before the manifest, so its recorded hash stays valid.
    (workdir / "alie.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for item in artifacts:
        if item["path"] == result["json_path"]:
            item["sha256"] = sha256_file(result["json_path"])
            item["bytes"] = Path(result["json_path"]).stat().st_size

    task_parameters = {key: value for key, value in settings.items() if key != "binary"}
    settings_path = result.get("settings_path")
    settings_record: dict[str, Any] | None = None
    if settings_path and Path(settings_path).is_file():
        settings_record = {
            "path": settings_path,
            "sha256": sha256_file(settings_path),
            "bytes": Path(settings_path).stat().st_size,
            "kind": "settings",
            "content": Path(settings_path).read_text(encoding="utf-8"),
        }
    manifest = {
        "schema_version": "1.0",
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "analysis": "alie",
        "software": {
            "name": "Multiwfn",
            "multiwfn_version": result.get("version", "unknown"),
            "version": result.get("version", "unknown"),
            "build_fingerprint": result.get("build_fingerprint"),
            "binary_path": result.get("binary_path"),
            "binary_sha256": result.get("binary_sha256"),
            "binary_bytes": (Path(result["binary_path"]).stat().st_size
                             if result.get("binary_path") else None),
        },
        "input": {
            "path": str(source),
            "sha256": sha256_file(source),
            "bytes": source.stat().st_size,
            "kind": source.suffix.lower().lstrip("."),
            "metadata": metadata,
            "upstream_log": upstream or None,
        },
        "task": {
            "analysis": "alie",
            "input_path": str(source),
            "parameters": task_parameters,
            "units": {
                "rho": "electron_density_au",
                "grid_spacing_bohr": "bohr",
                "timeout": "seconds",
                "threads": "count",
                "value_au": "hartree",
                "value_eV": "eV",
                "value_kcal_mol": "kcal/mol",
                "coordinates_bohr": "bohr",
                "coordinates_angstrom": "angstrom",
                "area": "angstrom^2",
            },
            "menu_paths": result["menu_path"],
            "timeout": settings["timeout"],
            "threads": threads,
            "binary_path": result.get("binary_path"),
            "settings_path": result.get("settings_path"),
            "command": result.get("command"),
            "policy": {
                "claim_use": (params or {}).get("claim_use", "quantitative"),
                "allow_approximate": (params or {}).get("allow_approximate", False),
            },
        },
        "settings_sha256": result.get("settings_sha256"),
        "settings": settings_record,
        "environment": _environment(),
        "result": {
            "status": result["status"],
            "json_path": result["json_path"],
            "errors": result.get("errors"),
            "summary": result.get("summary"),
            "extrema": result.get("extrema"),
        },
        "artifacts": artifacts,
        "warnings": list(dict.fromkeys(result["warnings"])),
        "limitations": LIMITATIONS,
        "citations": citations() + [dict(ESP_SURFACE_CITATION)],
        "raw_output_paths": {
            "stdout": result.get("stdout_path"),
            "stderr": result.get("stderr_path"),
            "workdir": str(workdir),
        },
        "reproducibility": {
            "task": None,  # replaced below by the identical task object
            "settings_sha256": result.get("settings_sha256"),
            "note": (
                "Replay menu_paths/parameters and verify every SHA-256 hash. "
                "Hash/metadata verification only: no numerical re-execution or "
                "scientific convergence claim is implied."),
        },
    }
    manifest["reproducibility"]["task"] = manifest["task"]
    write_manifest(workdir / "manifest.json", manifest)
    result["manifest_written"] = True
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Multiwfn ALIE (average local ionization energy) surface extrema")
    parser.add_argument("input_path", help="wavefunction (.molden/.fchk/.wfn/.wfx)")
    parser.add_argument("--upstream-log", help="ORCA .out / Gaussian .log of the same job")
    parser.add_argument("--conversion", help="conversion.sha256 record binding the wavefunction to its source")
    parser.add_argument("--rho", type=float, default=DEFAULT_RHO)
    parser.add_argument("--grid-spacing-bohr", type=float, default=DEFAULT_GRID_SPACING_BOHR)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--timeout", type=float, default=300)
    parser.add_argument("--output-dir")
    parser.add_argument("--no-extrema-areas", action="store_true",
                        help="skip post-processing option 15 (area stays null)")
    parser.add_argument("--binary", help="Multiwfn executable (default: resolved vendor build)")
    args = parser.parse_args(argv)
    params: dict[str, Any] = {
        "rho": args.rho,
        "grid_spacing_bohr": args.grid_spacing_bohr,
        "timeout": args.timeout,
        "compute_extrema_areas": not args.no_extrema_areas,
    }
    if args.conversion:
        params["conversion"] = args.conversion
    if args.binary:
        params["binary"] = args.binary
    result = analyze_alie(args.input_path, upstream_log=args.upstream_log,
                          params=params, threads=args.threads,
                          output_dir=args.output_dir)
    print(json.dumps(result, indent=2, allow_nan=False))
    return 0 if result["status"] == "success" else 1


if __name__ == "__main__":
    raise SystemExit(main())

"""Reproducible Mayer, Wiberg and Laplacian bond orders via Multiwfn 9.

All unique off-diagonal atom pairs are exported to JSON. ``bonds=None`` means
all pairs; a sequence of 1-based pairs selects/reorders the returned bonds.
The full matrices are retained in each method's ``methods`` mapping.
"""
from __future__ import annotations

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
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Sequence

from . import guardrails, provenance
from .runner import build_version, resolve_binary, sha256_file

ANALYSIS = "bond_metrics"
SCHEMA_VERSION = "1.0"
METHODS = ("mayer", "wiberg", "lbo")
MATRIX_LABELS = {"mayer": "Bond order matrix", "wiberg": "Bond order matrix", "lbo": "Laplacian bond order matrix"}
MAIN_MENU = "Main function menu"
BOND_MENU = "Bond order analysis"
MATRIX_PROMPT = "If outputting bond order matrix to bndmat.txt in current folder? (y/n)"
NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?"
ROW_RE = re.compile(rf"^\s*(\d+)\s+({NUMBER}(?:\s+{NUMBER}){{0,4}})\s*$")


def normalize_bonds(bonds: Sequence[Sequence[int]] | None, atom_count: int | None = None) -> list[list[int]] | None:
    """Validate/canonicalize distinct 1-based pairs; None means all pairs."""
    if bonds is None:
        return None
    if isinstance(bonds, (str, bytes, Mapping)):
        raise ValueError("bonds must be a sequence of 1-based (i,j) pairs")
    result, seen = [], set()
    for pair in bonds:
        if isinstance(pair, (str, bytes, Mapping)):
            raise ValueError("each bond must be a sequence of two atom indices")
        values = list(pair)
        if len(values) != 2 or any(isinstance(x, bool) or not isinstance(x, int) for x in values):
            raise ValueError("each bond must contain exactly two integer atom indices")
        i, j = sorted(values)
        if i < 1 or j < 1 or i == j:
            raise ValueError("bond indices must be distinct positive 1-based integers")
        if atom_count is not None and (i > atom_count or j > atom_count):
            raise ValueError(f"bond {(i, j)} exceeds atom count {atom_count}")
        if (i, j) not in seen:
            result.append([i, j])
            seen.add((i, j))
    return result


def parse_bond_matrix(text: str, atom_count: int, expected_label: str = "Bond order matrix") -> dict[tuple[int, int], float]:
    """Parse Multiwfn Gaussian-style 5-column frames into off-diagonal pairs."""
    if expected_label not in text:
        raise ValueError(f"missing matrix label {expected_label!r}")
    lines = text.splitlines()
    start = next(i for i, line in enumerate(lines) if expected_label in line) + 1
    header, records, dimension, frame = [], {}, None, 0
    for raw in lines[start:]:
        line = raw.strip()
        if not line or line.startswith("Note"):
            if records:
                break
            continue
        fields = line.split()
        if fields and all(re.fullmatch(r"\d+", token) for token in fields):
            new_header = [int(token) for token in fields]
            if header:
                frame += 1
                if frame * 5 >= atom_count:
                    break  # next matrix in open-shell output, or EOF
            header = new_header
            continue
        match = ROW_RE.match(line)
        if not match or not header:
            if re.search(rf"\b(?:nan|[-+]?inf(?:inity)?)\b", line, re.I):
                raise ValueError("non-finite bond order in matrix")
            raise ValueError(f"unrecognized bndmat.txt line: {line!r}")
        row_index = int(match.group(1))
        values = [float(token.replace("D", "E").replace("d", "e")) for token in match.group(2).split()]
        if len(values) > len(header):
            raise ValueError("matrix row has more values than its column header")
        if any(not math.isfinite(value) for value in values):
            raise ValueError("non-finite bond order in matrix")
        records.setdefault(row_index, {}).update(zip(header[:len(values)], values))
    if not records:
        raise ValueError("bond order matrix has no numeric rows")
    dimension = dimension or max(header + list(records))
    if dimension != atom_count or len(records) != atom_count:
        raise ValueError(f"matrix dimension {dimension}/{len(records)} != atom count {atom_count}")
    if any(row not in records or row not in records[row] for row in range(1, atom_count + 1)):
        raise ValueError("bond order matrix is incomplete")
    result = {}
    for i in range(1, atom_count + 1):
        for j in range(i + 1, atom_count + 1):
            if j not in records[i]:
                raise ValueError(f"missing matrix entry {i},{j}")
            a, b = records[i][j], records[j][i]
            if not math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-10):
                raise ValueError(f"asymmetric bond order matrix entry {i},{j}")
            result[(i, j)] = a
    return result


def _plan(method: str = "mayer") -> list[tuple[str, str]]:
    """One independent native session per bond-order method."""
    code = {"mayer": "1", "wiberg": "3", "lbo": "8"}[method]
    completion = ("Done, bond order matrix has been outputted to bndmat.txt" if method == "lbo"
                  else "Result have been outputted to bndmat.txt")
    return [(MAIN_MENU, "9"), (BOND_MENU, code), (MATRIX_PROMPT, "y"),
            (completion, "0"), (MAIN_MENU, "q")]


def _normalise(text: str) -> str:
    text = re.sub(r"\x1b(?:\[[0-?]*[ -/]*[@-~]|\][^\x07]*(?:\x07|\x1b\\))", "", text)
    return re.sub(r"\s+", " ", text.replace("\r", ""))


def _settings(threads: int) -> str:
    return ("; Generated by multiwfn_agent.bond_metrics\n"
            f"  nthreads= {threads}\n  isilent= 1\n"
            "  iautointgrid= 1\n  bndordthres= 0.05\n")


def _execute_single(input_path: str | Path, workdir: Path, method: str, threads: int = 8,
                     timeout: float = 300, binary: str | None = None) -> dict[str, Any]:
    """Run one method in a fresh absolute-path sandbox with incremental logs."""
    source, workdir = Path(input_path).resolve(), Path(workdir).expanduser().resolve()
    workdir.mkdir(parents=True, exist_ok=False)
    copied = workdir / source.name
    shutil.copy2(source, copied)
    settings_path = workdir / "settings.ini"
    settings_path.write_text(_settings(threads), encoding="utf-8")
    executable = resolve_binary(binary)
    version = build_version(str(executable))
    plan = _plan(method)
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS=str(threads), MKL_NUM_THREADS=str(threads),
               OMP_STACKSIZE="256M", LC_ALL="C", LANG="C", TERM="xterm")
    env.pop("Multiwfnpath", None)
    output, errors = bytearray(), bytearray()
    terminal_path = workdir / "terminal.txt"
    plan_index, exit_code, status = 0, None, "error"
    started = time.monotonic()
    master, slave = pty.openpty()
    try:
        proc = subprocess.Popen([str(executable), str(copied)], cwd=workdir, env=env,
                                stdin=slave, stdout=slave, stderr=subprocess.PIPE,
                                start_new_session=True, close_fds=True)
    finally:
        os.close(slave)
    os.set_blocking(master, False)
    os.set_blocking(proc.stderr.fileno(), False)
    search_from, last_output_at = 0, time.monotonic()
    deadline = started + timeout

    def matched_prompt() -> tuple[str, str, int] | None:
        text = _normalise(output.decode("utf-8", errors="replace"))
        if plan_index >= len(plan):
            return None
        marker, response = plan[plan_index]
        position = text.find(_normalise(marker), search_from)
        if position < 0:
            return None
        tail = text[position:]
        if marker == MATRIX_PROMPT and tail.strip() != _normalise(marker).strip():
            return None
        if marker == MAIN_MENU and "300 Other functions (Part 3)" not in tail:
            return None
        if marker == BOND_MENU and "20 Bond order density (BOD) and natural adaptive orbital (NAdO) analyses" not in tail:
            return None
        return marker, response, position

    try:
        while True:
            now = time.monotonic()
            if now >= deadline:
                status = "timeout"
                break
            readable, _, _ = select.select([master, proc.stderr.fileno()], [], [], min(0.1, max(0.001, deadline - now)))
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
                    output.extend(chunk)
                    terminal_path.write_bytes(output)
                    changed = True
                elif proc.poll() is not None:
                    break
            if proc.stderr.fileno() in readable:
                chunk = os.read(proc.stderr.fileno(), 65536)
                if chunk:
                    last_output_at = time.monotonic()
                    errors.extend(chunk)
                    changed = True
            if not changed and time.monotonic() - last_output_at >= 0.08:
                match = matched_prompt()
                if match is not None:
                    marker, response, position = match
                    os.write(master, (response + "\n").encode("ascii"))
                    plan_index += 1
                    search_from = position + len(_normalise(marker))
                    last_output_at = time.monotonic()
                    if marker.startswith(("Result have been outputted", "Done, bond order matrix")):
                        matrix = workdir / "bndmat.txt"
                        if not matrix.is_file():
                            raise RuntimeError("native export completion without bndmat.txt")
                        shutil.copy2(matrix, workdir / f"{method}_bndmat.txt")
        if plan_index == len(plan) and status != "timeout":
            try:
                exit_code = proc.wait(timeout=10)
            except subprocess.TimeoutExpired:
                status = "timeout"
            else:
                status = "success" if exit_code == 0 else "error"
        elif status != "timeout":
            status = "error"
    except Exception as exc:
        status = "error"
        errors.extend(f"{type(exc).__name__}: {exc}".encode())
    finally:
        if proc.poll() is None:
            try:
                os.killpg(proc.pid, signal.SIGTERM)
                proc.wait(timeout=2)
            except (ProcessLookupError, subprocess.TimeoutExpired):
                try:
                    os.killpg(proc.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
        if proc.stderr:
            errors.extend(proc.stderr.read() or b"")
            proc.stderr.close()
        os.close(master)
        (workdir / "stdout.txt").write_bytes(output)
        (workdir / "stderr.txt").write_bytes(errors)
        terminal_path.write_bytes(output)
    return {
        "status": status, "exit_code": exit_code, "workdir": str(workdir), "method": method,
        "stdout_path": str(workdir / "stdout.txt"), "stderr_path": str(workdir / "stderr.txt"),
        "terminal_path": str(terminal_path), "settings_path": str(settings_path),
        "settings": settings_path.read_text(), "settings_sha256": sha256_file(settings_path),
        "input_sha256": sha256_file(copied), "version": version, "binary_path": str(executable),
        "binary_sha256": version["binary_sha256"], "build_fingerprint": version["build_fingerprint"],
        "command": [str(executable), str(copied)], "responses": [r for _, r in plan],
        "responses_sent": plan_index, "elapsed_seconds": round(time.monotonic() - started, 6),
    }


def execute_local(input_path: str | Path, workdir: Path, threads: int = 8,
                  timeout: float = 900, binary: str | None = None) -> dict[str, Any]:
    """Run independent Mayer/Wiberg/LBO sessions; retain partial failure evidence."""
    source, workdir = Path(input_path).resolve(), Path(workdir).expanduser().resolve()
    workdir.mkdir(parents=True, exist_ok=False)
    sessions = {}
    for method in METHODS:
        sessions[method] = _execute_single(source, workdir / method, method, threads=threads,
                                           timeout=timeout, binary=binary)
    first = sessions["mayer"]
    required_ok = all(sessions[m]["status"] == "success" for m in ("mayer", "wiberg"))
    status = "success" if required_ok else "error"
    return {
        "status": status, "exit_code": first["exit_code"], "workdir": str(workdir),
        "stdout_path": first["stdout_path"], "stderr_path": first["stderr_path"],
        "terminal_path": first["terminal_path"], "settings_path": first["settings_path"],
        "settings": first["settings"], "settings_sha256": first["settings_sha256"],
        "input_sha256": first["input_sha256"], "version": first["version"],
        "binary_path": first["binary_path"], "binary_sha256": first["binary_sha256"],
        "build_fingerprint": first["build_fingerprint"], "command": first["command"],
        "responses": [r for s in sessions.values() for r in s["responses"][:s["responses_sent"]]],
        "responses_sent": sum(s["responses_sent"] for s in sessions.values()),
        "sessions": sessions, "elapsed_seconds": round(sum(s["elapsed_seconds"] for s in sessions.values()), 6),
    }


def _distance_angstrom(md: Mapping[str, Any], i: int, j: int) -> float | None:
    coordinates = md.get("coordinates")
    if not coordinates or md.get("coordinates_unit") not in {"angstrom", "bohr"}:
        return None
    factor = 0.529177210903 if md["coordinates_unit"] == "bohr" else 1.0
    return math.dist(coordinates[3*(i-1):3*i], coordinates[3*(j-1):3*j]) * factor


def _artifact(path: Path, kind: str) -> dict[str, Any]:
    return {"path": str(path.resolve()), "sha256": sha256_file(path),
            "bytes": path.stat().st_size, "kind": kind}


def analyze_bond_metrics(input_path: str, upstream_log: str | None = None,
                         bonds: Sequence[Sequence[int]] | None = None,
                         threads: int = 8, output_dir: str | None = None) -> dict:
    """Run Mayer/Wiberg and attempt LBO, returning compact evidence and handles.

    Mayer and Wiberg are required for success. LBO is reported independently;
    its failure is an explicit partial result, never fabricated bond orders.
    """
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError("threads must be a positive integer")
    source = Path(input_path).expanduser().resolve()
    if not source.is_file():
        raise FileNotFoundError(f"input wavefunction not found: {source}")
    md = guardrails.inspect_wavefunction(source, upstream_log=upstream_log)
    if not md.get("ok"):
        raise ValueError(f"wavefunction rejected ({md.get('error_code')}): {'; '.join(md.get('errors', []))}")
    if md.get("periodic"):
        raise ValueError("periodic wavefunctions are unsupported for bond-order analysis")
    requested_pairs = normalize_bonds(bonds, md["atom_count"])
    base = Path(output_dir or (Path.cwd() / "runs")).expanduser().resolve()
    workdir = base / f"bondmetrics-{time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())}-{uuid.uuid4().hex[:10]}"
    execution = execute_local(source, workdir, threads=threads)
    result: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION, "analysis": ANALYSIS, "status": execution["status"],
        "input_path": str(source), "upstream_log": str(Path(upstream_log).resolve()) if upstream_log else None,
        "input_metadata": md, "requested_bonds": requested_pairs,
        "selection": "specified" if requested_pairs is not None else "all_unique_pairs",
        "workdir": execution["workdir"], "stdout_path": execution["stdout_path"],
        "stderr_path": execution["stderr_path"], "execution": execution,
        "methods": {}, "bonds": [], "method_status": {m: s["status"] for m, s in execution["sessions"].items()},
        "warnings": list(md.get("parse_warnings", [])),
        "menu_paths": {"mayer": [9, 1, "output bndmat.txt=y"],
                       "wiberg": [9, 3, "output bndmat.txt=y"],
                       "lbo": [9, 8, "output bndmat.txt=y"]},
        "limitations": [
            "Bond orders are method-dependent wavefunction indices, not formal integer bond orders.",
            "LBO uses Becke fuzzy space with modified Tian-Lu radii and Multiwfn's adaptive 45 x 302 grid.",
            "All unique pairs are calculated; geometrically nonbonded pairs may have nonzero indices.",
            "Matrix entries are printed to 8 decimals; LBO does not replace topology or other bonding evidence.",
        ],
    }
    matrices, artifacts = {}, []
    for method in METHODS:
        session = execution["sessions"][method]
        matrix_path = Path(session["workdir"]) / f"{method}_bndmat.txt"
        if session["status"] == "success" and matrix_path.is_file():
            try:
                matrices[method] = parse_bond_matrix(matrix_path.read_text(encoding="utf-8"), md["atom_count"], MATRIX_LABELS[method])
                artifacts.append(_artifact(matrix_path, "bond_order_matrix"))
            except (OSError, ValueError) as exc:
                result["method_status"][method] = "error"
                result["warnings"].append(f"{method} matrix parse failed: {exc}")
        else:
            result["warnings"].append(f"{method} did not complete; no bond orders reported for this method")
    if not all(m in matrices for m in ("mayer", "wiberg")):
        result["status"] = "error"
        result["error"] = "Mayer and Wiberg are required; inspect per-session evidence"
        return result
    pairs = requested_pairs if requested_pairs is not None else [list(pair) for pair in matrices["mayer"]]
    for i, j in pairs:
        values = {method: matrix[(i, j)] for method, matrix in matrices.items()}
        result["bonds"].append({
            "atom_i": i, "atom_j": j, "element_i": md["elements"][i-1], "element_j": md["elements"][j-1],
            "distance_angstrom": _distance_angstrom(md, i, j), "bond_order": values,
            "has_negative_component": any(value < 0 for value in values.values()),
        })
    result["methods"] = {method: {f"{i}-{j}": value for (i, j), value in matrix.items()} for method, matrix in matrices.items()}
    for session in execution["sessions"].values():
        for key, kind in (("stdout_path", "stdout"), ("stderr_path", "stderr"), ("terminal_path", "terminal"), ("settings_path", "settings")):
            artifacts.append(_artifact(Path(session[key]), kind))
    result["artifacts"] = artifacts
    result["version"] = execution["version"]
    result["build_fingerprint"] = execution["build_fingerprint"]
    result["settings_path"] = execution["settings_path"]
    result["settings"] = execution["settings"]
    result["settings_sha256"] = execution["settings_sha256"]
    result_path = workdir / "result.json"
    task = {"analysis": ANALYSIS, "input_path": str(source),
            "parameters": {"mayer": True, "wiberg": True, "lbo": True, "bonds": requested_pairs},
            "units": {"bond_order": "dimensionless", "distance": "angstrom"},
            "menu_paths": result["menu_paths"], "timeout": 900, "threads": threads,
            "binary_path": execution["binary_path"]}
    manifest_result = dict(result, artifacts=artifacts)
    manifest = provenance.make_manifest(manifest_result, task)
    provenance.write_manifest(workdir / "manifest.json", manifest)
    result["manifest_path"] = str(workdir / "manifest.json")
    result_path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    result["artifacts"].append(_artifact(result_path, "result"))
    result["artifacts"].append(_artifact(workdir / "manifest.json", "manifest"))
    return result

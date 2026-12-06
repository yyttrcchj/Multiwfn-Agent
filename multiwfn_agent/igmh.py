"""Finite-molecule IGMH and IRI real-space weak-interaction analyses.

Public entry points accept a wavefunction file containing density/MO data and
return compact JSON-safe dictionaries.  Multiwfn performs the calculation in an
isolated directory; large grids stay on disk and are represented by hashed
artifact handles.  Periodic systems are deliberately unsupported.

Menu evidence: Multiwfn 2026.12.3 ``visweak.f90`` and ``otherfunc.f90``:
* IGMH: main 20 -> 11 -> fragment count/atom lists -> grid -> post 3.
* IRI:   main 20 -> 4 -> grid -> post 3.

The scalar counts are **threshold-selected grid-point counts**, not connected
regions or chemical bond counts.  delta-g has atomic units (a.u.).  The sign
lambda2-rho field is a signed electron density (a.u.).  No energy is inferred
from either field.
"""
from __future__ import annotations

import array
import json
import math
import os
import re
import select
import shutil
import signal
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Sequence

from .guardrails import inspect_wavefunction
from .provenance import citations, make_manifest, sha256_file, write_manifest
from .runner import build_version, fingerprint, resolve_binary

SCHEMA_VERSION = "1.0"
_PARAMETERS = {"grid_quality", "grid_spacing_bohr", "timeout", "dg_threshold", "export_scatter"}
_MENU_PATH = {"igmh": {"main": 20, "weak_interaction": 11, "post_processing": 3}, "iri": {"main": 20, "weak_interaction": 4, "post_processing": 3}}
_IGMH_CITATION = {"key": "igmh_2022", "authors": "Tian Lu and Qinxue Chen", "title": "Visualization analysis of noncovalent interactions using IGMH", "journal": "Journal of Computational Chemistry", "volume": "43", "pages": "539", "year": 2022, "doi": "10.1002/jcc.26812"}
_IRI_CITATION = {"key": "iri_2021", "authors": "Tian Lu and Qinxue Chen", "title": "Interaction Region Indicator (IRI): A Simple Real Space Function Clearly Revealing Both Chemical Bonds and Weak Interactions", "journal": "Chemistry-Methods", "volume": "1", "pages": "231-239", "year": 2021, "doi": "10.1002/cmtd.202100007"}


class WeakInteractionError(RuntimeError):
    """Operational or numerical failure of an IGMH/IRI workflow."""


def _finite(value: Any, name: str) -> float:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a finite number")
    try:
        number = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a finite number") from exc
    if not math.isfinite(number):
        raise ValueError(f"{name} must be a finite number")
    return number


def normalize_fragments(fragments: Sequence[Sequence[int]] | None, atom_count: int | None = None) -> list[list[int]]:
    """Validate exactly two disjoint, ordered, 1-based atom lists.

    An explicit ``None`` is ambiguous (IGMH supports arbitrary fragments), so it
    is rejected rather than silently choosing chemically meaningful fragments.
    """
    if fragments is None:
        raise ValueError("fragments must contain exactly two explicit atom lists")
    if isinstance(fragments, (str, bytes)) or len(fragments) != 2:
        raise ValueError("fragments must contain exactly two atom lists")
    result: list[list[int]] = []
    seen: set[int] = set()
    for group in fragments:
        if isinstance(group, (str, bytes)) or not isinstance(group, Sequence):
            raise ValueError("each fragment must be a sequence of 1-based atom indices")
        if not group:
            raise ValueError("fragments cannot be empty")
        indices: list[int] = []
        for item in group:
            if isinstance(item, bool) or not isinstance(item, int) or item < 1:
                raise ValueError("fragment atom indices must be positive integers")
            if item in seen:
                raise ValueError("fragment atom lists must be disjoint")
            if atom_count is not None and item > atom_count:
                raise ValueError(f"fragment atom index {item} exceeds atom count {atom_count}")
            seen.add(item)
            indices.append(item)
        if indices != sorted(indices):
            raise ValueError("fragment atom indices must be in ascending order")
        result.append(indices)
    return result


def _atom_spec(fragment: Sequence[int]) -> str:
    """Serialize atoms using Multiwfn's comma/range syntax.

    ``1,13`` denotes only atoms 1 and 13; a contiguous list must be written
    ``1-13``.  Noncontiguous runs stay separated by commas.
    """
    if not fragment:
        return ""
    parts: list[str] = []
    start = previous = fragment[0]
    for atom in fragment[1:]:
        if atom == previous + 1:
            previous = atom
            continue
        parts.append(str(start) if start == previous else f"{start}-{previous}")
        start = previous = atom
    parts.append(str(start) if start == previous else f"{start}-{previous}")
    return ",".join(parts)


def _responses(kind: str, fragments: Sequence[Sequence[int]], params: Mapping[str, Any]) -> list[str]:
    answers: list[str] = ["20", "11" if kind == "igmh" else "4"]
    if kind == "igmh":
        answers.extend(["2", _atom_spec(fragments[0]), _atom_spec(fragments[1])])
    quality = params.get("grid_quality", "medium")
    qualities = {"low": "1", "medium": "2", "high": "3"}
    if quality not in qualities:
        raise ValueError("grid_quality must be low, medium, or high")
    spacing = params.get("grid_spacing_bohr")
    if spacing is None:
        answers.append(qualities[quality])
    else:
        spacing = _finite(spacing, "grid_spacing_bohr")
        if spacing <= 0:
            raise ValueError("grid_spacing_bohr must be positive")
        answers.extend(["4", f"{spacing:g}"])
    answers.extend(["3"])
    if params.get("export_scatter", True):
        answers.append("2")
    answers.extend(["0", "0", "q"])
    return answers


def _menu_plan(kind: str, fragments: Sequence[Sequence[int]], params: Mapping[str, Any]) -> list[tuple[str, str]]:
    """Return marker/response pairs in exact Fortran prompt order."""
    answers = iter(_responses(kind, fragments, params))
    plan = [("Main function menu", next(answers)), ("Visual study of weak interaction", next(answers))]
    if kind == "igmh":
        plan.extend([("How many fragments will be defined?", next(answers)), ("Input atom indices for fragment 1", next(answers)), ("Input atom indices for fragment 2", next(answers))])
    plan.append(("Please select a method to set up grid", next(answers)))
    if params.get("grid_spacing_bohr") is None:
        plan.append(("Post-processing menu", next(answers)))
    else:
        plan.extend([("Input the number of grid points or grid spacing in X,Y,Z directions", next(answers)), ("Post-processing menu", next(answers))])
    if params.get("export_scatter", True):
        plan.append(("Post-processing menu", next(answers)))
    # After the last post-processing action: exit post menu, exit weak-interaction
    # menu, then quit the main menu. Each menu reprints its own header.
    plan.extend([("Post-processing menu", next(answers)), ("Visual study of weak interaction", next(answers)), ("Main function menu", next(answers))])
    return plan


def _read_cube(path: str | os.PathLike[str]) -> dict[str, Any]:
    """Stream a Gaussian cube, validating axes, atom table, count and finiteness.

    Returns only header metadata and scalar statistics; grid values are never
    retained in the returned dictionary.
    """
    cube_path = Path(path)
    with cube_path.open("r", encoding="utf-8") as handle:
        title = handle.readline().strip()
        comment = handle.readline().strip()
        try:
            natoms_token, ox, oy, oz = handle.readline().split()
            natoms, origin = int(natoms_token), [float(ox), float(oy), float(oz)]
            axes = []
            dimensions = []
            for _ in range(3):
                count, x, y, z = handle.readline().split()
                dimensions.append(int(count))
                axes.append([float(x), float(y), float(z)])
            atoms = []
            for _ in range(natoms):
                fields = handle.readline().split()
                if len(fields) != 5:
                    raise ValueError(f"invalid atom record in {cube_path.name}")
                atoms.append((int(fields[0]), float(fields[2]), float(fields[3]), float(fields[4])))
        except (ValueError, IndexError) as exc:
            raise WeakInteractionError(f"invalid cube header in {cube_path}: {exc}") from exc
    if natoms < 0 or any(n <= 0 for n in dimensions):
        raise WeakInteractionError(f"invalid cube dimensions/atom count in {cube_path}")
    if not all(math.isfinite(value) for value in origin + [value for axis in axes for value in axis]):
        raise WeakInteractionError(f"nonfinite cube header in {cube_path}")
    count = math.prod(dimensions)
    if count <= 0:
        raise WeakInteractionError(f"invalid cube grid size in {cube_path}")
    minimum = math.inf
    maximum = -math.inf
    nfinite = 0
    nvalues = 0
    with cube_path.open("r", encoding="utf-8") as handle:
        for _ in range(6 + natoms):
            handle.readline()
        for line in handle:
            for token in line.split():
                nvalues += 1
                try:
                    value = float(token)
                except ValueError as exc:
                    raise WeakInteractionError(f"invalid cube value in {cube_path}: {token!r}") from exc
                if not math.isfinite(value):
                    raise WeakInteractionError(f"nonfinite cube value in {cube_path}")
                nfinite += 1
                minimum = min(minimum, value)
                maximum = max(maximum, value)
    if nvalues != count:
        raise WeakInteractionError(f"cube grid size mismatch in {cube_path}: header={count}, values={nvalues}")
    return {
        "path": str(cube_path.resolve()), "title": title, "comment": comment,
        "atom_count": natoms, "atoms": atoms, "origin_bohr": origin,
        "axes_bohr": axes, "dimensions": dimensions, "n_values": nfinite,
        "min": minimum, "max": maximum,
    }


def _index_to_ijk(index: int, dimensions: Sequence[int], order: Sequence[int]) -> list[int]:
    """Map a linear cube-data index to (i,j,k) for a given axis nesting order."""
    outer, middle, inner = order
    first, remainder = divmod(index, dimensions[middle] * dimensions[inner])
    second, third = divmod(remainder, dimensions[inner])
    ijk = [0, 0, 0]
    ijk[outer], ijk[middle], ijk[inner] = first, second, third
    return ijk


def detect_grid_order(rho_values: Sequence[float], cube: Mapping[str, Any], sample: int = 4) -> dict[str, Any]:
    """Determine which axis varies fastest in the cube's data block.

    Gaussian's documented cube order is x-fastest, while Multiwfn's ``outcube``
    writes z-fastest (its reader states the data are in reversed Fortran order).
    Rather than assume either, the ordering is tested on the nuclear cusps: the
    correct nesting places the deepest sign(lambda2)rho points on nuclei.  Only
    the few deepest points are used, because value depth otherwise correlates
    with distance and would favour whichever axis has the smallest spacing.
    """
    import heapq
    import itertools

    dimensions = cube["dimensions"]
    atoms = cube["atoms"]
    bohr_to_angstrom = 0.529177210903
    depths = heapq.nsmallest(sample, range(len(rho_values)), key=lambda index: rho_values[index])
    best: dict[str, Any] | None = None
    for order in itertools.permutations(range(3)):
        distances = []
        for index in depths:
            ijk = _index_to_ijk(index, dimensions, order)
            xyz = [cube["origin_bohr"][axis] + sum(ijk[q] * cube["axes_bohr"][q][axis] for q in range(3)) for axis in range(3)]
            distances.append(min(math.dist(xyz, atom[1:]) for atom in atoms) * bohr_to_angstrom)
        mean = sum(distances) / len(distances)
        if best is None or mean < best["mean_distance_angstrom"]:
            names = "xyz"
            best = {"order": list(order), "fastest_axis": names[order[2]], "mean_distance_angstrom": mean, "max_distance_angstrom": max(distances)}
    assert best is not None
    best["sample_size"] = len(depths)
    best["verified"] = best["max_distance_angstrom"] < 0.5
    best["method"] = "Deepest sign(lambda2)rho points must sit on nuclei; the best of six axis nestings is chosen."
    return best


COVALENT_SCREEN_RHO = -0.1  # Multiwfn visweak post-option 9 cutoff for IRI


def _igmh_summary(sl2r: Mapping[str, Any], dg_inter: Mapping[str, Any], threshold: float, top_n: int = 10) -> dict[str, Any]:
    """Summarize the IGMH delta-g_inter field with sign(lambda2)rho bins.

    Counts are grid points, never connected regions, atoms, bonds, or energies.
    Bins use the sign(lambda2)rho ranges customary in NCI/IGMH discussion.
    """
    if sl2r["dimensions"] != dg_inter["dimensions"] or sl2r["axes_bohr"] != dg_inter["axes_bohr"] or sl2r["origin_bohr"] != dg_inter["origin_bohr"] or sl2r["atoms"] != dg_inter["atoms"]:
        raise WeakInteractionError("paired cube headers/grids are inconsistent")
    rho_values = array.array("d")
    dg_values = array.array("d")
    for path, target in ((sl2r["path"], rho_values), (dg_inter["path"], dg_values)):
        with open(path, encoding="utf-8") as handle:
            for _ in range(6 + sl2r["atom_count"]):
                handle.readline()
            for line in handle:
                target.extend(float(token) for token in line.split())
    if len(rho_values) != len(dg_values) or len(rho_values) != math.prod(sl2r["dimensions"]):
        raise WeakInteractionError("paired cube value counts are inconsistent")
    grid_order = detect_grid_order(rho_values, sl2r)
    counts = {"all_grid_points": len(dg_values), "at_or_above_threshold": 0, "strong_attractive": 0, "moderate_attractive": 0, "weak_vdw": 0, "weak_repulsive": 0, "strong_repulsive": 0}
    selected_rho: list[float] = []
    selected_values: list[float] = []
    peaks: list[tuple[float, float, int]] = []
    for index, (rho, value) in enumerate(zip(rho_values, dg_values)):
        if not math.isfinite(rho) or not math.isfinite(value):
            raise WeakInteractionError("nonfinite paired grid value")
        if value < threshold:
            continue
        counts["at_or_above_threshold"] += 1
        selected_values.append(value)
        selected_rho.append(rho)
        if rho <= -0.02:
            counts["strong_attractive"] += 1
        elif rho <= -0.01:
            counts["moderate_attractive"] += 1
        elif rho < 0.01:
            counts["weak_vdw"] += 1
        elif rho < 0.02:
            counts["weak_repulsive"] += 1
        else:
            counts["strong_repulsive"] += 1
        peaks.append((value, rho, index))
    peaks.sort(reverse=True)
    bohr_to_angstrom = 0.529177210903
    origin = sl2r["origin_bohr"]
    axes = sl2r["axes_bohr"]
    peak_records = []
    for value, rho, index in peaks[:top_n]:
        ijk = _index_to_ijk(index, sl2r["dimensions"], grid_order["order"])
        xyz = [origin[axis] + sum(ijk[q] * axes[q][axis] for q in range(3)) for axis in range(3)]
        peak_records.append({"value": value, "sign_lambda2_rho": rho, "xyz_angstrom": [round(item * bohr_to_angstrom, 4) for item in xyz], "grid_index": ijk})
    return {
        "function": "delta_g_inter",
        "counts": counts,
        "sign_lambda2_rho_range_at_selected": [min(selected_rho), max(selected_rho)] if selected_rho else None,
        "function_range_at_selected": [min(selected_values), max(selected_values)] if selected_values else None,
        "peaks": peak_records,
        "thresholds": {"function_min": threshold, "bins_note": "strong_attractive rho<=-0.02; moderate_attractive -0.02<rho<=-0.01; weak_vdw -0.01<rho<0.01; weak_repulsive 0.01<=rho<0.02; strong_repulsive rho>=0.02"},
        "count_definition": "Grid points with delta-g_inter at or above the stated threshold, binned by sign(lambda2)rho; not connected regions, atoms, bonds, or interaction energies.",
        "grid_order": grid_order,
    }


def _iri_summary(sl2r: Mapping[str, Any], iri: Mapping[str, Any], top_n: int = 10, rho_floor: float = 0.001) -> dict[str, Any]:
    """Summarize IRI inside the density window where interactions actually live.

    IRI diverges in the low-density tail, so a plain "IRI >= isovalue" count is
    dominated by vacuum.  Only points with |sign(lambda2)rho| >= ``rho_floor``
    are classified, points with sign(lambda2)rho <= -0.1 are counted as covalent
    (Multiwfn's own screening rule), and interaction regions are reported as the
    *lowest* IRI points in the attractive weak bin, since IRI minima mark
    interaction regions rather than maxima.
    """
    if sl2r["dimensions"] != iri["dimensions"] or sl2r["axes_bohr"] != iri["axes_bohr"] or sl2r["origin_bohr"] != iri["origin_bohr"] or sl2r["atoms"] != iri["atoms"]:
        raise WeakInteractionError("paired cube headers/grids are inconsistent")
    rho_values = array.array("d")
    iri_values = array.array("d")
    for path, target in ((sl2r["path"], rho_values), (iri["path"], iri_values)):
        with open(path, encoding="utf-8") as handle:
            for _ in range(6 + sl2r["atom_count"]):
                handle.readline()
            for line in handle:
                target.extend(float(token) for token in line.split())
    if len(rho_values) != len(iri_values) or len(rho_values) != math.prod(sl2r["dimensions"]):
        raise WeakInteractionError("paired cube value counts are inconsistent")
    grid_order = detect_grid_order(rho_values, sl2r)
    counts = {"all_grid_points": len(iri_values), "outside_density_window": 0, "covalent_region": 0, "weak_region": 0, "weak_attractive": 0, "weak_vdw": 0, "weak_repulsive": 0}
    minima: dict[str, float] = {}
    candidates: list[tuple[float, float, int]] = []
    for index, (rho, value) in enumerate(zip(rho_values, iri_values)):
        if not math.isfinite(rho) or not math.isfinite(value):
            raise WeakInteractionError("nonfinite paired grid value")
        if rho <= COVALENT_SCREEN_RHO:
            counts["covalent_region"] += 1
            continue
        if abs(rho) < rho_floor:
            counts["outside_density_window"] += 1
            continue
        counts["weak_region"] += 1
        if rho <= -0.01:
            counts["weak_attractive"] += 1
            label = "weak_attractive"
        elif rho < 0.01:
            counts["weak_vdw"] += 1
            label = "weak_vdw"
        else:
            counts["weak_repulsive"] += 1
            label = "weak_repulsive"
        minima[label] = min(minima.get(label, value), value)
        if label == "weak_attractive":
            candidates.append((value, rho, index))
    candidates.sort()
    bohr_to_angstrom = 0.529177210903
    origin = sl2r["origin_bohr"]
    axes = sl2r["axes_bohr"]
    peak_records = []
    for value, rho, index in candidates[:top_n]:
        ijk = _index_to_ijk(index, sl2r["dimensions"], grid_order["order"])
        xyz = [origin[axis] + sum(ijk[q] * axes[q][axis] for q in range(3)) for axis in range(3)]
        peak_records.append({"value": value, "sign_lambda2_rho": rho, "xyz_angstrom": [round(item * bohr_to_angstrom, 4) for item in xyz], "grid_index": ijk})
    return {
        "function": "iri",
        "counts": counts,
        "iri_minimum_per_bin": minima,
        "peaks": peak_records,
        "thresholds": {"covalent_screen_rho": COVALENT_SCREEN_RHO, "density_window_abs_rho_min": rho_floor, "bins_note": "weak_attractive rho<=-0.01; weak_vdw -0.01<rho<0.01; weak_repulsive rho>=0.01; |rho|<0.001 excluded as low-density tail"},
        "count_definition": "Grid points in the stated density window, split by sign(lambda2)rho; peaks are the LOWEST-IRI weak-attractive points, because IRI minima mark interaction regions. Counts are not bonds or energies.",
        "grid_order": grid_order,
    }


def parse_igmh_log(text: str) -> dict[str, float]:
    """Parse Multiwfn's three printed delta-g integrals (atomic units).

    A present but unparseable/non-finite value is an error, not a silent miss.
    """
    names = {"": "integral_delta_g", "_inter": "integral_delta_g_inter", "_intra": "integral_delta_g_intra"}
    pattern = re.compile(r"Integral of delta-g(_inter|_intra)?\s+over whole space:\s*(\S+)", re.I)
    result: dict[str, float] = {}
    for match in pattern.finditer(text):
        name = names[match.group(1) or ""]
        token = match.group(2).replace("D", "E").replace("d", "e")
        try:
            value = float(token)
        except ValueError as exc:
            raise WeakInteractionError(f"unparseable delta-g integral {token!r} in Multiwfn output") from exc
        if not math.isfinite(value):
            raise WeakInteractionError("nonfinite delta-g integral in Multiwfn output")
        result[name] = value
    return result


_FLOAT = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?"


def parse_prescreening(text: str) -> dict[str, Any]:
    """Record IGM grid prescreening, which decides which points were evaluated.

    With ``IGMvdwscl`` active Multiwfn skips grids far from any atom pair, so a
    zero in the exported cube may mean "not evaluated", not "no interaction".
    """
    scale = re.search(r"Prescreening grids with IGMvdwscl parameter:\s*([-+0-9.eEdD]+)", text)
    percent = re.search(r"Percent of screened grids:\s*([-+0-9.eEdD]+)\s*%", text)
    spacing = re.search(r"Grid spacing in X,Y,Z is\s+([-+0-9.eEdD]+)\s+([-+0-9.eEdD]+)\s+([-+0-9.eEdD]+)", text)
    record: dict[str, Any] = {"active": bool(scale)}
    if scale:
        record["igm_vdw_scale"] = float(scale.group(1).replace("D", "E"))
    if percent:
        record["percent_screened"] = float(percent.group(1).replace("D", "E"))
    if spacing:
        record["grid_spacing_bohr"] = [float(spacing.group(k).replace("D", "E")) for k in (1, 2, 3)]
    return record


def _artifact(path: Path, kind: str) -> dict[str, Any]:
    return {"path": str(path.resolve()), "sha256": sha256_file(path), "bytes": path.stat().st_size, "kind": kind}


def _write_vmd_script(path: Path, cube_names: Sequence[str], isovalues: Sequence[float], input_name: str, fastest_axis: str = "z") -> None:
    """Write a VMD script that shows each exported cube as an isosurface.

    The cube files carry the grid; ``input_name`` is loaded first for context.
    VMD is not executed here, so the isovalues are starting suggestions only.
    """
    colors = (3, 1, 4)
    lines = [
        "# Generated by multiwfn_agent.igmh",
        f"# Cube grid data ordering: {fastest_axis} varies fastest (verified empirically in the result JSON).",
        "# Isosurface style arguments: <isovalue> <minimum> <maximum> <step> <volid>; check them visually.",
        f"mol new {input_name} type molden waitfor all",
        "mol delrep 0 top",
        "mol representation CPK 0.3 12 12",
        "mol color Name",
        "mol addrep top",
    ]
    for index, (name, value) in enumerate(zip(cube_names, isovalues)):
        lines.extend([
            f"mol new {name} type cube waitfor all",
            "mol delrep 0 top",
            f"mol representation Isosurface {value:.8g} 0 0 0 1",
            f"mol color ColorID {colors[index % len(colors)]}",
            "mol selection all",
            "mol material Opaque",
            "mol addrep top",
        ])
    lines.append("display resetview")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _run_process(command: Sequence[str], workdir: Path, log_path: Path, plan: Sequence[tuple[str, str]], timeout: float, threads: int) -> tuple[list[str], float]:
    """PTY prompt/state driver: answer only after observing each expected marker."""
    import errno
    import pty
    import re as _re
    started = time.monotonic()
    env = os.environ.copy()
    env.update({"OMP_NUM_THREADS": str(threads), "OMP_STACKSIZE": "256M", "MKL_NUM_THREADS": str(threads), "LC_ALL": "C", "LANG": "C", "TERM": "xterm"})
    env.pop("Multiwfnpath", None)
    raw = bytearray()
    sent: list[str] = []
    master, slave = pty.openpty()
    try:
        process = subprocess.Popen(command, cwd=workdir, env=env, stdin=slave, stdout=slave, stderr=subprocess.STDOUT, start_new_session=True, close_fds=True)
    finally:
        os.close(slave)
    os.set_blocking(master, False)
    cursor = 0
    deadline = started + timeout
    try:
        with log_path.open("wb") as log:
            while True:
                if time.monotonic() >= deadline:
                    raise WeakInteractionError(f"Multiwfn timed out after {timeout:g}s at prompt {len(sent)}/{len(plan)}; see {log_path}")
                readable, _, _ = select.select([master], [], [], 0.1)
                if readable:
                    try:
                        chunk = os.read(master, 65536)
                    except OSError as exc:
                        if exc.errno == errno.EIO:
                            break
                        raise
                    if not chunk:
                        break
                    raw.extend(chunk)
                    log.write(chunk)
                    log.flush()
                    continue
                if process.poll() is not None:
                    break
                # Quiet interval: Fortran has reached a read statement.
                text = _re.sub(r"\s+", " ", raw.decode("utf-8", errors="replace").replace("\r", ""))
                if len(sent) < len(plan):
                    marker, response = plan[len(sent)]
                    position = text.find(marker, cursor)
                    if position >= 0:
                        os.write(master, (response + "\n").encode("ascii"))
                        sent.append(response)
                        cursor = position + len(marker)
        try:
            code = process.wait(timeout=5)
        except subprocess.TimeoutExpired:
            code = -1
        if code != 0:
            raise WeakInteractionError(f"Multiwfn exited {code}; see {log_path}")
        if len(sent) != len(plan):
            raise WeakInteractionError(f"Multiwfn menu did not reach all expected prompts ({len(sent)}/{len(plan)}); see {log_path}")
        return sent, time.monotonic() - started
    finally:
        if process.poll() is None:
            try:
                os.killpg(process.pid, signal.SIGTERM)
                process.wait(timeout=2)
            except (ProcessLookupError, subprocess.TimeoutExpired):
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
        os.close(master)


def _analyze(kind: str, input_path: str | os.PathLike[str], fragments: Sequence[Sequence[int]] | None, upstream_log: str | os.PathLike[str] | None, params: Mapping[str, Any] | None, threads: int, output_dir: str | os.PathLike[str] | None) -> dict[str, Any]:
    if kind not in {"igmh", "iri"}:
        raise ValueError("kind must be igmh or iri")
    if isinstance(threads, bool) or not isinstance(threads, int) or threads < 1:
        raise ValueError("threads must be a positive integer")
    if params is not None and not isinstance(params, Mapping):
        raise ValueError("params must be a mapping")
    parameters = dict(params or {})
    unknown = set(parameters) - _PARAMETERS
    if unknown:
        raise ValueError(f"unknown parameters: {', '.join(sorted(unknown))}")
    timeout = _finite(parameters.get("timeout", 3600), "timeout")
    if timeout <= 0:
        raise ValueError("timeout must be positive")
    dg_threshold = _finite(parameters.get("dg_threshold", 0.02 if kind == "igmh" else 0.5), "dg_threshold")
    if dg_threshold < 0:
        raise ValueError("dg_threshold cannot be negative")
    source = Path(input_path).expanduser().resolve()
    if not source.is_file():
        raise FileNotFoundError(f"input wavefunction not found: {source}")
    metadata = inspect_wavefunction(source, upstream_log=upstream_log)
    if not metadata.get("ok"):
        raise WeakInteractionError(f"input validation failed: {'; '.join(metadata.get('errors', []))}")
    if metadata.get("periodic"):
        raise ValueError("PERIODIC_UNSUPPORTED: IGMH/IRI wrapper supports finite molecules only")
    if not metadata.get("has_orbitals"):
        raise WeakInteractionError("input does not contain usable wavefunction/orbital information")
    atom_count = metadata.get("atom_count")
    if kind == "igmh":
        groups = normalize_fragments(fragments, atom_count)
    else:
        groups = []
        if fragments is not None:
            raise ValueError("IRI is a whole-molecule analysis and does not accept fragments")
    plan = _menu_plan(kind, groups, parameters)
    binary = resolve_binary()
    version = build_version(str(binary))
    base = Path(output_dir).expanduser().resolve() if output_dir else Path.cwd() / "runs"
    runid = f"{kind}-{time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())}-{os.urandom(5).hex()}"
    workdir = base / runid
    workdir.mkdir(parents=True, exist_ok=False)
    copied = workdir / source.name
    shutil.copy2(source, copied)
    settings = "; Generated by multiwfn_agent.igmh; deterministic per-run settings\n" + f"  nthreads= {threads} // Parallel thread count\n  isilent= 1 // Never open interactive plotting windows\n"
    (workdir / "settings.ini").write_text(settings, encoding="utf-8")
    responses, elapsed = _run_process([str(binary), str(copied)], workdir, workdir / "multiwfn.log", plan, timeout, threads)
    names = ("sl2r.cub", "dg_inter.cub") if kind == "igmh" else ("func1.cub", "func2.cub")
    cubes = [_read_cube(workdir / name) for name in names]
    if cubes[0]["atom_count"] != atom_count:
        raise WeakInteractionError("cube atom count differs from input wavefunction")
    summary = _igmh_summary(cubes[0], cubes[1], dg_threshold) if kind == "igmh" else _iri_summary(cubes[0], cubes[1])
    log_text = (workdir / "multiwfn.log").read_text(encoding="utf-8", errors="replace")
    prescreening = parse_prescreening(log_text) if kind == "igmh" else {"active": False}
    log_integrals = parse_igmh_log(log_text) if kind == "igmh" else {}
    if kind == "igmh" and len(log_integrals) != 3:
        raise WeakInteractionError("Multiwfn output is missing finite delta-g integrals")
    scatter_path = workdir / "scatter_points.txt"
    if parameters.get("export_scatter", True):
        if not (workdir / "output.txt").is_file():
            raise WeakInteractionError("Multiwfn did not export scatter points")
        shutil.move(str(workdir / "output.txt"), scatter_path)
    isovalues = (0.5, 0.02 if kind == "igmh" else 0.5)
    script_path = workdir / f"{kind}.vmd"
    _write_vmd_script(script_path, names, isovalues, source.name, summary["grid_order"]["fastest_axis"])
    summary_text = json.dumps({"analysis": kind, "fragments": groups, "parameters": parameters, "integrals": log_integrals, **summary}, indent=2, allow_nan=False) + "\n"
    (workdir / "summary.json").write_text(summary_text, encoding="utf-8")
    artifact_paths = [copied, workdir / "settings.ini", workdir / "multiwfn.log", *(workdir / name for name in names), script_path, workdir / "summary.json"]
    if scatter_path.is_file():
        artifact_paths.append(scatter_path)
    artifacts = [_artifact(path, "input" if path == copied else "settings" if path.name == "settings.ini" else "cube" if path.suffix == ".cub" else "analysis_output") for path in artifact_paths]
    limitations = ["Finite nonperiodic molecules only.", "Grid-point threshold counts are not connected interaction regions, bonds, atom counts, or energies.", "VMD isovalues are starting suggestions and must be visually checked.", "Upstream quantum-chemistry convergence is inherited from the supplied log/guardrail inspection; this wrapper does not recompute the SCF."]
    if kind == "igmh":
        limitations.insert(1, f"Multiwfn IGMvdwscl prescreening skipped {prescreening.get('percent_screened')}% of box grid points (scale {prescreening.get('igm_vdw_scale')}); a zero in the exported cube can mean 'not evaluated', so delta-g_intra/delta-g are not exported.")
    replay_parameters = {"grid_quality": parameters.get("grid_quality", "medium"), "dg_threshold": dg_threshold, "export_scatter": bool(parameters.get("export_scatter", True)), "threads": threads}
    if parameters.get("grid_spacing_bohr") is not None:
        replay_parameters["grid_spacing_bohr"] = parameters["grid_spacing_bohr"]
    replay_parameters["fragments"] = groups
    warnings = [
        "VMD isosurfaces are suggestions only; they were not rendered in this environment.",
        "Threshold-selected grid-point counts are not connected regions, bonds, atoms, or interaction energies.",
    ]
    if kind == "igmh":
        warnings.append(f"IGMvdwscl prescreening skipped {prescreening.get('percent_screened')}% of box grid points; a zero cube value may mean 'not evaluated', not zero interaction.")
    compact = {
        "schema_version": SCHEMA_VERSION, "status": "success", "analysis": kind,
        "input_path": str(source), "input_sha256": sha256_file(source), "input_metadata": metadata,
        "workdir": str(workdir), "fragments": groups, "parameters": replay_parameters,
        "menu_path": _MENU_PATH[kind], "responses": responses,
        "version": version, "elapsed_seconds": round(elapsed, 6),
        "integrals": log_integrals if kind == "igmh" else None, "prescreening": prescreening,
        "grid": {key: cubes[0][key] for key in ("atom_count", "origin_bohr", "axes_bohr", "dimensions", "n_values")},
        **summary,
        "cubes": [{key: value for key, value in cube.items() if key not in {"atoms", "title", "comment"}} for cube in cubes],
        "scatter_points": {"path": str(scatter_path) if scatter_path.is_file() else None, "columns": ["delta_g_inter_au", "delta_g_intra_au", "delta_g_au", "sign_lambda2_rho_au"] if kind == "igmh" else ["x_angstrom", "y_angstrom", "z_angstrom", "sign_lambda2_rho_au", "iri_au"], "note": "Large point dump kept out of JSON; hashed as an artifact. IGMH rows carry no coordinates and follow the cube data order (x outer, z inner); IRI rows carry Angstrom coordinates."},
        "artifacts": artifacts,
        "units": {"delta_g": "atomic_units", "sign_lambda2_rho": "electron_density_au", "cube_origin_axes": "bohr", "counts": "grid_points"},
        "limitations": limitations, "warnings": warnings,
    }
    manifest_path = workdir / f"{kind}_manifest.json"
    task = {
        "analysis": kind, "input_path": str(source), "parameters": replay_parameters,
        "units": {"grid_spacing_bohr": "bohr", "timeout": "seconds", "threads": "count", "dg_threshold": "atomic_units", "fragments": "1-based atom indices", "export_scatter": "boolean"},
        "menu_paths": {"main": 20, "weak_interaction": _MENU_PATH[kind]["weak_interaction"], "post_processing": 3, "responses": responses},
        "timeout": timeout, "threads": threads, "binary_path": str(binary),
        "policy": {"periodic": False, "upstream_log": str(Path(upstream_log).resolve()) if upstream_log else None, "grid_order": summary["grid_order"], "prescreening": prescreening},
    }
    manifest_result = {
        **compact, "binary_path": str(binary), "binary_sha256": version["binary_sha256"],
        "build_fingerprint": version["build_fingerprint"], "settings_path": str(workdir / "settings.ini"),
        "settings_sha256": sha256_file(workdir / "settings.ini"), "stdout_path": str(workdir / "multiwfn.log"),
        "stderr_path": None,
    }
    manifest = make_manifest(manifest_result, task)
    manifest["citations"].append(dict(_IGMH_CITATION if kind == "igmh" else _IRI_CITATION))
    write_manifest(manifest_path, manifest)
    # The manifest cannot contain its own hash; expose its handle only in result.json.
    compact["manifest_path"] = str(manifest_path)
    compact["artifacts"].append(_artifact(manifest_path, "manifest"))
    (workdir / "result.json").write_text(json.dumps(compact, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return compact


def analyze_igmh(input_path: str | os.PathLike[str], fragments: Sequence[Sequence[int]] | None = None, upstream_log: str | os.PathLike[str] | None = None, params: Mapping[str, Any] | None = None, threads: int = 8, output_dir: str | os.PathLike[str] | None = None) -> dict[str, Any]:
    """Run IGMH on two explicit fragments of a finite molecule."""
    return _analyze("igmh", input_path, fragments, upstream_log, params, threads, output_dir)


def analyze_iri(input_path: str | os.PathLike[str], fragments: Sequence[Sequence[int]] | None = None, upstream_log: str | os.PathLike[str] | None = None, params: Mapping[str, Any] | None = None, threads: int = 8, output_dir: str | os.PathLike[str] | None = None) -> dict[str, Any]:
    """Run whole-molecule IRI; ``fragments`` is accepted for API symmetry only."""
    return _analyze("iri", input_path, fragments, upstream_log, params, threads, output_dir)

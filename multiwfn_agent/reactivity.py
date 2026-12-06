"""Bond dual descriptor (BDD) / conceptual-DFT reactivity analysis via ORCA + Multiwfn.

This module wraps the ``orca-multiwfn-bdd`` workflow as a library so a single
molecule (given as a fixed geometry) can be turned into a ranked list of
nucleophilic and electrophilic *chemical bonds*:

    1. derive the vertical N, N+1 and N-1 charge/multiplicity states from the
       N-electron state and generate three ORCA single-point inputs (Multiwfn
       CDFT option 22);
    2. run the three vertical single points with ORCA at the *same* frozen
       geometry (no optimization of the ions);
    3. have Multiwfn CDFT option 22 compute the bond dual descriptor BDD and
       export ``BDD.txt`` / ``BDD_sorted.txt`` (plus atom-condensed ``CDFT.txt``);
    4. keep only atom pairs that are geometrically connected (covalent-radius
       and distance filter) -- Multiwfn's global BDD ranking contains
       non-bonded pairs that must not be read as bonds;
    5. return the most nucleophilic (most negative BDD) and most electrophilic
       (most positive BDD) heavy-atom bonds, the atom-condensed Fukui functions
       and dual descriptor (CDD = f+ - f- from ``CDFT.txt``), together with a
       provenance manifest.

Design notes
------------
* Stdlib only. The public ``run_bdd_workflow`` accepts an injectable ``run``
  callable (default :func:`_run`) so the whole pipeline can be exercised in
  tests without ORCA or Multiwfn.
* Pure helpers (:func:`derive_states`, :func:`parse_orca_geometry`,
  :func:`parse_bdd_entries`, :func:`filter_direct_bonds`, :func:`rank_bonds`,
  :func:`patch_orca_input_text`) never touch the filesystem or subprocesses and
  are unit-tested directly.
* Never deletes prior results: a non-empty output directory is rejected so a
  previous BDD run cannot be silently overwritten.
* Negative BDD  -> stronger nucleophilic character of the bond.
  Positive BDD  -> stronger electrophilic character of the bond.
  (Sign convention from the ``orca-multiwfn-bdd`` skill, Multiwfn CDFT theory.)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

SCHEMA_VERSION = "1.0"
ANALYSIS = "bdd"

DEFAULT_METHOD = "B3LYP 6-31G*"
DEFAULT_ORCA = "/home/dell/software/orca/orca611/orca"
DEFAULT_MPI_BIN = "/home/dell/software/openmpi/bin"
DEFAULT_MPI_LIB = "/home/dell/software/openmpi/lib"

#: Supported N-state (charge, multiplicity) -> the three vertical states.
#: N+1 means the system gains one electron (charge minus one); N-1 means it
#: loses one electron (charge plus one).  See the skill's supported-state table.
STATE_SETS: Dict[Tuple[int, int], Dict[str, Tuple[int, int]]] = {
    (0, 1): {"N": (0, 1), "N+1": (-1, 2), "N-1": (1, 2)},
    (1, 2): {"N": (1, 2), "N+1": (0, 1), "N-1": (2, 1)},
    (-1, 2): {"N": (-1, 2), "N+1": (-2, 1), "N-1": (0, 1)},
    (1, 1): {"N": (1, 1), "N+1": (0, 2), "N-1": (2, 2)},
    (-1, 1): {"N": (-1, 1), "N+1": (-2, 2), "N-1": (0, 2)},
}

#: Covalent radii (Angstrom, Cordero et al.) used only for the direct-bond filter.
COVALENT_RADII: Dict[str, float] = {
    "H": 0.31,
    "B": 0.85,
    "C": 0.76,
    "N": 0.71,
    "O": 0.66,
    "F": 0.57,
    "Si": 1.11,
    "P": 1.07,
    "S": 1.05,
    "Cl": 1.02,
    "Br": 1.20,
    "I": 1.39,
}

_BDD_NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?"
_BDD_LINE = re.compile(
    rf"^\s*(\d+)\(\s*([A-Za-z]+)\s*\)\s+(\d+)\(\s*([A-Za-z]+)\s*\)\s*:\s+({_BDD_NUMBER})"
)
# Row of the CDFT.txt "Hirshfeld charges, condensed Fukui functions and condensed
# dual descriptors" table: Atom(El) q(N) q(N+1) q(N-1) f- f+ f0 CDD  (7 numbers).
_CDFT_ROW = re.compile(
    rf"^\s*(\d+)\(\s*([A-Za-z]+)\s*\)\s+"
    rf"({_BDD_NUMBER})\s+({_BDD_NUMBER})\s+({_BDD_NUMBER})\s+"
    rf"({_BDD_NUMBER})\s+({_BDD_NUMBER})\s+({_BDD_NUMBER})\s+({_BDD_NUMBER})\s*$"
)
_STATE_LINE = re.compile(r"(?m)^\*\s+xyz\s+(-?\d+)\s+(\d+)\s*$")
_PAL_LINE = re.compile(r"(?m)^%pal\s+nprocs\s+\d+\s+end\s*$")
_MAXCORE_LINE = re.compile(r"(?m)^%maxcore\s+\d+\s*$")


class BDDError(RuntimeError):
    """Raised when a BDD step fails or produced unusable output."""


# --------------------------------------------------------------------------- #
# Pure helpers (no filesystem / subprocess access)                             #
# --------------------------------------------------------------------------- #
def derive_states(charge: int, multiplicity: int) -> Dict[str, Tuple[int, int]]:
    """Return the ``N``/``N+1``/``N-1`` (charge, multiplicity) set.

    Raises :class:`BDDError` when the N-state is not one of the ordinary organic
    cases in :data:`STATE_SETS` (stop and ask rather than guess a spin state).
    """
    key = (int(charge), int(multiplicity))
    if key not in STATE_SETS:
        supported = ", ".join(f"charge={c} mult={m}" for c, m in STATE_SETS)
        raise BDDError(
            f"unsupported N-state charge/multiplicity {key}; supported: {supported}"
        )
    return {state: (int(c), int(m)) for state, (c, m) in STATE_SETS[key].items()}


def parse_orca_geometry(path: str | os.PathLike[str]) -> List[Dict[str, Any]]:
    """Parse the ``* xyz`` block of an ORCA input (or ``N.inp``) into atoms.

    Returns a 1-based ordered list of ``{"index", "element", "x", "y", "z"}``.
    """
    atoms: List[Dict[str, Any]] = []
    in_geometry = False
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        stripped = line.strip()
        if not in_geometry:
            if stripped.lower().startswith("* xyz"):
                in_geometry = True
            continue
        if stripped == "*":
            break
        fields = stripped.split()
        if len(fields) < 4 or not re.fullmatch(r"[A-Z][a-z]?", fields[0]):
            continue
        atoms.append(
            {
                "index": len(atoms) + 1,
                "element": fields[0],
                "x": float(fields[1]),
                "y": float(fields[2]),
                "z": float(fields[3]),
            }
        )
    if not atoms:
        raise BDDError(f"could not parse an '* xyz' geometry block from {path}")
    return atoms


def parse_bdd_entries(text: str) -> List[Dict[str, Any]]:
    """Parse ``BDD.txt`` lines into ``{i, elem_i, j, elem_j, bdd}`` records."""
    entries: List[Dict[str, Any]] = []
    for line in text.splitlines():
        match = _BDD_LINE.match(line)
        if not match:
            continue
        value = float(match.group(5))
        if not math.isfinite(value):
            continue
        entries.append(
            {
                "i": int(match.group(1)),
                "elem_i": match.group(2),
                "j": int(match.group(3)),
                "elem_j": match.group(4),
                "bdd": value,
            }
        )
    if not entries:
        raise BDDError("could not parse any BDD entries (expected 'i(El) j(El): value' lines)")
    return entries


def parse_cdft_entries(text: str) -> List[Dict[str, Any]]:
    """Parse the atom-condensed Fukui / dual-descriptor table from ``CDFT.txt``.

    Column layout of Multiwfn's CDFT.txt Hirshfeld table is
    ``Atom(El) q(N) q(N+1) q(N-1) f- f+ f0 CDD``.

    Charge/electron-density sign convention (charges ``q = Z - ∫ρ``), matching the
    printed CDFT.txt table:
      - ``f_minus`` (nucleophilic Fukui, for electrophilic attack) ``= q(N-1) - q(N)``
        ``= ∫[ρ_N - ρ_{N-1}]``
      - ``f_plus``  (electrophilic Fukui, for nucleophilic attack) ``= q(N) - q(N+1)``
        ``= ∫[ρ_{N+1} - ρ_N]``
      - ``f0 = (f_minus + f_plus) / 2``
      - ``cdd = f_plus - f_minus`` (condensed dual descriptor)

    Raw-table check (4-nitroaniline, atom 11 N): q(N)=-0.1563, q(N+1)=-0.2131,
    q(N-1)=0.0067 → f- = 0.0067-(-0.1563) = 0.1630, f+ = -0.1563-(-0.2131) = 0.0568,
    exactly the printed CDFT.txt values.

    ``cdd > 0`` marks an electrophilic atom; ``cdd < 0`` a nucleophilic atom.  The
    parser returns the CDFT.txt columns as-is (no re-derivation of sign).
    """
    atoms: List[Dict[str, Any]] = []
    for line in text.splitlines():
        match = _CDFT_ROW.match(line)
        if not match:
            continue
        values = [float(match.group(k)) for k in range(3, 10)]
        if not all(math.isfinite(v) for v in values):
            continue
        atoms.append(
            {
                "index": int(match.group(1)),
                "element": match.group(2),
                "q_N": values[0],
                "q_N1": values[1],
                "q_Nm1": values[2],
                "f_minus": values[3],
                "f_plus": values[4],
                "f0": values[5],
                "cdd": values[6],
            }
        )
    if not atoms:
        raise BDDError(
            "could not parse the condensed Fukui/dual-descriptor table from CDFT.txt"
        )
    return atoms


def rank_atoms(atom_entries: Sequence[Mapping[str, Any]], top_n: int = 5) -> Dict[str, Any]:
    """Rank atoms by the condensed dual descriptor ``cdd = f_plus - f_minus``.

    ``electrophilic_atoms`` = most positive cdd (prefer nucleophilic attack);
    ``nucleophilic_atoms``  = most negative cdd (prefer electrophilic attack).
    Ties keep index order.  The per-atom f+/f- values are already carried in the
    returned records so a reader can cross-check the dual descriptor.
    """
    ordered = sorted(atom_entries, key=lambda a: (a["cdd"], a["index"]))
    nucleophilic = [dict(a) for a in ordered[:top_n]]
    electrophilic = [dict(a) for a in reversed(ordered[-top_n:])]
    return {
        "nucleophilic_atoms": nucleophilic,
        "electrophilic_atoms": electrophilic,
        "highest_nucleophilic_atom": dict(ordered[0]) if ordered else None,
        "highest_electrophilic_atom": dict(ordered[-1]) if ordered else None,
    }


def _atom_distance(a: Mapping[str, Any], b: Mapping[str, Any]) -> float:
    return math.sqrt((a["x"] - b["x"]) ** 2 + (a["y"] - b["y"]) ** 2 + (a["z"] - b["z"]) ** 2)


def filter_direct_bonds(
    atoms: Sequence[Mapping[str, Any]],
    entries: Sequence[Mapping[str, Any]],
    bond_factor: float = 1.20,
    max_bond_distance: float = 2.20,
) -> List[Dict[str, Any]]:
    """Keep only BDD atom pairs that are geometrically bonded.

    An atom pair is a direct bond when its distance is <= min(max_bond_distance,
    bond_factor * (r_i + r_j)) using covalent radii.  H-H pairs are always
    dropped.  Bonded pairs are returned sorted by BDD ascending (most negative
    first).  Hydrogen-containing bonds are kept here (a caller can separate
    heavy-atom bonds from possible hydrogen bonds via :func:`rank_bonds`).
    """
    by_index = {atom["index"]: atom for atom in atoms}
    direct: List[Dict[str, Any]] = []
    for entry in entries:
        i, j = entry["i"], entry["j"]
        if i not in by_index or j not in by_index:
            continue
        elem_i, elem_j = entry["elem_i"], entry["elem_j"]
        if elem_i == "H" and elem_j == "H":
            continue
        if by_index[i]["element"] != elem_i or by_index[j]["element"] != elem_j:
            # The BDD record and geometry disagree on element identity -> unusable.
            continue
        dist = _atom_distance(by_index[i], by_index[j])
        radius_i = COVALENT_RADII.get(elem_i, 0.77)
        radius_j = COVALENT_RADII.get(elem_j, 0.77)
        cutoff = min(max_bond_distance, bond_factor * (radius_i + radius_j))
        if dist <= cutoff:
            direct.append(
                {
                    "i": i,
                    "elem_i": elem_i,
                    "j": j,
                    "elem_j": elem_j,
                    "distance": round(dist, 5),
                    "bdd": entry["bdd"],
                }
            )
    direct.sort(key=lambda item: item["bdd"])
    if not direct:
        raise BDDError("no geometrically connected atom pairs were found in the BDD data")
    return direct


def rank_bonds(
    bonds: Sequence[Mapping[str, Any]], top_n: int = 5
) -> Dict[str, Any]:
    """Split direct bonds into nucleophilic / electrophilic heavy-atom rankings.

    * ``nucleophilic``  = heavy-atom bonds with *negative* BDD (most negative first).
    * ``electrophilic`` = heavy-atom bonds with *positive* BDD (most positive first).

    A bond is only listed as nucleophilic if its BDD is negative and only as
    electrophilic if it is positive, so a negative-BDD bond is never mislabeled
    electrophilic (and vice versa).  Hydrogen-containing bonds are returned
    separately as ``hydrogen_contacts`` so a possible hydrogen bond is never
    silently ranked as a covalent reactive bond.
    """
    heavy = [b for b in bonds if b["elem_i"] != "H" and b["elem_j"] != "H"]
    hydro = [b for b in bonds if b["elem_i"] == "H" or b["elem_j"] == "H"]
    nucleophilic = sorted((b for b in heavy if b["bdd"] < 0), key=lambda b: b["bdd"])[:top_n]
    electrophilic = sorted((b for b in heavy if b["bdd"] > 0), key=lambda b: b["bdd"], reverse=True)[:top_n]
    hydro_sorted = sorted(hydro, key=lambda b: b["bdd"])
    return {
        "nucleophilic_bonds": [dict(b) for b in nucleophilic],
        "electrophilic_bonds": [dict(b) for b in electrophilic],
        "hydrogen_contacts": [dict(b) for b in hydro_sorted],
        "highest_nucleophilic": dict(nucleophilic[0]) if nucleophilic else None,
        "highest_electrophilic": dict(electrophilic[0]) if electrophilic else None,
    }


def patch_orca_input_text(text: str, nprocs: int, maxcore: int, charge: int, multiplicity: int) -> str:
    """Rewrite ``%pal``/``%maxcore`` and verify the ``* xyz`` charge/multiplicity.

    Pure string transform used by :func:`patch_orca_inputs`; raises
    :class:`BDDError` if the generated input's state does not match the one we
    requested (protects against a mismatched Multiwfn menu).
    """
    text = _PAL_LINE.sub(f"%pal nprocs {int(nprocs)} end", text)
    text = _MAXCORE_LINE.sub(f"%maxcore {int(maxcore)}", text)
    match = _STATE_LINE.search(text)
    if not match:
        raise BDDError("generated ORCA input has no '* xyz <charge> <mult>' line")
    got = (int(match.group(1)), int(match.group(2)))
    if got != (int(charge), int(multiplicity)):
        raise BDDError(
            f"generated ORCA input state {got} != expected {(int(charge), int(multiplicity))}"
        )
    return text


def write_xyz(atoms: Sequence[Mapping[str, Any]], path: str | os.PathLike[str], comment: str) -> None:
    """Write an XYZ file (Angstrom) from parsed atoms."""
    lines = [str(len(atoms)), comment]
    for atom in atoms:
        lines.append(
            f"{atom['element']:2s} {atom['x']: .12f} {atom['y']: .12f} {atom['z']: .12f}"
        )
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


# --------------------------------------------------------------------------- #
# Filesystem / subprocess helpers                                              #
# --------------------------------------------------------------------------- #
def _sha256(path: str | os.PathLike[str]) -> Optional[str]:
    digest = hashlib.sha256()
    try:
        with Path(path).open("rb") as handle:
            for block in iter(lambda: handle.read(1 << 20), b""):
                digest.update(block)
    except OSError:
        return None
    return digest.hexdigest()


def _artifact(path: str | os.PathLike[str], kind: Optional[str] = None) -> Dict[str, Any]:
    p = Path(path)
    return {
        "path": str(p.resolve()),
        "sha256": _sha256(p),
        "bytes": p.stat().st_size if p.is_file() else None,
        "kind": kind or (p.suffix.lstrip(".") or "file"),
    }


def _run(
    command: Sequence[str],
    cwd: Path,
    log_path: Path,
    env: Optional[Mapping[str, str]] = None,
    input_text: Optional[str] = None,
) -> None:
    """Run a command, capturing combined stdout/stderr to ``log_path``.

    Raises :class:`BDDError` on a non-zero exit code.  This is the single
    subprocess entry point and is injected into ``run_bdd_workflow`` for tests.
    """
    with Path(log_path).open("w", encoding="utf-8") as log:
        completed = subprocess.run(
            list(command),
            cwd=str(cwd),
            env=dict(env) if env is not None else None,
            input=input_text,
            universal_newlines=True,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=False,
        )
    if completed.returncode != 0:
        raise BDDError(
            f"command failed with exit code {completed.returncode}: {' '.join(command)}; see {log_path}"
        )


def orca_environment(orca: str | os.PathLike[str], mpi_bin: str | os.PathLike[str],
                     mpi_lib: str | os.PathLike[str]) -> Dict[str, str]:
    """Build a task-local environment (PATH/LD_LIBRARY_PATH) for ORCA + OpenMPI."""
    env = os.environ.copy()
    orca = Path(orca)
    env["PATH"] = os.pathsep.join([str(orca.parent), str(mpi_bin), env.get("PATH", "")])
    old_lib = env.get("LD_LIBRARY_PATH", "")
    env["LD_LIBRARY_PATH"] = os.pathsep.join(filter(None, [str(mpi_lib), old_lib]))
    return env


def _validate_executable(path: Path, label: str) -> None:
    if not path.is_file() or not os.access(path, os.X_OK):
        raise BDDError(f"{label} is not an executable file: {path}")


def _default_multiwfn() -> str:
    env = os.environ.get("MULTIWFN_BINARY")
    if env:
        return env
    root = Path(__file__).resolve().parent.parent
    for candidate in (
        root / "Multiwfn_2026.12.3_bin_Linux_noGUI" / "Multiwfn_noGUI",
        root / "build" / "Multiwfn_noGUI",
    ):
        if candidate.is_file():
            return str(candidate)
    # Fall back to the skill's reference binary path.
    return "/home/dell/software/multiwfn/Multiwfn_2026.3.27_bin_Linux_noGUI/Multiwfn_noGUI"


# Multiwfn menu sequences (Multiwfn CDFT module, option 22).  These are copied
# verbatim from the orca-multiwfn-bdd skill's run_bdd.py so the interactive menu
# is never hand-retyped.
def _menu_generate_inputs(method: str, states: Mapping[str, Tuple[int, int]]) -> str:
    n_c, n_m = states["N"]
    p_c, p_m = states["N+1"]
    m_c, m_m = states["N-1"]
    return (
        f"22\n-2\n2\n1\n{method}\n"
        f"{n_c} {n_m}\n{p_c} {p_m}\n{m_c} {m_m}\n"
        "n\n0\nq\n"
    )


_MENU_BDD = "22\n10\ny\n0\nq\n"
_MENU_CDFT = "22\n2\n0\nq\n"


def generate_orca_inputs(
    structure_name: str,
    workdir: Path,
    multiwfn: Path,
    method: str,
    states: Mapping[str, Tuple[int, int]],
    run: Callable[..., None] = _run,
) -> None:
    """Use Multiwfn CDFT option 22 to write ``N.inp`` / ``N+1.inp`` / ``N-1.inp``."""
    run(
        [str(multiwfn), structure_name],
        workdir,
        workdir / "multiwfn_generate.log",
        input_text=_menu_generate_inputs(method, states),
    )
    missing = [name for name in ("N.inp", "N+1.inp", "N-1.inp") if not (workdir / name).is_file()]
    if missing:
        raise BDDError(f"Multiwfn did not generate expected ORCA inputs: {', '.join(missing)}")


def patch_orca_inputs(
    workdir: Path,
    nprocs: int,
    maxcore: int,
    states: Mapping[str, Tuple[int, int]],
) -> None:
    for state, (charge, multiplicity) in states.items():
        path = workdir / f"{state}.inp"
        text = path.read_text(encoding="utf-8")
        path.write_text(
            patch_orca_input_text(text, nprocs, maxcore, charge, multiplicity),
            encoding="utf-8",
        )


def run_orca_states(
    workdir: Path,
    orca: Path,
    mpi_bin: Path,
    mpi_lib: Path,
    run: Callable[..., None] = _run,
) -> Dict[str, float]:
    """Run the three vertical single points and collect final energies (Hartree)."""
    env = orca_environment(orca, mpi_bin, mpi_lib)
    energies: Dict[str, float] = {}
    for state in ("N", "N+1", "N-1"):
        inp = workdir / f"{state}.inp"
        out = workdir / f"{state}.out"
        run([str(orca), inp.name], workdir, out, env=env)
        output = out.read_text(encoding="utf-8", errors="replace")
        if "ORCA TERMINATED NORMALLY" not in output:
            raise BDDError(f"ORCA did not terminate normally for {state}; see {out}")
        matches = re.findall(r"FINAL SINGLE POINT ENERGY\s+([-+]?\d+(?:\.\d+)?)", output)
        if not matches:
            raise BDDError(f"could not find FINAL SINGLE POINT ENERGY for {state}; see {out}")
        energies[state] = float(matches[-1])
        wfn = workdir / f"{state}.wfn"
        if not wfn.is_file() or wfn.stat().st_size == 0:
            raise BDDError(f"ORCA did not produce a non-empty {wfn.name} for {state}")
    return energies


def run_multiwfn_bdd(workdir: Path, multiwfn: Path, run: Callable[..., None] = _run) -> None:
    run(
        [str(multiwfn), "structure.xyz"],
        workdir,
        workdir / "multiwfn_bdd.log",
        input_text=_MENU_BDD,
    )
    for name in ("BDD.txt", "BDD_sorted.txt"):
        if not (workdir / name).is_file():
            raise BDDError(f"Multiwfn did not produce {name}")


def run_multiwfn_cdft(workdir: Path, multiwfn: Path, run: Callable[..., None] = _run) -> None:
    run(
        [str(multiwfn), "structure.xyz"],
        workdir,
        workdir / "multiwfn_cdft.log",
        input_text=_MENU_CDFT,
    )
    if not (workdir / "CDFT.txt").is_file():
        raise BDDError("Multiwfn did not produce CDFT.txt")


# --------------------------------------------------------------------------- #
# Report / manifest writers (filesystem)                                       #
# --------------------------------------------------------------------------- #
def _write_direct_bonds(path: Path, bonds: Sequence[Mapping[str, Any]]) -> None:
    with path.open("w", encoding="utf-8") as out:
        out.write("# Geometrically connected atom pairs selected from BDD.txt\n")
        out.write("# index1 element1 index2 element2 distance_A BDD\n")
        for b in bonds:
            out.write(
                f"{b['i']:3d} {b['elem_i']:2s} {b['j']:3d} {b['elem_j']:2s} "
                f"{b['distance']:10.5f} {b['bdd']:12.6f}\n"
            )
        out.write("\n# Heavy-atom pairs only, sorted by BDD\n")
        for b in bonds:
            if b["elem_i"] != "H" and b["elem_j"] != "H":
                out.write(
                    f"{b['i']:3d} {b['elem_i']:2s} {b['j']:3d} {b['elem_j']:2s} "
                    f"{b['distance']:10.5f} {b['bdd']:12.6f}\n"
                )


def _write_analysis_summary(
    path: Path,
    method: str,
    charge: int,
    multiplicity: int,
    states: Mapping[str, Tuple[int, int]],
    energies: Mapping[str, float],
    ranking: Mapping[str, Any],
    atom_ranking: Optional[Mapping[str, Any]] = None,
) -> None:
    with path.open("w", encoding="utf-8") as out:
        out.write("ORCA/Multiwfn bond dual descriptor analysis\n")
        out.write(f"method: {method}\n")
        out.write(f"N charge/multiplicity: {charge} {multiplicity}\n")
        out.write(f"N+1 charge/multiplicity: {states['N+1'][0]} {states['N+1'][1]}\n")
        out.write(f"N-1 charge/multiplicity: {states['N-1'][0]} {states['N-1'][1]}\n")
        out.write("energies_hartree:\n")
        for state in ("N", "N+1", "N-1"):
            out.write(f"  {state}: {energies[state]:.12f}\n")
        out.write("\nMost negative direct heavy-atom BDD values (nucleophilic):\n")
        for b in ranking["nucleophilic_bonds"]:
            out.write(
                f"  {b['i']}{b['elem_i']}-{b['j']}{b['elem_j']}: "
                f"{b['bdd']:.6f}  distance={b['distance']:.4f} A\n"
            )
        out.write("\nMost positive direct heavy-atom BDD values (electrophilic):\n")
        for b in ranking["electrophilic_bonds"]:
            out.write(
                f"  {b['i']}{b['elem_i']}-{b['j']}{b['elem_j']}: "
                f"{b['bdd']:.6f}  distance={b['distance']:.4f} A\n"
            )
        out.write(
            "\nInterpretation: negative BDD indicates stronger nucleophilic character; "
            "positive BDD indicates stronger electrophilic character.\n"
        )
        if atom_ranking:
            out.write(
                "\nAtom-condensed dual descriptor CDD = f+ - f- (Hirshfeld; "
                "CDD>0 electrophilic atom, CDD<0 nucleophilic atom):\n"
            )
            out.write("  Most nucleophilic atoms (most negative CDD):\n")
            for a in atom_ranking["nucleophilic_atoms"]:
                out.write(
                    f"    {a['index']}{a['element']}: CDD={a['cdd']:+.4f} "
                    f"(f-={a['f_minus']:.4f}, f+={a['f_plus']:.4f})\n"
                )
            out.write("  Most electrophilic atoms (most positive CDD):\n")
            for a in atom_ranking["electrophilic_atoms"]:
                out.write(
                    f"    {a['index']}{a['element']}: CDD={a['cdd']:+.4f} "
                    f"(f-={a['f_minus']:.4f}, f+={a['f_plus']:.4f})\n"
                )


def _multiwfn_citations() -> List[Dict[str, Any]]:
    try:
        from . import provenance  # read-only reuse of shared citation records

        return provenance.citations()
    except Exception:  # pragma: no cover - provenance is optional at import time
        return []


def build_manifest(
    *,
    structure_path: Path,
    method: str,
    charge: int,
    multiplicity: int,
    states: Mapping[str, Tuple[int, int]],
    energies: Mapping[str, float],
    workdir: Path,
    orca: Path,
    multiwfn: Path,
    mpi_bin: Path,
    mpi_lib: Path,
    nprocs: int,
    maxcore: int,
    bond_factor: float,
    max_bond_distance: float,
    artifacts: Sequence[Mapping[str, Any]],
    bond_ranking: Optional[Mapping[str, Any]] = None,
    atom_ranking: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """Assemble a schema-1.0 provenance manifest for the BDD run."""
    try:
        orca_version = subprocess.run(
            [str(orca), "--version"],
            capture_output=True,
            text=True,
            timeout=60,
            check=False,
        ).stdout
    except (OSError, subprocess.SubprocessError):
        orca_version = ""
    version_match = re.search(r"Program Version\s+([0-9][^\n]*)", orca_version)
    return {
        "schema_version": SCHEMA_VERSION,
        "analysis": ANALYSIS,
        "created_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
        "method": method,
        "n_state": {"charge": charge, "multiplicity": multiplicity},
        "states": {k: {"charge": c, "multiplicity": m} for k, (c, m) in states.items()},
        "vertical_single_points_only": True,
        "energies_hartree": {k: energies[k] for k in ("N", "N+1", "N-1")},
        "parameter_settings": {
            "nprocs": nprocs,
            "maxcore_mb": maxcore,
            "bond_factor": bond_factor,
            "max_bond_distance_angstrom": max_bond_distance,
        },
        "structure": _artifact(structure_path, "xyz"),
        "software": {
            "orca": {
                "path": str(orca.resolve()),
                "sha256": _sha256(orca),
                "version": version_match.group(1).strip() if version_match else None,
            },
            "multiwfn": {
                "path": str(multiwfn.resolve()),
                "sha256": _sha256(multiwfn),
            },
            "openmpi": {"bin": str(mpi_bin.resolve()), "lib": str(mpi_lib.resolve())},
        },
        "workdir": str(workdir.resolve()),
        "artifacts": list(artifacts),
        "results": {
            "bond_ranking": dict(bond_ranking) if bond_ranking else None,
            "atom_condensed_ranking": dict(atom_ranking) if atom_ranking else None,
        },
        "citations": _multiwfn_citations(),
        "environment": {
            "cwd": os.getcwd(),
            "python": sys.version.split()[0],
        },
    }


# --------------------------------------------------------------------------- #
# Orchestration                                                                #
# --------------------------------------------------------------------------- #
def _collect_artifacts(workdir: Path) -> List[Dict[str, Any]]:
    artifacts: List[Dict[str, Any]] = []
    for path in sorted(workdir.rglob("*")):
        if path.is_file():
            artifacts.append(_artifact(path, "bdd_output"))
    return artifacts


def write_provenance_manifest(
    workdir: Path,
    *,
    structure_path: Path,
    method: str,
    states: Mapping[str, Tuple[int, int]],
    energies: Mapping[str, float],
    multiwfn: Path,
    nprocs: int,
    maxcore: int,
    bond_factor: float,
    max_bond_distance: float,
    artifacts: Sequence[Mapping[str, Any]],
    warnings: Sequence[str],
) -> Optional[str]:
    """Write a ``provenance.make_manifest``-compliant manifest (analysis ``bdd``).

    The custom ``bdd_manifest.json`` is always written for human/audit use, but it
    is NOT in the shared provenance schema.  This emits a second,
    standards-compliant ``bdd_provenance_manifest.json`` that the shared
    ``multiwfn-agent verify`` understands (``bdd`` is a registered extension
    analysis).  Returns the path, or ``None`` if the shared modules are
    unavailable (the run is never failed over provenance bookkeeping).
    """
    try:
        from . import provenance, runner  # read-only reuse of shared modules
    except Exception:  # pragma: no cover - provenance is optional at import time
        return None
    try:
        version_info = runner.build_version(str(multiwfn))
        settings = {
            "method": method,
            "states": {k: {"charge": c, "multiplicity": m} for k, (c, m) in states.items()},
            "nprocs": int(nprocs),
            "maxcore_mb": int(maxcore),
            "bond_factor": bond_factor,
            "max_bond_distance_angstrom": max_bond_distance,
        }
        settings_content = json.dumps(settings, sort_keys=True)
        result = {
            "analysis": ANALYSIS,
            "input_path": str(structure_path),
            "binary_path": str(multiwfn),
            "version": version_info,
            "settings": settings_content,
            "artifacts": [{"path": a["path"], "kind": a.get("kind")} for a in artifacts],
            "workdir": str(workdir),
            "warnings": list(warnings),
        }
        task = {
            "analysis": ANALYSIS,
            "input_path": str(structure_path),
            "parameters": settings,
            "units": {
                "nprocs": "ranks",
                "maxcore_mb": "megabyte",
                "bond_factor": "covalent_radius_multiple",
                "max_bond_distance_angstrom": "angstrom",
            },
            "menu_paths": {"generate_orca_inputs": "22/-2/2/1", "bdd": "22/10", "cdft": "22/2"},
            "timeout": 3600,
            "threads": int(nprocs),
            "binary_path": str(multiwfn),
            "policy": {
                "local_run": True,
                "scheduler": None,
                "note": "3 vertical ORCA single points then Multiwfn CDFT option 22 (BDD + condensed)",
            },
        }
        manifest = provenance.make_manifest(result, task)
        out = workdir / "bdd_provenance_manifest.json"
        provenance.write_manifest(out, manifest)
        return str(out)
    except Exception:  # pragma: no cover - provenance must never break a run
        return None


def run_bdd_workflow(
    input_structure: str | os.PathLike[str],
    workdir: str | os.PathLike[str],
    *,
    method: str = DEFAULT_METHOD,
    nprocs: int = 16,
    maxcore: int = 2000,
    charge: int = 0,
    multiplicity: int = 1,
    bond_factor: float = 1.20,
    max_bond_distance: float = 2.20,
    top_n: int = 5,
    multiwfn: Optional[str | os.PathLike[str]] = None,
    orca: str | os.PathLike[str] = DEFAULT_ORCA,
    mpi_bin: str | os.PathLike[str] = DEFAULT_MPI_BIN,
    mpi_lib: str | os.PathLike[str] = DEFAULT_MPI_LIB,
    run: Callable[..., None] = _run,
) -> Dict[str, Any]:
    """Run the full vertical N/N+1/N-1 ORCA -> Multiwfn BDD workflow.

    ``input_structure`` may be any format Multiwfn can read (XYZ, MOL, ...); it is
    treated as a *fixed* geometry and copied into ``workdir`` as ``structure<ext>``.
    A non-empty ``workdir`` is refused so previous results are never overwritten.

    Returns a JSON-safe result dict; see the module docstring for the shape.
    """
    structure_path = Path(input_structure).expanduser().resolve()
    if not structure_path.is_file():
        raise BDDError(f"input structure does not exist: {structure_path}")
    if nprocs < 1 or maxcore < 1:
        raise BDDError("nprocs and maxcore must be positive")
    if top_n < 1:
        raise BDDError("top_n must be positive")

    # Accept composite "FUNC/BASIS" notation (e.g. the CLI default "B3LYP/6-31G*")
    # but hand ORCA/Multiwfn the simple-input form "FUNC BASIS" (space-separated).
    method = " ".join(str(method).replace("/", " ").split())

    states = derive_states(charge, multiplicity)

    multiwfn_path = Path(multiwfn).expanduser().resolve() if multiwfn else Path(_default_multiwfn()).expanduser().resolve()
    orca_path = Path(orca).expanduser().resolve()
    mpi_bin_path = Path(mpi_bin).expanduser().resolve()
    mpi_lib_path = Path(mpi_lib).expanduser().resolve()
    _validate_executable(multiwfn_path, "Multiwfn")
    _validate_executable(orca_path, "ORCA")
    if not mpi_bin_path.is_dir() or not mpi_lib_path.is_dir():
        raise BDDError(f"OpenMPI directories are missing: {mpi_bin_path}, {mpi_lib_path}")

    workdir = Path(workdir).expanduser().resolve()
    if workdir.exists() and any(workdir.iterdir()):
        raise BDDError(f"output directory is not empty: {workdir}")
    workdir.mkdir(parents=True, exist_ok=True)

    stable = workdir / f"structure{structure_path.suffix}"
    shutil.copy2(structure_path, stable)

    warnings: List[str] = []
    energies: Dict[str, float] = {}
    try:
        generate_orca_inputs(stable.name, workdir, multiwfn_path, method, states, run=run)
        patch_orca_inputs(workdir, nprocs, maxcore, states)
        energies = run_orca_states(workdir, orca_path, mpi_bin_path, mpi_lib_path, run=run)
        # Freeze the exact geometry ORCA actually used (12-decimal) for Multiwfn.
        atoms = parse_orca_geometry(workdir / "N.inp")
        write_xyz(atoms, workdir / "structure.xyz", "Coordinates used for ORCA/Multiwfn BDD")
        run_multiwfn_bdd(workdir, multiwfn_path, run=run)
        run_multiwfn_cdft(workdir, multiwfn_path, run=run)
        entries = parse_bdd_entries((workdir / "BDD.txt").read_text(encoding="utf-8"))
        bonds = filter_direct_bonds(atoms, entries, bond_factor, max_bond_distance)
        # Atom-condensed Fukui / dual descriptor is a secondary product: expose it
        # when Multiwfn wrote a parseable CDFT.txt, but never fail the whole run
        # over it (direct-bond BDD is the primary deliverable).
        try:
            atom_entries = parse_cdft_entries((workdir / "CDFT.txt").read_text(encoding="utf-8"))
        except (BDDError, OSError) as exc:
            atom_entries = []
            warnings.append(f"atom-condensed CDFT was not parsed: {exc}")
    except (BDDError, OSError, subprocess.SubprocessError) as exc:
        return {
            "status": "error",
            "analysis": ANALYSIS,
            "error": str(exc),
            "workdir": str(workdir),
            "energies_hartree": energies,
        }

    ranking = rank_bonds(bonds, top_n=top_n)
    atom_ranking: Dict[str, Any] = rank_atoms(atom_entries, top_n=top_n) if atom_entries else {}
    _write_direct_bonds(workdir / "BDD_direct_bonds.txt", bonds)
    _write_analysis_summary(
        workdir / "analysis_summary.txt", method, charge, multiplicity, states, energies,
        ranking, atom_ranking or None,
    )

    manifest = build_manifest(
        structure_path=stable,
        method=method,
        charge=charge,
        multiplicity=multiplicity,
        states=states,
        energies=energies,
        workdir=workdir,
        orca=orca_path,
        multiwfn=multiwfn_path,
        mpi_bin=mpi_bin_path,
        mpi_lib=mpi_lib_path,
        nprocs=nprocs,
        maxcore=maxcore,
        bond_factor=bond_factor,
        max_bond_distance=max_bond_distance,
        artifacts=_collect_artifacts(workdir),
        bond_ranking=ranking,
        atom_ranking=atom_ranking or None,
    )
    (workdir / "bdd_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True), encoding="utf-8"
    )
    provenance_manifest_path = write_provenance_manifest(
        workdir,
        structure_path=stable,
        method=method,
        states=states,
        energies=energies,
        multiwfn=multiwfn_path,
        nprocs=nprocs,
        maxcore=maxcore,
        bond_factor=bond_factor,
        max_bond_distance=max_bond_distance,
        artifacts=manifest["artifacts"],
        warnings=warnings,
    )

    return {
        "status": "success",
        "analysis": ANALYSIS,
        "method": method,
        "charge": charge,
        "multiplicity": multiplicity,
        "states": {k: {"charge": c, "multiplicity": m} for k, (c, m) in states.items()},
        "energies_hartree": {k: energies[k] for k in ("N", "N+1", "N-1")},
        "workdir": str(workdir),
        "structure_path": str(stable),
        "n_atoms": len(atoms),
        "bonds": [dict(b) for b in bonds],
        "n_direct_bonds": len(bonds),
        "nucleophilic_bonds": ranking["nucleophilic_bonds"],
        "electrophilic_bonds": ranking["electrophilic_bonds"],
        "hydrogen_contacts": ranking["hydrogen_contacts"],
        "highest_nucleophilic": ranking["highest_nucleophilic"],
        "highest_electrophilic": ranking["highest_electrophilic"],
        # Atom-condensed Fukui / dual descriptor (from CDFT.txt).
        "atom_condensed": [dict(a) for a in atom_entries],
        "n_atoms_condensed": len(atom_entries),
        "nucleophilic_atoms": atom_ranking.get("nucleophilic_atoms", []),
        "electrophilic_atoms": atom_ranking.get("electrophilic_atoms", []),
        "highest_nucleophilic_atom": atom_ranking.get("highest_nucleophilic_atom"),
        "highest_electrophilic_atom": atom_ranking.get("highest_electrophilic_atom"),
        "artifacts": manifest["artifacts"],
        "manifest_path": str(workdir / "bdd_manifest.json"),
        "provenance_manifest_path": provenance_manifest_path,
        "manifest": manifest,
        "warnings": warnings,
    }


# --------------------------------------------------------------------------- #
# Minimal CLI (``python -m multiwfn_agent.reactivity molecule.xyz --output-dir D``) #
# --------------------------------------------------------------------------- #
def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="ORCA/Multiwfn bond dual descriptor (BDD) analysis")
    parser.add_argument("input", type=Path, help="fixed-geometry structure file (XYZ/MOL/...)")
    parser.add_argument("--output-dir", type=Path, required=True, help="run directory (must be empty)")
    parser.add_argument("--method", default=DEFAULT_METHOD)
    parser.add_argument("--nprocs", type=int, default=16)
    parser.add_argument("--maxcore", type=int, default=2000)
    parser.add_argument("--charge", type=int, default=0)
    parser.add_argument("--multiplicity", type=int, default=1)
    parser.add_argument("--top-n", type=int, default=5)
    parser.add_argument("--multiwfn", default=None)
    parser.add_argument("--orca", default=DEFAULT_ORCA)
    parser.add_argument("--mpi-bin", default=DEFAULT_MPI_BIN)
    parser.add_argument("--mpi-lib", default=DEFAULT_MPI_LIB)
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = _build_arg_parser().parse_args(argv)
    try:
        result = run_bdd_workflow(
            args.input,
            args.output_dir,
            method=args.method,
            nprocs=args.nprocs,
            maxcore=args.maxcore,
            charge=args.charge,
            multiplicity=args.multiplicity,
            top_n=args.top_n,
            multiwfn=args.multiwfn,
            orca=args.orca,
            mpi_bin=args.mpi_bin,
            mpi_lib=args.mpi_lib,
        )
    except BDDError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    if result["status"] not in ("success", "ok"):
        print(f"ERROR: {result.get('error')}", file=sys.stderr)
        return 1
    print(f"BDD analysis complete: {result['workdir']}")
    for state in ("N", "N+1", "N-1"):
        print(f"  {state:3s} energy: {result['energies_hartree'][state]:.12f} Hartree")
    print("  Top nucleophilic (most negative BDD) heavy-atom bonds:")
    for b in result["nucleophilic_bonds"]:
        print(f"    {b['i']}{b['elem_i']}-{b['j']}{b['elem_j']}: {b['bdd']:+.6f}  d={b['distance']:.4f} A")
    print("  Top electrophilic (most positive BDD) heavy-atom bonds:")
    for b in result["electrophilic_bonds"]:
        print(f"    {b['i']}{b['elem_i']}-{b['j']}{b['elem_j']}: {b['bdd']:+.6f}  d={b['distance']:.4f} A")
    if result.get("n_atoms_condensed"):
        print("  Atom-condensed dual descriptor (CDD = f+ - f-):")
        for a in result["nucleophilic_atoms"]:
            print(f"    nucleophilic {a['index']}{a['element']}: CDD={a['cdd']:+.4f}")
        for a in result["electrophilic_atoms"]:
            print(f"    electrophilic {a['index']}{a['element']}: CDD={a['cdd']:+.4f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

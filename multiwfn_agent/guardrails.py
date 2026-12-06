"""Preflight validation and conservative scientific guardrails for Multiwfn.

The parser in this module deliberately extracts only documented header fields.
Unknown provenance is *not* a hard failure: it is classified as unverified and
must be disclosed rather than guessed.
"""
from __future__ import annotations

import json
import math
import os
import re
from pathlib import Path
from typing import Any, Mapping

SUPPORTED_FORMATS = {".fch", ".fchk", ".molden", ".wfn", ".wfx"}
GEOMETRY_FORMATS = {".xyz", ".pdb"}
ANALYSES = {"adch", "aim", "esp"}
PARAMETER_SCHEMA = {
    "adch": {"atom_density_mode": "1|2", "export_chg": "boolean"},
    "aim": {"atom_pairs": "list of distinct 1-based integer pairs", "target": "one 1-based atom pair", "bond_target": "alias for target", "bond_specific": "boolean", "reporting": "all|bond-specific", "search_nuclei": "boolean", "search_mode": "atomic_pairs|nuclear_positions|both"},
    "esp": {"grid_spacing_bohr": "bohr", "surface_isovalue": "electron_density_au", "export_surface": "boolean", "export_pqr": "boolean"},
}
COMMON_PARAMETERS = {"timeout": "seconds", "threads": "count", "claim_use": "quantitative|screening", "allow_approximate": "boolean", "orbital_index": "1-based integer", "state_index": "integer", "spin_treatment": "string"}
_PERIODIC_WORDS = ("pbc", "periodic", "crystal", "translation vector", "lattice")

_ELEMENTS = "XX H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr".split()
_ELEMENT_Z = {symbol: z for z, symbol in enumerate(_ELEMENTS) if z}
_FCHK_ARRAY = re.compile(r"^(.+?)\s+([IRC])\s+(?:N=\s*)?(\d+)\s*$")
_WFN_NUCLEUS = re.compile(r"^\s*([A-Z][a-z]?)\s+(\d+)\s+\(CENTRE\s+\d+\).*?CHARGE\s*=\s*([0-9.]+)", re.I)
_WFN_NUCLEUS_XYZ = re.compile(
    r"^\s*[A-Z][a-z]?\s+\d+\s+\(CENTRE\s+\d+\)\s+"
    r"([+-]?\d+\.\d+(?:[DdEe][+-]?\d+)?)\s+"
    r"([+-]?\d+\.\d+(?:[DdEe][+-]?\d+)?)\s+"
    r"([+-]?\d+\.\d+(?:[DdEe][+-]?\d+)?)"
)
BOHR_TO_ANGSTROM = 0.529177210903


def _number(value: Any) -> float | None:
    if isinstance(value, bool):
        return None
    try:
        out = float(value)
    except (TypeError, ValueError, OverflowError):
        return None
    return out if math.isfinite(out) else None


def _integer(value: Any) -> int | None:
    if isinstance(value, bool):
        return None
    try:
        out = int(value)
    except (TypeError, ValueError, OverflowError):
        return None
    return out


def _read_text(path: Path) -> str:
    with path.open("rb") as handle:
        raw = handle.read()
    if b"\x00" in raw:
        raise ValueError("binary/NUL bytes in a text wavefunction header")
    return raw.decode("utf-8-sig", errors="strict")


def _fchk_values(lines: list[str], key: str, kind: str, count: int) -> list[Any]:
    values: list[Any] = []
    for index, line in enumerate(lines):
        match = _FCHK_ARRAY.match(line.strip())
        if match and match.group(1).strip().lower() == key.lower() and match.group(2) == kind:
            declared = int(match.group(3))
            if count is not None and declared != count:
                raise ValueError(f"inconsistent {key} array length: {declared}, expected {count}")
            for follow in lines[index + 1 :]:
                stripped = follow.strip()
                if not stripped:
                    if values:
                        break
                    continue
                if _FCHK_ARRAY.match(stripped):
                    break
                tokens = stripped.replace("D", "E").replace("d", "e").split()
                try:
                    parsed = [int(x) if kind == "I" else float(x) for x in tokens]
                except ValueError as exc:
                    raise ValueError(f"invalid numeric data in {key}") from exc
                if kind == "R" and not all(math.isfinite(x) for x in parsed):
                    raise ValueError(f"non-finite numeric data in {key}")
                values.extend(parsed)
                if len(values) >= declared:
                    return values[:declared]
            raise ValueError(f"truncated {key} array: expected {declared} values, found {len(values)}")
    return []


def _parse_fchk(text: str) -> tuple[dict[str, Any], list[str]]:
    lines = text.splitlines()
    md: dict[str, Any] = {}
    issues: list[str] = []
    if not lines or not lines[0].strip():
        raise ValueError("missing fchk title/method line")
    md["method"] = None

    def integer_field(key: str) -> int | None:
        for idx, line in enumerate(lines):
            match = _FCHK_ARRAY.match(line.strip())
            if match and match.group(1).strip() == key and match.group(2) == "I":
                try:
                    if key in {"Number of atoms", "Charge", "Multiplicity", "Number of electrons", "Number of alpha electrons", "Number of beta electrons", "Number of translation vectors"}:
                        return int(match.group(3))
                    return int(lines[idx + 1].strip())
                except (ValueError, IndexError):
                    return None
        return None

    title = lines[1].strip() if len(lines) > 1 else ""
    route = ""
    for idx, line in enumerate(lines):
        match = _FCHK_ARRAY.match(line.strip())
        if match and match.group(1).strip() == "Route" and match.group(2) == "C":
            route_lines: list[str] = []
            for follow in lines[idx + 1 :]:
                if _FCHK_ARRAY.match(follow.strip()):
                    break
                route_lines.append(follow.strip())
            route = " ".join(route_lines).strip()
            break
    # A method/basis is accepted only from an explicit, single-token form; a
    # prose title that happens to contain a slash must never become a method.
    first_tokens = lines[0].strip().split()
    if len(first_tokens) == 1 and first_tokens[0].count("/") == 1:
        method, basis = first_tokens[0].split("/", 1)
        if method and basis:
            md["method"], md["basis"] = method, basis
    if title:
        md["source"] = title
        # A method/basis is accepted only from an explicit route/title form.
        for candidate in (route, title, lines[0]):
            parts = re.split(r"\s+", candidate.strip())
            if parts and "/" in parts[0] and len(parts[0].split("/")) == 2:
                md["method"], md["basis"] = parts[0].lstrip("#").split("/", 1)
                md["basis"] = md["basis"].split()[0]
                break
        if "method" not in md and route:
            tokens = route.split()
            if tokens and "/" in tokens[0]:
                md["method"], md["basis"] = tokens[0].lstrip("#").split("/", 1)
        if route:
            md["route"] = route
        if md.get("method") is None and len(lines) > 1:
            # formchk writes `<job>  <method>  <basis>` on the second line, which
            # is the authoritative fchk provenance when the title is prose. Only
            # a clean job/method/basis triple is accepted: any extra token means
            # the line carries more than method+basis, so nothing is guessed.
            job_keyword = re.compile(
                r"^(?:sp|fopt|optt?|opt=.+|freq|freq=.+|numfreq|stable.*|scan|irc.*|nmr|polar|force)$",
                re.I,
            )
            fields = [x for x in lines[1].split() if not job_keyword.match(x)]
            if len(fields) == 2:
                candidate_method = re.sub(r"^(?:RO|R|U)(?=[A-Za-z])", "", fields[0])
                if re.match(r"^[A-Za-z][A-Za-z0-9()\-+*_,]*$", candidate_method) and re.match(
                    r"^[A-Za-z0-9()\-+*_,]+$", fields[1]
                ):
                    md["method"], md["basis"] = candidate_method, fields[1]
    elif "/" in lines[0]:
        tokens = lines[0].strip().split()
        if len(tokens) == 1 and tokens[0].count("/") == 1:
            method, basis = tokens[0].split("/", 1)
            if method and basis:
                md["method"], md["basis"] = method, basis

    atoms = integer_field("Number of atoms")
    if atoms is None or atoms <= 0:
        raise ValueError("missing/invalid Number of atoms")
    md["atom_count"] = atoms
    atomic_numbers = _fchk_values(lines, "Atomic numbers", "I", atoms)
    if not atomic_numbers:
        nuclear = _fchk_values(lines, "Nuclear charges", "R", atoms)
        if nuclear:
            atomic_numbers = [int(round(x)) for x in nuclear]
    if atomic_numbers:
        if any(z < 1 or z >= len(_ELEMENTS) for z in atomic_numbers):
            raise ValueError("invalid atomic number")
        md["elements"] = [_ELEMENTS[z] for z in atomic_numbers]
    for key, name in (("Charge", "charge"), ("Multiplicity", "multiplicity"), ("Number of electrons", "electron_count"), ("Number of alpha electrons", "alpha_electrons"), ("Number of beta electrons", "beta_electrons")):
        value = integer_field(key)
        if value is not None:
            md[name] = value
    shells: list[int] | None = None
    for idx, line in enumerate(lines):
        match = _FCHK_ARRAY.match(line.strip())
        if match and match.group(1).strip() == "Shell types" and match.group(2) == "I":
            count = int(match.group(3))
            vals: list[int] = []
            for follow in lines[idx + 1 :]:
                if _FCHK_ARRAY.match(follow.strip()):
                    break
                vals.extend(int(x) for x in follow.split())
                if len(vals) >= count:
                    break
            if len(vals) != count:
                raise ValueError("truncated Shell types array")
            shells = vals
            # Gaussian SP shells may be encoded as negative shell types even
            # without ECP; only charge/shell-count agreement detects ECP.
            from collections import Counter
            ecp_markers = [i for i, x in enumerate(vals) if x < -1]
            # Negative -2/-3 commonly means merged SP shells, not ECP. Search
            # the explicit ECP potential arrays rather than misclassify.
            ecp_len = None
            for idx, line in enumerate(lines):
                m = _FCHK_ARRAY.match(line.strip())
                if m and m.group(1).strip() == "ECP-LenNCZ":
                    ecp_len = int(m.group(3))
                    break
            if ecp_len is not None:
                md["has_ecp"] = ecp_len > 0
            break
    coordinates_fchk = _fchk_values(lines, "Current cartesian coordinates", "R", 3 * atoms)
    if coordinates_fchk:
        md["coordinates"] = coordinates_fchk[: 3 * atoms]
        md["coordinates_unit"] = "bohr"
    mo = False
    basis_functions = None
    mo_arrays = 0
    for line in lines:
        match = _FCHK_ARRAY.match(line.strip())
        if not match:
            continue
        if match.group(1).strip() in {"Alpha MO coefficients", "Beta MO coefficients", "MO coefficients"} and match.group(2) == "R":
            mo = True
            count = int(match.group(3))
            values = _fchk_values(lines, match.group(1).strip(), "R", count)
            if len(values) != count:
                raise ValueError("truncated fchk MO coefficient array")
            if basis_functions is not None and count % basis_functions != 0:
                raise ValueError("fchk MO coefficient count is inconsistent with basis functions")
            mo_arrays += 1
        if match.group(1).strip() in {"Number of basis functions", "Number of independent functions"} and match.group(2) == "I":
            basis_functions = integer_field(match.group(1))
    md["has_orbitals"] = mo
    md["mo_array_count"] = mo_arrays
    if basis_functions is not None:
        md["basis_functions"] = basis_functions
    coordinates = _fchk_values(lines, "Current cartesian coordinates", "R", atoms * 3)
    if coordinates and len(coordinates) != atoms * 3:
        raise ValueError("truncated fchk coordinate array")
    if basis_functions is None and not mo:
        issues.append("no basis function or MO data found; input may be incomplete")
    if any(re.search(r"(?i)(?<![a-z])(?:nan|[+-]?inf(?:inity)?)(?![a-z])", line) for line in lines):
        md["non_finite_values"] = True
    translation_count = integer_field("Number of translation vectors")
    if translation_count:
        md["periodic"] = translation_count > 0
    return md, issues


def _parse_wfn(text: str) -> tuple[dict[str, Any], list[str]]:
    lines = text.splitlines()
    md: dict[str, Any] = {"source": lines[0].strip() if lines else ""}
    header = lines[1].strip() if len(lines) > 1 else ""
    atoms: list[str] = []
    charges: list[float] = []
    nuclear_coordinates: list[float] = []
    orbital_sections = 0
    expected_coefficients = None
    basis_functions = None
    current_values = None
    coefficient_count = 0
    header_match = re.search(r"(\d+)\s+MOL ORBITALS\s+(\d+)\s+PRIMITIVES\s+(\d+)\s+NUCLEI", header, re.I)
    if header_match:
        md["molecular_orbital_count"] = int(header_match.group(1))
        basis_functions = int(header_match.group(2))
        md["basis_functions"] = basis_functions
        if atoms and int(header_match.group(3)) != len(atoms):
            raise ValueError("WFN header nucleus count does not match parsed nuclei")
    for line in lines[1:]:
        nucleus = _WFN_NUCLEUS.match(line)
        if nucleus:
            symbol = nucleus.group(1).capitalize()
            z = int(round(float(nucleus.group(3))))
            if symbol in _ELEMENT_Z and z != _ELEMENT_Z[symbol]:
                raise ValueError(f"WFN element/atomic-number mismatch for {symbol}")
            atoms.append(symbol)
            charges.append(float(nucleus.group(3)))
            xyz = _WFN_NUCLEUS_XYZ.match(line)
            if xyz:
                coords = [float(token.replace("D", "E").replace("d", "e")) for token in xyz.groups()]
                if not all(math.isfinite(value) for value in coords):
                    raise ValueError("non-finite WFN nuclear coordinate")
                nuclear_coordinates.extend(coords)
        if re.match(r"^\s*MO\s+\d+", line):
            if current_values is not None:
                if expected_coefficients is not None and len(current_values) != expected_coefficients:
                    raise ValueError(f"truncated WFN MO coefficient block: found {len(current_values)}, expected {expected_coefficients}")
                coefficient_count += len(current_values)
                current_values = None
            orbital_sections += 1
            # Gaussian WFN stores one coefficient per contracted primitive for
            # each spherical MO; the header gives this count explicitly.
            expected_coefficients = basis_functions
            current_values = []
            continue
        if line.strip().startswith("END DATA"):
            break
        if orbital_sections:
            tokens = line.split()
            if tokens and all(re.fullmatch(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[DdEe][+-]?\d+)?", token) for token in tokens):
                values = [float(token.replace("D", "E").replace("d", "e")) for token in tokens]
                if any(not math.isfinite(value) for value in values):
                    raise ValueError("non-finite WFN MO coefficient")
                if current_values is None:
                    current_values = []
                current_values.extend(values)

            elif tokens:
                if current_values is not None and expected_coefficients is not None and len(current_values) < expected_coefficients:
                    raise ValueError("truncated WFN MO coefficient block")
                current_values = None
                expected_coefficients = None
    if current_values is not None:
        if expected_coefficients is not None and len(current_values) != expected_coefficients:
            raise ValueError(f"truncated WFN MO coefficient block: found {len(current_values)}, expected {expected_coefficients}")
        coefficient_count += len(current_values)
    md["orbital_count"] = orbital_sections
    md["coefficient_count"] = coefficient_count
    md["atom_count"] = len(atoms)
    if not atoms:
        raise ValueError("WFN contains no parseable nuclei")
    md["elements"] = atoms
    if len(nuclear_coordinates) == 3 * len(atoms):
        md["coordinates"] = nuclear_coordinates
        md["coordinates_unit"] = "bohr"
    md["has_orbitals"] = orbital_sections > 0
    if re.search(r"\bPBC\b|periodic|lattice|translation vector", text, re.I):
        md["periodic"] = True
    if header_match and int(header_match.group(3)) != len(atoms):
        raise ValueError("WFN header nucleus count does not match parsed nuclei")
    if header:
        md["source_header"] = header
        method = re.search(r"\b(Gaussian|ORCA|GAMESS|NWChem|Molpro|Psi4|Q-Chem)\b", header, re.I)
        if method:
            md["source_program"] = method.group(1)
    mult = re.search(r"\bmultiplicity\s*[=:]\s*(\d+)", lines[0] if lines else "", re.I)
    if mult:
        md["multiplicity"] = int(mult.group(1))
        md["multiplicity_source"] = "WFN title token"
    md["basis"] = None
    md["method"] = None
    md["charge"] = None
    if not orbital_sections:
        md["warnings"] = ["WFN header has nuclei but no MO sections; file may be truncated"]
    return md, [] if orbital_sections else ["no molecular orbital sections found"]


def _parse_wfx(text: str) -> tuple[dict[str, Any], list[str]]:
    # The XML-like WFX format is parsed with ElementTree, not regular expressions
    # for content, so tags in the header cannot be forged by unrelated text.
    import xml.etree.ElementTree as ET

    try:
        import re as _re
        text = _re.sub(r"<(/?)([A-Za-z][^>]*?)>", lambda m: "<" + m.group(1) + _re.sub(r"[^A-Za-z0-9_.-]", "_", _re.sub(r"\s*=.*$", "", m.group(2)).strip()) + ">", text)
        root = ET.fromstring("<WFX>" + text + "</WFX>")
    except ET.ParseError as exc:
        raise ValueError(f"malformed/truncated WFX XML: {exc}") from exc
    md: dict[str, Any] = {}

    def child(tag: str) -> Any:
        return root.find(tag.replace(" ", "_"))

    def scalar(tag: str, convert=str) -> Any:
        node = child(tag)
        if node is None or node.text is None or not node.text.strip():
            return None
        try:
            return convert(node.text.strip())
        except (ValueError, TypeError):
            return None

    md["atom_count"] = scalar("Number of Nuclei", int)
    if not md["atom_count"] or md["atom_count"] < 1:
        raise ValueError("WFX has missing/invalid Number of Nuclei")
    md["charge"] = scalar("Net Charge", int)
    md["multiplicity"] = scalar("Electronic Spin Multiplicity", int)
    md["electron_count"] = scalar("Number of Electrons", int)
    md["alpha_electrons"] = scalar("Number of Alpha Electrons", int)
    md["beta_electrons"] = scalar("Number of Beta Electrons", int)
    md["core_electrons"] = scalar("Number of Core Electrons", int)
    coords_node = child("Nuclear Cartesian Coordinates")
    if coords_node is not None and coords_node.text:
        try:
            coords = [float(x) for x in coords_node.text.split()]
        except ValueError:
            coords = []
        if len(coords) == 3 * md["atom_count"] and all(math.isfinite(x) for x in coords):
            md["coordinates"] = coords
            md["coordinates_unit"] = "bohr"
    names_node = child("Nuclear Names")
    z_node = child("Atomic Numbers")
    if names_node is not None and z_node is not None:
        names = (names_node.text or "").split()
        numbers = [int(x) for x in (z_node.text or "").split()]
        if len(names) == md["atom_count"] and len(numbers) == md["atom_count"]:
            elements = []
            for name, z in zip(names, numbers):
                match = re.match(r"([A-Za-z]+)", name)
                symbol = match.group(1).capitalize() if match else None
                if z < 1 or z >= len(_ELEMENTS):
                    raise ValueError("invalid WFX atomic number")
                if symbol and symbol in _ELEMENT_Z and _ELEMENT_Z[symbol] != z:
                    raise ValueError(f"WFX element/atomic-number mismatch for {symbol}")
                elements.append(_ELEMENTS[z])
            md["elements"] = elements
    title = scalar("Title")
    if title:
        md["source"] = title
        # WFX has no standardized method/basis tags. A title of the explicit
        # form method/basis is usable; otherwise provenance remains unknown.
        if "/" in title and " " not in title.strip():
            candidate_method, candidate_basis = title.strip().split("/", 1)
            if candidate_method.capitalize() in _ELEMENT_Z:
                md["source_element"] = candidate_method
                md["basis"] = candidate_basis
            else:
                md["method"], md["basis"] = candidate_method, candidate_basis
    mo_node = child("Molecular Orbital Primitive Coefficients")
    primitive_count = scalar("Number of Primitives", int)
    occupied_count = scalar("Number of Occupied Molecular Orbitals", int)
    md["has_orbitals"] = mo_node is not None
    if not md["has_orbitals"]:
        raise ValueError("WFX has no Molecular Orbital Coefficients block")
    mo_records = []
    current = None
    for node in mo_node:
        if node.tag == "MO_Number":
            if current is not None:
                mo_records.append(current)
            current = {"index": int((node.text or "0").strip()), "values": []}
            current["values"].extend(float(x.replace("D", "E")) for x in (node.tail or "").split())
        elif current is not None and node.tail:
            current["values"].extend(float(x.replace("D", "E")) for x in node.tail.split())
    if current is not None:
        mo_records.append(current)
    if mo_records and primitive_count:
        for record in mo_records:
            if len(record["values"]) != primitive_count:
                raise ValueError(f"WFX MO {record['index']} coefficient count {len(record['values'])} != primitive count {primitive_count}")
            if any(not math.isfinite(x) for x in record["values"]):
                raise ValueError("non-finite WFX MO coefficient")
        md["orbital_count"] = len(mo_records)
    elif occupied_count and primitive_count:
        # Standard WFX may instead expose a flat coefficient block.
        raw_coefficients = (mo_node.text or "").split()
        expected = occupied_count * primitive_count
        if len(raw_coefficients) != expected:
            raise ValueError(f"WFX coefficient count {len(raw_coefficients)} != occupied*primitives ({expected})")
        md["orbital_count"] = occupied_count
    issues = []
    edf_present = any("Additional_Electron_Density_Function" in node.tag for node in root)
    if edf_present:
        md["has_edf"] = True
    if child("Number of Core Electrons") is not None and (md.get("core_electrons") or 0) > 0:
        md["has_ecp"] = True
        issues.append("WFX core electrons indicate an ECP; core/valence density treatment must be checked")
    return md, issues


def _parse_molden(text: str) -> tuple[dict[str, Any], list[str]]:
    lines = text.splitlines()
    md: dict[str, Any] = {}
    atoms: list[str] = []
    coordinates: list[float] = []
    units = None
    in_atoms = False
    for line in lines:
        stripped = line.strip()
        if stripped.startswith("["):
            section = stripped.split()[0].lower()
            in_atoms = section == "[atoms]"
            header = stripped.lower()
            if in_atoms and re.search(r"\bau\b", header):
                units = "bohr"
            elif in_atoms and "ang" in header:
                units = "angstrom"
            continue
        if in_atoms and stripped:
            fields = stripped.split()
            if len(fields) >= 6:
                try:
                    int(fields[1])
                    z = int(fields[2])
                    xyz = [float(x.replace("D", "E")) for x in fields[3:6]]
                except ValueError as exc:
                    raise ValueError("malformed Molden atom record") from exc
                if any(not math.isfinite(x) for x in xyz):
                    raise ValueError("non-finite Molden atomic coordinate")
                symbol = fields[0].capitalize()
                if z < 1 or z >= len(_ELEMENTS):
                    raise ValueError("invalid Molden atomic number")
                if symbol in _ELEMENT_Z and _ELEMENT_Z[symbol] != z:
                    raise ValueError(f"Molden element/atomic-number mismatch for {symbol}")
                atoms.append(_ELEMENTS[z])
                coordinates.extend(xyz)
    if not atoms:
        raise ValueError("Molden contains no parseable [Atoms] section")
    md.update(atom_count=len(atoms), elements=atoms, coordinates_unit=units)
    md["coordinates"] = coordinates
    mo_match = re.search(r"^\[MO\]\s*$", text, re.M | re.I)
    if not mo_match:
        raise ValueError("Molden contains no [MO] section")
    tail = text[mo_match.end():]
    md["has_orbitals"] = bool(re.search(r"^\s*Sym\s*=", tail, re.M))
    if not md["has_orbitals"]:
        raise ValueError("Molden [MO] section has no orbital coefficients")
    energy_count = len(re.findall(r"^\s*Ene\s*=", tail, re.M))
    spin_count = len(re.findall(r"^\s*Spin\s*=", tail, re.M))
    occupation_count = len(re.findall(r"^\s*Occup\s*=", tail, re.M))
    if len({energy_count, spin_count, occupation_count}) != 1 or energy_count == 0:
        raise ValueError("inconsistent Molden MO energy/spin/occupation sections")
    md["orbital_count"] = energy_count
    occupations = []
    for match in re.finditer(r"^\s*Occup\s*=\s*([+-]?[0-9.]+)", tail, re.M):
        try:
            value = float(match.group(1))
        except ValueError as exc:
            raise ValueError("malformed Molden occupation") from exc
        if not math.isfinite(value):
            raise ValueError("non-finite Molden occupation")
        occupations.append(value)
    md["occupations"] = occupations
    # ORCA titles sometimes contain 'method/basis'; extract only that explicit form.
    title = ""
    title_match = re.search(r"^\[Title\]\s*$\n(.*?)(?=^\[|\Z)", text, re.M | re.S | re.I)
    if title_match:
        title = " ".join(title_match.group(1).strip().splitlines()).strip()
        md["source"] = title
    for source in (lines[0], title):
        match = re.search(r"\b([A-Za-z0-9+*_\-]+(?:/[A-Za-z0-9+*_\-]+)+)\b", source)
        if match and "/" in match.group(1):
            # Reject URL-like strings; retain only short method/basis tokens.
            tokens = match.group(1).split("/")
            if len(tokens) == 2 and all(len(x) < 40 for x in tokens):
                md["method"], md["basis"] = tokens
                break
    if re.search(r"\bECP\b|effective core|^\[pseudo\]", text[:mo_match.start()], re.I | re.M) or "ecp" in " ".join(lines[:8]).lower():
        md["has_ecp"] = True
    issues: list[str] = []
    _molden_consistency(md, issues)
    return md, issues


# Interatomic distance range is recorded only as neutral information. A declared
# unit is NOT judged from coordinate magnitude: a real case (xTB GFN2, board #310)
# showed that Angstrom-scale-looking numbers can be correct bohr values, so any
# such heuristic is a false-positive risk and is deliberately not applied here.
def _molden_consistency(md: dict[str, Any], issues: list[str]) -> None:
    coordinates = md.get("coordinates")
    elements = md.get("elements") or []
    if coordinates and len(coordinates) == 3 * len(elements) and len(elements) > 1:
        distances = []
        for i in range(len(elements)):
            for j in range(i + 1, len(elements)):
                a = coordinates[3 * i:3 * i + 3]
                b = coordinates[3 * j:3 * j + 3]
                distances.append(math.dist(a, b))
        md["interatomic_distance_range_declared_unit"] = [min(distances), max(distances)]
    occupations = md.get("occupations") or []
    if occupations:
        electron_count = sum(occupations)
        # Store an integral occupation sum as int so downstream type checks pass;
        # a genuinely fractional (state-averaged) sum stays a float.
        if abs(electron_count - round(electron_count)) < 1e-6:
            electron_count = int(round(electron_count))
        md["electron_count"] = electron_count
        if any(abs(value - round(value)) > 1e-6 for value in occupations):
            issues.append("fractional Molden occupations; electron count may be state-averaged")
        if any(value < 0 for value in occupations):
            md["electron_count_suspect"] = True
            issues.append("negative Molden occupation detected")
        # A sum below the neutral all-electron count is expected for valence-only
        # exports (GFN2-xTB freezes O 1s) and for ECP data whose core markers are
        # not visible here, so this is reported for review and never blocking.
        charge = md.get("charge")
        if charge is not None and not md.get("has_ecp"):
            expected = sum(_ELEMENT_Z.get(symbol, 0) for symbol in elements) - charge
            if expected > 0 and abs(electron_count - expected) > 1e-3:
                md["electron_count_review"] = True
                issues.append(
                    f"sum of Molden occupations {electron_count:g} differs from the neutral "
                    f"all-electron count {expected} for charge {charge}; expected for "
                    "valence-only/ECP exports and not auto-corrected or rejected"
                )
    if md.get("electron_count_suspect"):
        md["integrity_status"] = "suspect"


def _base_metadata(path: Path) -> dict[str, Any]:
    return {
        "path": str(path.resolve()),
        "format": path.suffix.lower().lstrip("."),
        "bytes": None,
        "atom_count": None,
        "elements": None,
        "charge": None,
        "multiplicity": None,
        "method": None,
        "basis": None,
        "source": None,
        "has_orbitals": False,
        "has_ecp": None,
        "periodic": False,
        "multi_frame": False,
        "non_finite_values": False,
        "provenance_status": "unverified",
        "capability": "unverified",
        "parse_warnings": [],
        "integrity_status": "consistent",
        "electron_count_suspect": False,
        "orbital_count_suspect": False,
        "electron_count_review": False,
        "upstream_log": None,
        "upstream_mismatch": False,
        "provenance_source": None,
        "sidecar": None,
    }


def _finish_metadata(md: dict[str, Any], issues: list[str], format_name: str) -> dict[str, Any]:
    if md.get("atom_count") and not md.get("elements"):
        issues.append("atom count is present but elements/atomic numbers are missing")
    md["parse_warnings"] = list(dict.fromkeys(issues))
    if md.get("has_orbitals"):
        md["provenance_status"] = "verified" if md.get("method") and md.get("basis") else "unverified"
    # Only verified provenance may be labelled quantitative: a valence-only or
    # undeclared export must not inherit a quantitative label it cannot support.
    if not md.get("has_orbitals"):
        md["capability"] = "unsupported"
    elif md.get("provenance_status") != "verified":
        md["capability"] = "unverified"
    else:
        md["capability"] = "quantitative"
    method = (md.get("method") or "").lower()
    # Header/title heuristics only affect classification, never invent fields.
    combined = " ".join(str(md.get(k) or "") for k in ("source", "route", "title")).lower()
    if re.search(r"\b(xtb|gfn[0-9x\-]*|pm3|am1|mndo|semiempirical|semi-empirical)\b", method + " " + combined):
        md["capability"] = "screening"
    return md


# ---------------------------------------------------------------------------
# Upstream engine log provenance (evidence-based, never inferred)
# ---------------------------------------------------------------------------
_BASIS_TOKEN = re.compile(
    r"^(?:def2|ma-def2|cc-pv|aug-cc-pv|6-31|6-311|sto-|sarc|x2c-|pcseg|pcss|iglo|ano-rcc|lanl|dhf)",
    re.I,
)
_SEMIEMPIRICAL_METHODS = re.compile(
    r"\b(?:gfn[0-9x\-]*|xtb|am1|pm3|pm6|pm7|mndo|indo|mindo[0-9]?|zindo|rm1)\b", re.I
)
_HF_METHOD = re.compile(r"^(?:r|u|ro)?hf$", re.I)
_ORCA_DIRECTIVES = {
    "opt", "optts", "freq", "numfreq", "anfreq", "tightscf", "verytightscf", "loosescf",
    "sloppyopt", "tightopt", "verytightopt", "loat", "rijcosx", "ri", "ri-j", "ri-jk",
    "ric", "norisc", "slowconv", "veryslowconv", "grid4", "grid5", "grid6", "defgrid2",
    "defgrid3", "normalprint", "largeprint", "smallprint", "miniprint", "noautostart",
    "autostart", "xcg", "nosym", "nodensity", "keepdens", "d4", "d3", "d3bj",
    "cpcm", "smd", "alpb", "nmr", "eprnmr", "moread", "noread", "pnos", "cbd",
    "shark", "cosx", "cosxgrid3", "rijcosz", "uno", "rpa", "corr", "composite",
}
_ORCA_TERMINATION = "****ORCA TERMINATED NORMALLY****"
_ORCA_ERRORS = (
    "ORCA finished by error termination",
    "aborting the run",
    "error termination in",
)
_GAUSSIAN_TERMINATION = "Normal termination of Gaussian"


def _detect_log_format(text: str) -> str | None:
    head = text[:200000]
    if "Entering Gaussian System" in text[:5000] or _GAUSSIAN_TERMINATION in text:
        return "gaussian"
    if "Error termination" in head and "Gaussian" in head:
        return "gaussian"
    if _ORCA_TERMINATION in text or re.search(r"^\|\s*\d+>\s*!", text, re.M):
        return "orca"
    return None


def _method_class(method: str | None) -> str | None:
    if not method:
        return None
    if _SEMIEMPIRICAL_METHODS.search(method):
        return "semiempirical"
    if _HF_METHOD.match(method):
        return "hartree-fock"
    return "dft"


def _parse_orca_log(text: str) -> dict[str, Any]:
    info: dict[str, Any] = {"format": "orca"}
    warnings: list[str] = []
    tokens: list[str] = []
    for line in text.splitlines():
        match = re.match(r"^\|\s*\d+>\s*!\s*(.+?)\s*$", line)
        if match:
            tokens.extend(token for token in match.group(1).split() if not token.startswith("%"))
    methods = [
        token for token in tokens
        if not _BASIS_TOKEN.match(token) and token.lower() not in _ORCA_DIRECTIVES
    ]
    basis_tokens = [token for token in tokens if _BASIS_TOKEN.match(token)]
    printed = re.search(r"Your calculation utilizes the basis:\s*(\S+)", text)
    if printed:
        # ORCA prints the basis it actually used; for a composite method with a
        # bundled basis (e.g. r2SCAN-3c) this can differ from the input echo.
        info["basis"] = printed.group(1)
        info["basis_source"] = "orca_utilized_basis_block"
        if basis_tokens:
            info["basis_declared"] = basis_tokens[0]
    elif basis_tokens:
        info["basis"] = basis_tokens[0]
        info["basis_source"] = "input_echo"
    if methods:
        info["method"] = methods[0]
    elif tokens:
        warnings.append("ORCA input echo has no recognizable method token")
    charge = re.search(r"^\s*Total Charge\s+Charge\s*\.+\s*(-?\d+)\s*$", text, re.M)
    if charge:
        info["charge"] = int(charge.group(1))
    multiplicity = re.search(r"^\s*Multiplicity\s+Mult\s*\.+\s*(\d+)\s*$", text, re.M)
    if multiplicity:
        info["multiplicity"] = int(multiplicity.group(1))
    atoms = re.search(r"^\s*Number of atoms\s*\.+\s*(\d+)\s*$", text, re.M)
    if atoms:
        info["atom_count"] = int(atoms.group(1))
    info["job_type"] = _job_type(tokens)
    if not methods:
        # Composite-method citation lines are not an input echo; never invent.
        info["method"] = None
    errors = [marker for marker in _ORCA_ERRORS if marker.lower() in text.lower()]
    if _ORCA_TERMINATION in text and not errors:
        info["termination"] = "normal"
    elif errors:
        info["termination"] = "error"
        warnings.append(f"ORCA log reports error termination: {errors[0]!r}")
    else:
        info["termination"] = "unterminated"
        warnings.append("ORCA log has no normal-termination marker; the job may be running or truncated")
    info["termination_verified"] = info["termination"] == "normal"
    if info.get("method"):
        info["method_class"] = _method_class(info["method"])
    if re.search(r"ECP PARAMETER INFORMATION|core charge reduced due to ECP", text, re.I):
        info["has_ecp"] = True
    if info.get("job_type") in ("opt", "ts-opt") and re.search(r"THE OPTIMIZATION DID NOT CONVERGE|OPTIMIZATION HAS NOT CONVERGED", text, re.I):
        info["optimization_converged"] = False
        warnings.append("ORCA optimization did not converge despite normal process termination")
    if info.get("method_class") == "semiempirical":
        warnings.append("upstream log declares a semiempirical method: screening-only, never quantitative")
    info["warnings"] = warnings
    return info


def _job_type(tokens: list[str]) -> str | None:
    lowered = {token.lower() for token in tokens}
    for keyword, label in (("optts", "ts-opt"), ("opt", "opt"), ("numfreq", "freq"), ("freq", "freq"), ("nmr", "nmr")):
        if keyword in lowered:
            return label
    return "single-point"


def _parse_gaussian_log(text: str) -> dict[str, Any]:
    info: dict[str, Any] = {"format": "gaussian"}
    warnings: list[str] = []
    route_lines: list[str] = []
    lines = text.splitlines()
    for index, line in enumerate(lines):
        if re.match(r"^\s*#", line):
            route_lines.append(line.strip())
            for follow in lines[index + 1 :]:
                stripped = follow.strip()
                if not stripped or stripped.startswith("-") or stripped.startswith("#"):
                    break
                route_lines.append(stripped)
            break
    route = " ".join(route_lines)
    if route:
        info["route"] = route
    method_basis = re.search(r"([A-Za-z][A-Za-z0-9()\-+,_]*)/([A-Za-z0-9()\-+,*]+)", route)
    if method_basis:
        info["method"] = method_basis.group(1)
        info["basis"] = method_basis.group(2)
        info["basis_source"] = "route_line"
    else:
        warnings.append("Gaussian route line has no method/basis token")
    match = re.search(r"Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)", text)
    if match:
        info["charge"] = int(match.group(1))
        info["multiplicity"] = int(match.group(2))
    atoms = re.search(r"NAtoms=\s*(\d+)", text)
    if atoms:
        info["atom_count"] = int(atoms.group(1))
    keywords = route.lower()
    info["job_type"] = "opt" if "opt" in keywords.split() or " opt" in keywords else ("freq" if "freq" in keywords else "single-point")
    if _GAUSSIAN_TERMINATION in text and "Error termination" not in text:
        info["termination"] = "normal"
    elif "Error termination" in text:
        info["termination"] = "error"
        warnings.append("Gaussian log reports an error termination")
    else:
        info["termination"] = "unterminated"
        warnings.append("Gaussian log has no 'Normal termination' marker; the job may be running or truncated")
    info["termination_verified"] = info["termination"] == "normal"
    method = info.get("method")
    if method:
        info["method_class"] = _method_class(method)
        stripped = re.sub(r"^(?:RO|R|U)(?=[A-Za-z])", "", method)
        if stripped != method and _method_class(stripped) is not None:
            info["method_normalized"] = stripped
            info["method_class"] = _method_class(stripped)
    if info.get("method_class") == "semiempirical":
        warnings.append("upstream log declares a semiempirical method: screening-only, never quantitative")
    info["warnings"] = warnings
    return info


_GEOMETRY_TOLERANCE_ANGSTROM = 1e-5


def _orca_final_geometry(text: str) -> dict[str, Any] | None:
    """Return the last CARTESIAN COORDINATES (ANGSTROEM) block ORCA printed."""
    lines = text.splitlines()
    starts = [i for i, line in enumerate(lines) if "CARTESIAN COORDINATES (ANGSTROEM)" in line.upper()]
    if not starts:
        return None
    elements: list[str] = []
    coordinates: list[float] = []
    for line in lines[starts[-1] + 1:]:
        tokens = line.split()
        if len(tokens) == 4 and re.fullmatch(r"[A-Za-z]{1,2}", tokens[0]):
            try:
                xyz = [float(token) for token in tokens[1:]]
            except ValueError:
                break
            if not all(math.isfinite(value) for value in xyz):
                return None
            elements.append(tokens[0].capitalize())
            coordinates.extend(xyz)
        elif elements:
            break
    if not elements or len(coordinates) != 3 * len(elements):
        return None
    return {
        "unit": "angstrom",
        "elements": elements,
        "coordinates": coordinates,
        "source": "orca_cartesian_coordinates_angstroem_final_block",
    }


def _gaussian_final_geometry(text: str) -> dict[str, Any] | None:
    """Return the last Gaussian Standard (else Input) orientation block."""
    lines = text.splitlines()
    starts = [i for i, line in enumerate(lines) if re.match(r"^\s*Standard orientation:", line, re.I)]
    if not starts:
        starts = [i for i, line in enumerate(lines) if re.match(r"^\s*Input orientation:", line, re.I)]
    if not starts:
        return None
    elements: list[str] = []
    coordinates: list[float] = []
    for line in lines[starts[-1] + 1:]:
        tokens = line.split()
        if len(tokens) == 6 and tokens[0].isdigit() and tokens[1].isdigit():
            z = int(tokens[1])
            if z < 1 or z >= len(_ELEMENTS):
                return None
            try:
                xyz = [float(token) for token in tokens[3:6]]
            except ValueError:
                break
            elements.append(_ELEMENTS[z])
            coordinates.extend(xyz)
        elif elements:
            break
    if not elements or len(coordinates) != 3 * len(elements):
        return None
    return {
        "unit": "angstrom",
        "elements": elements,
        "coordinates": coordinates,
        "source": "gaussian_standard_orientation_final_block",
    }


def _wavefunction_coordinates_angstrom(md: Mapping[str, Any]) -> tuple[list[str], list[float]] | None:
    coordinates = md.get("coordinates")
    elements = md.get("elements")
    unit = md.get("coordinates_unit")
    if not coordinates or not elements or unit not in {"bohr", "angstrom"}:
        return None
    if len(coordinates) != 3 * len(elements):
        return None
    factor = BOHR_TO_ANGSTROM if unit == "bohr" else 1.0
    return list(elements), [value * factor for value in coordinates]


def _pairwise_distances(coordinates: list[float]) -> list[float]:
    count = len(coordinates) // 3
    distances = []
    for i in range(count):
        for j in range(i + 1, count):
            a = coordinates[3 * i:3 * i + 3]
            b = coordinates[3 * j:3 * j + 3]
            distances.append(math.dist(a, b))
    return sorted(distances)


def _bind_geometry(md: Mapping[str, Any], record: Mapping[str, Any]) -> dict[str, Any]:
    """Prove the log describes *this* wavefunction, not merely a similar one.

    Binding is only claimed from data both sides actually carry. A rotation- or
    translation-invariant distance-spectrum match is reported separately from a
    direct per-atom match so the weaker evidence is never presented as the
    stronger one.
    """
    log_geometry = record.get("final_geometry")
    wavefunction = _wavefunction_coordinates_angstrom(md)
    if not log_geometry or not wavefunction:
        return {
            "status": "unavailable",
            "tolerance_angstrom": _GEOMETRY_TOLERANCE_ANGSTROM,
            "reason": "log or wavefunction carries no coordinates to bind",
        }
    elements, coordinates = wavefunction
    if elements != log_geometry["elements"]:
        return {
            "status": "fail",
            "mode": "composition",
            "tolerance_angstrom": _GEOMETRY_TOLERANCE_ANGSTROM,
            "reason": "element sequence differs between wavefunction and log final geometry",
        }
    direct = max(abs(a - b) for a, b in zip(coordinates, log_geometry["coordinates"]))
    if direct <= _GEOMETRY_TOLERANCE_ANGSTROM:
        return {
            "status": "pass",
            "mode": "direct",
            "max_deviation_angstrom": direct,
            "tolerance_angstrom": _GEOMETRY_TOLERANCE_ANGSTROM,
            "atoms_compared": len(elements),
            "log_source": log_geometry["source"],
        }
    spectrum_wf = _pairwise_distances(coordinates)
    spectrum_log = _pairwise_distances(log_geometry["coordinates"])
    if len(spectrum_wf) == len(spectrum_log) and spectrum_wf:
        spread = max(abs(a - b) for a, b in zip(spectrum_wf, spectrum_log))
        if spread <= _GEOMETRY_TOLERANCE_ANGSTROM:
            return {
                "status": "pass",
                "mode": "distance_spectrum",
                "max_deviation_angstrom": spread,
                "direct_max_deviation_angstrom": direct,
                "tolerance_angstrom": _GEOMETRY_TOLERANCE_ANGSTROM,
                "atoms_compared": len(elements),
                "log_source": log_geometry["source"],
                "note": "frames differ by a rigid transform; binding is rotation/translation invariant only",
            }
        return {
            "status": "fail",
            "mode": "distance_spectrum",
            "max_deviation_angstrom": spread,
            "direct_max_deviation_angstrom": direct,
            "tolerance_angstrom": _GEOMETRY_TOLERANCE_ANGSTROM,
            "reason": "interatomic distances differ beyond tolerance",
        }
    return {
        "status": "fail",
        "mode": "direct",
        "max_deviation_angstrom": direct,
        "tolerance_angstrom": _GEOMETRY_TOLERANCE_ANGSTROM,
        "reason": "coordinates differ beyond tolerance",
    }


_CONVERSION_RECORD_NAMES = ("conversion.sha256", "conversion.sha256sum", "conversion.json")


def _check_conversion(
    path: Path,
    md: Mapping[str, Any],
    conversion: str | os.PathLike[str] | None,
) -> dict[str, Any] | None:
    """Verify a producer-written conversion record that binds GBW -> wavefunction.

    Only a record that hashes *this* wavefunction is accepted as evidence; a
    record listing other files proves nothing about this export.
    """
    format_name = md.get("format")
    if conversion is None and format_name in {"fch", "fchk", "wfn", "wfx"}:
        # These formats either declare provenance in their own header or are
        # single-file exports; a sibling conversion record of some other tool is
        # irrelevant to them and must never block provenance.
        return {"status": "not_applicable", "reason": "format carries its own header provenance"}
    candidate: Path | None = Path(conversion) if conversion is not None else None
    if candidate is None:
        for name in _CONVERSION_RECORD_NAMES:
            sibling = path.parent / name
            if sibling.is_file():
                candidate = sibling
                break
    if candidate is None:
        if format_name in {"fch", "fchk"}:
            return {"status": "not_applicable", "reason": "fchk/fch provenance is declared in its own header"}
        if format_name in {"wfn", "wfx"}:
            return {"status": "not_applicable", "reason": "single-file wavefunction format"}
        return {"status": "missing", "reason": "no conversion record found next to the export"}
    if not candidate.is_file():
        return {"status": "missing", "reason": f"conversion record {candidate} does not exist"}
    try:
        from .provenance import sha256_file

        own_hash = sha256_file(path)
        text = candidate.read_text(encoding="utf-8")
    except (OSError, UnicodeError):
        return {"status": "unreadable", "path": str(candidate), "reason": "record cannot be read"}
    entries: list[dict[str, str]] = []
    for line in text.splitlines():
        fields = line.split()
        if len(fields) != 2 or len(fields[0]) != 64:
            continue
        if all(char in "0123456789abcdef" for char in fields[0].lower()):
            entries.append({"sha256": fields[0].lower(), "name": fields[1]})
    record: dict[str, Any] = {
        "path": str(candidate.resolve()),
        "entries": entries,
        "wavefunction_sha256": own_hash,
    }
    matched = [entry for entry in entries if entry["sha256"] == own_hash]
    if not entries:
        record.update(status="unreadable", reason="record has no sha256sum-style entries")
        return record
    if not matched:
        record.update(
            status="mismatch",
            reason="no record entry matches this wavefunction's sha256; the record describes other files",
        )
        return record
    record["matched_names"] = [entry["name"] for entry in matched]
    record["source_wavefunctions"] = [
        entry for entry in entries if not entry["name"].lower().endswith((".gbw", ".chk", ".wfn", ".molden", ".fchk"))
    ]
    record["source_binaries"] = [entry for entry in entries if entry["name"].lower().endswith((".gbw", ".chk"))]
    if record["source_binaries"]:
        record["status"] = "verified"
    else:
        record["status"] = "partial"
        record["reason"] = "wavefunction hash matches but no source wavefunction hash (.gbw/.chk) is recorded"
    return record


def _parse_upstream_log(text: str) -> tuple[dict[str, Any], list[str]]:
    format_name = _detect_log_format(text)
    if format_name is None:
        return {"format": None}, ["upstream log is not a recognized ORCA or Gaussian output; provenance not inferred"]
    if format_name == "orca":
        info = _parse_orca_log(text)
        geometry = _orca_final_geometry(text)
    else:
        info = _parse_gaussian_log(text)
        geometry = _gaussian_final_geometry(text)
    if geometry:
        info["final_geometry"] = geometry
        # The block's own element list is authoritative for the atom count.
        info["atom_count"] = len(geometry["elements"])
    return info, list(info.get("warnings") or [])


def _apply_upstream_log(
    md: dict[str, Any],
    upstream_log: str | os.PathLike[str] | None,
    path: Path,
    conversion: str | os.PathLike[str] | None = None,
) -> None:
    """Record explicit upstream engine evidence and prove its binding.

    Nothing is inferred from file names or directory layout: the log is parsed
    only when supplied, and an unparseable log leaves provenance unverified.
    Capability is upgraded only for a normally terminated job whose final
    geometry binds to this wavefunction and whose conversion record is verified.
    """
    md.setdefault("upstream_log", None)
    if upstream_log is None:
        return
    p = Path(upstream_log)
    try:
        stat = p.stat()
        text = _read_text(p)
        from .provenance import sha256_file

        record: dict[str, Any] = {"path": str(p.resolve()), "bytes": stat.st_size, "sha256": sha256_file(p)}
    except (OSError, UnicodeError, ValueError) as exc:
        md["upstream_log"] = {"path": str(p), "error": f"unreadable: {exc}"}
        md["parse_warnings"].append(f"upstream log {p.name} is unreadable; provenance not inferred")
        return
    parsed, warnings = _parse_upstream_log(text)
    record.update(parsed)
    record["warnings"] = warnings
    md["upstream_log"] = record
    issues = list(md.get("parse_warnings") or [])
    issues.extend(warnings)
    if not record.get("format"):
        md["parse_warnings"] = list(dict.fromkeys(issues))
        return
    atoms = record.get("atom_count")
    if isinstance(atoms, int) and isinstance(md.get("atom_count"), int) and atoms != md["atom_count"]:
        md["upstream_mismatch"] = True
        issues.append(
            f"upstream log atom count {atoms} disagrees with wavefunction atom count {md['atom_count']}; "
            "the log may belong to a different calculation"
        )
    for key, label in (("charge", "charge"), ("multiplicity", "multiplicity")):
        declared = record.get(key)
        if isinstance(declared, int) and isinstance(md.get(key), int) and declared != md[key]:
            md["upstream_mismatch"] = True
            issues.append(
                f"upstream log {label} {declared} disagrees with wavefunction {label} {md[key]}"
            )
    # Fill only genuinely absent fields, and always mark their evidence source.
    for key in ("charge", "multiplicity"):
        if md.get(key) is None and isinstance(record.get(key), int):
            md[key] = record[key]
            md["provenance_source"] = md.get("provenance_source") or "upstream_log"
    verified = bool(record.get("termination_verified"))
    usable = bool(md.get("has_orbitals"))
    binding = _bind_geometry(md, record)
    if record.get("format"):
        md["geometry_binding"] = binding
    if binding.get("status") == "fail":
        md["upstream_mismatch"] = True
        issues.append(
            "upstream log final geometry does not bind to this wavefunction "
            f"({binding.get('reason') or binding.get('mode')}); the log may describe a different calculation"
        )
    conversion_record = _check_conversion(path, md, conversion)
    if conversion_record is not None:
        md["conversion"] = conversion_record
    binding_ok = binding.get("status") == "pass"
    conversion_ok = (conversion_record or {}).get("status") in {"verified", "not_applicable"}
    if verified and record.get("method") and not binding_ok:
        issues.append(
            "upstream log method/basis is recorded but NOT accepted: the job's final geometry could not be "
            "bound to this wavefunction, so provenance stays unverified"
        )
    elif verified and record.get("method") and not conversion_ok:
        state = (conversion_record or {}).get("status", "missing")
        issues.append(
            f"upstream log and geometry bind, but conversion provenance is {state}: capability stays unverified "
            "until a conversion record hashing this wavefunction (and its source .gbw) is supplied"
        )
    elif verified and record.get("method") and not usable:
        # The file itself is unusable (e.g. an ORCA .gbw needing conversion), so
        # log evidence is recorded but no capability is granted for it.
        issues.append("upstream log evidence recorded, but this file has no usable orbitals; export/convert it first")
    elif verified and record.get("method"):
        for key in ("method", "basis"):
            value = record.get(key)
            if not value:
                continue
            current = md.get(key)
            if current and str(current).lower() != str(value).lower():
                md["upstream_conflict"] = True
                issues.append(
                    f"upstream log {key} {value!r} disagrees with wavefunction header {current!r}; "
                    "both are recorded and no value is invented"
                )
            elif not current:
                md[key] = value
                md["provenance_source"] = "upstream_log"
        if record.get("method_class") == "semiempirical":
            md["capability"] = "screening"
        elif record.get("basis"):
            if record.get("method_class") == "hartree-fock":
                issues.append("upstream log declares Hartree-Fock: no electron correlation; interpret ADCH/AIM/ESP accordingly")
            if md.get("capability") != "screening":
                md["provenance_status"] = "verified"
                md["capability"] = "quantitative"
        else:
            issues.append("upstream log has a method but no basis; provenance stays unverified")
    elif record.get("method") and not verified:
        issues.append("upstream log method/basis is not accepted because the job is not normally terminated")
    if binding_ok:
        md["provenance_binding"] = True
    md["parse_warnings"] = list(dict.fromkeys(issues))


def _looks_like_molden(path: Path) -> bool:
    """Detect a Molden signature in an otherwise unsupported extension.

    A bounded prefix read only; nothing is parsed and no field is inferred.
    """
    try:
        with path.open("rb") as handle:
            head = handle.read(4096)
    except OSError:
        return False
    try:
        text = head.decode("utf-8-sig", errors="strict")
    except UnicodeError:
        return False
    return text.lstrip().lower().startswith("[molden format]")


def inspect_wavefunction(
    path: str | os.PathLike[str],
    *,
    sidecar: str | os.PathLike[str] | None = None,
    upstream_log: str | os.PathLike[str] | None = None,
    conversion: str | os.PathLike[str] | None = None,
) -> dict[str, Any]:
    """Return safe header metadata, or ``ok=False`` with explicit read errors.

    A failed inspection never raises for ordinary I/O or malformed-input errors.
    Unsupported extensions are rejected rather than guessed by content; a Molden
    signature in a foreign extension is named explicitly so the caller can
    rename the file deliberately instead of trusting a guessed format.

    ``sidecar`` optionally names an engine JSON export for a same-run cross-check.
    When omitted, only a conventional sibling name is used; nothing is inferred.
    ``upstream_log`` optionally names the engine's own text output (ORCA .out,
    Gaussian .log) whose method/basis/charge/termination are verified evidence;
    without it, provenance stays whatever the wavefunction header itself proves.
    """
    p = Path(path)
    md = _base_metadata(p)
    if p.suffix.lower() in GEOMETRY_FORMATS:
        md.update(ok=False, error_code="WAVEFUNCTION_REQUIRED", errors=[f"{p.suffix.lower()} is geometry-only and contains no wavefunction"])
        return md
    format_name = p.suffix.lower().lstrip(".")
    extension_mismatch = False
    if p.suffix.lower() not in SUPPORTED_FORMATS:
        if p.suffix.lower() == ".gbw" and upstream_log is not None:
            # ORCA's binary wavefunction cannot be inspected here, but the paired
            # log is still explicit evidence; the caller must convert it first.
            _apply_upstream_log(md, upstream_log, p, conversion)
            md.update(
                ok=False,
                error_code="UNSUPPORTED_FORMAT",
                errors=[".gbw is a binary ORCA wavefunction that this tool cannot inspect"],
                suggestions=[
                    "convert the .gbw with `orca_2mkl <name> -molden` and inspect the resulting .molden, "
                    "passing the same upstream_log"
                ],
            )
            return md
        if not _looks_like_molden(p):
            md.update(ok=False, error_code="UNSUPPORTED_FORMAT", errors=[f"unsupported wavefunction extension {p.suffix!r}; expected one of {sorted(SUPPORTED_FORMATS)}"])
            return md
        # The file carries the format's own explicit signature in a foreign
        # extension. It is inspected for quarantine reporting only: the result
        # is never ``ok`` until the caller renames it deliberately.
        format_name = "molden"
        extension_mismatch = True
        md["format"] = "molden"
    try:
        stat = p.stat()
        md["bytes"] = stat.st_size
        if not p.is_file():
            raise IsADirectoryError("not a regular file")
        if stat.st_size == 0:
            md.update(ok=False, error_code="EMPTY", errors=["file is empty"])
            return md
        text = _read_text(p)
    except PermissionError:
        md.update(ok=False, error_code="UNREADABLE", errors=[f"permission denied reading {p}"])
        return md
    except (OSError, UnicodeError, ValueError) as exc:
        md.update(ok=False, error_code="TRUNCATED_OR_MALFORMED" if isinstance(exc, ValueError) and "empty" in str(exc) else "UNREADABLE", errors=[str(exc)])
        return md
    if not text.strip():
        md.update(ok=False, error_code="EMPTY", errors=["file has no text content"])
        return md
    issues: list[str] = []
    try:
        if format_name in {"fch", "fchk"}:
            parsed, issues = _parse_fchk(text)
        elif format_name == "wfn":
            parsed, issues = _parse_wfn(text)
        elif format_name == "wfx":
            parsed, issues = _parse_wfx(text)
        else:
            parsed, issues = _parse_molden(text)
        md.update(parsed)
        md.update(_finish_metadata(md, issues, format_name))
        if extension_mismatch:
            md["extension_mismatch"] = True
            issues.append(
                f"extension {p.suffix!r} is not a supported wavefunction format; the content carries an explicit "
                "[Molden Format] signature, so it was inspected for quarantine reporting and is not accepted as-is"
            )
            md["parse_warnings"] = list(dict.fromkeys(issues))
        _check_sidecar_json(p, md, sidecar)
        _apply_upstream_log(md, upstream_log, p, conversion)
        md["ok"] = bool(md.get("has_orbitals")) and not md.get("non_finite_values")
        if extension_mismatch:
            md["ok"] = False
            md["error_code"] = "UNKNOWN_EXTENSION_MOLDEN_CONTENT"
            md["errors"] = [
                f"file extension {p.suffix!r} is not a supported wavefunction format although the content is Molden; rename to .molden only after confirming the producer and units explicitly"
            ]
            md["suggestions"] = ["rename to .molden to enable analysis; nothing about the export is assumed from the extension"]
        elif md.get("upstream_mismatch"):
            md["ok"] = False
            md["error_code"] = "UPSTREAM_LOG_MISMATCH"
            md["errors"] = [
                "supplied upstream log contradicts this wavefunction (atom count, charge or multiplicity); it is not accepted as provenance"
            ]
            md["suggestions"] = ["re-export the wavefunction from the same job as the supplied log, or omit upstream_log"]
        elif md.get("non_finite_values"):
            md["error_code"] = "NON_FINITE_INPUT"
            md["errors"] = ["wavefunction header contains non-finite numeric values"]
        elif md.get("integrity_status") == "suspect":
            md["ok"] = False
            md["error_code"] = "WAVEFUNCTION_INTEGRITY_SUSPECT"
            md["errors"] = list(md.get("parse_warnings") or ["wavefunction export integrity is suspect"])
        elif not md["ok"]:
            md["error_code"] = "ORBITALS_REQUIRED"
            md["errors"] = ["no molecular orbital data found; file may be truncated"]
        else:
            md["errors"] = []
    except (ValueError, TypeError, IndexError, OverflowError) as exc:
        md.update(ok=False, error_code="TRUNCATED_OR_MALFORMED", errors=[str(exc)])
    return md

_SIDECAR_KEYS = {
    "number of electrons": "electron_count",
    "number of molecular orbitals": "orbital_count",
    "number of unpaired electrons": "unpaired_electrons",
    "charge": "charge",
}


def _check_sidecar_json(
    path: Path,
    md: dict[str, Any],
    sidecar: str | os.PathLike[str] | None = None,
) -> None:
    """Cross-check an explicitly supplied engine JSON sidecar.

    Only an explicitly supplied sidecar (or a conventional sibling name) is used;
    absent files leave provenance unknown rather than inferred. A same-run
    disagreement marks the export suspect; nothing is corrected.
    """
    explicit = sidecar is not None
    sidecar_path: Path | None = Path(sidecar) if explicit else None
    if sidecar_path is None or not sidecar_path.is_file():
        sidecar_path = None
        for candidate in (path.with_suffix(path.suffix + ".json"), path.with_suffix(".json")):
            if candidate.is_file():
                sidecar_path = candidate
                break
    if sidecar_path is None:
        if explicit:
            md["sidecar"] = {"path": str(sidecar), "error": "supplied sidecar not found"}
            md["parse_warnings"].append("supplied sidecar JSON is not a readable file; provenance not checked")
        return
    sidecar = sidecar_path
    try:
        data = json.loads(sidecar.read_text(encoding="utf-8"))
    except (OSError, ValueError, TypeError) as exc:
        md["sidecar"] = {"path": str(sidecar), "error": f"unreadable JSON: {exc}"}
        md["parse_warnings"].append(f"sidecar JSON {sidecar.name} is unreadable; provenance not checked")
        return
    if not isinstance(data, Mapping):
        md["sidecar"] = {"path": str(sidecar), "error": "JSON root is not an object"}
        md["parse_warnings"].append(f"sidecar JSON {sidecar.name} is not an object; provenance not checked")
        return
    observed: dict[str, Any] = {}
    for key, name in _SIDECAR_KEYS.items():
        value = data.get(key)
        if isinstance(value, bool):
            continue
        if isinstance(value, int):
            observed[name] = value
    record = {"path": str(sidecar), "fields": observed}
    declared_method = data.get("method")
    if isinstance(declared_method, str) and declared_method.strip():
        record["method"] = declared_method.strip()
    md["sidecar"] = record
    issues = list(md.get("parse_warnings") or [])
    if "electron_count" in observed and md.get("electron_count") is not None:
        if abs(observed["electron_count"] - md["electron_count"]) > 1e-3:
            md["electron_count_suspect"] = True
            issues.append(
                f"sidecar electron count {observed['electron_count']} disagrees with "
                f"wavefunction occupation sum {md['electron_count']:g}"
            )
    if "orbital_count" in observed and md.get("orbital_count") is not None:
        if observed["orbital_count"] != md["orbital_count"]:
            md["orbital_count_suspect"] = True
            issues.append(
                f"sidecar orbital count {observed['orbital_count']} disagrees with "
                f"wavefunction orbital count {md['orbital_count']}"
            )
    if md.get("electron_count_suspect") or md.get("orbital_count_suspect"):
        md["integrity_status"] = "suspect"
    # A declared charge makes a below-neutral electron count interpretable, but a
    # valence-only export (frozen cores) legitimately reports fewer electrons, so
    # this is disclosed for review and never treated as a defect. (Real case:
    # GFN2-xTB freezes O 1s, so neutral H2O reports 8 valence electrons.)
    charge = observed.get("charge")
    electrons = observed.get("electron_count", md.get("electron_count"))
    elements = md.get("elements") or []
    if isinstance(charge, int) and isinstance(electrons, int) and elements:
        neutral = sum(_ELEMENT_Z.get(symbol, 0) for symbol in elements)
        expected = neutral - charge
        if expected > electrons > 0:
            md["electron_count_review"] = True
            issues.append(
                f"electron count {electrons} is below the neutral all-electron count {expected}; "
                "typical for valence-only/ECP exports and not auto-corrected or rejected"
            )
    md["parse_warnings"] = list(dict.fromkeys(issues))
    # A declared engine method in an explicit sidecar is real provenance, not an
    # inference: use it only to classify capability, never to fill header fields.
    declared = (record.get("method") or "").lower()
    if declared and re.search(r"\b(xtb|gfn[0-9x\-]*|pm3|am1|mndo|semiempirical|semi-empirical)\b", declared):
        md["capability"] = "screening"
        md["parse_warnings"].append(
            f"engine JSON sidecar declares semiempirical method {record['method']!r}: screening-only, not quantitative"
        )


def _normalize_pairs(value: Any) -> list[list[int]] | None:
    if isinstance(value, Mapping):
        raw = value.get("pairs", value.get("atom_pairs"))
    else:
        raw = value
    if raw is None:
        return None
    if isinstance(raw, (str, bytes)) or not isinstance(raw, (list, tuple)):
        return None
    pairs: list[list[int]] = []
    for pair in raw:
        if isinstance(pair, Mapping):
            i, j = pair.get("i"), pair.get("j")
        elif isinstance(pair, (list, tuple)) and len(pair) == 2:
            i, j = pair
        else:
            return None
        ii, jj = _integer(i), _integer(j)
        if ii is None or jj is None or isinstance(i, bool) or isinstance(j, bool) or isinstance(i, float) or isinstance(j, float):
            return None
        pairs.append([ii, jj])
    return pairs


def validate_input(
    path: str | os.PathLike[str],
    analysis: str,
    parameters: Mapping[str, Any] | None = None,
    metadata: Mapping[str, Any] | None = None,
    *,
    allow_unverified: bool = False,
    policy: Mapping[str, Any] | None = None,
    sidecar: str | os.PathLike[str] | None = None,
    upstream_log: str | os.PathLike[str] | None = None,
    conversion: str | os.PathLike[str] | None = None,
) -> dict[str, Any]:
    """Validate a wavefunction, analysis request and numeric parameters.

    Policy options (CLI equivalents): ``allow_approximate`` permits explicit
    quantitative-claim use of screening methods; ``claim_use`` defaults to
    ``quantitative``. Neither option suppresses scientific warnings.
    """
    errors: list[str] = []
    warnings: list[str] = []
    suggestions: list[str] = []
    codes: list[str] = []
    if not isinstance(parameters or {}, Mapping):
        errors.append("parameters must be a JSON object")
        params = {}
    else:
        params = dict(parameters or {})
    analysis = str(analysis).lower()
    if analysis not in ANALYSES:
        errors.append(f"unsupported analysis {analysis!r}; expected adch, aim or esp")
    allowed = set(COMMON_PARAMETERS) | set(PARAMETER_SCHEMA.get(analysis, {}))
    for key in params:
        if key not in allowed:
            errors.append(f"unknown parameter {key!r} for {analysis}; allowed: {sorted(allowed)}")
            codes.append("UNKNOWN_PARAMETER")
    md = dict(metadata) if isinstance(metadata, Mapping) else inspect_wavefunction(path, sidecar=sidecar, upstream_log=upstream_log, conversion=conversion)
    if isinstance(metadata, Mapping):
        # Metadata can be supplied by a caller, but never trust an ok flag to
        # bypass actual file checks or fabricate structural data.
        actual = inspect_wavefunction(path, sidecar=sidecar, upstream_log=upstream_log, conversion=conversion)
        if not actual.get("ok"):
            md = actual
        else:
            merged = dict(actual)
            for key in ("charge", "multiplicity", "method", "basis", "source", "elements", "atom_count", "electron_count", "alpha_electrons", "beta_electrons", "has_ecp", "periodic", "multi_frame", "non_finite_values", "has_orbitals", "integrity_status", "upstream_mismatch"):
                if key in md and md[key] is not None:
                    merged[key] = md[key]
            md = merged
    if not md.get("ok", False):
        errors.extend(md.get("errors", ["invalid input"]))
        if md.get("error_code"):
            codes.append(str(md["error_code"]))
    suggestions.extend(str(item) for item in (md.get("suggestions") or []))
    input_sha256 = None
    try:
        from .provenance import sha256_file

        input_sha256 = sha256_file(path)
    except (OSError, ImportError):
        pass

    # Header/numeric integrity checks.
    if md.get("ok"):
        if not md.get("has_orbitals"):
            errors.append("no molecular orbital data found; a geometry-only or truncated file cannot support wavefunction analysis")
            codes.append("ORBITALS_REQUIRED")
        if md.get("non_finite_values"):
            errors.append("wavefunction header contains non-finite coordinates or coefficients")
            codes.append("NON_FINITE_INPUT")
        if md.get("periodic"):
            errors.append("periodic/PBC wavefunctions are unsupported in v1 (isolated molecules only)")
            codes.append("PBC_UNSUPPORTED")
        if md.get("multi_frame"):
            errors.append("multi-frame trajectories are unsupported; supply one molecular wavefunction")
            codes.append("MULTI_FRAME_UNSUPPORTED")
        if not md.get("atom_count"):
            errors.append("atom count is unavailable")
        if md.get("atom_count") and md.get("elements") and len(md["elements"]) != md["atom_count"]:
            errors.append("atom count and element list are inconsistent")
        for key in ("atom_count", "multiplicity", "alpha_electrons", "beta_electrons"):
            value = md.get(key)
            if value is not None and (not isinstance(value, int) or isinstance(value, bool) or value < 0):
                errors.append(f"invalid {key} in wavefunction metadata")
        electron_value = md.get("electron_count")
        if electron_value is not None:
            # A state-averaged occupation sum can legitimately be an integral float.
            if isinstance(electron_value, bool) or not isinstance(electron_value, (int, float)):
                errors.append("invalid electron_count in wavefunction metadata")
            elif not math.isfinite(float(electron_value)) or float(electron_value) < 0:
                errors.append("invalid electron_count in wavefunction metadata")
        if md.get("multiplicity") == 1:
            pass
        elif isinstance(md.get("multiplicity"), int) and md["multiplicity"] > 1:
            warnings.append("open-shell wavefunction: AIM/ESP results require explicit spin-state interpretation; use spin density where appropriate")
        alpha, beta = md.get("alpha_electrons"), md.get("beta_electrons")
        if isinstance(alpha, int) and isinstance(beta, int):
            electrons = alpha + beta
            if md.get("electron_count") is not None and md["electron_count"] != electrons:
                errors.append("electron count is inconsistent with alpha + beta electrons")
            inferred = alpha - beta + 1
            if md.get("multiplicity") is not None and inferred != md["multiplicity"]:
                errors.append("multiplicity is inconsistent with alpha/beta electron counts")
        if md.get("charge") is not None and md.get("electron_count") is not None and md.get("elements"):
            # Compare neutral valence electron total only for all-electron data.
            if not md.get("has_ecp") and md.get("core_electrons", 0) == 0:
                nuclear = sum(_ELEMENT_Z.get(e, 0) for e in md["elements"])
                if nuclear - md["charge"] != md["electron_count"]:
                    warnings.append("charge/electron-count relationship does not match a neutral all-electron interpretation; verify ECP/core treatment")
        for key in ("method", "basis"):
            if not md.get(key):
                warnings.append(f"missing {key} provenance; results are unverified and must not be assigned an invented value")
                suggestions.append(f"supply {key} via validated metadata or regenerate the wavefunction with explicit provenance")
        if md.get("capability") == "screening":
            warnings.append("xTB/semiempirical provenance detected: quantitative AIM/ESP is not supported; results are screening-only unless explicitly approved")
        if md.get("provenance_status") == "verified":
            record = md.get("upstream_log") or {}
            if record.get("format"):
                warnings.append(
                    f"method/basis provenance verified from an explicit upstream {record['format']} log "
                    f"(sha256 {record.get('sha256')}); the wavefunction header itself did not declare it"
                )
        if md.get("upstream_conflict"):
            warnings.append("upstream log and wavefunction header disagree on method/basis; both values are recorded and neither is invented")
        if md.get("upstream_mismatch"):
            warnings.append("upstream log contradicts this wavefunction's atom count/charge/multiplicity; provenance was not accepted")
        if md.get("capability") == "unverified" and md.get("provenance_status") != "verified":
            warnings.append("method/basis provenance is unverified, so the export is not classified as quantitative-capable; treat ADCH/AIM/ESP values as comparative until provenance is established")
        if md.get("has_ecp") or any(_ELEMENT_Z.get(e, 0) >= 37 for e in (md.get("elements") or [])):
            warnings.append("ECP/heavy atoms detected or possible: Multiwfn Hirshfeld/ADCH EDF treatment may be incomplete; verify core-density handling before quantitative interpretation")
        if md.get("provenance_status") != "verified":
            warnings.append("wavefunction provenance is incomplete/unverified; this does not block analysis but limits scientific claims")
    # Inspection warnings are disclosed even when inspection failed, since a
    # rejected export's reason must remain visible.
    for warning in md.get("parse_warnings") or []:
        warnings.append(str(warning))

    # Parameters common to all analyses. Defaults are intentionally absent:
    # callers must record actual defaults in the manifest.
    for key in ("grid_spacing_bohr", "surface_isovalue", "timeout", "threads"):
        if key in params:
            value = _number(params[key])
            if value is None:
                errors.append(f"{key} must be a finite number")
                codes.append("NON_FINITE_PARAMETER")
            elif value <= 0:
                errors.append(f"{key} must be positive")
                codes.append("INVALID_PARAMETER")
            elif key == "threads" and (not float(value).is_integer() or not isinstance(params[key], int) or isinstance(params[key], bool)):
                errors.append("threads must be a positive integer")
    if "grid_spacing_bohr" in params:
        value = _number(params["grid_spacing_bohr"])
        if value is not None and value > 10:
            warnings.append("grid_spacing_bohr > 10 is very coarse for quantitative ESP/AIM surface work")
    if "surface_isovalue" in params:
        value = _number(params["surface_isovalue"])
        if value is not None and value < 1e-8:
            warnings.append("surface_isovalue < 1e-8 a.u. may be outside the useful electron-density range")
    if analysis == "aim":
        search_mode = params.get("search_mode")
        if search_mode is not None and search_mode not in {"all", "full", "atomic_pairs", "pairs", "nuclei", "nuclear"}:
            errors.append("search_mode must be all/full/atomic_pairs/pairs or nuclei/nuclear")
            codes.append("INVALID_PARAMETER")
        if params.get("search_nuclei") is False:
            warnings.append("search_nuclei=false requests nuclear-only CP search in v1; all-CP mode is not used")
        pairs = _normalize_pairs(params.get("atom_pairs"))
        if params.get("atom_pairs") is not None and pairs is None:
            errors.append("atom_pairs must be a list of distinct pairs of 1-based integer indices")
        if pairs:
            errors.append("nonempty atom_pairs targeted search is not implemented in v1; omit atom_pairs for the all-CP search and use target for post-search labeling")
            codes.append("UNSUPPORTED_PARAMETER_VALUE")
        if pairs is not None:
            if not pairs:
                errors.append("atom_pairs must be omitted or nonempty; v1 does not implement targeted searches")
            seen: set[tuple[int, int]] = set()
            for i, j in pairs:
                if i < 1 or j < 1 or i == j:
                    errors.append(f"invalid atom pair [{i},{j}]: indices must be distinct 1-based integers")
                if md.get("atom_count") and (i > md["atom_count"] or j > md["atom_count"]):
                    errors.append(f"atom pair [{i},{j}] exceeds atom count {md['atom_count']}")
                pair = (min(i, j), max(i, j))
                if pair in seen:
                    errors.append(f"duplicate atom pair [{i},{j}] (including reversed duplicates)")
                seen.add(pair)
        target = params.get("target", params.get("bond_target"))
        if target is not None:
            if isinstance(target, Mapping) and ("i" in target or "j" in target):
                target_pairs = _normalize_pairs([[target.get("i"), target.get("j")]])
            elif isinstance(target, (list, tuple)) and len(target) == 2 and all(isinstance(x, int) and not isinstance(x, bool) for x in target):
                target_pairs = _normalize_pairs([list(target)])
            else:
                target_pairs = _normalize_pairs(target)
            if target_pairs is None or len(target_pairs) != 1:
                errors.append("explicit target must be one atom pair, e.g. {'i':1,'j':2}")
            elif any(i < 1 or j < 1 or i == j or (md.get("atom_count") and (i > md["atom_count"] or j > md["atom_count"])) for i, j in target_pairs):
                errors.append("target atom pair contains invalid or out-of-range 1-based indices")
        elif params.get("bond_specific") or params.get("reporting", "").lower() in {"bond", "bond-specific", "bond_specific"}:
            errors.append("bond-specific AIM reporting requires an explicit target atom pair")
    if "atom_density_mode" in params and params["atom_density_mode"] not in (1, 2, "1", "2"):
        errors.append("atom_density_mode must be 1 (built-in) or 2 (external)")
    for key in ("export_chg", "export_surface", "export_pqr", "bond_specific", "search_nuclei", "allow_approximate"):
        if key in params and not isinstance(params[key], bool):
            errors.append(f"{key} must be boolean")
    if "reporting" in params and not isinstance(params["reporting"], str):
        errors.append("reporting must be a string")
    for key in ("orbital_index", "state_index"):
        if key in params and (_integer(params[key]) is None or int(params[key]) < 1):
            errors.append(f"{key} must be a positive integer")
    # Recursively reject non-finite JSON values rather than emitting NaN/Infinity.
    def walk(value: Any, location: str) -> None:
        if isinstance(value, float) and not math.isfinite(value):
            errors.append(f"non-finite value at {location}")
            codes.append("NON_FINITE_PARAMETER")
        elif isinstance(value, Mapping):
            for key, item in value.items():
                walk(item, f"{location}.{key}")
        elif isinstance(value, (list, tuple)):
            for index, item in enumerate(value):
                walk(item, f"{location}[{index}]")
    walk(params, "parameters")

    merged_policy = dict(policy or {})
    if "claim_use" in params:
        merged_policy["claim_use"] = params["claim_use"]
    if allow_unverified:
        merged_policy["allow_unverified"] = True
    if merged_policy.get("claim_use", "quantitative") == "quantitative" and md.get("capability") == "screening" and not merged_policy.get("allow_approximate"):
        errors.append("screening-only method cannot be used for a quantitative claim without allow_approximate=True")
        codes.append("QUANTITATIVE_METHOD_UNSUPPORTED")
        suggestions.append("use a suitable wavefunction method, or set claim_use='screening' / allow_approximate=True")
    return {
        "ok": not errors,
        "errors": list(dict.fromkeys(errors)),
        "error_codes": list(dict.fromkeys(codes)),
        "warnings": list(dict.fromkeys(warnings)),
        "metadata": md,
        "suggestions": list(dict.fromkeys(suggestions)),
        "input_sha256": input_sha256,
        "policy": merged_policy,
        "analysis": analysis,
        "parameters": params,
    }

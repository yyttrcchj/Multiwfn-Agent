"""Defensive parsers for Multiwfn 2026.12.3 text and native result files.

Public API is deliberately small and stdlib-only::

    parse(analysis: str, stdout: str, workdir: str) -> dict
    parse_adch(stdout: str, workdir: str = "") -> dict
    parse_aim(stdout: str, workdir: str = "") -> dict
    parse_esp(stdout: str, workdir: str = "") -> dict

The parser never invents values.  Absent optional values are represented by
``None`` and accompanied by ``missing_fields``/``warnings``.  In particular,
Multiwfn's surface extrema tables do not report an individual basin area, and
CPs.txt does not report density or Laplacian.  Those fields are enriched only
when the corresponding native CPprop.txt data are available.
"""

from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Any, Iterable

BOHR_TO_ANGSTROM = 0.529177210903
CHARGE_SUM_TOLERANCE = 1.0e-6
# Multiwfn prints per-atom corrected charges with f12.6 (6 decimals). Summing N
# independently rounded values can accumulate up to N * 0.5e-6 of pure rounding
# error, so the corrected-vs-reported check must scale with atom count. The
# final normalized charges are printed with f14.8 and are checked strictly.
PRINTED_CHARGE_DECIMALS = 6
AU_TO_KCAL = 627.51
AU_TO_EV = 27.2113838
_NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?"
_CP_HEADER = re.compile(
    rf"^\s*-+\s*CP\s+(\d+),\s*Type\s*(\([^)]*\))\s*-+\s*$", re.I
)
_AIM_SUMMARY_ROW = re.compile(
    rf"^\s*(\d+)\s+({_NUMBER})\s+({_NUMBER})\s+({_NUMBER})\s*"
    r"(\([+-]?\d+\s*,\s*[+-]?\d+\))"
)
_CPTYPE_TO_LABEL = {1: "(3,-3)", 2: "(3,-1)", 3: "(3,+1)", 4: "(3,+3)"}


def _number(value: str | None) -> float | None:
    """Parse a finite Fortran/real number, rejecting NaN and infinity."""
    if value is None:
        return None
    try:
        result = float(value.replace("D", "E").replace("d", "e"))
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def _unique_warnings(values: Iterable[str]) -> list[str]:
    return list(dict.fromkeys(str(value) for value in values if value))


def _base(analysis: str, stdout: str) -> dict[str, Any]:
    return {
        "analysis": analysis,
        "status": "missing",
        "summary": {},
        "warnings": [],
        "missing_fields": [],
        "sources": [],
    }


def _finish(result: dict[str, Any]) -> dict[str, Any]:
    result["warnings"] = _unique_warnings(result.get("warnings", []))
    result["missing_fields"] = _unique_warnings(result.get("missing_fields", []))
    return result


def _read_native(workdir: str, name: str) -> tuple[str | None, dict[str, Any] | None]:
    if not workdir:
        return None, None
    path = Path(workdir) / name
    try:
        if not path.is_file():
            return None, None
        return path.read_text(encoding="utf-8", errors="replace"), {
            "path": str(path.resolve()),
            "name": name,
            "format": name.rsplit(".", 1)[-1].lower(),
        }
    except OSError as exc:
        return None, {"path": str(path), "name": name, "error": str(exc)}


def parse_adch(stdout: str, workdir: str = "", metadata: dict[str, Any] | None = None) -> dict[str, Any]:
    """Parse corrected and final ADCH charges from Multiwfn stdout.

    Corrected charges are the actual ADCH result.  If Multiwfn subsequently
    prints normalized ``Final atomic charges``, those become the primary
    ``charge`` value and the corrected value is retained as ``adch_charge``.
    A non-finite value anywhere in a parsed atom record makes the result an
    error rather than silently dropping that atom.
    """
    result = _base("adch", stdout)
    corrected: list[dict[str, Any]] = []
    finals: list[dict[str, Any]] = []
    reported_sum: float | None = None
    corrected_terminated = False
    active_corrected = False
    active_final = False
    bad_numbers = 0
    corrected_group = -1
    final_group = -1
    for line in (stdout or "").splitlines():
        if "Atomic dipole moment corrected (ADC) charges" in line:
            active_corrected, active_final = True, False
            corrected_group += 1
            continue
        match = re.match(
            rf"^\s*Atom:\s*(\d+)\s*([A-Za-z]+)\s+Corrected charge:\s*({_NUMBER}|NaN|[-+]?Inf(?:inity)?)\s+Before:\s*({_NUMBER}|NaN|[-+]?Inf(?:inity)?)",
            line,
            re.I,
        )
        if match:
            index, element, charge_text, before_text = match.groups()
            charge, before = _number(charge_text), _number(before_text)
            bad_numbers += int(charge is None) + int(before is None)
            corrected.append(
                {
                    "index": int(index),
                    "element": element,
                    "charge": charge,
                    "adch_charge": charge,
                    "before_correction": before,
                    "provenance": "stdout:ADC charges",
                    "_table_group": corrected_group,
                }
            )
            continue
        if active_corrected:
            match = re.search(r"Summing up all corrected charges:\s*(\S+)", line)
            if match:
                reported_sum = _number(match.group(1))
                corrected_terminated = True
                active_corrected = False
                continue
        if "Final atomic charges:" in line:
            active_final, active_corrected = True, False
            final_group += 1
            continue
        if active_final:
            match = re.match(
                rf"^\s*Atom\s+(\d+)\s*\(\s*([A-Za-z]+)\s*\)\s*:\s*({_NUMBER}|NaN|[-+]?Inf(?:inity)?)",
                line,
                re.I,
            )
            if match:
                index, element, charge_text = match.groups()
                charge = _number(charge_text)
                bad_numbers += int(charge is None)
                finals.append(
                    {
                        "index": int(index),
                        "element": element,
                        "charge": charge,
                        "provenance": "stdout:final normalized charges",
                        "_table_group": final_group,
                    }
                )
    # Repeated population analyses are legal. Keep every occurrence, in order.
    atoms = list(corrected)
    by_index_final = {(atom["_table_group"], atom["index"]): atom for atom in finals}
    for atom in corrected:
        final = by_index_final.get((atom["_table_group"], atom["index"]))
        if final is not None:
            atom["normalized_charge"] = final["charge"]
            atom["normalization_provenance"] = final["provenance"]
            atom["charge"] = final["charge"]
            atom["charge_provenance"] = "stdout:final normalized charges"
        else:
            atom["charge_provenance"] = atom["provenance"]
    for atom in atoms:
        atom.pop("_table_group", None)
    if not corrected:
        result["missing_fields"].append("ADCH corrected-charge table")
    if atoms and not finals:
        result["warnings"].append(
            "Final normalized charges were not found; reporting corrected ADCH charges."
        )
        result["missing_fields"].append("final normalized charges")
    if bad_numbers:
        result["status"] = "error"
        result["warnings"].append(
            f"ADCH output contained {bad_numbers} non-finite or malformed atom value(s); "
            "affected charges are null. The run must not be treated as successful."
        )
    valid = [atom["charge"] for atom in atoms if atom["charge"] is not None]
    computed_sum = math.fsum(valid) if valid else None
    corrected_sum = math.fsum(a["adch_charge"] for a in atoms if a["adch_charge"] is not None) if any(a["adch_charge"] is not None for a in atoms) else None
    expected_net_charge = None
    if isinstance(metadata, dict):
        for key in ("net_charge", "charge"):
            candidate = _number(str(metadata.get(key))) if metadata.get(key) is not None else None
            if candidate is not None:
                expected_net_charge = candidate
                break
    complete_final_block = bool(finals) and len(finals) == len(corrected)
    expected_atoms = None
    if isinstance(metadata, dict):
        try:
            expected_atoms = int(metadata.get("num_atoms") or metadata.get("atom_count"))
        except (TypeError, ValueError):
            expected_atoms = None
    atom_count_valid = expected_atoms is None or len(corrected) == expected_atoms
    net_charge_valid = expected_net_charge is None or (
        computed_sum is not None and abs(computed_sum - expected_net_charge) <= CHARGE_SUM_TOLERANCE
    )
    complete = corrected_terminated and complete_final_block and atom_count_valid and net_charge_valid
    rounding_tolerance = CHARGE_SUM_TOLERANCE + 0.5 * 10 ** (-PRINTED_CHARGE_DECIMALS) * len(corrected)
    result["summary"] = {
        "atoms": atoms,
        "corrected_atom_count": len(corrected),
        "final_atom_count": len(finals),
        "sum": computed_sum,
        "corrected_sum": corrected_sum,
        "reported_sum": reported_sum,
        "sum_tolerance": CHARGE_SUM_TOLERANCE,
        "corrected_sum_tolerance": rounding_tolerance,
        "sum_valid": (
            computed_sum is not None
            and len(valid) == len(atoms)
            and (reported_sum is None or abs(corrected_sum - reported_sum) <= rounding_tolerance)
        ),
        "nonfinite_count": bad_numbers,
        "corrected_table_terminated": corrected_terminated,
        "complete": complete,
        "expected_atom_count": expected_atoms,
        "atom_count_valid": atom_count_valid,
        "expected_net_charge": expected_net_charge,
        "net_charge_valid": net_charge_valid,
    }
    if computed_sum is None:
        result["missing_fields"].append("finite ADCH charges")
    elif result["summary"]["sum_valid"] is False:
        result["warnings"].append(
            "Charge-sum consistency check failed (corrected-charge sum differs from reported sum "
            f"beyond rounding tolerance; corrected={corrected_sum}, reported={reported_sum}, "
            f"tolerance={rounding_tolerance:.2e}) or one or more charges are invalid."
        )
    if atoms and bad_numbers == 0:
        result["status"] = "success" if result["summary"]["sum_valid"] and complete else "partial"
        if not corrected_terminated:
            result["warnings"].append("ADCH corrected-charge table is truncated: no summing terminator.")
            result["missing_fields"].append("ADCH corrected-charge sum terminator")
        if not complete_final_block:
            result["warnings"].append("ADCH final atomic-charge block is missing or incomplete.")
        if not atom_count_valid:
            result["warnings"].append(f"ADCH atom count {len(corrected)} differs from input metadata {expected_atoms}.")
        if not net_charge_valid:
            result["warnings"].append(
                f"ADCH charge sum {computed_sum} differs from independently known net charge {expected_net_charge}."
            )
    if not atoms and "NaN" in (stdout or ""):
        result["status"] = "error"
        result["warnings"].append("ADCH output contains NaN but no parseable atom records.")
    return _finish(result)


def _parse_cpprop(text: str) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    current: dict[str, Any] | None = None
    for line in text.splitlines():
        header = _CP_HEADER.match(line)
        if header:
            current = {
                "index": int(header.group(1)),
                "type": re.sub(r"\s+", "", header.group(2)),
                "provenance": "CPprop.txt",
            }
            records.append(current)
            continue
        if current is None:
            continue
        match = re.match(r"\s*Position \(Bohr\):\s*(.*)$", line, re.I)
        if match:
            values = [_number(value) for value in match.group(1).split()[:3]]
            if len(values) == 3 and all(value is not None for value in values):
                current["coordinates_bohr"] = values
            else:
                current["warnings"] = ["Invalid CP position in CPprop.txt"]
            continue
        match = re.match(r"\s*Density of all electrons:\s*(\S+)", line, re.I)
        if match:
            current["rho"] = _number(match.group(1))
            if current["rho"] is None:
                current["warnings"] = current.get("warnings", []) + ["Non-finite CP density"]
            continue
        match = re.match(r"\s*Laplacian of electron density:\s*(\S+)", line, re.I)
        if match:
            current["laplacian"] = _number(match.group(1))
            if current["laplacian"] is None:
                current["warnings"] = current.get("warnings", []) + ["Non-finite CP Laplacian"]
            continue
        match = re.match(r"\s*Connected atoms:\s*(\d+)\s*\(.*?\)\s*--\s*(\d+)\s*\(", line, re.I)
        if match:
            current["atom_pair"] = [int(match.group(1)), int(match.group(2))]
            current["atom_pair_provenance"] = "CPprop.txt:Connected atoms"
    return records


def _parse_cps_txt(text: str) -> list[dict[str, Any]]:
    lines = [line for line in text.splitlines() if line.strip()]
    records: list[dict[str, Any]] = []
    if not lines:
        return records
    start = 0
    try:
        declared = int(lines[0].strip())
        start = 1
    except ValueError:
        declared = None
    for line in lines[start:]:
        fields = line.split()
        if len(fields) < 5:
            continue
        try:
            index = int(fields[0])
            cp_type = int(fields[4])
        except ValueError:
            continue
        xyz = [_number(value) for value in fields[1:4]]
        records.append(
            {
                "index": index,
                "coordinates_bohr": xyz if len(xyz) == 3 and all(v is not None for v in xyz) else None,
                "type": _CPTYPE_TO_LABEL.get(cp_type),
                "legacy_type": cp_type,
                "provenance": "CPs.txt",
            }
        )
    if declared is not None and declared != len(records):
        return records
    return records


def _merge_aim(
    summaries: list[dict[str, Any]],
    props: list[dict[str, Any]],
    files: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    merged: dict[tuple[int, str], dict[str, Any]] = {}
    order: list[tuple[int, str]] = []
    for source_group in (files, summaries, props):
        for incoming in source_group:
            key = (incoming["index"], incoming.get("type") or "")
            if key not in merged:
                merged[key] = dict(incoming)
                order.append(key)
            else:
                target = merged[key]
                if not incoming.get("sources"):
                    target.setdefault("sources", [])
                previous_provenance = target.get("provenance")
                sources = target.setdefault("sources", [])
                for source in (previous_provenance, incoming.get("provenance")):
                    if source and source not in sources:
                        sources.append(source)
                for field, value in incoming.items():
                    if field == "warnings":
                        target[field] = target.get(field, []) + value
                    elif value is not None and (
                        incoming.get("provenance") == "CPprop.txt"
                        or field in ("rho", "laplacian", "atom_pair", "sources", "warnings", "legacy_type", "atom_pair_provenance")
                    ):
                        target[field] = value
    result = [merged[key] for key in order]
    for cp in result:
        sources = cp.setdefault("sources", [])
        if cp.get("provenance") and cp["provenance"] not in sources:
            sources.append(cp["provenance"])
    return result


def parse_aim(stdout: str, workdir: str = "") -> dict[str, Any]:
    """Parse all CP summary occurrences, enriched by CPs.txt/CPprop.txt."""
    result = _base("aim", stdout)
    summaries: list[dict[str, Any]] = []
    in_summary = False
    warnings: list[str] = []
    for line in (stdout or "").splitlines():
        if "Summary of found CPs:" in line:
            in_summary = True
            continue
        if "The number of critical points of each type:" in line:
            counts_match = re.search(
                r"\(3,-3\):\s*(\d+),\s*\(3,-1\):\s*(\d+),\s*\(3,\+1\):\s*(\d+),\s*\(3,\+3\):\s*(\d+)",
                line,
            )
            if counts_match:
                result["summary"]["type_counts"] = dict(
                    zip(("(3,-3)", "(3,-1)", "(3,+1)", "(3,+3)"), map(int, counts_match.groups()))
                )
            continue
        if "Poincare-Hopf verification:" in line:
            result["summary"]["poincare_hopf"] = line.split(":", 1)[1].strip()
            continue
        if "Warning: Poincare-Hopf relationship is not satisfied" in line:
            warnings.append("Multiwfn reported an unsatisfied Poincare-Hopf relationship; CPs may be missing.")
        match = _AIM_SUMMARY_ROW.match(line)
        if in_summary and match:
            index, *values, cp_type = match.groups()
            xyz = [_number(value) for value in values]
            summaries.append(
                {
                    "index": int(index),
                    "coordinates_bohr": xyz if all(value is not None for value in xyz) else None,
                    "type": re.sub(r"\s+", "", cp_type),
                    "provenance": "stdout:Summary of found CPs",
                }
            )
            continue
        if in_summary and line.strip() and not re.match(r"^\s*(Index|No CP|\d)", line):
            in_summary = False

    native_files: list[dict[str, Any]] = []
    provenance: list[dict[str, Any]] = []
    cps_text, cps_source = _read_native(workdir, "CPs.txt")
    if cps_text is not None:
        native_files.extend(_parse_cps_txt(cps_text))
        if cps_source:
            provenance.append(cps_source)
    elif cps_source:
        result["warnings"].append(f"Could not read CPs.txt: {cps_source['error']}")
    props_text, props_source = _read_native(workdir, "CPprop.txt")
    props = _parse_cpprop(props_text or "")
    if props_text is not None and props_source:
        provenance.append(props_source)
    elif props_source:
        result["warnings"].append(f"Could not read CPprop.txt: {props_source['error']}")
    cps = _merge_aim(summaries, native_files, props)
    for cp in cps:
        cp.setdefault("coordinates_bohr", None)
        cp.setdefault("rho", None)
        cp.setdefault("laplacian", None)
        cp.setdefault("atom_pair", None)
        for warning in cp.pop("warnings", []):
            warnings.append(f"CP {cp['index']}: {warning}")
    for cp in cps:
        if cp.get("atom_pair") and cp.get("coordinates_bohr") and cp.get("type"):
            cp["canonical_identity"] = {
                "atom_pair": cp["atom_pair"],
                "coordinates_bohr": cp["coordinates_bohr"],
                "type": cp["type"],
            }
    if not summaries and not cps:
        result["warnings"].append("No AIM critical points were found in stdout or native exports.")
        if "No CP has been found" not in (stdout or ""):
            result["missing_fields"].append("AIM CP summary")
    for field in ("rho", "laplacian"):
        missing = sum(cp.get(field) is None for cp in cps)
        if missing:
            result["missing_fields"].append(f"{field} for {missing}/{len(cps)} CPs")
            warnings.append(f"{field} is unavailable for {missing}/{len(cps)} CPs; export CPprop.txt.")
    # Only (3,-1) bond critical points have a meaningful connected atom pair;
    # nuclear (3,-3), ring (3,+1) and cage (3,+3) CPs legitimately have none.
    bcps = [cp for cp in cps if cp.get("type") == "(3,-1)"]
    missing_pairs = sum(cp.get("atom_pair") is None for cp in bcps)
    if missing_pairs:
        result["missing_fields"].append(f"atom_pair for {missing_pairs}/{len(bcps)} (3,-1) CPs")
        warnings.append(
            f"atom_pair is unavailable for {missing_pairs}/{len(bcps)} (3,-1) CPs; "
            "generate topology paths and export CPprop.txt."
        )
    result["summary"].update(
        {
            "critical_points": cps,
            "count": len(cps),
            "stdout_summary_count": len(summaries),
            "native_file_sources": provenance,
            "type_counts": result["summary"].get(
                "type_counts",
                {
                    label: sum(cp.get("type") == label for cp in cps)
                    for label in ("(3,-3)", "(3,-1)", "(3,+1)", "(3,+3)")
                },
            ),
        }
    )
    result["warnings"].extend(warnings)
    result["sources"] = provenance
    result["status"] = "success" if cps else "missing"
    if cps and any(cp.get(field) is None for cp in cps for field in ("rho", "laplacian")):
        result["status"] = "partial"
    return _finish(result)


def _extreme_region_areas(text: str) -> list[dict[str, Any]]:
    """Parse optional option-14 blocks: area of a region around one extreme.

    Multiwfn prints the selected extreme's kind and value, then the integrated
    region area. It does not echo the index, so attribution is by kind+value.
    """
    blocks: list[dict[str, Any]] = []
    current: dict[str, Any] | None = None
    for line in text.splitlines():
        match = re.search(
            rf"Value of this surface (minimum|maximum):\s*({_NUMBER})\s*a\.u\.",
            line,
            re.I,
        )
        if match:
            if current and current.get("area_angstrom2") is not None:
                blocks.append(current)
            current = {
                "kind": "minimum" if match.group(1).lower() == "minimum" else "maximum",
                "value_au": _number(match.group(2)),
            }
            continue
        if current is None:
            continue
        match = re.search(r"Area of selected surface region:\s*(" + _NUMBER + r")\s*Angstrom\^2", line, re.I)
        if match:
            current["area_angstrom2"] = _number(match.group(1))
            continue
        match = re.search(r"Average value of selected surface region:\s*(" + _NUMBER + r")\s*a\.u\.", line, re.I)
        if match:
            current["average_value_au"] = _number(match.group(1))
            continue
        match = re.search(r"Number of surface vertices in selected surface region:\s*(\d+)", line, re.I)
        if match:
            current["region_vertices"] = int(match.group(1))
    if current and current.get("area_angstrom2") is not None:
        blocks.append(current)
    return blocks


def _esp_rows(text: str, source: str, units: str = "kcal/mol") -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    kind: str | None = None
    for line in text.splitlines():
        count = re.search(r"Number of surface (minima|maxima):\s*(\d+)", line, re.I)
        if count:
            kind = "minimum" if count.group(1).lower() == "minima" else "maximum"
            continue
        match = re.match(
            rf"^\s*\*?\s*(\d+)\s+({_NUMBER})\s+({_NUMBER})\s+({_NUMBER})\s+({_NUMBER})\s+({_NUMBER})\s+({_NUMBER})\s*$",
            line,
        )
        if kind and match:
            index, au, ev, kcal, x, y, z = match.groups()
            values = [_number(value) for value in (kcal, x, y, z)]
            row: dict[str, Any] = {
                "index": int(index),
                "kind": kind,
                "value_kcal_mol": values[0],
                "coordinates_bohr": (
                    [values[1] / BOHR_TO_ANGSTROM, values[2] / BOHR_TO_ANGSTROM, values[3] / BOHR_TO_ANGSTROM]
                    if all(value is not None for value in values[1:]) else None
                ),
                "coordinates_angstrom": values[1:],
                "value_au": _number(au),
                "value_ev": _number(ev),
                "area_angstrom2": None,
                "provenance": source,
                "value_unit": units,
            }
            rows.append(row)
    return rows


def _pdb_extrema(text: str, source: str) -> list[dict[str, Any]]:
    unit = "kcal/mol"
    if re.search(r"B-factor.*\bis eV\b", text, re.I):
        unit = "eV"
    rows: list[dict[str, Any]] = []
    for line in text.splitlines():
        if not line.startswith(("HETATM", "ATOM  ")):
            continue
        element = line[76:78].strip().upper()
        kind = {"C": "maximum", "O": "minimum"}.get(element)
        if kind is None:
            continue
        try:
            index = int(line[6:11])
            xyz = [float(line[30:38]), float(line[38:46]), float(line[46:54])]
            value = float(line[60:66])
        except ValueError:
            continue
        if not all(math.isfinite(value) for value in xyz + [value]):
            continue
        rows.append(
            {
                "index": index,
                "kind": kind,
                "value_kcal_mol": value if unit == "kcal/mol" else value * (627.51 / 27.2113838),
                "coordinates_bohr": [value / BOHR_TO_ANGSTROM for value in xyz],
                "coordinates_angstrom": xyz,
                "area_angstrom2": None,
                "provenance": source,
                "value_unit": unit,
            }
        )
    return rows


def _pqr_extrema(text: str, source: str) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for line in text.splitlines():
        if not line.startswith("HETATM"):
            continue
        element = line[76:78].strip().upper()
        kind = {"C": "maximum", "O": "minimum"}.get(element)
        fields = line.split()
        if kind is None or len(fields) < 8:
            continue
        try:
            values = [float(value) for value in fields[-6:-1]]
            index = int(line[6:11])
        except (ValueError, IndexError):
            continue
        xyz = values[:3]
        au = values[3]
        if not all(math.isfinite(value) for value in xyz + [au]):
            continue
        rows.append(
            {
                "index": index,
                "kind": kind,
                "value_kcal_mol": au * 627.51,
                "value_au": au,
                "coordinates_bohr": [value / BOHR_TO_ANGSTROM for value in xyz],
                "coordinates_angstrom": xyz,
                "area_angstrom2": None,
                "provenance": source,
                "value_unit": "a.u.",
            }
        )
    return rows


def parse_esp(stdout: str, workdir: str = "") -> dict[str, Any]:
    """Parse surface ESP extrema, using text exports as optional enrichment."""
    result = _base("esp", stdout)
    stdout_rows = _esp_rows(stdout or "", "stdout:surface extrema")
    rows = list(stdout_rows)
    provenance: list[dict[str, Any]] = []
    for name, parser, units in (
        ("surfanalysis.txt", _esp_rows, "kcal/mol"),
        ("surfanalysis.pdb", _pdb_extrema, "kcal/mol"),
        ("extrema.pqr", _pqr_extrema, "a.u."),
        ("ESPext.pdb", _pdb_extrema, "kcal/mol"),
    ):
        text, source = _read_native(workdir, name)
        if text is None:
            continue
        parsed = parser(text, name) if units != "a.u." else parser(text, name)
        if not parsed:
            result["warnings"].append(f"{name} was present but contained no parseable extrema; it was not used.")
            continue
        rows.extend(parsed)
        if source:
            provenance.append(source)
    # Prefer precise text/stdout tables; native PDB/PQR are lower-precision fallbacks
    # and corroboration, never separate observations of the same surface extreme.
    # Physical matching (not index alone) preserves extrema after user deletions.
    extrema: list[dict[str, Any]] = []
    for row in rows:
        xyz = row.get("coordinates_bohr") or []
        value = row.get("value_kcal_mol")
        if len(xyz) != 3 or not all(math.isfinite(v) for v in xyz):
            result["warnings"].append(f"Ignored {row['kind']} with invalid coordinates from {row['provenance']}.")
            continue
        if value is None or not math.isfinite(value):
            result["warnings"].append(f"Ignored {row['kind']} with non-finite ESP from {row['provenance']}.")
            continue
        match = next((old for old in extrema if old["kind"] == row["kind"] and
                      math.dist(old["coordinates_bohr"], xyz) * BOHR_TO_ANGSTROM < 0.01), None)
        if match is None:
            extrema.append(row)
            continue
        precise = row["provenance"].startswith("stdout") or row["provenance"] == "surfanalysis.txt"
        old_precise = match["provenance"].startswith("stdout") or match["provenance"] == "surfanalysis.txt"
        if precise and not old_precise:
            row["corroborating_sources"] = [match["provenance"]]
            extrema[extrema.index(match)] = row
        elif precise == old_precise and row["provenance"] != match["provenance"]:
            match.setdefault("corroborating_sources", []).append(row["provenance"])
    for block in _extreme_region_areas(stdout or ""):
        if block.get("value_au") is None or block.get("area_angstrom2") is None:
            continue
        candidates = [
            row
            for row in extrema
            if row["kind"] == block["kind"]
            and row.get("value_au") is not None
            and abs(row["value_au"] - block["value_au"]) <= 1.0e-6
        ]
        if len(candidates) == 1:
            row = candidates[0]
            row["area_angstrom2"] = block["area_angstrom2"]
            row["area_provenance"] = "stdout:calc. area in a region around a surface extreme"
            if block.get("average_value_au") is not None:
                row["region_average_value_au"] = block["average_value_au"]
            if block.get("region_vertices") is not None:
                row["region_vertices"] = block["region_vertices"]
        else:
            result["warnings"].append(
                f"Could not uniquely attribute a region area to {block['kind']} value "
                f"{block['value_au']} a.u. ({len(candidates)} candidates); area was not assigned."
            )
    for row in extrema:
        if row["area_angstrom2"] is None:
            result["missing_fields"].append(f"area for {row['kind']} {row['index']}")
    if extrema and any(row["area_angstrom2"] is None for row in extrema):
        result["warnings"].append(
            "Multiwfn reports no per-extremum area by default: option 14 needs an explicit "
            "value criterion to delimit the region. area_angstrom2 is null where no "
            "region-area block was present, and is criterion-dependent when present."
        )
    area_match = re.search(r"Overall surface area:\s*\S+\s+Bohr\^2\s*\(\s*(" + _NUMBER + r")\s+Angstrom\^2\)", stdout or "")
    surface_area = _number(area_match.group(1)) if area_match else None
    global_extrema: dict[str, Any] = {}
    for label, kind in (("minimum", "minimum"), ("maximum", "maximum")):
        match = re.search(
            rf"Global surface {label}:\s*({_NUMBER})\s*a\.u\.\s*at\s*({_NUMBER})\s+({_NUMBER})\s+({_NUMBER})\s*Ang",
            stdout or "",
            re.I,
        )
        if not match:
            continue
        au = _number(match.group(1))
        xyz = [_number(value) for value in match.groups()[1:4]]
        if au is None or not all(value is not None for value in xyz):
            continue
        global_extrema[label] = {
            "kind": kind,
            "value_au": au,
            "value_kcal_mol": au * AU_TO_KCAL,
            "value_ev": au * AU_TO_EV,
            "coordinates_angstrom": xyz,
            "coordinates_bohr": [value / BOHR_TO_ANGSTROM for value in xyz],
            "provenance": "stdout:Global surface extremum",
            "precision_note": "Multiwfn prints the global value with 6 decimals",
        }
    result["summary"] = {
        "extrema": extrema,
        "global_extrema": global_extrema or None,
        "count": len(extrema),
        "minimum_count": sum(row["kind"] == "minimum" for row in extrema),
        "maximum_count": sum(row["kind"] == "maximum" for row in extrema),
        "surface_area_angstrom2": surface_area,
        "native_file_sources": provenance,
    }
    result["sources"] = provenance
    if extrema:
        result["status"] = "success"
        if surface_area is None:
            result["missing_fields"].append("overall surface area")
    elif "The number of surface minima:     0" in (stdout or "") and "The number of surface maxima:     0" in (stdout or ""):
        result["status"] = "success"
    else:
        result["warnings"].append("No surface ESP extrema were found.")
    return _finish(result)


def parse(analysis: str, stdout: str, workdir: str, metadata: dict[str, Any] | None = None) -> dict[str, Any]:
    """Dispatch to an analysis parser; malformed/unknown input never raises."""
    parsers = {"adch": parse_adch, "aim": parse_aim, "esp": parse_esp}
    try:
        parser = parsers.get(str(analysis).strip().lower())
        if parser is None:
            return _finish(
                {
                    "analysis": str(analysis),
                    "status": "error",
                    "summary": {},
                    "warnings": [f"Unsupported analysis: {analysis!r}"],
                    "missing_fields": [],
                    "sources": [],
                }
            )
        if parser is parse_adch:
            return parser(stdout or "", workdir or "", metadata=metadata)
        return parser(stdout or "", workdir or "")
    except Exception as exc:  # Last-resort isolation for the execution layer.
        return _finish(
            {
                "analysis": str(analysis),
                "status": "error",
                "summary": {},
                "warnings": [f"Parser failure ({type(exc).__name__}): {exc}"],
                "missing_fields": ["parser output"],
                "sources": [],
            }
        )

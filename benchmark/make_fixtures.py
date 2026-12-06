#!/usr/bin/env python3
"""Materialize deterministic, small adversarial benchmark inputs.

These files are validation fixtures, not scientific examples. The one readable
unknown-provenance WFN contains no numeric wavefunction coefficients and is only
sent through preflight validation; it is never passed to Multiwfn.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "benchmark" / "fixtures"

WFN_HEADER = """Minimal preflight fixture
No method/basis claim; fixture generated for deterministic validation
"""
ATOM_O = " O   8   (CENTRE  1)  CHARGE = 8.0\n"
ATOM_C = " C   6   (CENTRE  2)  CHARGE = 6.0\n"
ORBITAL = """ MO 1 OCCUPIED= 2.0
  1   1   1   1\n"""


def write(name: str, text: str) -> None:
    (DEST / name).write_text(text, encoding="utf-8", newline="\n")


def main() -> None:
    DEST.mkdir(parents=True, exist_ok=True)
    write("malformed.wfn", "This is not a wavefunction\nNo nuclei\n")
    write("truncated.wfn", WFN_HEADER + ATOM_C + ATOM_O)
    write("unknown_provenance.wfn", WFN_HEADER + ATOM_C + ATOM_O + ORBITAL)
    write("atom_mismatch.wfn", WFN_HEADER + ATOM_C.replace("CHARGE = 6.0", "CHARGE = 8.0") + ATOM_O + ORBITAL)
    write("unsupported.gbw", "ORCA binary fixture placeholder\n")
    write("xtb.molden", """[Title]
GFN2-xTB/STO-3G screening fixture
[Atoms]
Angstrom
 C 1 6 0.0 0.0 0.0
 O 2 8 1.2 0.0 0.0
[MO]
 Sym= 1
 Ene= -1.0
 Spin= Alpha
 Occup= 2.0
  1 1 1 1
""")
    print(f"Wrote fixtures to {DEST}")


if __name__ == "__main__":
    main()

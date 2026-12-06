# Real-world fixture: xTB GFN2 Molden export (valence-only, foreign extension)

Copied byte-identically from a real run, not synthesized. Verified with `cmp`:

| file | sha256 | source |
| --- | --- | --- |
| `molden.input` | `eb7d9b8a6090b75477243bbc1e28e72c3beba6a1cc453678f6ce5dd8b7378104` | exported xTB Molden file |
| `xtbout.json` | `727f8a4fa80e94a568fa3a7ea48b63c6ce1fc0d98f61aa0617745ceabe8d4504` | corresponding xTB JSON output |
| `xtbopt.xyz` | `483204f44dafa2de68d561b46e85dfe7fd4f5394eaca719597c61bbf7fa6a228` | final xTB optimized geometry |

Producer: xTB 6.7.1 (edcfbbe), `xtb water.xyz --gfn 2 --opt tight --molden --json`
(see `xtbout.json` → `program call`). Neutral H2O, `[Atoms] AU`, `[Title]` empty,
no charge/multiplicity in the Molden header.

## What this fixture proves (and what it does not)

- The file's own `[Molden Format]` signature sits in a `.input` extension, which is
  not a supported wavefunction extension. Guardrails inspect it for a *quarantine
  report* (`ok=False`, `UNKNOWN_EXTENSION_MOLDEN_CONTENT`) and never accept it as-is.
- Coordinates: O–H = `1.8122752919577152` bohr = `0.959014784` Å, which equals
  `xtbopt.xyz` / `1.8897261254578292` componentwise. **`[Atoms] AU` is correct.**
  This is a declared-unit consistency check, not an inference of coordinate
  units from distance magnitudes. The recorded value is
  `interatomic_distance_range_declared_unit = [1.812275…, 2.918311…]`.
- Electron counts: occupations `2,2,2,2,0,0` → 8 electrons, 6 orbitals. `xtbout.json`
  agrees exactly (8 electrons, 6 orbitals, 0 unpaired), so `integrity_status` stays
  `consistent`. GFN2-xTB freezes the O 1s core, so 8 — not 10 — is the correct
  valence count; requiring 10 would be wrong.
- When the sidecar is supplied explicitly, its declared `method` (`GFN2-xTB`)
  classifies the export as `screening`, so a `quantitative` claim fails with
  `QUANTITATIVE_METHOD_UNSUPPORTED`. Without a sidecar the export is
  `provenance_status=unverified` / `capability=unverified` (never `quantitative`).

These files are inputs to `tests/test_guardrails.py::MoldenExportIntegrityTests`.
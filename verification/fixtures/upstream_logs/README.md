# Real-world fixtures: upstream engine log + conversion record

Copied byte-identically from real runs (verified with `cmp`), not synthesized.

## ORCA water (oracle for the whole provenance path)

| file | sha256 | source |
| --- | --- | --- |
| `orca_water.molden` | `cd98d13359b67fe7b2d2e2c346714edd5ad339157f91b5563bf79131ce712129` | exported ORCA water Molden file |
| `orca_water.out` | `93e424b836c498110889ef73aa9f863f57188c7814cdc3bd2773f308389ea26f` | corresponding ORCA output log |
| `conversion.sha256` | `9d6ad1b79ca09062cff35bc3f1b5a6667f1a5d732d943b4094c21c2e94aaf023` | derived from the ORCA export |

`conversion.sha256` records the real conversion the export came from:

```
f487784f72b31d216d1d0fad98391c42439f84d13e46422b72f4d8302b9b565a  orca.gbw
cd98d13359b67fe7b2d2e2c346714edd5ad339157f91b5563bf79131ce712129  orca_water.molden
```

The `.gbw` hash is the original ORCA wavefunction's hash; the wavefunction line is
this fixture's own hash, so the record is falsifiable: change one byte of the
Molden and the record no longer matches it.

Producer evidence inside `orca_water.out`: `! r2SCAN-3c Opt`, `! def2-SVP`,
`%pal nprocs 1`, `Total Charge 0`, `Multiplicity 1`, `Number of atoms 3`,
final `CARTESIAN COORDINATES (ANGSTROEM)` block, `****ORCA TERMINATED NORMALLY****`.

## Gaussian water

| file | sha256 | source |
| --- | --- | --- |
| `gaussian_water.fchk` | `b91eb9599f56b977cb1edf6b180031285f9ff1b4262916ed866efc3f81cce9b0` | exported Gaussian water formatted checkpoint |
| `gaussian_water.out` | `e6c25ac91fb316e13229ffbda8fdd8d9bb122369d0910b127c78ad1d26b76460` | corresponding Gaussian output log |

Route `#p B3LYP/6-31G(d) Opt Freq`, `Charge = 0 Multiplicity = 1`, `NAtoms= 3`,
`Normal termination of Gaussian 16`. The fchk carries its own header provenance,
so no conversion record applies to it (`status="not_applicable"`).

## What the tests require of this evidence

- `upstream_log` alone is **not** enough. `capability=quantitative` additionally needs
  the log's final geometry to bind to the wavefunction (per-atom within `1e-5` Å, or
  rigid-transform-invariant distance spectrum within `1e-5` Å) **and** a verified
  conversion record for ORCA-format exports. Measured here: direct binding
  `4.74e-07` Å for water, `4.76e-07` Å for phenol.
- A perturbed final geometry, a charge/multiplicity/atom-count contradiction, or a
  conversion record that hashes other files all leave capability `unverified` and, for
  geometry/charge contradictions, fail inspection with `UPSTREAM_LOG_MISMATCH`.
- A semiempirical method in the log is `screening` even with a bound geometry and a
  valid conversion record; it can never become `quantitative`.
- Nothing is inferred from file names or directory layout: without an explicit
  `upstream_log`, the ORCA Molden stays `provenance_status=unverified`.

Fixtures feed `tests/test_guardrails.py::UpstreamLogProvenanceTests`.
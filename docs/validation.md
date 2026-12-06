# Validation summary

This file summarizes software validation. Raw calculation evidence, internal reports and manuscript materials are intentionally excluded from the software repository.

## Tested release

- Python: 3.12.13
- Typer: 0.29.3 (optional CLI frontend)
- FastMCP: 4.2.7 (optional MCP server)
- pytest: 9.2.0
- Native target: Multiwfn 2026.12.3 noGUI

The isolated software release tree passed **205 tests with one optional skip**. The skipped test is a native C2 bond-metrics integration requiring a large private wavefunction; unit tests and the small licensed fixture tests passed. The current complete development regression suite, including the post-benchmark guardrail regression, passed **330 tests**.

The default CLI was also tested without Typer and FastMCP. Console and module help return usage text; invalid commands return nonzero status; missing native binaries produce a structured error rather than false success.

## Deterministic benchmark

The frozen `release-20261206T1030Z` benchmark passed:

- 53/53 tasks;
- 160/160 numerical observables with zero absolute error against accepted native goldens;
- 18/18 expected rejections;
- zero silent errors;
- 31 native executions;
- 124.160525 seconds total operational time.

The summary and manifest are under `benchmark/v2/results/release-20261206T1030Z/`. Per-task raw run directories are omitted. An independent audit in the authors' complete evidence archive passed 526 checks.

These are engineering conformance measurements, not chemical-accuracy or LLM-performance results. The run is a frozen v0.1.0 snapshot; the v0.1.1 maintenance changes postdate it and are covered by a separate regression test.

## Scientific boundaries

- The wrapper does not validate the chemical appropriateness of a method.
- Upstream SCF/geometry convergence is not inferred from successful parsing.
- ESP extrema are not atomic charges; BCP density is not a binding energy.
- Opt-only workflows do not prove minima or provide thermochemistry.
- xTB results, if used, are screening-only.
- BDD/CDFT support is provisional.
- Conformer search and periodic systems are outside this release's accepted scope.
- No valid LLM benchmark is reported; invalid pilot attempts are excluded and are not a 0% accuracy result.

## Reproduce

```bash
python -m pip install '.[dev]'
python -m pytest -q
(cd . && sha256sum -c SHA256SUMS)
```

The repository is private during development. Anonymous reviewer access and public archival are separate release steps.

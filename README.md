# WaveLedger

A narrow, auditable Python interface for **Multiwfn 2026.12.3** wavefunction post-processing.

> [!NOTE]
> WaveLedger was published as **Multiwfn-Agent** through v0.1.3. The v0.1.5 release
> sets the distribution name and primary `waveledger` command (correcting the
> `waveldger` typo in v0.1.4). The Python import package `multiwfn_agent` is
> unchanged, and both `waveldger` and `multiwfn-agent` are kept as deprecated
> compatibility aliases until v0.2.0.

Version 0.1.5 exposes three analyses through a shared execution core, a command-line interface, and an optional MCP server:

| Analysis | Delivered result |
|---|---|
| `adch` | Per-atom ADCH charges with finite-value, charge-sum and normalization checks |
| `aim` | Electron-density critical points, including BCP `(3,-1)`, with atom-pair mapping |
| `esp` | Molecular-surface ESP minima/maxima in kcal/mol, coordinates and available areas |

The tool validates inputs, observes native prompts through a PTY state machine, isolates each run, records hashes and provenance, and supports replay/verification. It does not optimize geometries, run quantum-chemistry jobs, infer interaction energies, or judge whether an electronic-structure method is scientifically appropriate.

> [!IMPORTANT]
> This is a constrained engineering tool, not a validated research pipeline for arbitrary chemistry. Native analyses can fail or return nonfinite values; these are reported as failures. No LLM success rate or general chemical-accuracy claim is made.

## Repository scope

This is a **software release repository**. It intentionally excludes manuscript drafts, Supporting Information, unpublished case-study evidence, raw wavefunctions, large grids, private run logs and internal audit archives. Those materials are preserved separately by the authors.

The source code and releases are hosted in the [WaveLedger repository](https://github.com/yyttrcchj/WaveLedger).

## Requirements

- Linux with working PTY support and Python 3.10+.
- Multiwfn 2026.12.3 noGUI, obtained separately from the official distribution.
- A wavefunction containing the basis/orbitals required by the chosen analysis.
- Optional: Typer for its CLI frontend; FastMCP for the MCP server. The default CLI also works without Typer.

Other Multiwfn versions are not asserted compatible. Unknown prompts fail closed.

## Install

From a clean checkout:

```bash
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
# Optional interfaces:
python -m pip install '.[cli,mcp]'
```

Or install the tested wheel from [GitHub Releases](https://github.com/yyttrcchj/WaveLedger/releases):

```bash
python -m pip install waveledger-0.1.5-py3-none-any.whl
```

## Configure and run

Set the native executable explicitly; do not rely on another machine's paths:

```bash
export MULTIWFN_BINARY=/path/to/Multiwfn_noGUI
waveledger doctor
waveledger run examples/CO.fch --analysis adch --params '{}' \
  --output-dir runs/example-adch --json
waveledger run examples/PhenolDimer.wfn --analysis aim --params '{}' \
  --output-dir runs/example-aim --json
waveledger run examples/CO.fch --analysis esp \
  --params '{"surface_isovalue":0.001}' --output-dir runs/example-esp --json
```

Use `waveledger --help` for commands and `python -m multiwfn_agent --help` for the module entrypoint. The former `waveldger` and `multiwfn-agent` commands still resolve to the same entry point and will be removed in v0.2.0.

The optional backend planner contains site-specific defaults. Public users must configure their own ORCA, Gaussian, xTB, OpenMPI, Multiwfn and scheduler paths. Backend discovery and `doctor` perform static inspection only; they do not submit jobs.

## Reproduce tests

```bash
python -m pip install '.[dev]'
python -m pytest -q
```

The release test suite requires the small licensed vendor fixtures under `examples/vendor/` and `verification/fixtures/`. A native C2 bond-metrics integration test is skipped when its large private wavefunction is unavailable; this is an optional integration test, not a unit-test failure.

## Benchmark

The deterministic benchmark definitions are in `benchmark/v2/`. The authoritative run summary is `benchmark/v2/results/release-20261206T1030Z/results.md`; raw per-task run directories are intentionally omitted. See [benchmark protocol](docs/benchmark-protocol.md) for scope and limitations.

Reported engineering results are not chemical-accuracy or LLM-performance measurements.

## Build Multiwfn

The wrapper is independent of the native build. To reproduce the tested local native build, obtain the official Multiwfn 2026.12.3 source separately and follow [build notes](docs/build.md). The wrapper does not relicense or redistribute Multiwfn.

## Documentation

- [Design and trust boundaries](docs/design.md)
- [Build instructions](docs/build.md)
- [Benchmark protocol](docs/benchmark-protocol.md)
- [Validation summary](docs/validation.md)
- [Release notes](docs/release-notes-v0.1.5.md)
- [Previous release notes (v0.1.4)](docs/release-notes-v0.1.4.md)
- [Previous release notes (v0.1.1)](docs/release-notes-v0.1.1.md)
- [Release scope](docs/release-scope.md)

## Licensing and citation

The wrapper and original documentation are MIT-licensed; see [LICENSE](LICENSE). Multiwfn, third-party programs and vendor examples retain their own terms; see [examples/Multiwfn_LICENSE.txt](examples/Multiwfn_LICENSE.txt).

When using Multiwfn, cite the required main papers:

- Lu, T.; Chen, F. *J. Comput. Chem.* **2012**, *33*, 580–592. DOI: [10.1002/jcc.22885](https://doi.org/10.1002/jcc.22885).
- Lu, T. *J. Chem. Phys.* **2024**, *161*, 082503. DOI: [10.1063/5.0216272](https://doi.org/10.1063/5.0216272).

`waveledger cite` prints attribution information. WaveLedger v0.1.3 is archived on Zenodo at [10.5281/zenodo.24889773](https://doi.org/10.5281/zenodo.24889773). The [concept DOI](https://doi.org/10.5281/zenodo.24889772) identifies WaveLedger across versions.

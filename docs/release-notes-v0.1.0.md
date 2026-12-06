# Multiwfn-Agent v0.1.0

This is a **software-only release** from a repository that is private during development. The release assets are the Python wheel and source distribution. Manuscripts, Supporting Information, raw calculation evidence and internal archives are intentionally not included.

## Features

- Guardrailed CLI and optional MCP interface for Multiwfn 2026.12.3.
- ADCH charges, AIM critical points and molecular-surface ESP extrema.
- Input validation, isolated PTY execution, artifact hashes, replay and verification.
- Deterministic benchmark definitions and a current run summary.
- Small licensed example inputs and native build notes.

## Validation

The isolated software tree passed **204 tests with one optional skip**. The skipped native integration test requires a large private wavefunction that is not distributed. The default CLI works without Typer; the MCP interface requires FastMCP.

The deterministic benchmark summary reports 53/53 tasks, 160/160 zero-error observables and 18/18 expected rejections with zero silent errors. These are engineering results, not chemical-accuracy or LLM-performance claims.

## Limitations

- Multiwfn must be obtained separately and cited.
- Configure backend paths for your own machine; discovery does not submit jobs.
- No claim of arbitrary chemical accuracy, general method validation, thermochemistry or binding energies.
- No valid LLM benchmark is reported.
- Conformer search and periodic systems are outside the accepted scope.
- Public repository access and archival DOI are pending.

## Install

```bash
python -m pip install multiwfn_agent-0.1.0-py3-none-any.whl
```

See the repository README for native setup, tests and citations. The wrapper is MIT-licensed; third-party components retain their own terms.

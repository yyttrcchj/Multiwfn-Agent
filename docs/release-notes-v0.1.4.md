# WaveLedger v0.1.4

This release renames the project and its distribution. It adds no chemistry
calculations, analyses or model-performance claims, and it does not change any
numerical parser, guardrail or provenance field.

## Renaming

| Item | Before (≤ v0.1.3) | Now (v0.1.4) |
|---|---|---|
| Project name | Multiwfn-Agent | WaveLedger |
| Distribution (`pyproject.toml` `name`) | `multiwfn-agent` | `waveldger` |
| Console command | `multiwfn-agent` | `waveldger` |
| MCP server name | `multiwfn-agent` | `waveldger` |
| Python import package | `multiwfn_agent` | `multiwfn_agent` (unchanged) |

- `waveldger` is the supported command. `multiwfn-agent` remains as a deprecated
  console-script alias pointing at the same entry point and is removed in v0.2.0.
- The import package `multiwfn_agent` is deliberately unchanged: `import
  multiwfn_agent`, `python -m multiwfn_agent` and the file paths recorded in the
  frozen `release-20261206T1030Z` benchmark manifest all keep working, so the
  archived per-file SHA-256 fingerprints stay verifiable.
- `scripts/run_demo.py` now defaults to the `waveldger` command and reads the
  `WAVELEDGER_CLI` environment variable (previously `MULTIWFN_AGENT_CLI`).
- `LICENSE`, `CITATION.cff`, `README.md`, `examples/README.md` and
  `docs/design.md` use the WaveLedger name.

## Not changed

- No change to ADCH, AIM or ESP parsers, PTY prompt tables, guardrails,
  `settings.ini` generation or manifest schema.
- `benchmark/v2/tasks.json` keeps the `multiwfn-agent-benchmark-v2` suite
  identifier, and the frozen result files under
  `benchmark/v2/results/release-20261206T1030Z/` are untouched.
- `build/RELEASE_ENVIRONMENT.txt` still records the validated v0.1.0 environment
  (`multiwfn-agent==0.1.0`); it is historical evidence, not a current pin.
- The v0.1.3 Zenodo record is immutable and still carries the former name.

## Install

```bash
python -m pip install waveldger-0.1.4-py3-none-any.whl
```

## Validation

- Regression suite: run `python -m pytest -q` after `python -m pip install '.[dev]'`.
- `waveldger --help` and the deprecated `multiwfn-agent --help` must both exit 0
  and list `inspect`, `run`, `replay`, `verify`, `cite`, `doctor`.

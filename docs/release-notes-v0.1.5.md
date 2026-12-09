# WaveLedger v0.1.5

This release corrects the misspelled package and command name introduced in
v0.1.4 (`waveldger` -> `waveledger`). It adds no chemistry calculations,
analyses or model-performance claims, and it does not change any numerical
parser, guardrail, manifest schema or frozen benchmark evidence.

## Renaming

| Item | v0.1.4 | Now (v0.1.5) |
|---|---|---|
| Project name | WaveLedger | WaveLedger |
| Distribution (`pyproject.toml` `name`) | `waveldger` | `waveledger` |
| Console command | `waveldger` | `waveledger` |
| MCP server name | `waveldger` | `waveledger` |
| Python import package | `multiwfn_agent` | `multiwfn_agent` (unchanged) |

- `waveledger` is the supported primary command. Both `waveldger` and
  `multiwfn-agent` remain as deprecated console-script aliases pointing at the
  same entry point until v0.2.0.
- The import package `multiwfn_agent` is deliberately unchanged: `import
  multiwfn_agent`, `python -m multiwfn_agent` and the file paths recorded in the
  frozen `release-20261206T1030Z` benchmark manifest all keep working, so the
  archived per-file SHA-256 fingerprints stay verifiable.
- `scripts/run_demo.py` now defaults to the `waveledger` command and reads the
  `WAVELEDGER_CLI` environment variable (falling back to `MULTIWFN_AGENT_CLI`).

## Not changed

- No change to ADCH, AIM or ESP parsers, PTY prompt tables, guardrails,
  `settings.ini` generation or manifest schema.
- `benchmark/v2/tasks.json` keeps the `multiwfn-agent-benchmark-v2` suite
  identifier, and the frozen result files under
  `benchmark/v2/results/release-20261206T1030Z/` are untouched.
- The historical v0.1.3 and v0.1.4 Zenodo records remain immutable.

## Install

```bash
python -m pip install waveledger-0.1.5-py3-none-any.whl
```

## Validation

- Regression suite: run `python -m pytest -q` after `python -m pip install '.[dev]'`.
- `waveledger --help`, `waveldger --help` and `multiwfn-agent --help` must all
  exit 0 and list `inspect`, `run`, `replay`, `verify`, `cite`, `doctor`.

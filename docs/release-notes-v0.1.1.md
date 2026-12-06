# Multiwfn-Agent v0.1.1

This software-only maintenance release adds two input-provenance safeguards that were validated after the frozen v0.1.0 benchmark snapshot. It does not add chemistry calculations, analyses or model-performance claims.

## Changes from v0.1.0

- Recognize Molden `[Pseudo]` sections as evidence of effective core potentials.
- Detect ORCA logs that terminate normally but explicitly state that an optimization did not converge, and emit a warning instead of treating process termination as optimization convergence.

A regression test covers both cases. These changes do not alter the ADCH, AIM or ESP numerical parsers or the frozen benchmark fixtures.

## Validation

- Current complete regression suite: **330 passed**.
- Software-only tree: **205 passed, 1 optional skip** because the large C2 wavefunction is intentionally not distributed.
- The frozen `release-20261206T1030Z` benchmark remains **53/53 tasks, 160/160 observables, 18/18 expected rejections and zero silent errors**. It was produced with the earlier v0.1.0 source and is retained as historical frozen evidence; it is not represented as a rerun against the v0.1.1 source.

## Install

```bash
python -m pip install multiwfn_agent-0.1.1-py3-none-any.whl
```

The repository remains private during development. Manuscripts, Supporting Information, raw calculations and internal archives are not Release assets. Public access and a Zenodo DOI remain pending author action.

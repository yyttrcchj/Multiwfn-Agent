# Deterministic benchmark protocol

## Purpose

The benchmark tests whether the wrapper executes intended native operations, validates inputs and provenance, rejects malformed or unsupported tasks, and returns parsed results without silent errors. It does not test LLM ability or general chemical accuracy.

## Task classes

The 53-task suite contains:

- 30 valid numerical tasks covering ADCH, AIM and ESP;
- expected rejection tasks for malformed inputs, invalid parameters, unsupported provenance and geometry mismatches;
- disclosure and API-error controls;
- one native watchdog-timeout control.

Expected numerical values are native-output checks. They are not experimental references or model outputs.

## Execution

The runner calls the public Python API. It does not submit scheduler jobs or access the network. Each native operation runs in an isolated directory with pinned settings and a timeout.

The manifest hashes the source tree, loaded bytecode, native executable, benchmark runner, tasks and input fixtures. A failed assertion, unexpected acceptance/rejection or source change causes a nonzero exit status.

## Metrics

Report task pass counts, numerical observable counts and absolute errors, expected-rejection counts, silent-error counts and native execution counts. Operational timing is metadata, not a performance comparison.

## Reproduce

Full task regeneration and execution require the authors' complete native evidence tree, including large wavefunctions and accepted per-task outputs that are not distributed in this software-only repository. The bundled frozen results preserve the original execution paths as provenance; those paths are not additional distributed files. With that evidence available, run:

```bash
python benchmark/v2/run_benchmark_v2.py \
  --threads 1 --timeout 600 \
  --output-dir benchmark/v2/results/my-run
```

The current summary and manifest are in `benchmark/v2/results/release-20261206T1030Z/`. Raw per-task directories and private source evidence are not distributed in this software repository.

## Interpretation limits

Passing the benchmark establishes tested software behavior for these fixtures. It does not establish arbitrary-input correctness, chemical accuracy, binding energies, thermochemistry, or LLM/agent performance.

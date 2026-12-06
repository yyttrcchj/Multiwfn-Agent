# Design and implementation contract

> [!IMPORTANT]
> **Manuscript DRAFT for final author/repository/archive metadata; C1–C5
> numerical analyses accepted.** Water ORCA/Gaussian runs are pipeline smoke only;
> C1–C4 are accepted case studies and C5 is accepted supplementary Opt-only
> evidence. ALIE, bond metrics and IGMH/IRI are accepted supplementary analyses;
> BDD remains provisional. Backend discovery still never submits jobs, and the
> package exposes no submission API. The LLM pilot is INVALID with zero
> reportable model outcomes.

## 1. Purpose and non-goals

`multiwfn-agent` v0.1 is a deterministic, auditable adapter around a fixed
Multiwfn noGUI build. It turns a typed analysis request into an isolated native
run, parses evidence into compact structured results, and records enough
provenance for another person or agent to verify and replay it.

The design follows the useful parts of `方案/ChatGPT.md` and
`方案/Gemini.md`: prompt-responsive execution instead of blind stdin strings,
format and physics guardrails, isolated settings/output, hashes and manifests,
and strong baselines. It deliberately does **not** adopt their speculative
success rates, publication probabilities, broad 15–25 tool target, or claims
that a wrapper alone is a novel scientific method.

### In scope

- Multiwfn **2026.12.3** noGUI, finite isolated molecules.
- ADCH atomic charges (main function `7 -> 11`).
- QTAIM electron-density critical points, including BCPs (topology main
  function `2`, select function `1`).
- Quantitative molecular-surface ESP extrema (main function `12`).
- CLI plus optional MCP, with the same validation/execution/provenance core.
- Replay of recorded tasks and hash verification of recorded evidence.
- Optional read-only discovery/planning for existing site backend scripts;
  no engine execution or submission.

### Out of scope

Geometry optimization, SCF, ORCA/Gaussian/xTB execution, automatic wavefunction
generation/conversion, periodic systems, trajectories/multi-frame input,
CDFT, excited-state hole/electron analysis, IGMH/RDG, NEB, surface rendering,
LLM fine-tuning, and autonomous chemical interpretation. These require separate
scientific contracts; adding them is not a matter of adding menu numbers.

## 2. Layers and trust boundaries

```mermaid
flowchart TD
    C["CLI / MCP / Python caller"] --> T["Typed task\nanalysis + parameters + policy"]
    T --> V["validate_input\nformat, metadata, physics policy"]
    V -->|"reject"| E["Structured error + remediation"]
    V -->|"allow with warnings"| X["Execution core"]
    X --> S["Per-run workspace\ninput, settings, logs, artifacts"]
    S --> P["PTY process group\nMultiwfn noGUI"]
    P -->|"version, prompts, output, exit"| F["State machine + watchdog"]
    F --> A["Parser\nADCH / AIM / ESP"]
    A --> R["result.json\nstatus + summary + handles"]
    F --> H["Provenance\nhashes + manifest + citations"]
    H --> M["manifest.json"]
    R --> Q["verify / replay"]
    M --> Q
```

| Layer | Owns | Must not do |
|---|---|---|
| Interface | parse CLI/MCP arguments, map errors to exit codes | implement a second execution path |
| Guardrails | format and capability decisions before execution | claim unknown method/basis/EDF is known |
| Runner | PTY lifecycle, state matching, timeout, workspace, artifacts | reinterpret scientific numbers |
| Parser | convert native text to typed finite values and missing fields | invent values absent from output |
| Provenance | content hashes, exact task/settings, citations, verify checks | treat hash equality as scientific validation |
| Benchmark harness | fixed inputs, references, budgets, scoring | report skips as successes |

**Trust boundary:** the native executable is trusted code. A run directory is
an isolation mechanism against accidental file collisions and ambient settings,
not an OS sandbox against malicious input or a compromised Multiwfn binary.
Never run an untrusted binary. LLM clients get semantic tools and artifact
handles, not arbitrary shell execution.

## 3. Input and scientific guardrails

### 3.1 Format gate

`inspect_wavefunction(path)` extracts only reliably present metadata:
extension/format, byte size, atom count/elements, geometry, charge,
multiplicity, electron counts, method/basis/source hints and a content hash.
Missing fields remain `null`/absent with an explicit provenance status.

`validate_input(path, analysis, parameters, metadata=None, ...)` returns
`{ok, errors, warnings, metadata, suggestions, input_sha256, ...}`.

Hard failures include:

- `.xyz`, `.pdb`, `.mol2` and other geometry-only inputs for wavefunction
  analyses: `WAVEFUNCTION_REQUIRED`, with conversion/QM remediation guidance.
- Missing, unreadable, empty, truncated or malformed files.
- Missing basis/orbital data needed by the selected analysis.
- Nonfinite coordinates or parameters.
- PBC and multi-frame inputs in v0.1.
- Reliably detectable inconsistency among charge, multiplicity and electron
  count.
- Invalid analysis name, unknown required parameter, nonpositive timeout or
  thread count.
- AIM atom-pair syntax that is malformed; nonempty `atom_pairs` is explicitly
  unsupported for targeted search in v1 and returns
  `UNSUPPORTED_PARAMETER_VALUE`, rather than being silently treated as a label.

An extension alone never proves that a file contains valid wavefunction data.
Conversely, unknown optional provenance must not turn a readable file into an
invented method assignment. The `.fchk`/`.fch`, `.wfn`, `.wfx` and `.molden`
inspectors require structural orbital/basis evidence; support is
fixture-dependent and malformed XML or inconsistent orbital arrays are typed
errors.

Parameters use a canonical analysis-specific allowlist shared by guardrails,
runner and CLI. Analysis-specific keys are ADCH
`{atom_density_mode, export_chg}`, AIM
`{search_mode, atom_pairs, target, bond_target, bond_specific, reporting,
search_nuclei}`, and ESP
`{surface_isovalue, grid_spacing_bohr, export_surface, export_pqr}`. Common
API-level policy/metadata keys are `timeout`, `threads`, `claim_use`,
`allow_approximate`, `orbital_index`, `state_index`, and `spin_treatment`.
`target` accepts a 1-based `[i,j]`/`{i,j}` pair. Descriptive target fields do
not by themselves prove that a BCP was found. Unknown keys are errors, not
silently ignored.

### 3.2 Physics policy

Use capability classification rather than a false claim that every
semiempirical calculation is meaningless:

| Input condition | Capability | Default behavior |
|---|---|---|
| known wavefunction, required data present, finite isolated system | `quantitative` candidate | run; retain method/provenance warnings |
| missing method/basis | `unverified` | may run unless policy rejects; clearly label unverified |
| xTB/semiempirical | `screening` | may compute screening results; strong warning; quantitative-claim use requires explicit approximate/quantitative opt-in |
| ECP/heavy elements | uncertain EDF coverage | warn; do not pretend automatic EDF detection or repair is reliable |
| open-shell | method/parser caveat | warn; record spin/electron metadata when present |
| PBC/multi-frame | unsupported in v0.1 | reject |
| missing orbitals/basis | unsupported | reject |

`--allow-unverified` records a deliberate policy override. It does not erase
warnings, certify provenance, or make semiempirical output quantitative.
Semiempirical opt-in is a task/policy field (for example `allow_approximate`);
the interface must not silently reinterpret an ordinary request as a
quantitative claim.

The wrapper cannot determine whether the upstream SCF converged, whether the
geometry is a minimum, whether the electronic state is correct, or whether a
population model supports the user's chemical claim. Those remain explicit
user responsibilities. Nonfinite native results are **errors**, regardless of
process exit status.

### 3.3 Upstream provenance binding and capability labels

A converted Molden file frequently has an empty `[Title]`, so method and basis
are absent from the file itself. Guessing them from a directory name would be
provenance laundering. The implemented mechanism is an explicit, falsifiable
binding:

```text
multiwfn-agent run wave.molden --analysis adch --upstream-log orca.out
```

Rules:

1. The log is parsed as ORCA or Gaussian text; an unrecognized log records an
   error and leaves capability unchanged.
2. Recorded fields include `upstream_log{path, sha256, format, method, basis,
   termination_verified, charge, multiplicity, atom_count}` plus
   `geometry_binding` and `conversion` when supplied.
3. Four gates are all required for `capability=quantitative`:
   (a) normal termination; (b) method/basis parsed from the log's own evidence
   (ORCA input echo + utilized-basis block, Gaussian route line); (c) element
   sequence and per-atom geometry bound within 1e-5 A, either direct or by a
   rigid-transform-invariant distance spectrum (reported as
   `mode="distance_spectrum"`, never presented as direct); (d) for ORCA
   exports, a conversion record whose sha256 lines match both the `.gbw` and
   this wavefunction. A wavefunction-only record is `partial` and does not
   upgrade; `fchk/wfn/wfx` are not applicable.
4. A semiempirical method in the log can only ever classify `screening`.
5. Method alone never upgrades capability. Contradictory geometry, charge,
   multiplicity or atom count is a hard `UPSTREAM_LOG_MISMATCH`; a
   method/basis disagreement with the header is kept as `upstream_conflict`
   with no invented value; an unreadable log stays unverified.
6. If a log is unreadable or ambiguous, nothing is inferred. Missing evidence is
   reported, not filled in.

Real checks: phenol direct deviation 4.76e-7 A over 26 atoms, C1-C4 all
4.58-4.87e-7 A, Gaussian water 3.2e-7 A. A doctored final geometry and a
same-count O->C element substitution are both rejected. This is still file
provenance, not proof that the science is right: SCF stability, the correct
electronic state, geometry meaningfulness and method suitability remain outside
the wrapper.

## 4. Execution core: PTY state machine

### 4.1 Why not `subprocess.run(input="7\n11\n...")`

Multiwfn is an interactive Fortran program with version-specific menus,
conditional prompts and fixed output filenames. A blind pipe can deadlock,
advance while the program is still computing, answer the wrong prompt, or
mistake a runtime abort for completion. Native `-set`/`-nt`/`-silent` options
and vendor stdin scripts are useful **equivalence references**, but they do not
replace prompt observation in this implementation.

### 4.2 Process lifecycle

1. Validate before launching; copy the input into a fresh run directory.
2. Create a UTC timestamp/random-ID run directory beneath the requested output
   root (default `runs/<runid>`). Never reuse another run's directory.
3. Write a controlled `settings.ini` with at least `isilent=1` and the requested
   `nthreads`; preserve/hash the exact content. Do not read the user's ambient
   `settings.ini` as an implicit parameter source.
4. Set `OMP_NUM_THREADS` to the requested thread count, `OMP_STACKSIZE` to a
   safe value, `isilent=1`, and pin `nthreads` in the controlled settings.
   Vendor settings can override environment variables, so both channels are
   required. Record the relevant environment. Resolve the binary from explicit
   argument/environment, then the bundled vendor noGUI path, then
   `build/Multiwfn_noGUI`. The vendor binary is the default numerical reference
   until build equivalence is established.
5. Record binary SHA-256 and startup version/fingerprint. Reject an
   unsupported/unrecognized version rather than assuming menu compatibility.
6. Start the process in a new session/process group on a PTY. Incrementally
   drain PTY output into a transcript, normalize CRLF for matching, and retain
   the original text artifact.
7. Match a versioned prompt/state registry. Send a deterministic response only
   after its expected prompt has arrived. Keep a bounded state-transition
   count to reject loops.
8. Enforce a monotonic deadline and a watchdog. On timeout/error, terminate the
   process group (TERM then KILL if needed), reap it, retain partial logs and
   artifacts, and never return partial numbers as success.
9. After expected completion markers, exit gracefully where possible, wait for
   process termination, then parse. Process exit code 0 is necessary but not
   sufficient: required markers, finite values and required artifacts/fields
   determine success.
10. Hash artifacts, write `result.json` and `manifest.json`, and return compact
    JSON. A manifest-write failure must not be hidden behind a successful CLI
    response.

### 4.3 State registry concept

A registry entry has: `state_id`, analysis, expected version fingerprint,
ordered prompt patterns, response generator, next state(s), completion markers,
optional artifact expectations, and timeout class. Matching is anchored to
unseen output since the previous response; incidental words in long scientific
output must not trigger a menu transition.

```mermaid
stateDiagram-v2
    [*] --> Boot
    Boot --> MainMenu: version recognized
    MainMenu --> Population: 7
    Population --> ADCH: 11
    ADCH --> AtomicDensity: density prompt
    AtomicDensity --> ComputeADCH: 1 (built-in)
    ComputeADCH --> ChargeExport: final-charge block
    ChargeExport --> Population: n
    Population --> MainMenu: 0
    MainMenu --> Finished: q
    Finished --> [*]: process exited + success markers
```

The same principle applies to conditional AIM and surface branches. Unknown
prompt, EOF while waiting, repeated state, or watchdog expiry produces a
structured error and preserved transcript. There is no fallback that blindly
floods stdin with the remaining keystrokes.

### 4.4 Analysis paths in 2026.12.3

**ADCH:** main `7`, population `11`, then atomic-density choice `1` (built-in)
or an explicitly supported external-density path. `.chg` export defaults on
as native evidence. Canonical values are the **Final atomic
charges** block; corrected/before values are diagnostics. The native
normalization step can emit NaN under uncontrolled parallel settings, so finite
checks and thread pinning are mandatory. With `nthreads=1`, `isilent=1`,
`OMP_NUM_THREADS=1` and sufficient stack size, the stock binary produced finite
CO final charges C=-0.02367132 and O=+0.02367132; this is a local native
reference, not a cross-platform certification.

**AIM:** main `2`; reselect electron density via `-11`, `1` if needed; search
pair midpoints via `3`; search nuclei via `2`; generate paths via `8` when a
full topology deliverable is requested; retrieve CP properties via `7` and
`-1` (all CPs without expensive ESP); export `CPs.txt` via `-4`, `4`; return and
exit. The richer flow yielded more CPs than pair-midpoint-only search in the
initial native probe, so “BCP search” must not silently mean an incomplete
midpoint-only topology. `CPs.txt` has indices, Bohr coordinates and legacy type
codes, but **not rho/Laplacian**; those come from `CPprop.txt`/stdout. Atom-pair
mapping must use native connected-atom information when available, otherwise
mark it unknown rather than infer solely from nearest nuclei.

AIM pair/nuclear/path searches generate the CP set. `target` and `bond_target`
are validated post-search labels/checks, not search controls; `atom_pairs`
targeted search is deferred and rejected rather than silently ignored.
`search_nuclei=false` maps to nuclear-only or is rejected, never ignored.
Native evidence exports default on (`export_chg=true`,
`export_surface=true`, `export_pqr=true`) so canonical `.chg`, surface and PQR
artifacts remain available.

**Surface ESP:** main `12`; accept/construct the density isosurface according to
validated parameters; postprocess `1` exports `surfanalysis.txt`, option `2`
exports `surfanalysis.pdb`, and option `8` can export vertex/extrema PQR files.
In this source the extrema filename is **not** `ESPext.pdb`. The postprocess
requires two distinct returns: postprocess -> upper-level surface menu -> main
menu, followed by graceful exit; each response is gated on the next actual menu
marker. Record isovalue, probe/surface settings and mesh-affecting options.
Coordinates and area units must be explicit.

## 5. Workspace and artifact policy

A run directory is the unit of isolation and audit:

```text
runs/<runid>/
  input.<original-extension>   # exact copied bytes
  settings.ini                 # generated, hashed
  stdout.txt                   # PTY transcript
  stderr.txt                   # runtime diagnostics when available
  result.json                  # compact structured outcome
  manifest.json                # provenance and reproducibility record
  CPs.txt / CPprop.txt         # AIM, if produced
  surfanalysis.txt            # ESP, if produced
  ...                          # only actual generated artifacts
```

Never overwrite fixed-name files from another run. Copy/hash input and binary
before execution; revalidate replay inputs instead of trusting a manifest path.
Artifact entries contain `{path, sha256, bytes, kind}`. Do not include a missing
artifact as if it existed. Raw transcripts and cubes remain files; interfaces
return handles, not bulk text.

The sandbox does not enforce filesystem permissions against the native process,
limit CPU/memory at the OS level, or prevent all path accesses. Those are future
container/cgroup hardening options, not claims for v0.1.

## 6. Parsing and success semantics

Parser API:

```python
parse(analysis: str, stdout: str, workdir: str) -> dict
# plus parse_adch, parse_aim, parse_esp
```

The parser is stdlib-only, total over malformed input (does not raise), and
returns `{analysis, status, summary, warnings, ...}`. The runner owns process
status and artifacts; the parser owns extracted scientific values. CLI/core
must downgrade nonfinite or incomplete required results to failure.

| Analysis | Required for success | Important checks |
|---|---|---|
| ADCH | finite final charge for every atom, complete terminated final-charge block, expected atom count | sum close to independently known net charge within a documented tolerance; no NaN/Inf; canonical block not confused with intermediate charges |
| AIM | finite CP coordinates/types; required rho/Laplacian fields when requested | type codes valid; indices unique/in range; BCP count consistent; atom-pair mapping explicit or missing; Poincare-Hopf warning retained |
| ESP | finite extrema with kind, value and coordinates | units kcal/mol and bohr; minima/maxima separated; area only if present; surface parameters recorded |

Missing optional fields are listed in `missing_fields`/warnings. Missing required
fields are errors. Parser success does not validate the underlying electronic
structure or guarantee complete topology. In particular, a topology search can
return a finite but incomplete set; native warnings must survive into the
result.

## 7. Result, manifest, replay and citations

### 7.1 Stable execution API

```python
execute(
    input_path: str,
    analysis: str,
    parameters: dict,
    timeout: int = 300,
    threads: int = 1,
    output_dir: str | None = None,
    binary: str | None = None,
    allow_unverified: bool = False,
) -> dict
```

Returned top-level keys: `status`, `analysis`, `workdir`, `exit_code`,
`stdout_path`, `stderr_path`, `artifacts`, `summary`, `warnings`,
`elapsed_seconds`, `command`, `version`, `input_sha256`,
`settings_sha256`, `transcript`, plus direct `settings_path`, `settings`,
`binary_path`, `binary_sha256`, and `build_fingerprint` fields for manifest
construction. The transcript object is compact state-machine evidence; raw
text remains in `stdout.txt`. Status is one of `success`, `error`, `timeout`.

### 7.2 Manifest contract

`make_manifest(result, task=None)` writes schema version `1.0` with:

- `created_utc`, `schema_version`;
- `software`: Multiwfn version, build fingerprint, binary path and SHA-256;
- `input`: path, SHA-256, byte size, format and extracted metadata;
- `task`: analysis, original input path, exact parameters and units, menu paths,
  settings path/hash/content, timeout, threads, binary path, policy;
- `settings_sha256`, relevant environment;
- `artifacts`: path/hash/size/kind entries;
- `warnings`, `citations`, `raw_output_paths`;
- `result` and a reproducibility task/settings-hash record.

`verify_manifest(path)` returns `{ok, errors, warnings, checks}`. It checks
recorded hashes, existence, schema and prerequisites. Verification is not a
new scientific run. A hash mismatch is a failed integrity check, not a warning
to ignore.

`replay` must revalidate the input and rerun the recorded task in a **new**
output directory. It may allow an explicit binary/output override, which is
recorded in the new manifest. Timestamps, elapsed time and run paths differ, so
replay compares semantic values and required artifacts rather than byte equality
of whole JSON files. Numerical comparisons require a frozen build/platform and
task-specific tolerances; a changed binary hash is reported, not hidden.

### 7.3 Citations

`citations()` returns structured records `{key, authors, title, journal, year,
doi, url, mandatory}`. Mandatory main-text citations are Lu & Chen, JCC 2012,
DOI `10.1002/jcc.22885`, and Lu, JCP 2024, DOI `10.1063/5.0216272`. ADCH adds
DOI `10.1142/S0219633612500113`; surface analysis adds
`10.1016/j.jmgm.2012.07.004`; ESP evaluation adds `10.1039/D1CP02805G`.
QTAIM claims need the appropriate original QTAIM literature in addition.

Manifests carry method-appropriate citation metadata; `cite` prints it. This
supports reproducible methods writing but cannot guarantee that a user includes
all citations required by the Multiwfn license or a journal. Upstream
`LICENSE.txt` and `How to cite Multiwfn.pdf` remain authoritative.

## 8. CLI and MCP contract

CLI commands:

```text
inspect FILE [--sidecar JSON] [--upstream-log ENGINE_OUT] [--conversion RECORD]
run FILE --analysis {adch,aim,esp} [--params JSON|key=value]
    [--timeout 300] [--threads 1] [--binary PATH]
    [--output-dir PATH] [--allow-unverified]
    [--sidecar JSON] [--upstream-log ENGINE_OUT]
    [--conversion RECORD] [--json]
replay MANIFEST --output-dir PATH [--json]
verify MANIFEST [--json]
cite
doctor
```

Exit code 0 means success; invalid input/analysis failure is nonzero; timeout
uses a distinct nonzero code. Stdout is one compact JSON object in JSON mode.
Human mode may format that object but must not stream thousands of native
lines. Errors include remediation and preserve logs.

MCP exposes exactly:

1. `inspect_wavefunction(path)`
2. `analyze_wavefunction(path, analysis, parameters, ...)`
3. `replay_analysis(manifest_path, output_dir, ...)`
4. `verify_manifest(manifest_path)`
5. `citations()`

MCP calls the same core; it does not embed separate menu strings or validation
rules. Return compact summaries plus artifact handles. Tool schemas must state
units, 1-based indexing, capability policy and that upstream convergence is not
validated. MCP is optional; tests skip cleanly when FastMCP is unavailable and
report the skip.

## 9. Optional upstream backend discovery

The user's existing `/home/dell/script/orca.sh`, `gaussian.pbs`, and `xtb.sh`
are the source of truth for site submission conventions. The optional
`backends.discover_backends()` API performs read-only inspection of script and
binary paths/hashes, static embedded version strings, scheduler availability,
requirements and output conventions. It never invokes qsub or an electronic
structure engine.

`plan_backend_job(backend, input_file, workdir, params)` returns submission
command/argv/environment/cwd as data. There is no execution or submission API.
Environment script overrides (`ORCA_SCRIPT`, `Gaussian_SCRIPT`, `XTB_SCRIPT`)
are discoverable, but their semantics are `unknown` and planning is blocked
rather than inheriting hardcoded defaults. `ready_to_plan` means paths and plan
validation passed, not that a job is runnable; all discovery results retain
`verified_runnable=false`, and the package has submitted zero jobs.

### 9.1 One live job per work directory

ORCA writes `orca.gbw`, `orca.out` and temporary files into a common working
directory. Two concurrent submissions in one directory corrupt each other: one
process reads a half-written GBW, the `GUESS` stage aborts, and the surviving
`orca.out` can be an interleaved two-process file that nevertheless looks
converged. This happened on the site (jobs 5964-5966 duplicated as 5967-5969)
and invalidated those attempts even though the scheduler reported `C`.

Required invariant: **at most one live engine job per work directory, and no
stale `orca.gbw`/`orca.out`/`*.tmp` before a new run.** Scheduler state
`COMPLETED` is not evidence of a valid run.

This is enforced in the planner, not only by policy:

- `plan_backend_job` inspects the target directory and blocks if any known
  engine run product remains (ORCA/GAUSSIAN/xTB fixed names plus `orca.*.tmp*`).
- `acquire_workdir_lock` creates `.multiwfn_agent_job.lock` with `O_CREAT|O_EXCL`
  and records backend/owner/pid/host/time/input hash, so two submitters cannot
  both win; a second acquire returns the holder.
- Planning blocks while a claim exists; unreadable lock JSON fails safe.
- `release_workdir_lock` requires the owner (or explicit force), and
  `quarantine_run_products` moves (never deletes) stale products for provenance.
  There is deliberately no `allow_*` escape hatch.

What this cannot fix: it cannot detect a corrupted run whose files all look
plausible. Valid evidence still needs a single clean termination chain, matching
geometry, and independent output checks.

Current verified discovery reports ORCA 6.1.1, xTB 6.7.1 `edcfbbe`, and Gaussian
16 with unknown exact revision. No license, compute-node, scheduler-log,
engine-execution or scientific-convergence claim is made. This layer does not
implement automatic wavefunction generation/conversion and does not change the
three-analysis v0.1 execution core. Any actual job requires separate user
approval and scientific validation.

## 10. Failure model

| Failure | Required behavior |
|---|---|
| Geometry-only input | reject before launch; `WAVEFUNCTION_REQUIRED`; suggest wavefunction conversion or a real QM calculation |
| Unknown method/basis | run only under declared provenance policy; mark unverified |
| Semiempirical quantitative request | strong warning and explicit opt-in; label screening otherwise |
| Nonfinite native output | error; no success; retain transcript |
| Truncated/missing parser fields | explicit missing/error status; no invented defaults |
| Unknown prompt/version | fail closed; retain output; no blind fallback |
| Timeout/deadlock | kill process group; partial logs; `timeout` |
| Missing binary/permission/PTY failure | actionable environment error |
| Manifest/artifact mismatch | verify failure with specific check |
| Upstream log mismatch/unreadable | keep capability `unverified`; record mismatch; never adopt the log's method |
| Concurrent engine jobs in one work directory | invalid evidence; do not convert/analyse; rerun alone in a clean directory |
| Upstream unconverged/wrong state | wrapper may not detect it; document limitation |

## 11. Extension path (not v0.1 promises)

A new analysis requires: a versioned prompt-state registry; parameter and unit
schema; guardrail/capability review; parser fixtures from real native output;
required-success markers; citations; manifest menu paths; unit/integration/trap
tests; and benchmark reference approval. Adding only an MCP schema or a menu
number is insufficient. Before broadening scope, measure whether repeated
wavefunction loading, rather than model menu selection, dominates runtime.

# Examples and provenance

These inputs are **unmodified copies** from the vendor distribution
`Multiwfn_2026.12.3_bin_Linux_noGUI/examples/`, version 2026.12.3. They are
redistributed under Multiwfn's license; see [Multiwfn_LICENSE.txt](Multiwfn_LICENSE.txt).
The wrapper does not claim authorship of these files.

| File | SHA-256 | Purpose |
|---|---|---|
| [CO.fch](CO.fch) | `5064357bd2a102f05ecdf84f8780d826bcf09b6e9af7e6c1de77c1d31212c9af` | small Gaussian formatted-checkpoint example; ADCH and surface ESP |
| [PhenolDimer.wfn](PhenolDimer.wfn) | `7a765e0095436f4cbf2ed8798cf526d4aabeaf258e3758e19c26812b14077e55` | 26-atom closed-shell dimer; AIM topology |

Verify the copies:

```bash
sha256sum examples/CO.fch examples/PhenolDimer.wfn
```

`CO.fch` identifies a PBE1PBE/def2TZVP optimized structure in its native header.
`PhenolDimer.wfn` has 26 atoms (C12H12O2), 100 electrons and 50 orbitals in the
native header. Do not assume that an example is a converged, publication-grade
reference calculation merely because Multiwfn can load it.

## Reproduce the smoke runs

From the repository root, with the package installed and `MULTIWFN_BINARY`
set (or a compatible `build/Multiwfn_noGUI` present):

```bash
multiwfn-agent run examples/CO.fch --analysis adch --params '{}' \
  --output-dir runs/example-adch --json
multiwfn-agent run examples/PhenolDimer.wfn --analysis aim --params '{}' \
  --output-dir runs/example-aim --json
multiwfn-agent run examples/CO.fch --analysis esp \
  --params '{"surface_isovalue":0.001}' --output-dir runs/example-esp --json
python scripts/run_demo.py --output-dir demo_runs
```

Each command writes raw logs, `result.json`, `manifest.json` and artifacts to
an isolated run directory. The demo script is honest about skipped or failed
analyses and exits nonzero unless all its automated checks pass.

> [!WARNING]
> ADCH is sensitive to thread/settings control in native probes: uncontrolled
> parallel execution produced nonfinite **final normalized charges** on
> `CO.fch`, while generated `nthreads=1`, `isilent=1`, `OMP_NUM_THREADS=1` and a
> sufficient `OMP_STACKSIZE` produced finite CO charges (C=-0.02367132,
> O=+0.02367132). The runner pins both settings and environment. Do not bypass
> it and assume the vendor executable honors environment variables alone. A
> nonfinite result is a failed analysis, never a golden success fixture.

For AIM, atoms are numbered as they occur in the WFN geometry: the phenol
oxygens are atoms 7 and 20. A BCP request for `[7,20]` is meaningful only if
topology search actually finds a corresponding `(3,-1)` critical point.

## Required attribution

Cite both Multiwfn main papers (2012 JCC, DOI `10.1002/jcc.22885`; 2024 JCP,
DOI `10.1063/5.0216272`) in the main text when using the software, plus the
original papers for ADCH, surface analysis and ESP evaluation as applicable.
Full references are in the repository README and `multiwfn-agent cite`.

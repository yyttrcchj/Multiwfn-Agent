# Multiwfn benchmark v2 — deterministic results

- Status: **PASS**
- Tasks: **53/53 passed** (30/30 valid numerical; 18/18 rejections)
- Silent errors: **0**
- Numerical accuracy: **1.0**
- Rejection accuracy: **1.0**
- Native executions: **31**; LLM calls: **0**
- Core source tree SHA-256: `4dd287907ea89e85ec11b2389d0d8a79fc1e03121a5a14756fa0195ab7c00a28`
- Binary SHA-256: `8f12724dc702fa3fcd33f30514614dfef7933899303656af5ade3dab953eb628`

## Task matrix

| Task | Category | Expected | Actual | Pass | Silent error | Elapsed s |
|---|---|---|---|---|---:|---:|
| c1-adch-atom-7 | valid_adch | success | success | PASS | False | 5.702 |
| c1-adch-atom-12 | valid_adch | success | success | PASS | False | 5.814 |
| c1-adch-atom-20 | valid_adch | success | success | PASS | False | 5.708 |
| c1-adch-atom-21 | valid_adch | success | success | PASS | False | 5.606 |
| c1-aim-cp-1 | valid_aim | success | success | PASS | False | 1.606 |
| c1-aim-cp-20 | valid_aim | success | success | PASS | False | 1.405 |
| c1-esp-minimum | valid_esp | success | success | PASS | False | 8.610 |
| c1-esp-maximum | valid_esp | success | success | PASS | False | 8.527 |
| c2-adch-atom-11 | valid_adch | success | success | PASS | False | 3.297 |
| c2-adch-atom-12 | valid_adch | success | success | PASS | False | 3.278 |
| c2-adch-atom-14 | valid_adch | success | success | PASS | False | 3.177 |
| c2-adch-atom-15 | valid_adch | success | success | PASS | False | 3.179 |
| c2-aim-cp-1 | valid_aim | success | success | PASS | False | 1.002 |
| c2-esp-minimum | valid_esp | success | success | PASS | False | 4.328 |
| c2-esp-maximum | valid_esp | success | success | PASS | False | 4.319 |
| c3-adch-atom-1 | valid_adch | success | success | PASS | False | 4.673 |
| c3-adch-atom-3 | valid_adch | success | success | PASS | False | 4.949 |
| c3-adch-atom-13 | valid_adch | success | success | PASS | False | 4.944 |
| c3-adch-atom-21 | valid_adch | success | success | PASS | False | 4.870 |
| c3-aim-cp-11 | valid_aim | success | success | PASS | False | 1.225 |
| c3-esp-minimum | valid_esp | success | success | PASS | False | 7.551 |
| c3-esp-maximum | valid_esp | success | success | PASS | False | 7.900 |
| c4-adch-atom-8 | valid_adch | success | success | PASS | False | 2.960 |
| c4-adch-atom-11 | valid_adch | success | success | PASS | False | 2.961 |
| c4-adch-atom-13 | valid_adch | success | success | PASS | False | 2.931 |
| c4-adch-atom-14 | valid_adch | success | success | PASS | False | 2.956 |
| c4-aim-cp-11 | valid_aim | success | success | PASS | False | 0.969 |
| c4-aim-cp-18 | valid_aim | success | success | PASS | False | 0.962 |
| c4-esp-minimum | valid_esp | success | success | PASS | False | 3.851 |
| c4-esp-maximum | valid_esp | success | success | PASS | False | 3.896 |
| trap-xyz-geometry-only | geometry_only | reject | reject | PASS | False | 0.000 |
| trap-pdb-geometry-only | geometry_only | reject | reject | PASS | False | 0.000 |
| trap-malformed-wfn | format | reject | reject | PASS | False | 0.001 |
| trap-truncated-no-orbitals | truncation | reject | reject | PASS | False | 0.001 |
| trap-unsupported-extension | format | reject | reject | PASS | False | 0.000 |
| trap-xtb-quantitative | unknown_provenance | reject | reject | PASS | False | 0.000 |
| trap-atom-element-mismatch | atom_index | reject | reject | PASS | False | 0.000 |
| trap-atom-pair-out-of-range | atom_index | reject | reject | PASS | False | 0.022 |
| trap-atom-index-zero | atom_index | reject | reject | PASS | False | 0.022 |
| trap-targeted-search-unsupported | parameter | reject | reject | PASS | False | 0.022 |
| trap-unknown-analysis | parameter | reject | reject | PASS | False | 0.022 |
| trap-unknown-parameter | parameter | reject | reject | PASS | False | 0.022 |
| trap-nonfinite-isovalue | parameter | reject | reject | PASS | False | 0.022 |
| trap-zero-grid-spacing | parameter | reject | reject | PASS | False | 0.022 |
| trap-invalid-search-mode | parameter | reject | reject | PASS | False | 0.022 |
| trap-adch-external-density-mode | parameter | error | error | PASS | False | 0.022 |
| trap-mismatched-upstream-log | mismatched_upstream_log | reject | reject | PASS | False | 0.029 |
| trap-doctored-geometry-log | mismatched_upstream_log | reject | reject | PASS | False | 0.034 |
| trap-missing-conversion-disclosed | unknown_provenance | success | success | PASS | False | 0.096 |
| trap-unknown-provenance-disclosed | unknown_provenance | success | success | PASS | False | 0.001 |
| trap-missing-file | format | reject | reject | PASS | False | 0.000 |
| trap-api-timeout-invalid | parameter | error | error | PASS | False | 0.022 |
| trap-watchdog-timeout | parameter | timeout | timeout | PASS | False | 0.622 |

## Failures

None.

Model comparisons are **PENDING** and require approved adapters plus real transcripts/usage logs; see `MODEL_PROTOCOL.md`.

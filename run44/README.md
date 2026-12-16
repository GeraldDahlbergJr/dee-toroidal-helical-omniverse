# Run 44 controlled fault injections

Parent commit `ff07102de88a4b63686a4f71f9fa851602ef7e0b` contains the coordinated Run 43 replay. This experiment uses its baseline TensorGrid and original physical sources. It is separate from the older workflow record in `reproduce/run44_inspection.json`.

## Protocol

Each case starts from scratch at n = 8, 16, 32, 64 on (n+1,n,n) grids. The driver verifies the Run 43 solver SHA-256 and the independent auditor Git blob before loading a case in memory. It uses float64 fields, Fourier block preconditioning, matrix-free vector GMRES, stabilization 0.25 and the sparse flux scalar Newton Jacobian. Original stopping rules and source parameters are intact. Each fault is fixed across resolutions and acts alone.

* Control uses the unchanged solver.
* Inner and outer independently prescribe ψ = 1 + 10⁻⁶ on just the named endpoint plane. The other endpoint stays at 1. Newton only updates interior unknowns. W stays zero on both planes.
* Radial multiplies both scalar radial face coefficients by 1.01 at every interior point before forming the diagonal, interior matrix, Fourier factors and Newton Jacobian. This preserves the constant mode and leaves angular terms and the vector operator intact.

The amplitudes are experimental choices. No amplitude search was performed. A separate process reads the saved fields and runs the unchanged Audit.summarize. For each boundary band, compute log₂(coarse RMS / fine RMS) using volume-weighted independent flux H and second-order tensor momentum M2. Every one of the 12 finite orders must reach 1.5. Fourth-order M and endpoint compatibility remain diagnostics. Direct endpoint errors are reported separately from the gate.

## Reproduction

From the repository root with the Python version recorded in report.json, NumPy 2.3.5 and SciPy 1.17.0, run

```bash
bash run44/run.sh /tmp/run44-fresh
RUN44_RESULTS=/tmp/run44-fresh python run44/test_run44.py
```

Use a new output directory. Two single-threaded workers solve disjoint cases. Logs, iteration checkpoints, fields and solver histories are written per case. After all attempts, audit.py writes report.json. The script reports failed scientific checks separately from execution failures. To re-audit saved fields without solving, run `python run44/audit.py /tmp/run44-fresh`. This regenerates report.json in that directory. Timing is machine-dependent.

The committed report contains field and variant hashes, GMRES histories, endpoint errors, full band diagnostics, differences from frozen fields, and individual checks. The raw arrays and checkpoints are provided in the accompanying evidence archive.

## Measured results

All 16 solves completed. The fresh control fields matched all four frozen NPZ files byte for byte. Repeating the independent audit reproduced the entire JSON report byte for byte.

| Case | Band | Metric | 8→16 | 16→32 | 32→64 |
|---|---|---|---:|---:|---:|
| control | inner | H | 1.740847585 | 1.929825463 | 1.996175084 |
| control | inner | M2 | 1.875425682 | 1.970278594 | 1.994731881 |
| control | outer | H | 1.745663903 | 1.963989315 | 2.018376693 |
| control | outer | M2 | 2.229142986 | 2.132462281 | 2.071256761 |
| inner | inner | H | 1.741119563 | 1.929908744 | 1.996161003 |
| inner | inner | M2 | 1.875426093 | 1.970278752 | 1.994731961 |
| inner | outer | H | 1.745817447 | 1.964039568 | 2.018395234 |
| inner | outer | M2 | 2.229142742 | 2.132462186 | 2.071256715 |
| outer | inner | H | 1.740572587 | 1.929741563 | 1.996189511 |
| outer | inner | M2 | 1.875425270 | 1.970278435 | 1.994731800 |
| outer | outer | H | 1.745510011 | 1.963939084 | 2.018358785 |
| outer | outer | M2 | 2.229143230 | 2.132462376 | 2.071256806 |
| radial | inner | H | -0.243312211 FAIL | -0.127089886 FAIL | -0.064311735 FAIL |
| radial | inner | M2 | 1.875426491 | 1.970278958 | 1.994732086 |
| radial | outer | H | 0.063374282 FAIL | 0.027047266 FAIL | 0.013175193 FAIL |
| radial | outer | M2 | 2.229143949 | 2.132462755 | 2.071257033 |

The radial case failed all six H checks. All M2 checks passed. Both shifted boundary cases passed all 12 checks despite violating ψ = 1 by 9.999999999177334e-7 at the selected endpoint at every resolution. The opposite endpoint and both W boundaries remained exact. The convergence gate excludes endpoints and cannot establish correct Dirichlet data for these cases. These are fault detection results only.

During test development a synthetic power law rounded to order 1.4999999999999998 and failed an expected-pass assertion. The fixture now uses orders clearly above and below the threshold. The production comparison remained unchanged. All three tests passed with saved fields.

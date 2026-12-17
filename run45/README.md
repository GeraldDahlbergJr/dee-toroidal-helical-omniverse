# Run 45 independent boundary integrity validation

**Passed within the registered tolerance. Failed unrestricted detection.** The experiment measures fault detection on deterministic test cases. It provides no estimate of performance on unseen faults or physical validity.

## Provenance and method

* Run 43 ff07102de88a4b63686a4f71f9fa851602ef7e0b and Run 44 29a2377d053b743217490849d66d2916d4bc0cda are unchanged ancestors. SHA-256 manifests cover 865 original files, six Run 44 files and the complete Run44.zip archive. All verified before and after execution.
* [Protocol](PROTOCOL.md) committed and pushed at f73604d9a1a524fbe718575d7315acac4d309eba before new solves. Solver driver be99061691a99f13685645c73132bd65ca221e7f. Measurement and scoring 8ba66f17bdc88f76cada5326eccb36f172cb4887.
* Python 3.12.14, NumPy 2.3.5, SciPy 1.17.0, Linux x86_64, two workers with single-threaded BLAS. See [environment](results/environment.txt). Original float64 fields, Fourier-block preconditioning, matrix-free vector GMRES and sparse scalar Newton Jacobian. All 24 solves and 96 vector GMRES calls succeeded. Largest final scalar Hmax was 6.50305e-11 and largest vector true residual norm was 3.61634e-10.
* Six fresh series, 65 post-solve array challenges and four archived series each cover 8, 16, 32 and 64. These share source fields and are statistically dependent. Only the coupled series injects both faults during a fresh solve. Vector challenges test saved data integrity. They do not establish how a solver with nonzero vector boundary data would behave.
* The array auditor imports only NumPy and checks all points of both prescribed ψ = 1 and W = 0 planes. It flags maximum absolute error strictly above 1e-12. The frozen PDE audit separately requires every H and M2 order to reach 1.5. A combined alarm means either test failed.
* All four fresh control and +1% radial NPZs reproduced their respective Run 43 and Run 44 counterparts byte for byte. All archived audits matched and a second full measurement reproduced data.json byte for byte. The two clean series therefore represent the same numerical fields.

## Detection results including sub-tolerance probes and archives

| Unit and detector | TP | TN | FP | FN |
|---|---:|---:|---:|---:|
| Boundary channel per grid | 272 | 2064 | 0 | 64 |
| Boundary series | 52 | 7 | 0 | 16 |
| Convergence against any corruption | 41 | 2 | 0 | 32 |
| Convergence interpreted as radial diagnosis | 14 | 34 | 27 | 0 |
| Combined against any corruption | 57 | 2 | 0 | 16 |

All 16 missed series were ±1e-14 offsets, one per endpoint, component and sign. Each was missed on four grids. All ±1e-10 and ±1e-6 boundary probes and single-point challenges were detected. The archived inner and outer faults again escaped convergence and were caught directly. Of 900 individual convergence checks, 154 failed. Convergence failure alone would misidentify 27 boundary-only series as radial corruption.

All nine mixed series failed six H orders apiece and passed six M2 orders apiece. In the coupled solve, inner H orders were −0.243295, −0.127095, −0.064313 and outer H orders were 0.063428, 0.027049, 0.013174. In 5 of 72 matched comparisons, adding boundary faults reduced H RMS. The largest reduction was 23.01% at n = 8 in the inner band of the −1% radial array with positive inner and negative outer shifts (0.00517086 to 0.00398100). No mixed series escaped detection. Alternating signs also triggered direct alarms despite signed cancellation.

## Evidence and reproduction

[Summary](results/summary.json) splits fresh above-tolerance cases, subthreshold cases and archive. [Series](results/series.csv) identifies all decisions. [Channel errors](results/channel_errors.csv), [RMS](results/residuals.csv), [orders](results/orders.csv), [cancellation](results/cancellation.csv), [solves](results/solves.csv) and [full data](results/data.json) retain the measurements. [Solve archive](results/solves.zip) includes fields, logs, checkpoints and GMRES histories. Post-solve arrays are regenerated deterministically and hashed as concatenated C-order ψ and W bytes.

From repository root with the recorded versions, use a fresh directory. To repeat the numerical solves replace the unzip command with `bash run45/run.sh /tmp/new45`. Solver timing varies.

```bash
set -e
sha256sum --quiet -c run45/results.sha256
python run45/test_boundary.py
unzip -q run45/results/solves.zip -d /tmp/new45
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python run45/measure.py /tmp/new45 /tmp/new45/data.json
python run45/score.py /tmp/new45/data.json
python run45/verify.py /tmp/new45 /tmp/new45/data.json
cmp run45/results/data.json /tmp/new45/data.json
```

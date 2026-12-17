# Run 46 fresh replication — registered FAIL

The earlier local branch and ZIP were unavailable. This is a new experiment with prior knowledge of the reported findings. Protocol 73b5ca0 on experiment/run46-solver-boundary precedes execution. The new design has nine nonradial cases and 60 changed channels, compared with six reported nominal checks and 54 changed channels previously. Counts and cancellation percentages are specific to each design.

## Evidence

The Run 45 tag run45-integrity-benchmark-v1 resolves to 33cae5b8603c7471b6c8d5e7e37554430362c636. Replay reproduced all 75 series through 64 byte for byte in data.json (SHA-256 46f9fd0bc356d57ce2f56e4ec4bb9755806af9cb654bdb01cfe8f49adc87c314). Archive checks, manifests, boundary tests and verification passed. All six fresh control and radial NPZ files matched their Run 45 counterparts exactly. No tracked changes outside run46. Run 45 remains frozen.

All 15 solves and 60 vector GMRES calls succeeded. Checkpoints match final fields. The lift subtracts the divergence of the prescribed boundary tensor from the interior right hand side and restores the lift before scalar coupling. The angular correction of the plane-constant lift is zero. Vector-only interior changes peaked between 8.99e-7 and 9.79e-7 across grids (interior.log).

Direct inspection classified 60/60 changed and 60/60 unchanged channels correctly. Control, vector and coupled each passed all eight band orders despite the latter two carrying faults. Radial and mixed each failed all four H orders and passed all four M2 orders.

## Independent physical residuals

The frozen NumPy auditor recomputes flux H and tensor divergence from saved fields independently of solver matrices. It shares source definitions with the solver. For C equal to one quarter of the sum of repeated angular second differences divided by squared local arc increments, stabilized momentum subtracts psi^-10 C(W). Its largest absolute interior component was below 2.8e-12. Supplementary H adds 8 psi^-5 C(psi) to frozen H.

| n | Control H max | Vector H max | Coupled H max | Largest corrected H among these |
|---|---:|---:|---:|---:|
| 8 | 9.27e-4 | 9.27e-4 | 9.32e-4 | 5.28e-10 |
| 16 | 3.21e-4 | 3.21e-4 | 3.23e-4 | 2.43e-11 |
| 32 | 9.04e-5 | 9.04e-5 | 9.08e-5 | 1.18e-10 |

All nine frozen H maxima exceed 1e-8. Accounting for stabilization explains the discrepancy without changing the gate. All six radial and mixed cases exceed 0.006 even after correction.

Mixed versus radial reduced inner M2 RMS at n=8 by 0.07915% and outer H RMS there by only 3.57e-7%. The other ten comparisons increased. These paired observations show that a smaller aggregate residual can accompany extra corruption. The tiny H change has no established practical significance.

## Reproduction and limits

From a clean checkout of the tagged GitHub repository GeraldDahlbergJr/dee-toroidal-helical-omniverse, overlay this directory. Verify with sha256sum -c run46/SHA256SUMS. Use an unused /tmp/new45 and run bash run46/replay.sh then bash run46/verify.sh. For new solves use a separate checkout with only the scripts and protocol copied in, run bash run46/run.sh then python run46/check.py and python run46/interior.py. Inspect numerical_failures in results.json independently of process exit status. Per-case solve.json records versions, timings and GMRES histories. Logs retain execution details.

Two CPU cores and 8 GiB RAM. Fresh grids stopped at 32 to bound cost. Resolution 64 was archive replay only. Constant opposite plane offsets and one radial perturbation are deterministic dependent challenges. No general certification or physical validation follows.

# Run 47 — PASS within registered scope

Protocol a0b6bee preceded numerical execution. Run 46 remains FAIL at ac28a043b899a21eecd50fe650e13d8794dbe22f on the verified GitHub branch experiment/run46-solver-boundary. Its nine failures reproduced exactly before publication. Runs 43–46 are unchanged.

## What the audit can distinguish

The positive Fourier correction derived in PROTOCOL.md removed the systematic flux discrepancy on all 16 cases with nominal radial operators. It left clear residuals on all 29 radial faults (±0.1% or ±1%). A solver can satisfy its interior equations with wrong boundary data. Each of the nine boundary-only cases passed corrected H, so endpoint checks remain essential. Ten cases carried both faults. Measurements are deterministic, with 39 unique NPZ hashes across 45 trials. Repeated fields and common source terms preclude statistical generalization.

| Detector and target | TP | TN | FP | FN |
|---|---:|---:|---:|---:|
| Frozen H against radial |29|0|16|0|
| Reversed correction against radial |29|0|16|0|
| Corrected H against radial |29|16|0|0|
| Direct against boundary |19|26|0|0|
| Corrected H against any |29|7|0|9|
| Combined against any |38|7|0|0|

## Resolution and precision

| n | Control raw H max | Largest nominal radial corrected H | Smallest faulty radial corrected H max | Largest corrected M component | Largest H max after float32 storage |
|---|---:|---:|---:|---:|---:|
|8|9.27e-4|5.28e-10|6.46e-4|8.35e-13|8.39e-3|
|16|3.21e-4|2.43e-11|9.16e-4|1.61e-12|1.72e-2|
|32|9.04e-5|1.24e-10|1.12e-3|2.81e-12|6.12e-2|
|64|2.34e-5|4.13e-10|1.26e-3|1.18e-12|2.31e-1|

Frozen control H decreases with refinement. Corrected maxima are nonmonotonic. Constant tests were exact and mode errors stayed below 7.66e-11. The FFT physical correction differed from the direct extended stencil (64 significand bits, shared geometry) by at most 3.39e-16. Quantizing both fields to float32 before double evaluation caused 16 radial false alarms and zero misses. All main boundary classifications survived. This tests storage precision only.

All four post-solve 1e-14 offsets escaped both tests. All eight larger offsets triggered both. At 1e-12 the represented shift was 1.0000889e-12, just above tolerance. Even without operator corruption, changing saved scalar endpoints can trigger H through the adjacent flux. H alone cannot identify the cause of arbitrary field corruption.

## Cancellation

For each sign of 1% radial perturbation, compare vector plus radial against radial alone in the inner and outer bands on three grids. Positive reduction means smaller weighted RMS after adding the vector fault. Corrected H decreased in 0/12 pairs. Raw H decreased in 3/12 by at most 3.57e-7 percent. Corrected M decreased in 5/12, most at n=16 positive inner, from 6.26e-13 to 3.93e-14 (93.72%). Both values are tiny relative to the gate. These reductions do not establish improved accuracy or a causal mechanism. No combined classification was lost.

## Reproduction

Use the Run 46 GitHub branch of GeraldDahlbergJr/dee-toroidal-helical-omniverse at the commit above and overlay run47. From repository root verify SHA256SUMS, run bash run47/verify.sh and inspect results.json. For fresh solves copy the scripts to a separate clean Run 46 checkout with an empty run47/fields path absent, then run bash run47/run.sh and OPENBLAS_NUM_THREADS=1 python run47/audit.py. The solver logs and solve.json files record versions, checkpoints and GMRES histories. The audit reads Run 45 solves.zip directly. The frozen geometry, matter and flux routines are shared. Only the stabilization evaluation is independently reimplemented.

Six new solves passed on two CPU cores and 8 GiB RAM. Fresh computations were limited to n=8,16,32 for cost. Resolution 64 covers only six archived Run 45 cases. This experiment does not establish physical validity, universal detection or behavior beyond the tested resolutions.

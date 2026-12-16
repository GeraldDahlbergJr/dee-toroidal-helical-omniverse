# Run 45 preregistration

Frozen parent ff07102de88a4b63686a4f71f9fa851602ef7e0b, Run 44 29a2377d053b743217490849d66d2916d4bc0cda. Prior Run 44 outcomes are known. No Run 45 numerical results have been inspected.

All series use n = 8, 16, 32, 64. Fresh original-source solves use the Run 44 driver, float64, flux scalar, Fourier blocks, matrix-free vector GMRES and sparse Newton Jacobian with unchanged stopping rules. Solve clean, radial coefficient changes ±1% and ±0.1%, and +1% with inner ψ increased by 1e-6 and outer ψ decreased by 1e-6 simultaneously. Also independently re-audit all four archived Run 44 series, reported separately.

Challenge the fresh control arrays after solving. For each of two endpoints and ψ, Wx, Wy, Wz separately, add ±1e-6, ±1e-10, ±1e-14 over the plane. Also inject one +1e-10 point at angular indices (n-1,n-1) in each channel separately. On each of the four fresh pure radial series add opposite ±1e-6 ψ offsets on the two ends in both orientations. Include a clean-base case with opposite ±1e-6 values on alternating angular columns of all eight channels. These test signed cancellation. Compare combined H RMS with corresponding radial-only H RMS to report reductions, without selecting cases by outcome.

## Fixed decisions

* Independently read both complete endpoint planes. Prescribed ψ = 1 and Cartesian W = (0,0,0) everywhere. Flag each channel iff maximum absolute error exceeds 1e-12, absolute only. Invalid shape, non-float64, nonfinite fields or nonpositive ψ invalidate a trial. Log all errors. No missing trial counts as a pass.
* Every deliberate nonzero injection counts as a positive, including sub-tolerance probes. Report those separately and in totals. Score per channel per grid and per series. A boundary series alarms if any channel alarms at any level.
* Preserve original independent volume-weighted H and M2 RMS in both boundary bands. Require all 12 adjacent log2 ratios finite and >= 1.5. Report this gate against any fault and against radial truth separately. This gate is not specific to radial faults. Combined alarm is boundary alarm OR convergence failure. Count false positives and negatives for each detector with explicit truth labels.
* Reliability requires no control alarms, byte-identical fresh control NPZs, no missed above-tolerance boundary channels, no spurious channel alarms, all radial cases failing convergence, no above-tolerance combined misses, complete finite measurements, successful solves and unchanged baseline hashes. Also report unrestricted detection including sub-tolerance misses. No post-hoc tolerance changes or claims of physical validation.

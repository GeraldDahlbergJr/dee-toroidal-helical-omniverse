"""Dirichlet contract from RUN43_COORDINATED_REPLAY_20261103.md.

Pure array auditor. No solver, grid builder, injection metadata or PDE imports.
"""
import numpy as np

TOL = 1e-12


def inspect(psi, vector, n):
    shape = (n+1, n, n)
    for field, expected in ((psi, shape), (vector, (3, *shape))):
        if field.shape != expected or field.dtype != np.float64:
            raise ValueError("Expected float64 fields on the prescribed grid")
        if not np.isfinite(field).all():
            raise ValueError("Nonfinite field")
    if psi.min() <= 0:
        raise ValueError("Nonpositive conformal factor")
    result = {}
    for side, i in (("inner", 0), ("outer", n)):
        errors = (psi[i]-1.0, vector[0,i], vector[1,i], vector[2,i])
        for name, error in zip(("psi", "Wx", "Wy", "Wz"), errors):
            absolute = np.abs(error)
            maximum = float(absolute.max())
            result[f"{side}.{name}"] = dict(
                maximum=maximum, rms=float(np.sqrt(np.mean(error**2))),
                signed_mean=float(error.mean()), count=int((absolute > TOL).sum()),
                alarm=maximum > TOL)
    return result

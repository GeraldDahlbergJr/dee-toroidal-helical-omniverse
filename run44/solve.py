"""Run one isolated case using the pinned Run 43 implementation."""
import hashlib
import json
import os
from pathlib import Path
import sys
import time
import traceback

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "research/run43_consistent_momentum.py"
AUDIT = ROOT / "reproduce/diagnose_toroidal_boundary_convergence.py"
CASES = ("control", "inner", "outer", "radial")
LEVELS = (8, 16, 32, 64)


def variant(case):
    data = SOURCE.read_bytes()
    if hashlib.sha256(data).hexdigest() != "bd9f25822fa108e6cc910c7e9ca5b28bce7d41bb4fe9fe68806c5488f127a9b9":
        raise ValueError("Unexpected solver")
    audit = AUDIT.read_bytes()
    blob = b"blob %d\0" % len(audit) + audit
    if hashlib.sha1(blob).hexdigest() != "5e4e54e1e1d84b785c4e66eac9b4d7fffdc43e22":
        raise ValueError("Unexpected auditor")
    source = data.decode()
    if case in ("inner", "outer"):
        # Newton updates only interior entries, so the offset stays fixed.
        index = 0 if case == "inner" else -1
        anchor = "u=np.ones(self.size)"
        change = f"u.reshape(self.shape)[{index}] += 1e-6"
    elif case == "radial":
        # The first two entries are the two radial faces. Recompute the
        # diagonal in the original code before building L and the Jacobian.
        anchor = "terms.append((row,-sum(v for _,v in terms)))"
        change = "terms[:2] = [(col, 1.01*v) for col,v in terms[:2]]"
    elif case == "control":
        return source
    else:
        raise ValueError(case)
    if source.count(anchor) != 1:
        raise ValueError(anchor)
    lines = [change, anchor] if case == "radial" else [anchor, change]
    return source.replace(anchor, "\n        ".join(lines))


def run(case, n, out):
    if n not in LEVELS:
        raise ValueError(n)
    out.mkdir(parents=True)
    os.environ.update(DEE_SCALAR_ORDER="flux", DEE_PRECONDITIONER="fourier",
                      DEE_EXPERIMENT=str(out.resolve()))
    source = variant(case)
    namespace = dict(__file__=str(SOURCE), __name__="run44_variant")
    exec(compile(source, str(SOURCE), "exec"), namespace)
    start = time.monotonic()
    row = dict(case=case, n=n, numpy=np.__version__, scipy=scipy.__version__,
               python=sys.version, solver_sha256=hashlib.sha256(source.encode()).hexdigest())
    grid = None
    try:
        grid = namespace["TensorGrid"](n)
        u, w, iterations = grid.solve()
        path = out / "fields.npz"
        np.savez_compressed(path, psi=u.reshape(grid.shape),
                            W_cartesian=w.reshape((3,) + grid.shape))
        row.update(iterations=iterations, sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    except Exception:
        row["error"] = traceback.format_exc()
        raise
    finally:
        row.update(seconds=time.monotonic()-start, gmres=grid.history if grid else [])
        (out / "solve.json").write_text(json.dumps(row, indent=2)+"\n")


if __name__ == "__main__":
    case, level, directory = sys.argv[1:]
    run(case, int(level), Path(directory))

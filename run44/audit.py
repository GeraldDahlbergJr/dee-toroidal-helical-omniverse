"""Recompute the unchanged 12 Run 43 checks from saved arrays."""
import hashlib
import json
import math
from pathlib import Path
import sys
import traceback

import numpy as np

from solve import CASES, LEVELS, ROOT, variant

sys.path.insert(0, str(ROOT / "reproduce"))
from diagnose_toroidal_boundary_convergence import Audit

BASE = ROOT / "research/results/coordinated-replay-20261103-1831/baseline"
METRICS = ("independent_flux_H", "independent_tensor_M_order2")
BANDS = ("inner_boundary_band", "outer_boundary_band")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inspect(directory, case, n):
    dest = directory / f"{case}-{n}"
    row = json.loads((dest / "solve.json").read_text())
    path = dest / "fields.npz"
    if "error" in row:
        raise RuntimeError(row["error"])
    if (row["case"], row["n"], row["sha256"], row["solver_sha256"]) != (
        case, n, digest(path), hashlib.sha256(variant(case).encode()).hexdigest()
    ):
        raise ValueError("Inconsistent case metadata")
    with np.load(path) as fields:
        u, w = fields["psi"], fields["W_cartesian"]
    shape = (n+1, n, n)
    if u.shape != shape or w.shape != (3,)+shape or u.dtype != np.float64 or w.dtype != np.float64:
        raise ValueError("Invalid shape or precision")
    if not (np.isfinite(u).all() and np.isfinite(w).all() and u.min() > 0):
        raise ValueError("Invalid fields")
    with np.load(BASE / f"fields_{n}.npz") as ref:
        row["max_delta_from_frozen"] = {
            "psi": float(abs(u-ref["psi"]).max()),
            "W": float(abs(w-ref["W_cartesian"]).max())}
    if case == "control":
        row["byte_identical"] = row["sha256"] == digest(BASE / f"fields_{n}.npz")
    row["endpoint_errors"] = {
        side: dict(psi=float(abs(u[i]-1).max()), W=float(abs(w[:, i]).max()))
        for side, i in (("inner", 0), ("outer", -1))}
    row["audit"] = Audit(shape).summarize(u, w)
    return row


def checks(rows):
    for band in BANDS:
        for metric in METRICS:
            for a, b in zip(LEVELS, LEVELS[1:]):
                order = None
                if a in rows and b in rows:
                    x, y = [rows[n]["audit"][band][metric]["volume_weighted_rms"] for n in (a,b)]
                    if x > 0 and y > 0 and math.isfinite(x/y) and x/y > 0:
                        order = math.log2(x/y)
                yield dict(band=band, metric=metric, pair=[a,b], order=order,
                           passed=order is not None and order >= 1.5)


def main(directory):
    report = {}
    errors = {}
    for case in CASES:
        rows = {}
        for n in LEVELS:
            try:
                rows[n] = inspect(directory, case, n)
            except Exception:
                errors[f"{case}-{n}"] = traceback.format_exc()
        tests = list(checks(rows))
        passed = sum(t["passed"] for t in tests)
        report[case] = dict(rows=rows, checks=tests, passed=passed,
                            gate="PASS" if passed == 12 else "FAIL")
        print(case, passed, "/ 12", flush=True)
        for t in tests:
            if not t["passed"]:
                print(t)
    output = dict(baseline="ff07102de88a4b63686a4f71f9fa851602ef7e0b",
                  cases=report, errors=errors)
    (directory / "report.json").write_text(json.dumps(output, indent=2, allow_nan=False)+"\n")
    if errors or any(not r["byte_identical"] for r in report["control"]["rows"].values()):
        raise SystemExit("Execution or control reproduction error. See report.json.")


if __name__ == "__main__":
    main(Path(sys.argv[1]))

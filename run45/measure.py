"""Generate the fixed challenge set and measure each trial separately."""
import hashlib
import io
import json
import math
from pathlib import Path
import sys
import traceback
import zipfile

import numpy as np
import boundary

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / 'reproduce'))
from diagnose_toroidal_boundary_convergence import Audit

LEVELS = (8, 16, 32, 64)
SIDES = ("inner", "outer")
CHANNELS = [s+"."+c for s in SIDES for c in ("psi","Wx","Wy","Wz")]
RADIAL = ("plus", "minus", "smallplus", "smallminus")
BANDS = ("inner_boundary_band","outer_boundary_band")
METRICS = ("independent_flux_H","independent_tensor_M_order2")
BASE = ROOT / "research/results/coordinated-replay-20261103-1831/baseline"


def design():
    # Group by source to avoid repeatedly decompressing the same NPZ.
    opposite = {"inner.psi":1e-6, "outer.psi":-1e-6}
    yield "control", "control", {}, "solve", False
    for ch in CHANNELS:
        for a in (1e-6,-1e-6,1e-10,-1e-10,1e-14,-1e-14):
            yield f"{ch}.{a:+g}", "control", {ch:a}, "plane", False
        yield ch+".point", "control", {ch:1e-10}, "point", False
    yield "alternating", "control", dict.fromkeys(CHANNELS,1e-6), "alternating", False
    for source in RADIAL:
        yield source, source, {}, "solve", True
        for sign in (1,-1):
            yield f"{source}.{sign:+d}", source, {k:sign*v for k,v in opposite.items()}, "plane", True
    yield "coupled", "coupled", opposite, "solve", True
    for case in ("control","inner","outer","radial"):
        truth = {case+".psi":1e-6} if case in SIDES else {}
        yield "old."+case, "old."+case, truth, "archive", case=="radial"


def load(source,n,fresh,archive,old):
    if source.startswith("old."):
        case = source.split(".")[1]
        data = archive.read(f"evidence/{case}-{n}/fields.npz")
        meta = old["cases"][case]["rows"][str(n)]
    else:
        case = source
        path = fresh/f"{case}-{n}"
        data = (path/"fields.npz").read_bytes()
        meta = json.loads((path/"solve.json").read_text())
    digest = hashlib.sha256(data).hexdigest()
    if digest != meta["sha256"] or meta["case"] != case or meta["n"] != n:
        raise ValueError("Source mismatch")
    if not meta["gmres"] or any(s["info"] for s in meta["gmres"]):
        raise ValueError("Solver failure")
    with np.load(io.BytesIO(data),allow_pickle=False) as fields:
        return fields["psi"], fields["W_cartesian"], digest


def trial(u,w,n,truth,mode,auditor):
    if mode not in ("solve","archive"):
        u,w = u.copy(),w.copy()
        for key,amp in truth.items():
            side,field = key.split(".")
            plane = u if field=="psi" else w[["Wx","Wy","Wz"].index(field)]
            face = plane[0 if side=="inner" else -1]
            if mode=="point":
                face[-1,-1] += amp
            elif mode=="alternating":
                face[:,::2] += amp
                face[:,1::2] -= amp
            else:
                face += amp
    endpoints = boundary.inspect(u,w,n)
    h = hashlib.sha256(u.tobytes())
    h.update(w.tobytes())
    result = dict(boundary=endpoints, audit=auditor.summarize(u,w),
                  array_sha256=h.hexdigest())
    json.dumps(result,allow_nan=False)
    return result


def measure(fresh):
    old = json.loads((ROOT/"run44/report.json").read_text())
    series = {name:dict(source=source,truth=truth,mode=mode,radial=radial,rows={})
              for name,source,truth,mode,radial in design()}
    with zipfile.ZipFile(HERE/"Run44.zip") as archive:
        for n in LEVELS:
            auditor = Audit((n+1,n,n))
            last = None
            for name,s in series.items():
                try:
                    if last != s["source"]:
                        u,w,digest = load(s["source"],n,fresh,archive,old)
                        last = s["source"]
                    r = trial(u,w,n,s["truth"],s["mode"],auditor)
                    r["source_sha256"] = digest
                    if name=="control":
                        r["identical"] = digest==hashlib.sha256((BASE/f"fields_{n}.npz").read_bytes()).hexdigest()
                    if s["mode"]=="archive":
                        r["audit_reproduced"] = r["audit"]==old["cases"][name[4:]]["rows"][str(n)]["audit"]
                    s["rows"][n] = r
                except Exception:
                    s["rows"][n] = dict(error=traceback.format_exc())
            print("measured",n,flush=True)
    return series


def orders(s):
    for band in BANDS:
        for metric in METRICS:
            for a,b in zip(LEVELS,LEVELS[1:]):
                p = None
                try:
                    x,y = [s["rows"][n]["audit"][band][metric]["volume_weighted_rms"] for n in (a,b)]
                    p = math.log2(x/y)
                    if not math.isfinite(p):
                        p = None
                except (KeyError,ZeroDivisionError,ValueError):
                    pass
                yield dict(band=band,metric=metric,pair=[a,b],order=p,passed=p is not None and p>=1.5)


if __name__=="__main__":
    results = measure(Path(sys.argv[1]))
    for s in results.values():
        s["orders"] = list(orders(s))
    with open(sys.argv[2],"x") as f:
        json.dump(results,f,indent=2,allow_nan=False)

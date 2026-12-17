"""Verify the preserved evidence and independently cross-check the scoring."""
from pathlib import Path
import hashlib
import json
import subprocess
import zipfile
import numpy as np

from fresh import variant
from measure import design,LEVELS,CHANNELS,BASE,HERE,ROOT
import sys


def check(condition,detail):
    if not condition:
        raise ValueError(detail)


def verify(fresh,results):
    for file in ("run43.sha256","run44.sha256"):
        subprocess.run(["sha256sum","--quiet","-c",HERE/file],cwd=ROOT,check=True)
    with zipfile.ZipFile(HERE/"Run44.zip") as archive:
        for line in archive.read("SHA256SUMS").decode().splitlines():
            digest,p = line.split("  ")
            check(hashlib.sha256(archive.read(p)).hexdigest()==digest,p)
        for n in LEVELS:
            for case in ("control","plus","minus","coupled","smallminus","smallplus"):
                path = fresh/f"{case}-{n}"
                meta = json.loads((path/"solve.json").read_text())
                check(meta["solver_sha256"]==hashlib.sha256(variant(case).encode()).hexdigest(),path)
                data = (path/"fields.npz").read_bytes()
                check(meta["sha256"]==hashlib.sha256(data).hexdigest(),path)
                if case=="control":
                    check(data==(BASE/f"fields_{n}.npz").read_bytes(),path)
                if case=="plus":
                    check(data==archive.read(f"evidence/radial-{n}/fields.npz"),path)
                with np.load(path/f"checkpoint_{n}_{meta['iterations']-1}.npz") as cp, np.load(path/"fields.npz") as fields:
                    for key in ("psi","W_cartesian"):
                        check(np.array_equal(cp[key].ravel(),fields[key].ravel()),path)
                    check(cp["Hmax"]<1e-9 and cp["change"]<1e-12,path)
    report = json.loads(results.read_text())
    check(len(report)==len(list(design()))==75,"series count")
    for name,source,truth,mode,radial in design():
        s = report[name]
        check((source,truth,mode,radial)==(s["source"],s["truth"],s["mode"],s["radial"]),name)
        for n in LEVELS:
            row = s["rows"][str(n)]
            for key in CHANNELS:
                measurement = row["boundary"][key]
                amp = truth.get(key,0)
                expected = abs((1+amp)-1) if key.endswith(".psi") else abs(amp)
                if mode=="alternating" and key.endswith(".psi"):
                    expected = max(expected,abs((1-amp)-1))
                check(measurement["maximum"]==expected,(name,key,n))
                check(measurement["alarm"]==(expected>1e-12),(name,key,n))
        for t in s["orders"]:
            a,b = [s["rows"][str(n)]["audit"][t["band"]][t["metric"]]["volume_weighted_rms"] for n in t["pair"]]
            check(abs(np.log2(a/b)-t["order"])<1e-14 and t["passed"]==(t["order"]>=1.5),name)
    print("Verified archives, solver sources, checkpoints, injections and orders")


if __name__=="__main__":
    verify(Path(sys.argv[1]),Path(sys.argv[2]))

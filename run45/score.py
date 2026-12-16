"""Score saved measurements against the registered design."""
import csv
import json
import sys
from pathlib import Path
from measure import design, LEVELS, CHANNELS, BANDS, METRICS
from boundary import TOL


def label(expected,alarm):
    return ("T" if expected==alarm else "F")+("P" if alarm else "N")


def score(data,out):
    if set(data)!={x[0] for x in design()}:
        raise ValueError("Missing or extra series")
    count = {}
    errors = []
    misses = []
    decisions = []
    cancellation = []
    orders = []
    residuals = []
    for name,s in data.items():
        truth = s["truth"]
        group = "archive" if s["mode"]=="archive" else "fresh"
        if truth and max(map(abs,truth.values())) <= TOL:
            group = "subthreshold"
        def record(detector,code):
            for subset in (group,"all"):
                totals = count.setdefault(subset,{}).setdefault(detector,dict(TP=0,TN=0,FP=0,FN=0))
                totals[code]+=1
        alarm = False
        complete = True
        for level in LEVELS:
            n = str(level)
            row = s["rows"][n]
            if "error" in row:
                errors.append([name,n,row["error"]])
                complete = False
                continue
            for flag in ("identical","audit_reproduced"):
                if not row.get(flag,True):
                    errors.append([name,n,flag])
            for channel in CHANNELS:
                item = row["boundary"][channel]
                alarm |= item["alarm"]
                code = label(channel in truth,item["alarm"])
                record("channel",code)
                if code.startswith("F"):
                    misses.append([name,n,channel,code,item["maximum"]])
            for band in BANDS:
                for metric in METRICS:
                    value = row["audit"][band][metric]["volume_weighted_rms"]
                    residuals.append([name,n,band,metric,value])
                    if truth and s["radial"] and metric==METRICS[0]:
                        reference = "plus" if name=="coupled" else s["source"]
                        base = data[reference]["rows"][n].get("audit",{}).get(band,{}).get(metric,{}).get("volume_weighted_rms")
                        cancellation.append([name,n,band,base,value,value/base if base else None])
        for item in s["orders"]:
            orders.append([name,item["band"],item["metric"],*item["pair"],item["order"],item["passed"]])
        if not complete or len(s["orders"])!=12 or any(t["order"] is None for t in s["orders"]):
            errors.append([name,"incomplete"])
            continue
        failure = any(not t["passed"] for t in s["orders"])
        any_fault = bool(truth) or s["radial"]
        codes = dict(boundary=label(bool(truth),alarm),gate_any=label(any_fault,failure),
                     gate_radial=label(s["radial"],failure),combined=label(any_fault,alarm or failure))
        for k,v in codes.items():
            record(k,v)
        decisions.append([name,group,sum(not t["passed"] for t in s["orders"]),*codes.values()])
    for filename,header,rows in [
        ("series","name group failed_orders boundary gate_any gate_radial combined",decisions),
        ("channel_errors","name n channel outcome maximum",misses),
        ("cancellation","name n band radial_H combined_H ratio",cancellation),
        ("orders","name band metric coarse fine order passed",orders),
        ("residuals","name n band metric rms",residuals)]:
        with (out/(filename+".csv")).open("w",newline="") as f:
            writer = csv.writer(f,lineterminator="\n")
            writer.writerow(header.split())
            writer.writerows(rows)
    passed = not errors and not any(
        count[group][detector][kind] for group in ("fresh","archive")
        for detector,kind in (("combined","FP"),("combined","FN"),("channel","FP"),
                              ("channel","FN"),("gate_radial","FN")))
    summary = dict(errors=errors,counts=count,registered_scope_pass=passed,
                   unrestricted_pass=passed and not misses and not count["all"]["combined"]["FN"])
    (out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary))


if __name__=="__main__":
    path = Path(sys.argv[1])
    score(json.loads(path.read_text()),path.parent)

"""Replay the historical curve benchmark and audit scale sensitivity; research only."""
import argparse, csv, hashlib, io, json, re, zipfile
from pathlib import Path
import numpy as np
import openpyxl
from scipy.optimize import least_squares

ARCHIVE = "446f953856e17e21998fb49d55a413ed7f22b142956b4488115a4f50946e4fff"
INVENTORY = "1f6dc1530fa3130a522c5662bec2030bb7653084d08e89452a04194da1b84052"

def verify(path, expected):
    with Path(path).open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != expected:
            raise ValueError("Fingerprint mismatch")

def sheet(z, path):
    b = openpyxl.load_workbook(io.BytesIO(z.read(path)), read_only=True, data_only=True)
    try:
        return list(b.worksheets[0].values)
    finally:
        b.close()

def curve(t, p):
    f, g, d = p
    return f*np.exp(g*np.asarray(t)) + (1-f)*np.exp(-d*np.asarray(t))

def score_trace(t, y, start):
    # Exact historical v0.15 eligibility and fitting; no parameter changes.
    t, y = np.asarray(t, float), np.asarray(y, float)
    if len(t) != len(y) or not np.isfinite(t).all() or np.any(np.diff(t) <= 0):
        raise ValueError("Invalid measurement grid")
    idx = np.flatnonzero((t >= start) & np.isfinite(y))
    if not len(idx):
        return None
    a = idx[0]
    if y[a] <= 0 or t[a]-start > 6:
        return None
    u = (t-t[a])/24
    tr = (u >= 0) & (u <= 2) & np.isfinite(y)
    te = (u > 2) & (u <= 4) & np.isfinite(y)
    if tr.sum() < 5 or te.sum() < 5 or u[tr][-1] < 1.75 or u[te][-1] < 3.75:
        return None
    if np.any(y[tr|te] < 0):
        raise ValueError("Negative count")
    v = y/y[a]
    fit = least_squares(lambda p: curve(u[tr],p)-v[tr], [.5,.2,.2],
                        bounds=([0,0,0],[1,2,2]), max_nfev=150)
    if not fit.success or not np.isfinite(fit.x).all():
        return "fit_failed"
    old = np.array([np.mean(abs(v[te]-curve(u[te],fit.x))),
                    np.mean(abs(v[te]-v[tr][-1]))])
    # A different denominator changes the metric only, never the predictions.
    median = float(np.median(y[tr]))
    if median <= 0 or not np.isfinite(median):
        raise ValueError("Nonpositive early median")
    alternate = old*(y[a]/median)
    return {"anchor_mae": old, "early_median_mae": alternate,
            "scale_ratio": median/y[a]}

def run(archive, inventory):
    verify(archive, ARCHIVE)
    verify(inventory, INVENTORY)
    with zipfile.ZipFile(inventory) as z:
        inv = list(csv.DictReader(io.StringIO(z.read("workbook_inventory.csv").decode())))
    groups = {}
    excluded = controls = ineligible = failed = 0
    with zipfile.ZipFile(archive) as z:
        for w in inv:
            n = int(w["replicates"])
            if w["experiment"] == "GH1950_1treat":
                excluded += n
                continue
            if "UTCtrl" in w["experiment"]:
                controls += n
                continue
            c = sheet(z, w["condition_file"])
            start = float(c[11][1])
            if c[10][1] != "Elapsed Time at Treatment" or c[2][1] != n:
                raise ValueError("Unexpected conditions schema")
            if abs(start-(c[5][1]-c[8][1]).total_seconds()/3600) > 1e-5:
                raise ValueError("Cached time mismatch")
            r = [x for x in sheet(z,w["count_file"]) if isinstance(x[0],(int,float))]
            t = [x[0] for x in r]
            group = re.match(r"GH\d+",w["experiment"]).group()
            for j in range(n):
                y = [x[j+1] if len(x)>j+1 and isinstance(x[j+1],(int,float)) else np.nan for x in r]
                s = score_trace(t,y,start)
                if s is None:
                    ineligible += 1
                elif isinstance(s,str):
                    failed += 1
                else:
                    groups.setdefault(group,[]).append(s)
    folds = []
    for k,v in sorted(groups.items()):
        fold = {"group": k, "traces": len(v)}
        for metric in ("anchor_mae","early_median_mae"):
            a = np.mean([x[metric] for x in v],axis=0)
            fold[metric] = dict(zip(("curve","persistence"),a.tolist()))
        folds.append(fold)
    macro = {}
    for metric in ("anchor_mae","early_median_mae"):
        macro[metric] = {k: float(np.mean([f[metric][k] for f in folds]))
                         for k in ("curve","persistence")}
    return {"status":"historical_prediction_scale_sensitivity_only",
            "input_hashes":{"archive":ARCHIVE,"inventory":INVENTORY},
            "excluded_conflict":excluded,"excluded_controls":controls,
            "ineligible":ineligible,"fit_failures":failed,
            "evaluated":sum(f["traces"] for f in folds),"groups":len(folds),
            "folds":folds,"macro_mae":macro,
            "groups_improved":{m:sum(f[m]["curve"]<f[m]["persistence"] for f in folds) for m in macro},
            "limitations":"Same historical fits and cohort. Alternate denominator uses early observed median; retrospective metric sensitivity, not a new model or evidence of treatment prediction. Future coverage determines eligibility. No raw counts changed."}

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ("archive","inventory","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a = p.parse_args()
    a.out.write_text(json.dumps(run(a.archive,a.inventory),indent=2)+"\n")

"""Longitudinal provenance and direct-copy audit. No therapeutic modelling."""
import argparse, csv, hashlib, io, json, re, zipfile
from collections import Counter
from pathlib import Path
import numpy as np
import openpyxl

ARCHIVE_SHA="446f953856e17e21998fb49d55a413ed7f22b142956b4488115a4f50946e4fff"
INVENTORY_SHA="1f6dc1530fa3130a522c5662bec2030bb7653084d08e89452a04194da1b84052"

def verify(path, expected):
    with Path(path).open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!=expected:
            raise ValueError("Fingerprint mismatch")

def numeric(x):
    return float(x) if isinstance(x,(int,float)) else np.nan

def sheet(z,name):
    b=openpyxl.load_workbook(io.BytesIO(z.read(name)),read_only=True,data_only=True)
    try: return list(b.worksheets[0].values)
    finally: b.close()

def align(raw,processed):
    raw,processed=np.asarray(raw,float),np.asarray(processed,float)
    if not len(raw) or not len(processed) or not np.isfinite(raw).all() or not np.isfinite(processed).all() or np.any(np.diff(raw)<=0) or np.any(np.diff(processed)<=0):
        raise ValueError("Invalid time axis")
    ix=np.clip(np.searchsorted(raw,processed),0,len(raw)-1)
    prev=np.maximum(ix-1,0)
    ix=np.where(abs(raw[prev]-processed)<abs(raw[ix]-processed),prev,ix)
    if np.any(abs(raw[ix]-processed)>1e-6):
        raise ValueError("Unmatched timestamp")
    return ix

def direct_matches(y,u):
    y,u=np.asarray(y,float),np.asarray(u,float)
    if y.ndim!=1 or u.ndim!=2 or len(y)!=len(u) or not len(y) or not np.isfinite(y).all():
        raise ValueError("Invalid count array")
    equal=np.isfinite(u)&np.isclose(u,y[:,None],rtol=0,atol=1e-6)
    return int(equal.all(axis=0).sum()),int(equal.any(axis=1).sum())

def group_plan(counts):
    if len(counts)<2: raise ValueError("At least two source groups required")
    return [{"held_out":g,"training_groups":sorted(set(counts)-{g}),
             "held_out_trajectories":counts[g],
             "training_trajectories":sum(counts.values())-counts[g]} for g in sorted(counts)]

def run(archive,inventory):
    verify(archive,ARCHIVE_SHA);verify(inventory,INVENTORY_SHA)
    with zipfile.ZipFile(inventory) as a:
        inv=list(csv.DictReader(io.StringIO(a.read("workbook_inventory.csv").decode())))
    raws={}; records=[]
    with zipfile.ZipFile(archive) as z:
        if z.testzip() is not None: raise ValueError("Archive CRC failure")
        names=[n for n in z.namelist() if "/Raw Data/" in n and n.endswith(".xlsx") and not n.startswith("__MACOSX/")]
        for n in names:
            r=sheet(z,n)
            gh=re.search(r"GH\d+",r[0][0]).group()
            if gh in raws: raise ValueError("Duplicate raw group")
            i=next(i for i,v in enumerate(r) if v[:2]==("Date Time","Elapsed"))
            rr=[v for v in r[i+1:] if isinstance(v[1],(int,float))]
            raws[gh]=(np.array([v[1] for v in rr],float),np.array([[numeric(x) for x in v[2:]] for v in rr]))
        for w in inv:
            gh=re.match(r"GH\d+",w["experiment"]).group()
            t,a=raws[gh]
            r=[x for x in sheet(z,w["count_file"]) if isinstance(x[0],(int,float))]
            ix=align(t,[x[0] for x in r])
            for j in range(int(w["replicates"])):
                y=np.array([numeric(x[j+1]) if len(x)>j+1 else np.nan for x in r])
                mask=np.isfinite(y)
                whole,point=direct_matches(y[mask],a[ix[mask],:])
                records.append((gh,w["experiment"],int(mask.sum()),whole,point))
    eligible=[r for r in records if r[1]!="GH1950_1treat"]
    counts=Counter(r[0] for r in eligible)
    return {"status":"direct_copy_audit_only","archive_sha256":ARCHIVE_SHA,"inventory_sha256":INVENTORY_SHA,
            "raw_source_groups":len(raws),"processed_workbooks":len(inv),"trajectories":len(records),
            "observations":sum(r[2] for r in records),
            "trajectories_matching_any_single_raw_well":sum(r[3]>0 for r in records),
            "points_equal_to_any_raw_well_at_same_time":sum(r[4] for r in records),
            "eligible_trajectories":len(eligible),"excluded_experiment":"GH1950_1treat",
            "group_counts":dict(counts),"proposed_group_holdout_plan":group_plan(counts),
            "limitations":"Direct numerical equality only; point matches do not identify wells. No preprocessing transformation inferred. Group split plan not model evaluation."}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--archive",required=True,type=Path);p.add_argument("--inventory",required=True,type=Path);p.add_argument("--out",required=True,type=Path)
    a=p.parse_args();a.out.write_text(json.dumps(run(a.archive,a.inventory),indent=2)+"\n")

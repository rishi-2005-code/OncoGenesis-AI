"""Source reconciliation and untreated-control growth baseline. Research only."""
import argparse, hashlib, io, json, re, zipfile
from pathlib import Path
from xml.etree import ElementTree as ET
import numpy as np
from scipy.optimize import least_squares

NS={"m":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
PREFIX="Drug-Response-Dynamics-Model-Calibration-main/"
HORIZON=230.0

def git_blob(data):
    return hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()

def cached_rows(data):
    with zipfile.ZipFile(io.BytesIO(data)) as book:
        strings=[]
        if "xl/sharedStrings.xml" in book.namelist():
            sr=ET.fromstring(book.read("xl/sharedStrings.xml"))
            strings=["".join(t.text or "" for t in si.findall(".//m:t",NS)) for si in sr.findall("m:si",NS)]
        tree=ET.fromstring(book.read("xl/worksheets/sheet1.xml"))
    out=[]
    for row in tree.findall(".//m:sheetData/m:row",NS):
        vals={}
        for c in row.findall("m:c",NS):
            col=re.match("[A-Z]+",c.attrib["r"]).group()
            v=c.find("m:v",NS); kind=c.get("t")
            if kind=="inlineStr":
                value="".join(t.text or "" for t in c.findall(".//m:t",NS))
            elif v is None or v.text is None: continue
            elif kind=="s": value=strings[int(v.text)]
            elif kind in ("str","e","b"): value=v.text
            else: value=float(v.text)
            vals[col]=value
        out.append(vals)
    return out

def nearest_matches(raw,processed,tol=1e-6):
    a=np.asarray(raw,float); b=np.asarray(processed,float)
    if not len(a) or not len(b) or not np.isfinite(a).all() or not np.isfinite(b).all() or np.any(np.diff(a)<=0) or np.any(np.diff(b)<=0):
        raise ValueError("Nonfinite, empty or non-increasing time axis")
    p=np.searchsorted(a,b)
    d=np.minimum(abs(b-a[np.clip(p,0,len(a)-1)]),abs(b-a[np.clip(p-1,0,len(a)-1)]))
    return int((d<=tol).sum())

def logistic(t,rate,capacity):
    """Continuous normalized logistic curve; not exact MATLAB Euler solver."""
    return capacity/(1+(capacity-1)*np.exp(-rate*np.asarray(t)/24))

def held_out_controls(groups):
    if len(groups)<3: raise ValueError("Require three or more independent source experiment groups")
    results=[]
    for held in sorted(groups):
        train=[(t,y) for key,traces in groups.items() if key!=held for t,y in traces]
        def residual(p):
            return np.concatenate([(logistic(t,*p)-y)/np.sqrt(len(t)) for t,y in train])
        fit=least_squares(residual,[.3,40],bounds=([0,1],[5,500]),max_nfev=2000)
        if not fit.success: raise RuntimeError("Control fit failed")
        test=groups[held]
        errors=[float(np.mean(abs(logistic(t[1:],*fit.x)-y[1:]))) for t,y in test]
        baseline=[float(np.mean(abs(1-y[1:]))) for t,y in test]
        results.append({"held_out":held,"training_groups":sorted(set(groups)-{held}),"replicates":len(test),"test_observations":sum(len(t)-1 for t,y in test),"logistic_macro_mae":float(np.mean(errors)),"persistence_macro_mae":float(np.mean(baseline))})
    return {"folds":results,"experiment_macro_logistic_mae":float(np.mean([r["logistic_macro_mae"] for r in results])),"experiment_macro_persistence_mae":float(np.mean([r["persistence_macro_mae"] for r in results]))}

def run(archive,manifest):
    rawmap={}; groups={}; matches=[]
    with zipfile.ZipFile(archive) as z:
        for path,expected in manifest["git_blobs"].items():
            if git_blob(z.read(PREFIX+path))!=expected: raise ValueError("Upstream blob mismatch: "+path)
        names=[n for n in z.namelist() if n.startswith(PREFIX) and not n.endswith("/") and "/._" not in n]
        raw=[n for n in names if "/Raw Data/" in n and n.endswith(".xlsx")]
        for n in sorted(raw):
            r=cached_rows(z.read(n))
            g=re.search(r"GH\d+",r[0]["A"]).group()
            heads=[i for i,v in enumerate(r) if v.get("A")=="Date Time" and v.get("B")=="Elapsed"]
            if len(heads)!=1 or g in rawmap: raise ValueError("Ambiguous raw experiment: "+n)
            rawmap[g]=[v["B"] for v in r[heads[0]+1:] if isinstance(v.get("B"),float)]
        proc=[n for n in names if "-Cell-Count-Data/" in n and n.endswith(".xlsx") and "conditions" not in n.lower()]
        for n in sorted(proc):
            r=cached_rows(z.read(n)); name=Path(n).name
            g=re.search(r"GH\d+",name).group()
            t=[v["A"] for v in r if isinstance(v.get("A"),float)]
            matches.append({"file":name,"experiment":g,"time_entries":len(t),"matched":nearest_matches(rawmap[g],t)})
            if "UTCtrl" not in name: continue
            traces=[]
            for col in sorted(set(r[0])-{"A"}):
                a=np.array([(v["A"],v[col]) for v in r if isinstance(v.get("A"),float) and isinstance(v.get(col),float) and v["A"]<=HORIZON])
                if len(a)<3 or not np.isfinite(a).all() or a[0,0]!=0 or a[0,1]<=0 or np.any(a[:,1]<0) or np.any(np.diff(a[:,0])<=0): raise ValueError("Invalid control trajectory")
                traces.append((a[:,0],a[:,1]/a[0,1]))
            groups[g]=traces
    return {"archive_sha256":hashlib.sha256(Path(archive).read_bytes()).hexdigest(),"upstream_commit":manifest["upstream_commit"],"upstream_files_matched":len(manifest["git_blobs"]),"raw_experiments":len(rawmap),"processed_workbooks":len(matches),"processed_time_entries":sum(v["time_entries"] for v in matches),"matched_time_entries":sum(v["matched"] for v in matches),"fully_matched_time_grids":sum(v["matched"]==v["time_entries"] for v in matches),"control_horizon_hours":HORIZON,"control_validation":held_out_controls(groups),"limitations":"Timestamp correspondence only; count transforms not reconciled. Untreated processed controls only; three held-out source groups, different cell lines. Continuous logistic baseline, not reproduction of treated models, efficacy or clinical evidence."}

def prism_structure_inventory(path):
    import csv
    from collections import defaultdict
    identities=defaultdict(set); missing=0; rows=0
    with open(path,newline="",encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            key=r["broad_id"].strip(); s=r["smiles"].strip()
            if not key: raise ValueError("Missing batch identifier")
            rows+=1
            if s and s.lower() not in {"na","nan","null"}: identities[key].add(s)
            else: missing+=1; identities[key]
    return {"rows":rows,"batch_ids":len(identities),"missing_structure_rows":missing,
            "single_string_batch_ids":sum(len(v)==1 for v in identities.values()),
            "ambiguous_string_batch_ids":sum(len(v)>1 for v in identities.values()),
            "status":"string_coverage_only_not_cross_assay_identity"}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--archive",required=True,type=Path);p.add_argument("--manifest",required=True,type=Path);p.add_argument("--out",required=True,type=Path)
    p.add_argument("--prism",type=Path)
    a=p.parse_args()
    result=run(a.archive,json.loads(a.manifest.read_text()))
    if a.prism: result["prism_structure_inventory"]=prism_structure_inventory(a.prism)
    a.out.write_text(json.dumps(result,indent=2)+"\n")

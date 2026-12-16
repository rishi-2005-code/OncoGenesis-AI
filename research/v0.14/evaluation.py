"""Research-only measurement forecasting and joint genomic data audit."""
import argparse, csv, hashlib, io, json, re, zipfile
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl

FILES={
 "archive":"446f953856e17e21998fb49d55a413ed7f22b142956b4488115a4f50946e4fff",
 "inventory":"1f6dc1530fa3130a522c5662bec2030bb7653084d08e89452a04194da1b84052",
 "expression":"39eff342bbbbe0a40208545e93a69cc85a945899592f9d683f87e3b2bb121670",
 "crispr":"d155149181308f8e16b6a4677cde3e5af1ddef68ada1947486ae8c0bcb231452",
 "metadata":"a4cac376131b41aa10b60a075b11c80264bfa860a5509d22cde259c5e85867f8",
}

def verify(paths):
    for k,digest in FILES.items():
        with Path(paths[k]).open("rb") as f:
            if hashlib.file_digest(f,"sha256").hexdigest()!=digest:
                raise ValueError("Fingerprint mismatch: "+k)

def forecast_features(t,y):
    t,y=np.asarray(t,float),np.asarray(y,float)
    if len(t)!=len(y) or not len(t) or not np.isfinite(t).all() or np.any(np.diff(t)<=0) or np.any(y[np.isfinite(y)]<0):
        raise ValueError("Invalid trajectory")
    past=(t<=24)&np.isfinite(y)
    future=(t>24)&(t<=48)&np.isfinite(y)
    if past.sum()<3 or future.sum()<3 or t[past][0]!=0 or t[past][-1]<18 or t[future][-1]<42 or y[past][-1]<=0:
        return None
    anchor=y[past][-1]
    x=t[past]-t[past][-1]
    yn=y[past]/anchor
    slope=float(np.dot(x,yn-1)/np.dot(x,x))
    return slope,t[future]-t[past][-1],y[future]/anchor

def benchmark(groups):
    if len(groups)<3 or any(not v for v in groups.values()):
        raise ValueError("Insufficient source groups")
    folds=[]
    for held in sorted(groups):
        train=[s for g in groups if g!=held for s,_,_ in groups[g]]
        ref=float(np.median(train))
        errors=[]
        for s,t,y in groups[held]:
            errors.append([np.mean(abs(y-1)),np.mean(abs(y-np.maximum(0,1+s*t))),np.mean(abs(y-np.maximum(0,1+ref*t)))])
        folds.append({"group":held,"trajectories":len(errors),"mae":dict(zip(["persistence","local_linear","training_median_drift"],np.mean(errors,axis=0).tolist()))})
    keys=list(folds[0]["mae"])
    macro={k:float(np.mean([f["mae"][k] for f in folds])) for k in keys}
    d=np.array([f["mae"]["persistence"]-f["mae"]["local_linear"] for f in folds])
    return {"folds":folds,"macro_mae":macro,"local_linear_improved_groups":int((d>0).sum()),"deletion_summary_range": [float(min(np.delete(d,i).mean() for i in range(len(d)))),float(max(np.delete(d,i).mean() for i in range(len(d))))]}

def longitudinal(archive,inventory):
    with zipfile.ZipFile(inventory) as a:
        inv=list(csv.DictReader(io.StringIO(a.read("workbook_inventory.csv").decode())))
    groups={}; excluded=0; ineligible=0
    with zipfile.ZipFile(archive) as z:
        for w in inv:
            n=int(w["replicates"])
            if w["experiment"]=="GH1950_1treat":
                excluded+=n; continue
            b=openpyxl.load_workbook(io.BytesIO(z.read(w["count_file"])),read_only=True,data_only=True)
            try: rows=[v for v in b.worksheets[0].values if isinstance(v[0],(int,float))]
            finally: b.close()
            g=re.match(r"GH\d+",w["experiment"]).group()
            t=[v[0] for v in rows]
            for j in range(n):
                y=[v[j+1] if len(v)>j+1 and isinstance(v[j+1],(int,float)) else np.nan for v in rows]
                item=forecast_features(t,y)
                if item is None: ineligible+=1
                else: groups.setdefault(g,[]).append(item)
    return {"quarantined":excluded,"ineligible":ineligible,"evaluated":sum(map(len,groups.values())),"source_groups":len(groups),**benchmark(groups)}

def gene_ids(header):
    ids=[]
    for h in header:
        m=re.fullmatch(r".+ \((\d+)\)",h)
        if m is None: raise ValueError("Unrecognized gene header")
        ids.append(m.group(1))
    counts=Counter(ids)
    return ids, {k for k,v in counts.items() if v>1}

def read_matrix(path):
    with Path(path).open(newline="") as f:
        reader=csv.reader(f); header=next(reader); genes,ambiguous=gene_ids(header[1:])
        keep=[i for i,g in enumerate(genes) if g not in ambiguous]
        rows={}
        for r in reader:
            if len(r)!=len(header) or not r[0] or r[0] in rows: raise ValueError("Malformed matrix")
            rows[r[0]]=np.array([float(r[i+1]) if r[i+1] else np.nan for i in keep],dtype=np.float32)
        if not rows: raise ValueError("Empty matrix")
    return pd.DataFrame.from_dict(rows,orient="index",columns=[genes[i] for i in keep]),len(ambiguous),len(genes)-len(keep)

def genomics(expression,crispr,metadata):
    e,ea,ec=read_matrix(expression)
    c,ca,cc=read_matrix(crispr)
    m=pd.read_csv(metadata,dtype=str)
    if m.ModelID.isna().any() or not m.ModelID.is_unique: raise ValueError("Invalid metadata")
    shared=sorted(set(e.index)&set(c.index))
    genes=sorted(set(e.columns)&set(c.columns))
    if not shared or not genes or not set(shared)<=set(m.ModelID): raise ValueError("Invalid overlap")
    breast=sorted(set(shared)&set(m[m.OncotreeLineage=="Breast"].ModelID))
    def coverage(ids):
        a,b=e.loc[ids,genes].to_numpy(),c.loc[ids,genes].to_numpy()
        if np.isinf(a).any() or np.isinf(b).any(): raise ValueError("Infinite entries")
        both=np.isfinite(a)&np.isfinite(b)
        return {"models":len(ids),"gene_ids":len(genes),"paired_entries":int(both.size),"both_finite":int(both.sum()),"expression_missing":int(np.isnan(a).sum()),"crispr_missing":int(np.isnan(b).sum()),"models_complete":int(both.all(axis=1).sum())}
    return {"expression_shape":list(e.shape),"crispr_shape":list(c.shape),"expression_ambiguous_gene_ids":ea,"expression_excluded_columns":ec,"crispr_ambiguous_gene_ids":ca,"crispr_excluded_columns":cc,"shared":coverage(shared),"breast":coverage(breast),"status":"joint_measurement_coverage_only"}

def run(paths):
    verify(paths)
    return {"status":"retrospective_measurement_benchmark_and_data_coverage","longitudinal":longitudinal(paths["archive"],paths["inventory"]),"genomics":genomics(paths["expression"],paths["crispr"],paths["metadata"]),"fingerprints":FILES,"limitations":"Generic short-window forecasting on processed observations; no treatment inputs, intervention prediction or mechanistic calibration. Source-group summaries are descriptive. Gene alignment and missingness only; no dependency inference."}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in FILES: p.add_argument("--"+k,required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    a=p.parse_args();a.out.write_text(json.dumps(run(vars(a)),indent=2)+"\n")

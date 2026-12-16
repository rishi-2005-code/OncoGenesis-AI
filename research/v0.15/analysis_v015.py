"""Retrospective reduced curve calibration and exploratory paired genomic statistics."""
import argparse,csv,hashlib,io,json,re,zipfile
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl
from scipy.optimize import least_squares
from scipy.stats import t as student_t

FILES={
"archive":"446f953856e17e21998fb49d55a413ed7f22b142956b4488115a4f50946e4fff",
"inventory":"1f6dc1530fa3130a522c5662bec2030bb7653084d08e89452a04194da1b84052",
"metadata":"a4cac376131b41aa10b60a075b11c80264bfa860a5509d22cde259c5e85867f8",
"expression":"39eff342bbbbe0a40208545e93a69cc85a945899592f9d683f87e3b2bb121670",
"crispr":"d155149181308f8e16b6a4677cde3e5af1ddef68ada1947486ae8c0bcb231452"}
def verify(paths):
    for k,h in FILES.items():
        with Path(paths[k]).open("rb") as f:
            if hashlib.file_digest(f,"sha256").hexdigest()!=h:
                raise ValueError("Fingerprint mismatch: "+k)

def curve(t,p):
    # Reduced, noninteracting two-component exponential curve, not the full published model.
    f,g,d=p
    return f*np.exp(g*np.asarray(t))+(1-f)*np.exp(-d*np.asarray(t))

def fit_curve(t,y):
    t,y=np.asarray(t,float),np.asarray(y,float)
    if len(t)!=len(y) or len(t)<3 or t[0]!=0 or np.any(np.diff(t)<=0) or not np.isfinite(y).all() or np.any(y<0) or y[0]!=1:
        raise ValueError("Invalid calibration data")
    # Time in days. Bounds are numerical restrictions, not measured biological parameters.
    r=least_squares(lambda p:curve(t,p)-y,[.5,.2,.2],bounds=([0,0,0],[1,2,2]),max_nfev=150)
    return r.x if r.success and np.isfinite(r.x).all() else None

def score_trace(t,y,start):
    t,y=np.asarray(t,float),np.asarray(y,float)
    if len(t)!=len(y) or not np.isfinite(t).all() or np.any(np.diff(t)<=0):
        raise ValueError("Invalid measurement grid")
    idx=np.flatnonzero((t>=start)&np.isfinite(y))
    if not len(idx):return None
    a=idx[0]
    if y[a]<=0 or t[a]-start>6:return None
    u=(t-t[a])/24
    tr=(u>=0)&(u<=2)&np.isfinite(y)
    te=(u>2)&(u<=4)&np.isfinite(y)
    if tr.sum()<5 or te.sum()<5 or u[tr][-1]<1.75 or u[te][-1]<3.75:return None
    if np.any(y[tr|te]<0):raise ValueError("Negative count")
    v=y/y[a]
    p=fit_curve(u[tr],v[tr])
    if p is None:return "fit_failed"
    pred=curve(u[te],p)
    base=np.repeat(v[tr][-1],te.sum())
    return [float(np.mean(abs(v[te]-pred))),float(np.mean(abs(v[te]-base))),float(np.mean(abs(v[tr]-curve(u[tr],p))))]

def rows(z,path):
    b=openpyxl.load_workbook(io.BytesIO(z.read(path)),read_only=True,data_only=True)
    try:return list(b.worksheets[0].values)
    finally:b.close()

def longitudinal(archive,inventory):
    with zipfile.ZipFile(inventory) as a:
        inv=list(csv.DictReader(io.StringIO(a.read("workbook_inventory.csv").decode())))
    groups={};excluded=controls=ineligible=failed=0
    with zipfile.ZipFile(archive) as z:
        for w in inv:
            n=int(w["replicates"])
            if w["experiment"]=="GH1950_1treat":excluded+=n;continue
            if "UTCtrl" in w["experiment"]:controls+=n;continue
            c=rows(z,w["condition_file"])
            if c[10][1]!="Elapsed Time at Treatment" or c[2][1]!=n:raise ValueError("Unexpected conditions schema")
            start=float(c[11][1])
            delta=(c[5][1]-c[8][1]).total_seconds()/3600
            if abs(start-delta)>1e-5:raise ValueError("Inconsistent cached time")
            r=[x for x in rows(z,w["count_file"]) if isinstance(x[0],(int,float))]
            t=[x[0] for x in r];g=re.match(r"GH\d+",w["experiment"]).group()
            for j in range(n):
                y=[x[j+1] if len(x)>j+1 and isinstance(x[j+1],(int,float)) else np.nan for x in r]
                q=score_trace(t,y,start)
                if q is None:ineligible+=1
                elif isinstance(q,str):failed+=1
                else:groups.setdefault(g,[]).append(q)
    if not groups:raise ValueError("No eligible traces")
    folds=[{"group":g,"traces":len(v),"curve_mae":float(np.mean(v,axis=0)[0]),"persistence_mae":float(np.mean(v,axis=0)[1]),"calibration_mae":float(np.mean(v,axis=0)[2])} for g,v in sorted(groups.items())]
    d=np.array([f["persistence_mae"]-f["curve_mae"] for f in folds])
    return {"excluded_conflict":excluded,"excluded_controls":controls,"ineligible":ineligible,"fit_failures":failed,"evaluated":sum(f["traces"] for f in folds),"groups":len(folds),"folds":folds,"group_macro_mae":{k:float(np.mean([f[k] for f in folds])) for k in ["curve_mae","persistence_mae","calibration_mae"]},"groups_improved":int((d>0).sum()),"deletion_summary_range":[float(min(np.delete(d,i).mean() for i in range(len(d)))),float(max(np.delete(d,i).mean() for i in range(len(d))))]}

def matrix(path,selected):
    with Path(path).open(newline="") as f:
        rd=csv.reader(f);h=next(rd);genes=[]
        for x in h[1:]:
            m=re.fullmatch(r".+ \((\d+)\)",x)
            if m is None:raise ValueError("Unexpected gene header")
            genes.append(m.group(1))
        cnt=Counter(genes);keep=[i for i,g in enumerate(genes) if cnt[g]==1];seen=set();data={}
        for r in rd:
            if len(r)!=len(h) or not r[0] or r[0] in seen:raise ValueError("Invalid matrix row")
            seen.add(r[0])
            if r[0] in selected:data[r[0]]=[float(r[i+1]) if r[i+1] else np.nan for i in keep]
    return pd.DataFrame.from_dict(data,orient="index",columns=[genes[i] for i in keep])

def rank_stats(a,b,min_n):
    ok=a.notna()&b.notna()
    x=a.where(ok).rank(axis=0);y=b.where(ok).rank(axis=0)
    xc=x-x.mean();yc=y-y.mean()
    n=ok.sum().to_numpy()
    den=np.sqrt((xc**2).sum().to_numpy()*(yc**2).sum().to_numpy())
    rho=np.divide((xc*yc).sum().to_numpy(),den,out=np.full(len(n),np.nan),where=(den>0)&(n>=min_n))
    rho=np.clip(rho,-1,1)
    stat=np.abs(rho)*np.sqrt(np.maximum(n-2,0)/np.maximum(1-rho**2,1e-15))
    p=2*student_t.sf(stat,n-2)
    return rho,p

def adjust(p,method="bh"):
    p=np.asarray(p,float);out=np.full(len(p),np.nan);ix=np.flatnonzero(np.isfinite(p));q=p[ix]
    if not len(q):return out
    order=np.argsort(q);r=q[order];n=len(r)
    if method=="bh":z=np.minimum.accumulate((r*n/np.arange(1,n+1))[::-1])[::-1]
    elif method=="holm":z=np.maximum.accumulate(r*(n-np.arange(n)))
    else:raise ValueError("Invalid method")
    out[ix[order]]=np.minimum(z,1)
    return out

def genomics(expression,crispr,metadata):
    m=pd.read_csv(metadata,dtype=str)
    if m.ModelID.isna().any() or not m.ModelID.is_unique:raise ValueError("Invalid metadata")
    b=m[m.OncotreeLineage.eq("Breast")].dropna(subset=["PatientID"])
    e=matrix(expression,set(b.ModelID));c=matrix(crispr,set(b.ModelID))
    b=b[b.ModelID.isin(set(e.index)&set(c.index))].sort_values("ModelID")
    cohort=b.drop_duplicates("PatientID")
    ordered=sorted(cohort.PatientID,key=lambda s:hashlib.sha256(("v015:"+s).encode()).hexdigest())
    if len(ordered)!=45:raise ValueError("Unexpected cohort size")
    model=cohort.set_index("PatientID").ModelID
    genes=sorted(set(e.columns)&set(c.columns))
    a=e.loc[model.loc[ordered].tolist(),genes];v=c.loc[a.index,genes]
    if np.isinf(a.to_numpy()).any() or np.isinf(v.to_numpy()).any():raise ValueError("Infinite value")
    rd,pd0=rank_stats(a.iloc[:30],v.iloc[:30],24)
    rv,pv=rank_stats(a.iloc[30:],v.iloc[30:],12)
    selected=adjust(pd0)<=.05
    valid=selected&np.isfinite(pv)
    hold=np.full(len(pv),np.nan)
    # Count all selected tests in the validation family; undefined results treated as p=1.
    hold[selected]=np.where(np.isfinite(pv[selected]),pv[selected],1)
    confirmed=selected&valid&(adjust(hold,"holm")<=.05)&(np.sign(rd)==np.sign(rv))
    return {"shared_breast_models":len(b),"unique_patient_identifiers":len(cohort),"discovery_groups":30,"validation_groups":15,"shared_gene_ids":len(genes),"discovery_testable":int(np.isfinite(pd0).sum()),"discovery_bh_selected":int(selected.sum()),"validation_testable_selected":int(valid.sum()),"validation_same_sign":int((valid&(np.sign(rd)==np.sign(rv))).sum()),"validation_holm_same_sign":int(confirmed.sum()),"discovery_median_rho":float(np.nanmedian(rd)),"validation_median_rho":float(np.nanmedian(rv))}

def run(paths):
    verify(paths)
    return {"status":"exploratory_retrospective_analysis","fingerprints":FILES,"longitudinal":longitudinal(paths["archive"],paths["inventory"]),"genomics":genomics(paths["expression"],paths["crispr"],paths["metadata"]),"limitations":"Reduced curve fitted to early observed post-treatment measurements, not original model reproduction or intervention prediction. Patient-identifier split within one cell-model dataset; approximate rank tests, exploratory associations, not causal dependencies or independent patient validation."}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in FILES:p.add_argument("--"+k,required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    a=p.parse_args();a.out.write_text(json.dumps(run(vars(a)),indent=2)+"\n")

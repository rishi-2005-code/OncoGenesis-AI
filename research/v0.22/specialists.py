"""Fold-2-selected rare-category specialist experiment on v0.21 reference features."""
import argparse,json
from pathlib import Path
import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from threadpoolctl import threadpool_limits
from native_pipeline import load_previous, fit_classifier

def choose(y,base,sp,metric):
    # fixed candidate grid; no test labels accepted by this function.
    best=None
    for alpha in (0.,.25,.5,.75,1.):
        for dead in (.35,.5,.65):
            for epi in (.35,.5,.65):
                p=combine(base,sp,alpha,dead,epi)
                r=metric(y,p);key=(r["minimum_f1"],r["macro_f1"])
                if best is None or key>best[0]:best=(key,(alpha,dead,epi),r)
    return best[1],best[2]

def combine(base,sp,alpha,dead,epi):
    z=np.log(np.maximum(base,1e-9))
    # Specialist log odds relative to thresholds; blend with multiclass odds.
    for j,k,t in ((0,3,dead),(1,4,epi)):
        s=np.clip(sp[:,j],1e-6,1-1e-6)
        b=np.clip(base[:,k],1e-6,1-1e-6)
        z[:,k]+=alpha*(np.log(s/(1-s))-np.log(t/(1-t))-np.log(b/(1-b)))
    return z.argmax(1)

def run(features,previous,out):
    prev=load_previous(previous)
    report=json.loads((features/"results.json").read_text())
    ds=[]
    for i,h in enumerate(report["feature_files_sha256"],1):
        p=features/f"features{i}.npz"
        if prev.digest(p)!=h:raise ValueError("feature fingerprint")
        with np.load(p,allow_pickle=False) as d:ds.append(dict(d))
    x,y=ds[0]["x"],ds[0]["y"]
    with threadpool_limits(limits=4):
        base=fit_classifier(features,prev)
        val=base.predict_proba(ds[1]["x"]);test=base.predict_proba(ds[2]["x"])
        if prev.metrics(ds[2]["y"],test.argmax(1))["confusion"]!=report["test"]["confusion"]:raise ValueError("baseline did not reproduce")
        sv=[];st=[]
        for k in (3,4):
            yy=(y==k).astype(int)
            m=HistGradientBoostingClassifier(max_iter=80,max_leaf_nodes=31,learning_rate=.12,l2_regularization=1.,early_stopping=False,random_state=42)
            w=(np.bincount(yy).max()/np.bincount(yy)[yy])**.5
            m.fit(x,yy,sample_weight=w)
            sv.append(m.predict_proba(ds[1]["x"])[:,1]);st.append(m.predict_proba(ds[2]["x"])[:,1])
        params,v=choose(ds[1]["y"],val,np.stack(sv,1),prev.metrics)
        r=prev.metrics(ds[2]["y"],combine(test,np.stack(st,1),*params))
    result={"status":"exploratory_reference_boundary_specialists","params":list(params),"validation":v,"test":r,"baseline":report["test"],"limitations":"Same reference boundaries and previously explored folds; no new image features or independent evaluation. Binary specialists are not calibrated. No automatic detection conclusions."}
    out.write_text(json.dumps(result,indent=2)+"\n");print(json.dumps(result),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("features","previous","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();run(a.features,a.previous,a.out)

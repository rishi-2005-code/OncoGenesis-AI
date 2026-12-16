"""Validation-selected abstention for the reference-boundary classifier."""
import argparse,json
from pathlib import Path
import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from threadpoolctl import threadpool_limits
import joblib
from nucleus_classifier import digest, metrics, CLASSES

def select_thresholds(y,proba,target=.8,min_count=50):
    if proba.shape!=(len(y),5) or not np.isfinite(proba).all() or not np.allclose(proba.sum(1),1) or np.any((proba<0)|(proba>1)):
        raise ValueError("Invalid probability array")
    pred=proba.argmax(1);confidence=proba.max(1)
    thresholds=[];records=[]
    for k in range(5):
        chosen=None
        for t in np.linspace(.2,1,81):
            ok=(pred==k)&(confidence>=t)
            n=int(ok.sum())
            if n>=min_count and float((y[ok]==k).mean())>=target:
                chosen=float(t);break
        thresholds.append(chosen)
        ok=(pred==k)&(confidence>=chosen) if chosen is not None else np.zeros(len(y),bool)
        records.append({"accepted":int(ok.sum()),"precision":float((y[ok]==k).mean()) if ok.any() else None})
    return thresholds,records

def assess(y,proba,thresholds):
    pred=proba.argmax(1);confidence=proba.max(1)
    accepted=np.array([t is not None for t in thresholds])[pred]& (confidence>=np.array([1.01 if t is None else t for t in thresholds])[pred])
    rows=[]
    for k,name in enumerate(CLASSES):
        n=(y==k).sum();a=(accepted&(pred==k)).sum();tp=(accepted&(pred==k)&(y==k)).sum()
        rows.append({"class":name,"truth":int(n),"accepted_predictions":int(a),"correct_accepted":int(tp),"precision":float(tp/a) if a else None,"recall_including_abstentions":float(tp/n) if n else None,"true_class_coverage":float((accepted&(y==k)).sum()/n) if n else None})
    return {"accepted":int(accepted.sum()),"total":len(y),"coverage":float(accepted.mean()),"accepted_accuracy":float((pred[accepted]==y[accepted]).mean()) if accepted.any() else None,"classes":rows}

def run(root):
    prior=json.loads((root/"results.json").read_text())
    ds=[]
    for i,h in enumerate(prior["feature_files_sha256"],1):
        p=root/f"features{i}.npz"
        if digest(p)!=h:raise ValueError("Feature fingerprint mismatch")
        with np.load(p,allow_pickle=False) as d:ds.append(dict(d))
    x,y=ds[0]["x"],ds[0]["y"]
    freq=np.bincount(y,minlength=5)
    w=(freq.max()/freq[y])**prior["selected_weight_power"]
    model=HistGradientBoostingClassifier(max_iter=100,max_leaf_nodes=31,learning_rate=.12,l2_regularization=1.,early_stopping=False,random_state=42)
    with threadpool_limits(limits=4):
        model.fit(x,y,sample_weight=w)
        val=model.predict_proba(ds[1]["x"])
        test=model.predict_proba(ds[2]["x"])
    if metrics(ds[2]["y"],test.argmax(1))["confusion"]!=prior["test"]["confusion"]:raise ValueError("Baseline classifier did not reproduce")
    threshold,records=select_thresholds(ds[1]["y"],val)
    r={"status":"exploratory_validation_selected_abstention","classes":CLASSES,"target_validation_precision":.8,"minimum_validation_predictions":50,"thresholds":threshold,"validation_selection":records,"validation":assess(ds[1]["y"],val,threshold),"test":assess(ds[2]["y"],test,threshold),"limitations":"Raw model scores not calibrated probabilities; validation empirical precision criterion does not guarantee external precision. Reference boundaries supplied. Fold 3 previously explored; no slide-level independence. Abstentions count against recall. No clinical use."}
    joblib.dump(model,root/"classifier_local.joblib")
    (root/"selective.json").write_text(json.dumps(r,indent=2)+"\n")
    return r
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",type=Path,required=True);a=p.parse_args();print(json.dumps(run(a.root)),flush=True)

"""Validation-only class-logit offset search; not probability calibration."""
import argparse, json
from pathlib import Path
from collections import Counter
import numpy as np
import torch
from rare_train import load_base, eligible, CLASSES, TARGETS, fingerprint

def metrics_from_scores(y, scores, bias, base):
    return base.metrics(base.confusion(y, (scores+bias).argmax(-1)))

def objective(c):
    d=np.diag(c);den=c.sum(0)+c.sum(1)
    if np.any(den[1:]==0):raise ValueError("Absent scored nuclear category")
    dice=2*d[1:]/den[1:]
    return float((dice.mean()+dice[np.array(TARGETS)-1].mean())/2)

def fit_offsets(y,scores):
    if scores.shape!=(len(y),6) or not np.isfinite(scores).all() or np.any((y<0)|(y>5)):
        raise ValueError("Invalid tuning observations")
    bias=np.zeros(6,dtype=np.float32)
    def score(p):
        return objective(np.bincount(6*y.astype(np.int64)+p,minlength=36).reshape(6,6))
    best=score(scores.argmax(1))
    history=[best]
    for _ in range(3):
        for c in (2,4,5,1,3):
            others=scores+bias
            others[:,c]=-np.inf
            alt=others.argmax(1)
            maximum=others[np.arange(len(y)),alt]
            # Fixed background offset; class-specific relative scores.
            chosen=float(bias[c])
            for v in sorted(set([chosen,*np.arange(-4,4.01,.5).tolist()])):
                p=np.where((scores[:,c]+v>maximum)|((scores[:,c]+v==maximum)&(c<alt)),c,alt)
                s=score(p)
                if s>best+1e-12:
                    best=s;chosen=v
            bias[c]=chosen
        history.append(best)
    return bias,history

def sample_validation(model,d,idx,base):
    rng=np.random.default_rng(2021)
    xx=[];yy=[]
    with torch.no_grad():
        for ids in np.array_split(idx,max(1,int(np.ceil(len(idx)/64)))):
            x,_=base.tensors(d["images"],d["labels"],ids)
            z=model(x).permute(0,2,3,1).numpy().reshape(len(ids),4096,6)
            target=d["labels"][ids].reshape(len(ids),4096)
            for row,l in zip(z,target):
                pick=rng.choice(4096,256,replace=False)
                ok=l[pick]!=255
                xx.append(row[pick][ok]);yy.append(l[pick][ok])
    return np.concatenate(yy),np.concatenate(xx)

def evaluate_offsets(model,d,idx,base,bias):
    model.eval();c=np.zeros((6,6),np.int64)
    with torch.no_grad():
        for ids in np.array_split(idx,max(1,int(np.ceil(len(idx)/64)))):
            x,_=base.tensors(d["images"],d["labels"],ids)
            z=model(x).permute(0,2,3,1).numpy()
            c+=base.confusion(d["labels"][ids],(z+bias).argmax(-1))
    r=base.metrics(c);r["confusion"]=c.tolist()
    r["predicted_pixels"]=dict(zip(CLASSES,c.sum(0).tolist()))
    r["precision"]={k:float(c[i,i]/c[:,i].sum()) if c[:,i].sum() else None for i,k in enumerate(CLASSES)}
    r["recall"]={k:float(c[i,i]/c[i,:].sum()) if c[i,:].sum() else None for i,k in enumerate(CLASSES)}
    r["macro_nuclear_dice"]=float(np.mean([r["class_dice"][k] for k in CLASSES[1:]]))
    return r

def run(root,basepath,checkpoint,out):
    torch.set_num_threads(3);torch.use_deterministic_algorithms(True)
    base=load_base(basepath);model=base.UNet()
    model.load_state_dict(torch.load(checkpoint,map_location="cpu",weights_only=True));model.eval()
    data=[dict(np.load(root/f"compact{i}.npz",allow_pickle=False)) for i in (1,2,3)]
    counts=Counter(h for d in data for h in d["hashes"]);idx=[eligible(d,counts) for d in data]
    if [len(i) for i in idx]!=[2620,2464,2655]:raise ValueError("Unexpected cohort")
    y,z=sample_validation(model,data[1],idx[1],base)
    bias,hist=fit_offsets(y,z)
    print("validation search",hist,"offsets",bias.tolist(),flush=True)
    val=evaluate_offsets(model,data[1],idx[1],base,bias)
    test=evaluate_offsets(model,data[2],idx[2],base,bias)
    r={"status":"exploratory_validation_only_logit_adjustment","checkpoint_sha256":fingerprint(checkpoint),"compact_sha256":{str(i):fingerprint(root/f"compact{i}.npz") for i in (1,2,3)},"tuning_pixels":len(y),"tuning_truth_pixels":np.bincount(y,minlength=6).tolist(),"offsets":bias.tolist(),"selection_history":hist,"validation":val,"test":test,
       "limitations":"Fixed validation-pixel sample; class offsets optimized on Fold 2, evaluated on previously explored Fold 3. No probability calibration or independent external evaluation. Post-hoc exploratory comparison; no clinical interpretation."}
    out.write_text(json.dumps(r,indent=2)+"\n");return r
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","base","checkpoint","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();run(a.root,a.base,a.checkpoint,a.out)

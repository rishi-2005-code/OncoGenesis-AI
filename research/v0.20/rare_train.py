"""Rare-category fine-tuning of the v0.19 compact U-Net; research only."""
import argparse, hashlib, json, sys
from pathlib import Path
from collections import Counter
import numpy as np
import torch
from torch import nn
import torch.nn.functional as F

BASE_BLOB="815d5984275ec6324df8733a2388646ae5dfb85c"
CLASSES=["background","neoplastic","inflammatory","connective","dead","epithelial"]
TARGETS=(2,4,5)
def load_base(path):
    b=Path(path).read_bytes()
    if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!=BASE_BLOB:
        raise ValueError("Base source mismatch")
    import importlib.util
    spec=importlib.util.spec_from_file_location("base_unet",path)
    m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
    return m
def fingerprint(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()
def eligible(d,counts):
    return np.flatnonzero(d["valid"] & np.array([counts[h]==1 for h in d["hashes"]]))
def pools(labels,idx):
    result=[idx[(labels[idx]==c).any(axis=(1,2))] for c in TARGETS]
    if any(len(v)==0 for v in result):raise ValueError("Missing rare category in training")
    return result
def batch_indices(rng,idx,groups):
    # Half uniform, half target-enriched. Repeated training patches allowed.
    return rng.permutation(np.concatenate([rng.choice(idx,16,replace=True)]+[rng.choice(g,n,replace=True) for g,n in zip(groups,(5,6,5))]))
def loss_fn(logits,y,weights):
    ce=F.cross_entropy(logits,y,weight=weights,ignore_index=255)
    valid=y!=255
    one=F.one_hot(y.masked_fill(~valid,0),6).permute(0,3,1,2).float()*valid[:,None]
    prob=logits.softmax(1)*valid[:,None]
    inter=(prob*one).sum((0,2,3));truth=one.sum((0,2,3))
    den=prob.sum((0,2,3))+truth
    present=truth[1:]>0
    dice=1-((2*inter[1:]+1)/(den[1:]+1))[present].mean() if present.any() else ce*0
    return ce+dice
def evaluate(model,d,idx,base):
    model.eval();c=np.zeros((6,6),np.int64)
    with torch.no_grad():
        for ids in np.array_split(idx,max(1,int(np.ceil(len(idx)/64)))):
            x,_=base.tensors(d["images"],d["labels"],ids)
            p=model(x).argmax(1).numpy()
            c+=base.confusion(d["labels"][ids],p)
    r=base.metrics(c)
    r["confusion"]=c.tolist()
    r["predicted_pixels"]=dict(zip(CLASSES,c.sum(0).tolist()))
    r["precision"]={k:float(c[i,i]/c[:,i].sum()) if c[:,i].sum() else None for i,k in enumerate(CLASSES)}
    r["recall"]={k:float(c[i,i]/c[i,:].sum()) if c[i,:].sum() else None for i,k in enumerate(CLASSES)}
    r["macro_nuclear_dice"]=float(np.mean([r["class_dice"][k] for k in CLASSES[1:]]))
    return r
def atomic_save(obj,path):
    temp=path.with_suffix(".tmp");torch.save(obj,temp);temp.replace(path)
def setup(root,basepath,checkpoint):
    base=load_base(basepath)
    data=[dict(np.load(root/f"compact{i}.npz",allow_pickle=False)) for i in (1,2,3)]
    counts=Counter(h for d in data for h in d["hashes"])
    idx=[eligible(d,counts) for d in data]
    if [len(i) for i in idx]!=[2620,2464,2655]:raise ValueError("Cohort differs from v0.19")
    model=base.UNet()
    model.load_state_dict(torch.load(checkpoint,map_location="cpu",weights_only=True))
    return base,data,idx,model
def train_epoch(model,opt,base,d,idx,groups,weights,epoch,steps=24):
    rng=np.random.default_rng(2020+epoch)
    model.train();losses=[]
    for _ in range(steps):
        ids=batch_indices(rng,idx,groups)
        x,y=base.tensors(d["images"],d["labels"],ids)
        if rng.random()<.5:x=x.flip(-1);y=y.flip(-1)
        if rng.random()<.5:x=x.flip(-2);y=y.flip(-2)
        opt.zero_grad();loss=loss_fn(model(x),y,weights);loss.backward();opt.step()
        losses.append(float(loss.detach()))
    return float(np.mean(losses))
def run(root,basepath,checkpoint,out,epochs=6):
    torch.manual_seed(2020);torch.set_num_threads(3);torch.use_deterministic_algorithms(True)
    out.mkdir(exist_ok=True,parents=True)
    base,data,idx,model=setup(root,basepath,checkpoint)
    opt=torch.optim.Adam(model.parameters(),lr=.001)
    groups=pools(data[0]["labels"],idx[0])
    weights=torch.tensor([1.,3.,7.,5.,18.,6.])
    history=[];best=-1.;bestepoch=0
    identity={"compact_sha256":{str(i):fingerprint(root/f"compact{i}.npz") for i in (1,2,3)},"initial_checkpoint_sha256":fingerprint(checkpoint),"base_blob":BASE_BLOB}
    state=out/"resume.pt"
    if state.exists():
        saved=torch.load(state,map_location="cpu",weights_only=True)
        if saved["identity"]!=identity or saved["epochs"]!=epochs:raise ValueError("Checkpoint configuration mismatch")
        model.load_state_dict(saved["model"]);opt.load_state_dict(saved["optimizer"])
        history=saved["history"];best=saved["best"];bestepoch=saved["bestepoch"]
    for ep in range(len(history)+1,epochs+1):
        loss=train_epoch(model,opt,base,data[0],idx[0],groups,weights,ep)
        val=evaluate(model,data[1],idx[1],base)
        # Balance rare categories with overall nuclear quality; no Fold 3 selection.
        rare=float(np.mean([val["class_dice"][CLASSES[c]] for c in TARGETS]))
        key=(rare+val["macro_nuclear_dice"])/2
        history.append({"epoch":ep,"loss":loss,"validation":val,"selection_score":key})
        if key>best:
            best=key;bestepoch=ep;atomic_save(model.state_dict(),out/"best.pt")
        atomic_save({"identity":identity,"epochs":epochs,"model":model.state_dict(),"optimizer":opt.state_dict(),"history":history,"best":best,"bestepoch":bestepoch},state)
        print("epoch",ep,"loss",loss,"validation rare mean",rare,"selection",key,flush=True)
    model.load_state_dict(torch.load(out/"best.pt",map_location="cpu",weights_only=True))
    test=evaluate(model,data[2],idx[2],base)
    result={"status":"exploratory_rare_category_finetuning","identity":identity,"epochs":epochs,"steps_per_epoch":24,"batch_size":32,"train_pool_sizes":dict(zip([CLASSES[c] for c in TARGETS],map(len,groups))),"eligible":[len(i) for i in idx],"history":history,"selected_epoch":bestepoch,"test":test,
            "limitations":"Same 64px cohort and original folds; fine-tuned prior Fold 1 model, selected on Fold 2. Fold 3 was explored in earlier releases; no virgin external or slide-independent test. Pixel semantics, not instance classification or clinical diagnosis. Single seed; no statistical superiority claim. Weights and compact arrays remain local."}
    (out/"results.json").write_text(json.dumps(result,indent=2)+"\n")
    return result
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("root","base","checkpoint","out"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--epochs",type=int,default=6)
    a=p.parse_args();run(a.root,a.base,a.checkpoint,a.out,a.epochs)

"""Compact U-Net and fold-separated semantic benchmark (research only)."""
import argparse, json
from collections import Counter
from pathlib import Path
import numpy as np
import torch
from torch import nn

CLASSES=["background","neoplastic","inflammatory","connective","dead","epithelial"]
class Block(nn.Sequential):
    def __init__(self,a,b):
        super().__init__(nn.Conv2d(a,b,3,padding=1),nn.ReLU(),nn.Conv2d(b,b,3,padding=1),nn.ReLU())
class UNet(nn.Module):
    def __init__(self):
        super().__init__()
        self.e1=Block(3,8);self.e2=Block(8,16);self.mid=Block(16,32)
        self.d2=Block(48,16);self.d1=Block(24,8);self.out=nn.Conv2d(8,6,1)
        self.pool=nn.MaxPool2d(2)
    def forward(self,x):
        a=self.e1(x);b=self.e2(self.pool(a));c=self.mid(self.pool(b))
        c=self.d2(torch.cat([nn.functional.interpolate(c,scale_factor=2,mode="nearest"),b],1))
        c=self.d1(torch.cat([nn.functional.interpolate(c,scale_factor=2,mode="nearest"),a],1))
        return self.out(c)

def confusion(y,p):
    if y.shape!=p.shape or np.any((y!=255)&((y<0)|(y>5))) or np.any((p<0)|(p>5)):raise ValueError("Invalid labels")
    ok=y!=255
    return np.bincount(6*y[ok].astype(int)+p[ok].astype(int),minlength=36).reshape(6,6)

def metrics(c):
    d=np.diag(c);den=c.sum(0)+c.sum(1)
    dice=np.divide(2*d,den,out=np.full(6,np.nan),where=den>0)
    tp=c[1:,1:].sum();fgden=c[1:,:].sum()+c[:,1:].sum()
    return {"foreground_dice":float(2*tp/fgden) if fgden else None,
            "class_dice":{k:float(v) if np.isfinite(v) else None for k,v in zip(CLASSES,dice)},
            "truth_pixels":dict(zip(CLASSES,c.sum(1).tolist()))}

def tensors(x,y,idx):
    return torch.from_numpy(x[idx].transpose(0,3,1,2).copy()).float()/255,torch.from_numpy(y[idx].astype(np.int64))

def run(root,epochs=2):
    torch.manual_seed(42);torch.set_num_threads(3);torch.use_deterministic_algorithms(True)
    data=[dict(np.load(root/f"compact{i}.npz",allow_pickle=False)) for i in (1,2,3)]
    counts=Counter(h for d in data for h in d["hashes"])
    inds=[np.flatnonzero(d["valid"]&np.array([counts[h]==1 for h in d["hashes"]])) for d in data]
    if any(not len(i) for i in inds):raise ValueError("Empty split")
    model=UNet()
    tr=data[0];freq=np.bincount(tr["labels"][inds[0]].ravel(),minlength=256)[:6]
    if np.any(freq==0):raise ValueError("Absent training class")
    weights=np.sqrt(freq.max()/freq).clip(1,15)
    opt=torch.optim.Adam(model.parameters(),lr=.002)
    lossfn=nn.CrossEntropyLoss(weight=torch.tensor(weights,dtype=torch.float32),ignore_index=255)
    rng=np.random.default_rng(42);losses=[]
    for ep in range(epochs):
        model.train();ls=[]
        order=rng.permutation(inds[0])
        for ids in np.array_split(order,max(1,int(np.ceil(len(order)/32)))):
            x,y=tensors(tr["images"],tr["labels"],ids)
            opt.zero_grad();loss=lossfn(model(x),y);loss.backward();opt.step();ls.append(float(loss.detach()))
        losses.append(float(np.mean(ls)));print("epoch",ep+1,losses[-1],flush=True)
    model.eval();folds=[]
    with torch.no_grad():
        for f,(d,idx) in enumerate(zip(data,inds),1):
            c=np.zeros((6,6),np.int64);by={}; predictions=np.full_like(d["labels"],255)
            for ids in np.array_split(idx,max(1,int(np.ceil(len(idx)/64)))):
                x,_=tensors(d["images"],d["labels"],ids)
                pred=model(x).argmax(1).numpy().astype(np.uint8)
                predictions[ids]=pred
                for i,p in zip(ids,pred):
                    cc=confusion(d["labels"][i],p);c+=cc
                    k=str(d["types"][i]);by.setdefault(k,np.zeros((6,6),np.int64));by[k]+=cc
            np.save(root/f"pred{f}.npy",predictions)
            folds.append({"fold":f,"eligible":len(idx),"excluded":len(d["labels"])-len(idx),"metrics":metrics(c),"by_tissue":{k:metrics(v) for k,v in sorted(by.items())}})
    torch.save(model.state_dict(),root/"unet_local.pt")
    return {"status":"exploratory_64px_semantic_unet","epochs":epochs,"seed":42,"training_loss":losses,"weights":weights.tolist(),
            "duplicate_hash_groups":sum(n>1 for n in counts.values()),"cross_fold_duplicate_hash_groups":len(set(data[0]["hashes"])&set(data[1]["hashes"])|set(data[0]["hashes"])&set(data[2]["hashes"])|set(data[1]["hashes"])&set(data[2]["hashes"])),
            "folds":folds,"limitations":"64x64 downsampled pixels; original folds kept, no slide IDs; exclude all exact duplicate hashes and background-invalid patches; overlap pixels ignored. One fixed training run, no external validation, no instance or clinical conclusions."}
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",type=Path,required=True);p.add_argument("--epochs",type=int,default=2);a=p.parse_args()
    (a.root/"training.json").write_text(json.dumps(run(a.root,a.epochs),indent=2)+"\n")

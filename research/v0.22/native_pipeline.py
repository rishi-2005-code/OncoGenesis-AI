"""Native-resolution seed/foreground network and reference-classifier integration.
Research only. Original folds retained; sample is not a virgin external test.
"""
import argparse, json, hashlib, sys, zipfile
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi
from skimage.segmentation import watershed
from sklearn.ensemble import HistGradientBoostingClassifier
from threadpoolctl import threadpool_limits
import torch
from torch import nn
import torch.nn.functional as F

def load_previous(path):
    import importlib.util
    b=path.read_bytes()
    if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!="2c665fcc928c3969e22dbaf4c2d5b370d7a992fb":
        raise ValueError("v0.21 source mismatch")
    s=importlib.util.spec_from_file_location("previous",path)
    m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
    return m

def reference(mask):
    fg=mask[:,:,:5]>0
    if not np.array_equal(mask[:,:,5],~fg.any(-1)):raise ValueError("background")
    ambiguous=fg.sum(-1)>1
    lab=np.zeros(mask.shape[:2],np.int32);classes=[]
    for c in range(5):
        for k in np.unique(mask[:,:,c][fg[:,:,c]]):
            r=(mask[:,:,c]==k)&~ambiguous
            if r.any():
                classes.append(c);lab[r]=len(classes)
    return lab,np.array(classes,dtype=np.int64),ambiguous

def targets(lab):
    seed=np.zeros(lab.shape,bool)
    for k,s in enumerate(ndi.find_objects(lab),1):
        if s is None:continue
        r=lab[s]==k
        d=ndi.distance_transform_edt(np.pad(r,1))[1:-1,1:-1]
        seed[s]|=r&(d>=max(1,d.max()*.55))
    return np.stack([lab>0,seed]).astype(np.uint8)

def extract(archives,compact,features,previous,out,fold,per_tissue):
    prev=load_previous(previous);a=archives/f"Fold {fold}.zip";cp=compact/f"compact{fold}.npz"
    if prev.digest(a)!=prev.HASHES[fold-1] or prev.digest(cp)!=prev.COMPACT[fold-1]:raise ValueError("input fingerprint")
    with np.load(cp,allow_pickle=False) as d:
        valid=d["valid"];types=d["types"];hashes=d["hashes"]
    rng=np.random.default_rng(2200+fold)
    ix=set()
    for t in sorted(set(types)):
        ids=np.flatnonzero(valid&(types==t))
        ix.update(rng.choice(ids,min(len(ids),per_tissue),replace=False).tolist())
    # Enrich only training with patches containing rare classes.
    if fold==1:
        with np.load(features/"features1.npz",allow_pickle=False) as d:
            for k in (3,4):
                ids=np.unique(d["patch"][d["y"]==k])
                ix.update(rng.choice(ids,min(len(ids),24),replace=False).tolist())
    ix=sorted(ix)
    images=[];masks=[];seeds=[];classes=[];ambiguous=[]
    pre=f"Fold {fold}/"
    with zipfile.ZipFile(a) as z,z.open(pre+f"images/fold{fold}/images.npy") as i,z.open(pre+f"masks/fold{fold}/masks.npy") as m:
        si,fi,di=prev.header(i);sm,fm,dm=prev.header(m)
        if si!=(len(valid),256,256,3) or sm!=(len(valid),256,256,6) or fi or fm or di!=np.dtype("<f8") or dm!=np.dtype("<f8"):raise ValueError("schema")
        oi,om=i.tell(),m.tell()
        for k in ix:
            i.seek(oi+k*256*256*3*8);m.seek(om+k*256*256*6*8)
            im=np.frombuffer(i.read(256*256*3*8),di).reshape(256,256,3).astype(np.uint8)
            ma=np.frombuffer(m.read(256*256*6*8),dm).reshape(256,256,6)
            if hashlib.sha256(im.tobytes()).hexdigest()!=hashes[k]:raise ValueError("patch hash")
            lab,c,amb=reference(ma)
            images.append(im);masks.append(lab);seeds.append(targets(lab));classes.append(c.tolist());ambiguous.append(amb)
    np.savez(out/f"sample{fold}.npz",images=images,masks=masks,targets=seeds,ambiguous=ambiguous,classes_json=json.dumps(classes),indices=ix,types=types[ix])
    print("extracted",fold,len(ix),flush=True)

class Block(nn.Sequential):
    def __init__(self,a,b):
        super().__init__(nn.Conv2d(a,b,3,padding=1),nn.ReLU(),nn.Conv2d(b,b,3,padding=1),nn.ReLU())
class SeedNet(nn.Module):
    def __init__(self):
        super().__init__()
        self.a=Block(3,8);self.b=Block(8,16);self.c=Block(16,32);self.d=Block(48,16);self.e=Block(24,8);self.o=nn.Conv2d(8,2,1)
    def forward(self,x):
        a=self.a(x);b=self.b(F.max_pool2d(a,2));c=self.c(F.max_pool2d(b,2))
        d=self.d(torch.cat((F.interpolate(c,scale_factor=2,mode="nearest"),b),1))
        return self.o(self.e(torch.cat((F.interpolate(d,scale_factor=2,mode="nearest"),a),1)))

def decode(p,fg=.5,seed=.5):
    mask=p[0]>=fg
    marker,_=ndi.label((p[1]>=seed)&mask)
    # Every connected component gets a fallback marker if no seed is predicted.
    cc,n=ndi.label(mask)
    found=set(cc[marker>0]);next_id=int(marker.max())
    for k,s in enumerate(ndi.find_objects(cc),1):
        if s is None or k in found:continue
        r=cc[s]==k
        d=ndi.distance_transform_edt(np.pad(r,1))[1:-1,1:-1]
        y,x=np.unravel_index(d.argmax(),d.shape);next_id+=1
        marker[s][y,x]=next_id
    return watershed(-ndi.distance_transform_edt(mask),marker,mask=mask).astype(np.int32)

def match(t,p,amb):
    t=np.where(amb,0,t);p=np.where(amb,0,p)
    ti=np.unique(t[t>0]);pi=np.unique(p[p>0])
    if not len(ti) or not len(pi):return [],ti,pi
    # compact IDs, retain original label identities for category scoring
    a=np.searchsorted(ti,t);b=np.searchsorted(pi,p)
    hit=(t>0)&(p>0)
    joint=np.bincount(a[hit]*len(pi)+b[hit],minlength=len(ti)*len(pi)).reshape(len(ti),len(pi))
    na=np.bincount(a[t>0],minlength=len(ti));nb=np.bincount(b[p>0],minlength=len(pi))
    iou=joint/(na[:,None]+nb[None,:]-joint)
    pairs=[(int(ti[i]),int(pi[j]),float(iou[i,j])) for i,j in zip(*np.where(iou>.5))]
    return pairs,ti,pi

def detect_metrics(count):
    tp,fp,fn,s=count
    return {"tp":int(tp),"fp":int(fp),"fn":int(fn),"pq":float(s/(tp+.5*(fp+fn))) if tp+fp+fn else None,"f1":float(2*tp/(2*tp+fp+fn)) if tp+fp+fn else None}

def classify(im,lab,prev,model):
    ids=[];feats=[]
    for k,s in enumerate(ndi.find_objects(lab),1):
        if s is None:continue
        y,x=s;ids.append(k)
        feats.append(prev.region_features(im,lab[s]==k,(y.start,y.stop,x.start,x.stop)))
    return dict(zip(ids,model.predict(np.asarray(feats)).tolist())) if ids else {}

def fit_classifier(features,prev):
    with np.load(features/"features1.npz",allow_pickle=False) as d:x=d["x"];y=d["y"]
    r=json.loads((features/"results.json").read_text())
    if prev.digest(features/"features1.npz")!=r["feature_files_sha256"][0]:raise ValueError("feature fingerprint")
    model=HistGradientBoostingClassifier(max_iter=100,max_leaf_nodes=31,learning_rate=.12,l2_regularization=1.,early_stopping=False,random_state=42)
    with threadpool_limits(limits=4):model.fit(x,y,sample_weight=(np.bincount(y).max()/np.bincount(y)[y])**r["selected_weight_power"])
    return model

def evaluate(d,prob,fg,seed,prev=None,model=None):
    count=np.zeros(4);cat=np.zeros((5,4));cm=np.zeros((5,5),int)
    cs=json.loads(str(d["classes_json"]))
    for i,p in enumerate(prob):
        lab=decode(p,fg,seed)
        pairs,ti,pi=match(d["masks"][i],lab,d["ambiguous"][i])
        count+=[len(pairs),len(pi)-len(pairs),len(ti)-len(pairs),sum(v for _,_,v in pairs)]
        if model is not None:
            pred=classify(d["images"][i],lab,prev,model)
            truth={int(k):cs[i][int(k)-1] for k in ti}
            for k in ti:cat[truth[k],2]+=1
            for k in pi:cat[pred[k],1]+=1
            for a,b,v in pairs:
                t,q=truth[a],pred[b];cm[t,q]+=1
                if t==q:cat[t]+=[1,-1,-1,v]
    r=detect_metrics(count)
    if model is not None:
        r["category_metrics"]={k:detect_metrics(c) for k,c in zip(prev.CLASSES,cat)}
        r["matched_class_confusion"]=cm.tolist()
    return r

def predict(model,d,device):
    model.eval();ps=[]
    with torch.no_grad():
        for im in np.array_split(d["images"],max(1,int(np.ceil(len(d["images"])/4)))):
            ps.append(model(torch.from_numpy(im.transpose(0,3,1,2).copy()).float().to(device)/255).sigmoid().cpu().numpy())
    return np.concatenate(ps)

def train(root,features,previous,epochs,device):
    torch.manual_seed(22);torch.set_num_threads(3);torch.use_deterministic_algorithms(True)
    d=[dict(np.load(root/f"sample{i}.npz",allow_pickle=False)) for i in (1,2,3)]
    model=SeedNet().to(device);opt=torch.optim.Adam(model.parameters(),lr=.003);rng=np.random.default_rng(22)
    weights=torch.tensor([3.,8.],device=device).view(1,2,1,1)
    history=[];best=-1.;chosen=None
    for ep in range(1,epochs+1):
        model.train();loss=[]
        for ix in np.array_split(rng.permutation(len(d[0]["images"])),max(1,int(np.ceil(len(d[0]["images"])/4)))):
            x=torch.from_numpy(d[0]["images"][ix].transpose(0,3,1,2).copy()).float().to(device)/255
            y=torch.from_numpy(d[0]["targets"][ix]).float().to(device)
            v=torch.from_numpy(~d[0]["ambiguous"][ix]).to(device)[:,None]
            if rng.random()<.5:x=x.flip(-1);y=y.flip(-1);v=v.flip(-1)
            opt.zero_grad();z=model(x);p=z.sigmoid()*v
            l=(F.binary_cross_entropy_with_logits(z,y,pos_weight=weights,reduction="none")*v).sum()/(2*v.sum())
            l+=1-((2*(p*y).sum((0,2,3))+1)/(p.sum((0,2,3))+(y*v).sum((0,2,3))+1)).mean()
            l.backward();opt.step();loss.append(float(l.detach().cpu()))
        pv=predict(model,d[1],device)
        for fg in (.4,.5,.6):
            for seed in (.4,.6):
                r=evaluate(d[1],pv,fg,seed)
                if r["pq"]>best:
                    best=r["pq"];chosen=[ep,fg,seed]
                    torch.save(model.state_dict(),root/"best_detector.pt")
        history.append({"epoch":ep,"loss":float(np.mean(loss)),"best_validation_pq":best})
        print(history[-1],flush=True)
    model.load_state_dict(torch.load(root/"best_detector.pt",map_location=device,weights_only=True))
    prev=load_previous(previous);classifier=fit_classifier(features,prev)
    with threadpool_limits(limits=4):
        val=evaluate(d[1],predict(model,d[1],device),*chosen[1:],prev,classifier)
        test=evaluate(d[2],predict(model,d[2],device),*chosen[1:],prev,classifier)
    r={"status":"exploratory_native_resolution_seed_network","device":str(device),"epochs":epochs,"samples":[{"fold":i+1,"indices":a["indices"].tolist(),"tissues":a["types"].tolist()} for i,a in enumerate(d)],"history":history,"selected_epoch_fg_seed":chosen,"validation":val,"test":test,"limitations":"Bounded stratified samples, training rare enrichment; original folds previously explored, no slide provenance. Ambiguous pixels ignored for matching; no official benchmark replication. Classifier trained with reference boundaries, applied here to predicted boundaries. No external or clinical validation."}
    (root/"results.json").write_text(json.dumps(r,indent=2)+"\n");print(json.dumps(test),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("archives","compact","features","previous","out"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--fold",type=int,choices=[1,2,3]);p.add_argument("--per-tissue",type=int,default=2)
    p.add_argument("--epochs",type=int,default=2);p.add_argument("--device",choices=["cpu","cuda"],default="cpu")
    a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    if a.fold:extract(a.archives,a.compact,a.features,a.previous,a.out,a.fold,a.per_tissue)
    else:train(a.out,a.features,a.previous,a.epochs,torch.device(a.device))

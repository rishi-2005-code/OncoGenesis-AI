"""Memory-bounded native-resolution PanNuke multi-head trainer (research only)."""
import argparse, hashlib, importlib.util, json, math, zipfile
from pathlib import Path
import numpy as np
from numpy.lib import format as fmt
import torch
from torch import nn
import torch.nn.functional as F

HASHES=["a450ebdd0fb24a885aab2dd2dd55ba14dc563a651552279f855c389ee4a394f1","2a2fae6c21f36fe56170e50c9682f777b5e8625cd2e97bb07af0dcb9c2c1c200","f9b98cff155707fba88a7be4999d55509b87486b0e58957ce7bad7ce48f97de7"]
CLASSES=["neoplastic","inflammatory","connective","dead","epithelial"]
PRIOR_BLOB="adf82ba6ef568109368f0ddc352afa887475df2a"

def digest(path):
    with Path(path).open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def previous(path):
    b=path.read_bytes()
    if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!=PRIOR_BLOB:raise ValueError("Previous source fingerprint mismatch")
    s=importlib.util.spec_from_file_location("native_previous",path)
    m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
    return m

def device_for(name):
    if name=="auto":
        name="cuda" if torch.cuda.is_available() else "mps" if torch.backends.mps.is_available() else "cpu"
    if name=="cuda" and not torch.cuda.is_available():raise RuntimeError("CUDA unavailable")
    if name=="mps" and not torch.backends.mps.is_available():raise RuntimeError("MPS unavailable")
    return torch.device(name)

def header(f):
    v=fmt.read_magic(f)
    if v==(1,0):return fmt.read_array_header_1_0(f)
    if v==(2,0):return fmt.read_array_header_2_0(f)
    raise ValueError("NPY header")

def prepare(archives,cache,fold,prior):
    archive=archives/f"Fold {fold}.zip"
    if digest(archive)!=HASHES[fold-1]:raise ValueError("Archive fingerprint")
    dest=cache/f"fold{fold}";tmp=cache/f"fold{fold}.partial"
    if dest.exists() or tmp.exists():raise FileExistsError("Existing cache or partial cache; inspect before removing")
    cache.mkdir(parents=True,exist_ok=True);tmp.mkdir()
    pre=f"Fold {fold}/";valid=[];hashes=[];presence=[];counts=np.zeros(6,np.int64)
    with zipfile.ZipFile(archive) as z,z.open(pre+f"images/fold{fold}/images.npy") as a,z.open(pre+f"masks/fold{fold}/masks.npy") as b:
        sa,fa,da=header(a);sb,fb,db=header(b);n=sa[0]
        if sa!=(n,256,256,3) or sb!=(n,256,256,6) or fa or fb or da!=np.dtype("<f8") or db!=np.dtype("<f8"):raise ValueError("Schema")
        specs={"images":((n,256,256,3),"uint8"),"instances":((n,256,256),"uint16"),"types":((n,256,256),"uint8"),"seed":((n,256,256),"uint8")}
        arrays={k:fmt.open_memmap(tmp/(k+".npy"),mode="w+",dtype=d,shape=s) for k,(s,d) in specs.items()}
        for i in range(n):
            im=np.frombuffer(a.read(256*256*3*8),da).reshape(256,256,3)
            ma=np.frombuffer(b.read(256*256*6*8),db).reshape(256,256,6)
            if not np.isfinite(im).all() or im.min()<0 or im.max()>255 or np.any(im!=np.floor(im)) or not np.isfinite(ma).all() or ma.min()<0 or ma.max()>np.iinfo(np.int32).max or np.any(ma!=np.floor(ma)):raise ValueError("Invalid source pixels")
            im=im.astype(np.uint8);hashes.append(hashlib.sha256(im.tobytes()).hexdigest())
            fg=ma[:,:,:5]>0
            if not np.array_equal(ma[:,:,5],~fg.any(-1)):continue
            lab,c,amb=prior.reference(ma)
            if lab.max()>65535:raise ValueError("Instance overflow")
            y=np.r_[0,c+1][lab].astype(np.uint8);y[amb]=255
            arrays["images"][i]=im;arrays["instances"][i]=lab;arrays["types"][i]=y
            arrays["seed"][i]=prior.targets(lab)[1]
            valid.append(i);presence.append([bool(np.any(c==k)) for k in (3,4)])
            counts+=np.bincount(y[y!=255],minlength=6)
            if (i+1)%400==0:print("prepared",fold,i+1,n,flush=True)
        if a.read(1) or b.read(1):raise ValueError("Trailing data")
        for v in arrays.values():v.flush()
        del v,arrays
    manifest={"fold":fold,"archive_sha256":HASHES[fold-1],"prior_blob":PRIOR_BLOB,"patches":n,"valid":valid,"rgb_hashes":hashes,"rare_presence":presence,"class_counts":counts.tolist(),"files":{k:digest(tmp/(k+".npy")) for k in specs}}
    (tmp/"manifest.json").write_text(json.dumps(manifest)+"\n")
    tmp.rename(dest);print("complete",fold,len(valid),flush=True)

class Block(nn.Module):
    def __init__(self,a,b):
        super().__init__()
        self.body=nn.Sequential(nn.Conv2d(a,b,3,padding=1),nn.GroupNorm(4,b),nn.ReLU(),nn.Conv2d(b,b,3,padding=1),nn.GroupNorm(4,b))
        self.skip=nn.Conv2d(a,b,1) if a!=b else nn.Identity()
    def forward(self,x):return F.relu(self.body(x)+self.skip(x))

class MultiHead(nn.Module):
    def __init__(self):
        super().__init__()
        self.a=Block(3,16);self.b=Block(16,32);self.c=Block(32,64);self.d=Block(64,96)
        self.u3=Block(160,64);self.u2=Block(96,32);self.u1=Block(48,16)
        self.binary=nn.Conv2d(16,2,1);self.types=nn.Conv2d(16,6,1)
    def forward(self,x):
        a=self.a(x);b=self.b(F.max_pool2d(a,2));c=self.c(F.max_pool2d(b,2));d=self.d(F.max_pool2d(c,2))
        for u,skip in ((self.u3,c),(self.u2,b),(self.u1,a)):
            d=u(torch.cat((F.interpolate(d,scale_factor=2,mode="nearest"),skip),1))
        return self.binary(d),self.types(d)

def loss_fn(binary,types,y,seed,weights):
    v=(y!=255)[:,None]
    t=torch.stack(((y>0)&(y!=255),seed.bool()),1).float()
    b=F.binary_cross_entropy_with_logits(binary,t,pos_weight=binary.new_tensor([3.,6.]).view(1,2,1,1),reduction="none")
    p=binary.sigmoid()*v
    dice=1-((2*(p*t).sum((0,2,3))+1)/(p.sum((0,2,3))+(t*v).sum((0,2,3))+1)).mean()
    return (b*v).sum()/(2*v.sum().clamp_min(1))+dice+F.cross_entropy(types,y,weight=weights,ignore_index=255)

def load_cache(cache,fold):
    root=cache/f"fold{fold}";m=json.loads((root/"manifest.json").read_text())
    if m["fold"]!=fold or m["archive_sha256"]!=HASHES[fold-1] or m["prior_blob"]!=PRIOR_BLOB:raise ValueError("Cache provenance")
    d={}
    for k in ("images","instances","types","seed"):
        f=root/(k+".npy")
        if digest(f)!=m["files"][k]:raise ValueError("Cache file fingerprint")
        d[k]=np.load(f,mmap_mode="r",allow_pickle=False)
    return m,d

def batch(d,ids,device):
    x=torch.from_numpy(np.array(d["images"][ids]).transpose(0,3,1,2).copy()).to(device=device,dtype=torch.float32)/255
    y=torch.from_numpy(np.array(d["types"][ids],dtype=np.int64)).to(device)
    s=torch.from_numpy(np.array(d["seed"][ids])).to(device)
    return x,y,s

def evaluate(model,d,ids,device,prior,bs,thresholds):
    model.eval();count=np.zeros(4);cat=np.zeros((5,4))
    with torch.no_grad():
        for start in range(0,len(ids),bs):
            idx=ids[start:start+bs];x,_,_=batch(d,idx,device)
            z,t=model(x);p=z.sigmoid().cpu().numpy();t=t.softmax(1).cpu().numpy()
            for j,k in enumerate(idx):
                lab=prior.decode(p[j],*thresholds)
                truth=d["instances"][k];typ=d["types"][k];amb=typ==255
                pairs,ti,pi=prior.match(truth,lab,amb)
                count+=[len(pairs),len(pi)-len(pairs),len(ti)-len(pairs),sum(q for _,_,q in pairs)]
                tc={int(a):int(typ[truth==a][0])-1 for a in ti}
                pc={int(b):int(t[j,1:,lab==b].mean(axis=0).argmax()) for b in pi}
                for a in ti:cat[tc[a],2]+=1
                for b in pi:cat[pc[b],1]+=1
                for a,b,q in pairs:
                    if tc[a]==pc[b]:cat[tc[a]]+=[1,-1,-1,q]
    return {**prior.detect_metrics(count),"categories":{k:prior.detect_metrics(c) for k,c in zip(CLASSES,cat)}}

def save(obj,path):
    tmp=path.with_suffix(".tmp");torch.save(obj,tmp);tmp.replace(path)

def train(cache,out,prior,device,epochs,bs):
    torch.manual_seed(23);torch.set_num_threads(3)
    if device.type=="cpu":torch.use_deterministic_algorithms(True)
    data=[load_cache(cache,i) for i in (1,2,3)]
    hashes=[h for m,_ in data for h in m["rgb_hashes"]]
    if len(hashes)!=len(set(hashes)):raise ValueError("Duplicate RGB hashes; investigate before training")
    ids=[np.array(m["valid"],dtype=int) for m,_ in data]
    if any(not len(v) for v in ids):raise ValueError("Empty split")
    m,d=data[0];presence=np.array(m["rare_presence"],bool)
    pools=[ids[0][presence[:,i]] for i in range(2)]
    if any(not len(v) for v in pools):raise ValueError("Missing rare training category")
    freq=np.array(m["class_counts"],float)
    if np.any(freq==0):raise ValueError("Missing training class")
    weights=torch.tensor(np.sqrt(freq.max()/freq).clip(1,15),dtype=torch.float32,device=device)
    model=MultiHead().to(device);opt=torch.optim.AdamW(model.parameters(),lr=.001)
    out.mkdir(parents=True,exist_ok=True)
    config={"epochs":epochs,"batch_size":bs,"device":str(device),"torch":str(torch.__version__),"manifests":[digest(cache/f"fold{i}"/"manifest.json") for i in (1,2,3)]}
    state=out/"resume.pt";history=[];best=-1.;chosen=None;best_model=None
    if state.exists():
        r=torch.load(state,map_location=device,weights_only=True)
        if r["config"]!=config:raise ValueError("Resume configuration mismatch")
        model.load_state_dict(r["model"]);opt.load_state_dict(r["optimizer"]);history=r["history"];best=r["best"];chosen=r["chosen"];best_model=r["best_model"]
    for ep in range(len(history)+1,epochs+1):
        rng=np.random.default_rng(2300+ep);model.train();losses=[]
        for uniform in np.array_split(rng.permutation(ids[0]),math.ceil(len(ids[0])/bs)):
            # Most samples are uniform; at most one item per batch is rare-enriched.
            if len(uniform)>1 and rng.random()<.75:uniform[-1]=rng.choice(pools[int(rng.integers(2))])
            x,y,s=batch(d,uniform,device)
            if rng.random()<.5:x=x.flip(-1);y=y.flip(-1);s=s.flip(-1)
            opt.zero_grad();loss=loss_fn(*model(x),y,s,weights)
            if not torch.isfinite(loss):raise RuntimeError("Nonfinite loss")
            loss.backward();opt.step();losses.append(float(loss.detach().cpu()))
        val=evaluate(model,data[1][1],ids[1],device,prior,bs,(.5,.5))
        # Select on validation end-to-end category macro F1, not on test or binary alone.
        score=float(np.mean([v["f1"] or 0 for v in val["categories"].values()]))
        history.append({"epoch":ep,"loss":float(np.mean(losses)),"validation":val,"selection_score":score})
        if score>best:
            best=score;chosen=ep;best_model={k:v.detach().cpu().clone() for k,v in model.state_dict().items()}
        save({"config":config,"model":model.state_dict(),"optimizer":opt.state_dict(),"history":history,"best":best,"chosen":chosen,"best_model":best_model},state)
        print(json.dumps(history[-1]),flush=True)
    save(best_model,out/"best.pt")
    model.load_state_dict(best_model)
    test=evaluate(model,data[2][1],ids[2],device,prior,bs,(.5,.5))
    r={"status":"exploratory_full_fold_native_multihead","config":config,"eligible":[len(x) for x in ids],"history":history,"selected_epoch":chosen,"test":test,"limitations":"Same previously explored original folds; no slide IDs or external validation. Research only."}
    (out/"results.json").write_text(json.dumps(r,indent=2)+"\n")

def smoke(device):
    model=MultiHead().to(device);opt=torch.optim.AdamW(model.parameters(),lr=.001)
    x=torch.rand(1,3,256,256,device=device);y=torch.zeros((1,256,256),dtype=torch.long,device=device);y[:,32:64,32:64]=4;y[:,0,0]=255
    seed=(y==4).to(torch.uint8);loss=loss_fn(*model(x),y,seed,torch.ones(6,device=device))
    loss.backward();opt.step()
    if not torch.isfinite(loss):raise RuntimeError("Nonfinite loss")
    print(json.dumps({"device":str(device),"loss":float(loss.detach().cpu()),"parameters":sum(p.numel() for p in model.parameters()),"status":"synthetic_forward_backward_only"}))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("action",choices=["prepare","train","smoke"])
    p.add_argument("--archives",type=Path);p.add_argument("--cache",type=Path);p.add_argument("--out",type=Path)
    p.add_argument("--prior",type=Path,default=Path(__file__).resolve().parents[1]/"v0.22"/"native_pipeline.py")
    p.add_argument("--fold",type=int,choices=[1,2,3]);p.add_argument("--device",choices=["auto","cpu","cuda","mps"],default="auto")
    p.add_argument("--epochs",type=int,default=10);p.add_argument("--batch-size",type=int,default=2)
    a=p.parse_args()
    if a.epochs<1 or a.batch_size<1:p.error("positive epochs and batch size required")
    if a.action=="smoke":smoke(device_for(a.device))
    elif a.action=="prepare":
        if not (a.archives and a.cache and a.fold):p.error("prepare requires archives, cache, fold")
        prepare(a.archives,a.cache,a.fold,previous(a.prior))
    else:
        if not (a.cache and a.out):p.error("train requires cache, out")
        train(a.cache,a.out,previous(a.prior),device_for(a.device),a.epochs,a.batch_size)

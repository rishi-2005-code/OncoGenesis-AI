"""Full-resolution five-category classification of supplied annotated nuclei.
Not a detector or clinical classifier. Masks used as reference boundaries only.
"""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
from numpy.lib import format as fmt
from scipy.ndimage import find_objects
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import confusion_matrix
from threadpoolctl import threadpool_limits

CLASSES=["neoplastic","inflammatory","connective","dead","epithelial"]
HASHES=["a450ebdd0fb24a885aab2dd2dd55ba14dc563a651552279f855c389ee4a394f1","2a2fae6c21f36fe56170e50c9682f777b5e8625cd2e97bb07af0dcb9c2c1c200","f9b98cff155707fba88a7be4999d55509b87486b0e58957ce7bad7ce48f97de7"]
COMPACT=["c2f1093119735e3a778fdcd24d4c0136042f32d09905438e0e79285b61513167","8a56db25211f5a872f5de460e7481a7bfe34c1eec06528b0a1f796406272540f","815eecaa54fb679cfa9efd2ebdb3f137754da18266b11c4f3a0ef1cb9d437385"]

def digest(p):
    with Path(p).open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def header(f):
    v=fmt.read_magic(f)
    if v==(1,0):return fmt.read_array_header_1_0(f)
    if v==(2,0):return fmt.read_array_header_2_0(f)
    raise ValueError("Unsupported NPY header")

def region_features(image, region, box):
    """Class-agnostic geometric, stain/color and surrounding-context descriptors."""
    y0,y1,x0,x1=box
    crop=image[y0:y1,x0:x1]
    yy,xx=np.nonzero(region)
    n=len(yy)
    if not n:raise ValueError("Empty nucleus")
    pix=crop[region].astype(np.float32)/255
    h,w=region.shape
    a=float(n);vy=float(yy.var());vx=float(xx.var())
    cov=float(np.mean((yy-yy.mean())*(xx-xx.mean())))
    eig=np.linalg.eigvalsh([[vy,cov],[cov,vx]])
    od=-np.log((pix*255+1)/256)
    lum=pix.mean(1)
    f=[np.log1p(a),np.log1p(h),np.log1p(w),a/(h*w),min(h,w)/max(h,w),
       np.log1p(vy+vx),float(eig[0]/max(eig[1],1e-6)),
       float(y0==0 or x0==0 or y1==image.shape[0] or x1==image.shape[1])]
    f.extend(pix.mean(0));f.extend(pix.std(0));f.extend(od.mean(0));f.extend(od.std(0))
    f.extend(np.quantile(lum,[.1,.5,.9]))
    # Perimeter counts pixel edges, including crop border.
    pad=np.pad(region.astype(np.int8),1)
    per=float(np.abs(np.diff(pad,axis=0)).sum()+np.abs(np.diff(pad,axis=1)).sum())
    f.extend([per/np.sqrt(a),4*np.pi*a/max(per*per,1)])
    for margin in (6,18):
        ylo=max(0,y0-margin);yhi=min(image.shape[0],y1+margin)
        xlo=max(0,x0-margin);xhi=min(image.shape[1],x1+margin)
        surround=image[ylo:yhi,xlo:xhi].astype(np.float32).reshape(-1,3)/255
        # The expanded rectangle includes the nucleus; no other labels used.
        f.extend(surround.mean(0));f.extend(surround.std(0));f.extend(pix.mean(0)-surround.mean(0))
    return np.asarray(f,np.float32)

def patch_features(image,mask):
    if image.shape!=(256,256,3) or mask.shape!=(256,256,6):raise ValueError("Shape")
    fg=mask[:,:,:5]>0
    overlap=fg.sum(-1)>1
    if not np.array_equal(mask[:,:,5],~fg.any(-1)):
        raise ValueError("Background inconsistent")
    features=[];labels=[];removed=0
    for cls in range(5):
        m=mask[:,:,cls].astype(np.int32)
        ids=np.unique(m[m>0])
        if not len(ids):continue
        # Relabel sparse source IDs to consecutive IDs for bounded find_objects.
        pos=m>0
        rel=np.zeros(m.shape,np.int32);rel[pos]=np.searchsorted(ids,m[pos])+1
        for k,s in enumerate(find_objects(rel),1):
            if s is None:continue
            region=(rel[s]==k)&~overlap[s]
            if not region.any():removed+=1;continue
            y,x=s
            features.append(region_features(image,region,(y.start,y.stop,x.start,x.stop)))
            labels.append(cls)
    return features,labels,removed

def extract(archives,compact,out,fold):
    archive=archives/f"Fold {fold}.zip";cp=compact/f"compact{fold}.npz"
    if digest(archive)!=HASHES[fold-1] or digest(cp)!=COMPACT[fold-1]:raise ValueError("Input hash mismatch")
    with np.load(cp,allow_pickle=False) as c:
        valid=c["valid"];hashes=c["hashes"]
    pre=f"Fold {fold}/";features=[];target=[];patches=[];removed=0
    with zipfile.ZipFile(archive) as z:
        types=np.load(io.BytesIO(z.read(pre+f"images/fold{fold}/types.npy")),allow_pickle=False)
        with z.open(pre+f"images/fold{fold}/images.npy") as a,z.open(pre+f"masks/fold{fold}/masks.npy") as b:
            sa,fa,da=header(a);sb,fb,db=header(b)
            if sa!=(len(valid),256,256,3) or sb!=(len(valid),256,256,6) or fa or fb or da!=np.dtype("<f8") or db!=np.dtype("<f8"):raise ValueError("Schema")
            for i in range(len(valid)):
                im=np.frombuffer(a.read(256*256*3*8),da).reshape(256,256,3)
                ma=np.frombuffer(b.read(256*256*6*8),db).reshape(256,256,6)
                if valid[i]:
                    im=im.astype(np.uint8)
                    if hashlib.sha256(im.tobytes()).hexdigest()!=hashes[i]:raise ValueError("Patch hash mismatch")
                    f,y,r=patch_features(im,ma)
                    features.extend(f);target.extend(y);patches.extend([i]*len(y));removed+=r
                if (i+1)%400==0:print("fold",fold,i+1,"objects",len(target),flush=True)
            if a.read(1) or b.read(1):raise ValueError("Trailing data")
    p=out/f"features{fold}.npz";tmp=out/f"features{fold}.tmp.npz"
    np.savez(tmp,x=np.asarray(features,np.float32),y=np.asarray(target,np.int64),patch=np.asarray(patches,np.int64),types=types,removed=removed)
    tmp.replace(p)
    print("completed fold",fold,len(target),flush=True)

def metrics(y,p):
    c=confusion_matrix(y,p,labels=np.arange(5))
    d=np.diag(c);n=c.sum(1);q=c.sum(0)
    prec=np.divide(d,q,out=np.zeros(5,float),where=q>0)
    rec=np.divide(d,n,out=np.zeros(5,float),where=n>0)
    f=np.divide(2*d,n+q,out=np.zeros(5,float),where=n+q>0)
    return {"confusion":c.tolist(),"support":n.tolist(),"predicted":q.tolist(),"precision":prec.tolist(),"recall":rec.tolist(),"f1":f.tolist(),"macro_f1":float(f.mean()),"minimum_f1":float(f.min()),"accuracy":float(d.sum()/c.sum())}

def fit(out):
    ds=[]
    for i in (1,2,3):
        with np.load(out/f"features{i}.npz",allow_pickle=False) as d:ds.append(dict(d))
    x,y=ds[0]["x"],ds[0]["y"]
    freq=np.bincount(y,minlength=5)
    if len(freq)!=5 or np.any(freq==0) or any(not np.isfinite(d["x"]).all() for d in ds):raise ValueError("Invalid features")
    # Model selection: maximize minimum class F1, then macro F1 on Fold 2.
    choices=[];models=[]
    with threadpool_limits(limits=4):
        for power in (0.,.5,1.):
            w=(freq.max()/freq[y])**power
            model=HistGradientBoostingClassifier(max_iter=100,max_leaf_nodes=31,learning_rate=.12,l2_regularization=1.,early_stopping=False,random_state=42)
            model.fit(x,y,sample_weight=w)
            val=metrics(ds[1]["y"],model.predict(ds[1]["x"]))
            choices.append({"weight_power":power,"validation":val});models.append(model)
            print("candidate",power,val["f1"],flush=True)
        k=max(range(len(choices)),key=lambda i:(choices[i]["validation"]["minimum_f1"],choices[i]["validation"]["macro_f1"]))
        model=models[k]
        prediction=model.predict(ds[2]["x"])
    test=metrics(ds[2]["y"],prediction)
    baseline=metrics(ds[2]["y"],np.full(len(prediction),int(freq.argmax())))
    # Patch-cluster descriptive bootstrap of fixed held-out predictions, not slide-level inference.
    by=np.zeros((len(ds[2]["types"]),5,5),np.int64)
    np.add.at(by,(ds[2]["patch"],ds[2]["y"],prediction),1)
    active=by.sum((1,2))>0
    by=by[active]
    rng=np.random.default_rng(42)
    stats=[]
    for _ in range(500):
        c=by[rng.integers(len(by),size=len(by))].sum(0)
        den=c.sum(0)+c.sum(1)
        stats.append(np.divide(2*np.diag(c),den,out=np.zeros(5,float),where=den>0))
    return {"status":"reference_boundary_five_category_classifier","classes":CLASSES,"archive_sha256":HASHES,"compact_sha256":COMPACT,"feature_files_sha256":[digest(out/f"features{i}.npz") for i in (1,2,3)],"folds":[{"fold":i+1,"instances":len(d["y"]),"patches_with_instances":len(np.unique(d["patch"])),"support":np.bincount(d["y"],minlength=5).tolist(),"fully_overlapped_removed":int(d["removed"])} for i,d in enumerate(ds)],"validation_candidates":choices,"selected_weight_power":choices[k]["weight_power"],"test":test,"majority_reference":baseline,"patch_bootstrap_central_quantiles":np.quantile(stats,[.025,.975],axis=0).tolist(),"limitations":"Reference annotation boundaries supplied at inference; not end-to-end segmentation or detection. Same historically explored original folds, no slide IDs or external validation. Fixed-prediction patch bootstrap descriptive only. No clinical use or redistribution of raw data or model."}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--archives",type=Path);p.add_argument("--compact",type=Path);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--fold",type=int,choices=[1,2,3]);p.add_argument("--fit",action="store_true")
    a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
    if a.fit:
        r=fit(a.out);(a.out/"results.json").write_text(json.dumps(r,indent=2)+"\n");print(json.dumps(r["test"]),flush=True)
    else:extract(a.archives,a.compact,a.out,a.fold)

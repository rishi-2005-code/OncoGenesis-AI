"""Exploratory binary instance score on a fixed held-out prefix at 64px."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
from scipy.ndimage import label
from full_qc import HASHES, read_header

def instance_maps(mask,pred):
    m=mask[2::4,2::4,:5]
    overlap=(m>0).sum(-1)>1
    truth=np.zeros(pred.shape,np.int32)
    next_id=1
    for k in range(5):
        for ident in np.unique(m[:,:,k]):
            if ident==0:continue
            hit=(m[:,:,k]==ident)&~overlap
            if hit.any():
                truth[hit]=next_id
                next_id+=1
    predicted,n=label((pred>0)&(pred<255)&~overlap)
    return truth,predicted

def score(t,p):
    if t.shape!=p.shape:raise ValueError("Different shapes")
    nt=int(t.max());npred=int(p.max())
    a=np.bincount(t.ravel(),minlength=nt+1)
    b=np.bincount(p.ravel(),minlength=npred+1)
    joint=np.bincount(t.ravel()*(npred+1)+p.ravel(),minlength=(nt+1)*(npred+1)).reshape(nt+1,npred+1)[1:,1:]
    union=a[1:,None]+b[None,1:]-joint
    iou=np.divide(joint,union,out=np.zeros(joint.shape,float),where=union>0)
    hit=iou>.5
    tp=int(hit.sum())
    return np.array([tp,npred-tp,nt-tp,float(iou[hit].sum())])

def run(archive,compact):
    with archive.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!=HASHES[2]:raise ValueError("Fingerprint mismatch")
    pred=np.load(compact/"pred3.npy",allow_pickle=False)
    with np.load(compact/"compact3.npz",allow_pickle=False) as data:
        valid=data["valid"];types=data["types"]
    total=np.zeros(4);n=0
    with zipfile.ZipFile(archive) as z,z.open("Fold 3/masks/fold3/masks.npy") as f:
        shape,fortran,dtype=read_header(f)
        if shape!=(len(pred),256,256,6) or fortran or dtype!=np.dtype("<f8"):raise ValueError("Schema mismatch")
        for i in range(128):
            m=np.frombuffer(f.read(256*256*6*8),dtype).reshape(256,256,6)
            if not valid[i] or np.all(pred[i]==255):continue
            if types[i]!="Breast":raise ValueError("Unexpected tissue")
            total+=score(*instance_maps(m,pred[i]));n+=1
    tp,fp,fn,s=total
    return {"patches":n,"prefix_size":128,"tp":int(tp),"fp":int(fp),"fn":int(fn),"sum_matched_iou":float(s),
            "pooled_binary_pq":float(s/(tp+.5*fp+.5*fn)),
            "detection_f1":float(2*tp/(2*tp+fp+fn)),
            "limitations":"64px point-sampled ground-truth instances, binary connected components, IoU>0.5, ambiguous pixels ignored, pooled over eligible first 128 breast patches in fold 3. Not official PanNuke metric or full-resolution instance model."}
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archive",type=Path,required=True);p.add_argument("--compact",type=Path,required=True);a=p.parse_args()
    (a.compact/"instances.json").write_text(json.dumps(run(a.archive,a.compact),indent=2)+"\n")

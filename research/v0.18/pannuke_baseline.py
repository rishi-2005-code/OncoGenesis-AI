"""PanNuke archive inventory and exploratory binary nuclear-foreground benchmark."""
import argparse, hashlib, io, json, zipfile
from collections import Counter
from pathlib import Path
import numpy as np
from numpy.lib import format as fmt

HASHES = {
    1: "a450ebdd0fb24a885aab2dd2dd55ba14dc563a651552279f855c389ee4a394f1",
    2: "2a2fae6c21f36fe56170e50c9682f777b5e8625cd2e97bb07af0dcb9c2c1c200",
    3: "f9b98cff155707fba88a7be4999d55509b87486b0e58957ce7bad7ce48f97de7",
}
SAMPLE = 128

def header(f):
    v = fmt.read_magic(f)
    if v == (1, 0):
        return fmt.read_array_header_1_0(f)
    if v == (2, 0):
        return fmt.read_array_header_2_0(f)
    raise ValueError("Unsupported NPY format")

def validate_patch(image, mask):
    if image.shape != (256,256,3) or mask.shape != (256,256,6):
        raise ValueError("Unexpected patch shape")
    if not np.isfinite(image).all() or np.any(image<0) or np.any(image>255) or np.any(image!=np.floor(image)):
        raise ValueError("Invalid RGB values")
    if not np.isfinite(mask).all() or np.any(mask<0) or np.any(mask!=np.floor(mask)):
        raise ValueError("Invalid mask values")
    fg = mask[:,:,:5]>0
    if not np.array_equal(mask[:,:,5],(~fg.any(axis=-1)).astype(int)):
        raise ValueError("Inconsistent background")
    return fg.any(axis=-1)

def histograms(image, mask):
    fg = validate_patch(image,mask)
    gray = np.rint(image.mean(axis=-1)).astype(np.uint8)
    pos = np.bincount(gray[fg],minlength=256)
    neg = np.bincount(gray[~fg],minlength=256)
    return np.stack([pos,neg])

def metrics(hist, threshold):
    tp = int(hist[0,:threshold+1].sum())
    fp = int(hist[1,:threshold+1].sum())
    fn = int(hist[0,threshold+1:].sum())
    dice = 2*tp/(2*tp+fp+fn) if 2*tp+fp+fn else 1.
    iou = tp/(tp+fp+fn) if tp+fp+fn else 1.
    return dice,iou

def choose_threshold(hist):
    return max(range(256),key=lambda t:metrics(hist,t)[0])

def inspect(path, fold):
    with Path(path).open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!=HASHES[fold]:
            raise ValueError("Archive fingerprint mismatch")
    prefix = f"Fold {fold}/"
    with zipfile.ZipFile(path) as z:
        names = [prefix+f"images/fold{fold}/images.npy",prefix+f"masks/fold{fold}/masks.npy",prefix+f"images/fold{fold}/types.npy"]
        types = np.load(io.BytesIO(z.read(names[2])),allow_pickle=False)
        if types.ndim!=1 or types.dtype.kind!="U" or len(types)<SAMPLE or not np.all(types[:SAMPLE]=="Breast"):
            raise ValueError("Unexpected tissue labels")
        hists=[]; hashes=[]; overlap_pixels=overlap_patches=0
        with z.open(names[0]) as a,z.open(names[1]) as b:
            sa,fa,da=header(a); sb,fb,db=header(b)
            if sa!=(len(types),256,256,3) or sb!=(len(types),256,256,6) or fa or fb or da!=np.dtype("<f8") or db!=np.dtype("<f8"):
                raise ValueError("Unexpected array schema")
            for stream,name,shape,dtype in [(a,names[0],sa,da),(b,names[1],sb,db)]:
                if z.getinfo(name).file_size-stream.tell()!=int(np.prod(shape))*dtype.itemsize:
                    raise ValueError("Incorrect declared array length")
            for _ in range(SAMPLE):
                x=a.read(256*256*3*8); y=b.read(256*256*6*8)
                image=np.frombuffer(x,dtype=da).reshape(256,256,3)
                mask=np.frombuffer(y,dtype=db).reshape(256,256,6)
                hists.append(histograms(image,mask))
                overlap=int(((mask[:,:,:5]>0).sum(axis=-1)>1).sum())
                overlap_pixels+=overlap; overlap_patches+=int(overlap>0)
                hashes.append(hashlib.sha256(image.astype(np.uint8).tobytes()).hexdigest())
        return {"fold":fold,"patches":len(types),"tissues":dict(sorted(Counter(types.tolist()).items())),"sampled":SAMPLE,"overlap_pixels":overlap_pixels,"overlap_patches":overlap_patches},np.stack(hists),hashes

def run(root):
    data=[inspect(Path(root)/f"Fold {i}.zip",i) for i in (1,2,3)]
    seen=set()
    for _,_,keys in data:
        if len(set(keys))!=len(keys) or seen.intersection(keys):
            raise ValueError("Duplicate sampled image; review split")
        seen.update(keys)
    threshold=choose_threshold(data[0][1].sum(axis=0))
    folds=[]
    for (meta,hists,_),role in zip(data,("fit","validation","test")):
        pooled=hists.sum(axis=0)
        d,i=metrics(pooled,threshold)
        bd,bi=metrics(pooled,255)
        per=np.array([metrics(h,threshold) for h in hists])
        folds.append({**meta,"role":role,"foreground_pixels":int(pooled[0].sum()),"pixels":int(pooled.sum()),"pooled_dice":d,"pooled_iou":i,"mean_patch_dice":float(per[:,0].mean()),"all_foreground_dice":bd,"all_foreground_iou":bi})
    return {"status":"exploratory_binary_foreground_baseline","archive_sha256":HASHES,"total_patch_headers":sum(f["patches"] for f in folds),"sampled_patches":sum(f["sampled"] for f in folds),"threshold":threshold,"folds":folds,"limitations":"First 128 breast patches per fold, not a random or representative sample. Exact sampled-image duplication check only; no patient-level separation established. Binary semantic foreground, not instance segmentation, neoplastic classification or clinical diagnosis. Overlapping class pixels counted and included in foreground union; no multiclass interpretation. Full array contents not audited."}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    a.out.write_text(json.dumps(run(a.root),indent=2)+"\n")

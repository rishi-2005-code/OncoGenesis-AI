"""PanNuke fold QC and compact segmentation data preparation, research only."""
import argparse, hashlib, io, json, zipfile
from collections import Counter
from pathlib import Path
import numpy as np
from numpy.lib import format as fmt

HASHES=["a450ebdd0fb24a885aab2dd2dd55ba14dc563a651552279f855c389ee4a394f1","2a2fae6c21f36fe56170e50c9682f777b5e8625cd2e97bb07af0dcb9c2c1c200","f9b98cff155707fba88a7be4999d55509b87486b0e58957ce7bad7ce48f97de7"]
def labels(mask):
    fg=mask[:,:,:5]>0
    overlap=fg.sum(axis=-1)>1
    y=np.where(fg.any(axis=-1),fg.argmax(axis=-1)+1,0).astype(np.uint8)
    y[overlap]=255
    return y,overlap
def read_header(f):
    v=fmt.read_magic(f)
    if v==(1,0):return fmt.read_array_header_1_0(f)
    if v==(2,0):return fmt.read_array_header_2_0(f)
    raise ValueError("Unsupported NPY version")
def scan(path,fold,out):
    with path.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!=HASHES[fold-1]:raise ValueError("Hash mismatch")
    pre=f"Fold {fold}/"
    with zipfile.ZipFile(path) as z:
        img=pre+f"images/fold{fold}/images.npy"
        mask=pre+f"masks/fold{fold}/masks.npy"
        types=np.load(io.BytesIO(z.read(pre+f"images/fold{fold}/types.npy")),allow_pickle=False)
        n=len(types); x=np.empty((n,64,64,3),np.uint8); y=np.empty((n,64,64),np.uint8)
        hashes=[]; bad=[]; overlaps=0; overlap_patches=0; background_mismatch=0
        counts=np.zeros(6,np.int64); instances=np.zeros(5,np.int64)
        with z.open(img) as a,z.open(mask) as b:
            sa,fa,da=read_header(a); sb,fb,db=read_header(b)
            if sa!=(n,256,256,3) or sb!=(n,256,256,6) or fa or fb or da!=np.dtype("<f8") or db!=np.dtype("<f8"):raise ValueError("Schema mismatch")
            for i in range(n):
                im=np.frombuffer(a.read(256*256*3*8),da).reshape(256,256,3)
                ma=np.frombuffer(b.read(256*256*6*8),db).reshape(256,256,6)
                if not np.isfinite(im).all() or im.min()<0 or im.max()>255 or np.any(im!=np.floor(im)) or not np.isfinite(ma).all() or ma.min()<0 or np.any(ma!=np.floor(ma)):
                    raise ValueError(f"Invalid numeric data fold {fold} patch {i}")
                im=im.astype(np.uint8); yy,ov=labels(ma)
                bg=not np.array_equal(ma[:,:,5],(yy==0))
                if bg:background_mismatch+=1;bad.append(i)
                overlaps+=int(ov.sum());overlap_patches+=int(ov.any())
                counts+=np.bincount(yy[yy!=255],minlength=6)
                for k in range(5):instances[k]+=len(np.unique(ma[:,:,k][ma[:,:,k]>0]))
                hashes.append(hashlib.sha256(im.tobytes()).hexdigest())
                x[i]=np.rint(im.reshape(64,4,64,4,3).mean(axis=(1,3))).astype(np.uint8)
                y[i]=yy[2::4,2::4]
                if (i+1)%400==0:print(f"fold {fold}: {i+1}/{n}",flush=True)
            if a.read(1) or b.read(1):raise ValueError("Trailing array data")
        np.savez(out/f"compact{fold}.npz",images=x,labels=y,types=types,valid=~np.isin(np.arange(n),bad),hashes=np.array(hashes))
        result={"fold":fold,"patches":n,"tissues":dict(sorted(Counter(types.tolist()).items())),"overlap_pixels":overlaps,"overlap_patches":overlap_patches,"background_mismatch_patches":background_mismatch,"class_pixel_counts_excluding_overlap":counts.tolist(),"channel_instance_id_counts":instances.tolist(),"exact_duplicate_images_within_fold":n-len(set(hashes)),"archive_members":[v for v in z.namelist() if not v.startswith("__MACOSX/")]}
        (out/f"qc{fold}.json").write_text(json.dumps(result,indent=2)+"\n")
        return result
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True);p.add_argument("--fold",type=int,choices=[1,2,3],required=True)
    a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True);print(json.dumps(scan(a.root/f"Fold {a.fold}.zip",a.fold,a.out)),flush=True)

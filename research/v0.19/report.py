"""Aggregate QC, measured training results and same-resolution reference."""
import argparse, json, sys
from pathlib import Path
import numpy as np
import scipy
import torch
from full_qc import HASHES

def threshold_result(root):
    hist=[]
    train=json.loads((root/"training.json").read_text())
    if train["duplicate_hash_groups"]!=0:
        raise ValueError("Reference requires same eligible cohort; resolve duplicates")
    for f in (1,2,3):
        with np.load(root/f"compact{f}.npz",allow_pickle=False) as d:
            x=d["images"][d["valid"]];y=d["labels"][d["valid"]]
            g=np.rint(x.mean(-1)).astype(np.uint8)
            hist.append(np.stack([np.bincount(g[(y>0)&(y<255)],minlength=256),np.bincount(g[y==0],minlength=256)]))
    def dice(h,t):
        tp=h[0,:t+1].sum();fp=h[1,:t+1].sum();fn=h[0,t+1:].sum()
        return float(2*tp/(2*tp+fp+fn))
    t=max(range(256),key=lambda t:dice(hist[0],t))
    return {"threshold":t,"fold_dice":[dice(h,t) for h in hist]}

def aggregate(root):
    qcs=[json.loads((root/f"qc{i}.json").read_text()) for i in (1,2,3)]
    r=json.loads((root/"training.json").read_text())
    ins=json.loads((root/"instances.json").read_text())
    return {"status":"exploratory_full_fold_qc_and_64px_unet","archive_sha256":HASHES,
            "runtime":{"python":sys.version.split()[0],"torch":torch.__version__,"numpy":np.__version__,"scipy":scipy.__version__},
            "qc":qcs,"training":{k:v for k,v in r.items() if k!="folds"},
            "fold_metrics":[{k:v for k,v in f.items() if k!="by_tissue"} for f in r["folds"]],
            "test_tissue_foreground_dice":{k:v["foreground_dice"] for k,v in r["folds"][2]["by_tissue"].items()},
            "test_tissue_counts":{k:int(sum(v["truth_pixels"].values())) for k,v in r["folds"][2]["by_tissue"].items()},
            "instance_subset":ins,"same_resolution_threshold":threshold_result(root),
            "slide_separation":"Not established; no slide or patient identifiers in archive manifests. Original folds retained; exact image hashes unique.",
            "published_reference":{"source":"https://arxiv.org/abs/2003.10778","hover_net_mpq":0.4629,"hover_net_bpq":0.6596,"comparison":"Different resolution, subset, metric aggregation and protocol; no like-for-like ranking."}}
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",type=Path,required=True);a=p.parse_args()
    (a.root/"results.json").write_text(json.dumps(aggregate(a.root),indent=2)+"\n")

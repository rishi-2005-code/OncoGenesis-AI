"""Conditional robustness audit of frozen research predictions, not clinical validation."""
import argparse, hashlib, importlib.util, json
from pathlib import Path
import numpy as np
import pandas as pd

BASE_BLOB="357fc38299011f296da6801ebb1f8ad30591db28"
COLS=["pca5_ridge","median","LN_IC50"]
def load_base(path):
    b=Path(path).read_bytes()
    if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!=BASE_BLOB:
        raise ValueError("Historical evaluator changed")
    spec=importlib.util.spec_from_file_location("frozen_cross_assay",path)
    c=importlib.util.module_from_spec(spec);spec.loader.exec_module(c)
    return c

def weighted_spearman(values,weights):
    values=np.asarray(values,dtype=float);weights=np.asarray(weights,dtype=float)
    if values.ndim!=2 or values.shape[1]<2 or weights.ndim!=2 or weights.shape[1]!=len(values):
        raise ValueError("Invalid array shape")
    if not np.isfinite(values).all() or not np.isfinite(weights).all() or np.any(weights<0) or np.any(weights!=np.floor(weights)):
        raise ValueError("Require finite data and nonnegative integer weights")
    ranks=[]
    for v in values.T:
        less=(v[:,None]>v[None,:]).astype(float)
        ties=(v[:,None]==v[None,:]).astype(float)
        ranks.append(weights@less.T+(weights@ties.T+1)/2)
    ranks=np.stack(ranks,axis=-1)
    total=weights.sum(axis=1)
    mean=np.divide((ranks*weights[:,:,None]).sum(1),total[:,None],out=np.zeros((len(weights),values.shape[1])),where=total[:,None]>0)
    centered=ranks-mean[:,None,:]
    num=(weights[:,:,None]*centered[:,:,:1]*centered[:,:,1:]).sum(1)
    var=(weights[:,:,None]*centered**2).sum(1)
    den=np.sqrt(var[:,:1]*var[:,1:])
    result=np.divide(num,den,out=np.full(num.shape,np.nan),where=den>0)
    result[(weights>0).sum(1)<3]=np.nan
    return result

def robustness(j,n_draws=2000,seed=42):
    if j[["DRUG_ID","PatientID"]].isna().any().any() or j.duplicated(["DRUG_ID","PatientID"]).any():
        raise ValueError("Require unique compound/patient group observations")
    if not np.isfinite(j[["auc"]+COLS].to_numpy(float)).all():raise ValueError("Nonfinite endpoint")
    parts=[d for _,d in j.groupby("DRUG_ID") if len(d)>=5 and all(d[v].nunique()>=2 for v in ["auc"]+COLS)]
    groups=sorted(j.PatientID.unique());n=len(groups);ix={v:i for i,v in enumerate(groups)}
    if not parts or n<3 or n_draws<1:raise ValueError("Insufficient observations")
    draw=np.random.default_rng(seed).multinomial(n,np.repeat(1/n,n),size=n_draws)
    weights=np.vstack([np.ones((1,n)),np.ones((n,n))-np.eye(n),draw])
    scores=np.stack([weighted_spearman(d[["auc"]+COLS].to_numpy(),weights[:,[ix[k] for k in d.PatientID]]) for d in parts],axis=1)
    valid=np.isfinite(scores).all(axis=(1,2))
    if not valid[0]:raise ValueError("Original statistics undefined")
    deletion=scores[1:n+1][valid[1:n+1]]
    samples=scores[n+1:][valid[n+1:]]
    def statistics(x):
        if len(x)==0:return None
        med=np.median(x,axis=1)
        diff=np.median(x[:,:,0]-x[:,:,1],axis=1)
        return med,diff
    def bounds(x,percentiles):
        stats=statistics(x)
        if stats is None:return None
        med,diff=stats
        return {"median_correlation":{k:np.quantile(med[:,i],percentiles).tolist() for i,k in enumerate(COLS)},
                "median_paired_delta":np.quantile(diff,percentiles).tolist()}
    return {"status":"conditional_fixed_prediction_sensitivity",
            "matched_pairs":len(j),"scored_pairs":sum(map(len,parts)),"patient_groups":n,"scored_compounds":len(parts),
            "original_median_correlation":dict(zip(COLS,np.median(scores[0],axis=0).tolist())),
            "original_median_paired_delta":float(np.median(scores[0,:,0]-scores[0,:,1])),
            "deletion_checks":n,"valid_deletion_checks":len(deletion),"deletion_range":bounds(deletion,[0,1]),
            "bootstrap_draws":n_draws,"valid_draws":len(samples),"undefined_draws":n_draws-len(samples),"seed":seed,
            "conditional_central_95pct_quantiles":bounds(samples,[.025,.975]),
            "limitations":"Fixed predictions and fixed eligible compounds. Resample patient identifiers jointly across compounds. Resamples require at least three distinct observations and nonconstant ranks for every compound/endpoint. Incomplete draws excluded; quantiles conditional on acceptance, not confirmatory confidence intervals. Training overlap, model selection, compound sampling, assay differences and retraining uncertainty not addressed."}

def run(paths,base_path,frozen_path):
    c=load_base(base_path)
    required={k:v for k,v in c.FINGERPRINTS.items() if k!="CRISPRGeneEffect.csv"}
    for k,expected in required.items():
        with Path(paths[k]).open("rb") as f:
            if hashlib.file_digest(f,"sha256").hexdigest()!=expected:raise ValueError("Input fingerprint mismatch: "+k)
    g=c.read_gdsc(paths["GDSC2_fitted_dose_response_27Oct23.xlsx"])
    m=pd.read_csv(paths["Model.csv"],dtype=str)
    q,lookup,mm,internal=c.model_predictions(g,m,paths["OmicsExpressionProteinCodingGenesTPMLogp1.csv"],c.get_frozen(frozen_path))
    p=pd.read_csv(paths["secondary-screen-dose-response-curve-parameters.csv"],usecols=["broad_id","depmap_id","ccle_name","screen_id","auc","smiles","passed_str_profiling"])
    a=pd.read_csv(paths["screened_compounds_rel_8.5_inchi.csv"],dtype={"DRUG_ID":int})
    meta=pd.read_csv(paths["secondary-screen-cell-line-info.csv"])
    strict,_=c.strict_crosswalk(a,p)
    # Same identity and screen filters as the pinned v0.10 evaluator.
    pm=meta[(meta.passed_str_profiling==True)&(meta.primary_tissue=="breast")][["depmap_id","ccle_name"]].dropna().drop_duplicates()
    pm=pm[~pm.depmap_id.duplicated(False)]
    cross=mm.merge(pm,left_on="ModelID",right_on="depmap_id",validate="one_to_one")
    cross=cross[(c.norm(cross.CCLEName)==c.norm(cross.ccle_name))&cross.SangerModelID.isin(g.SANGER_MODEL_ID)]
    pp=p[(p.passed_str_profiling==True)&p.depmap_id.isin(cross.ModelID)].merge(cross[["ModelID","CCLEName"]],left_on="depmap_id",right_on="ModelID",validate="many_to_one")
    pp=pp[c.norm(pp.ccle_name)==c.norm(pp.CCLEName)].merge(strict[["DRUG_ID","broad_id"]],on="broad_id",validate="many_to_one")
    pp,_=c.prefer_redo(pp,["ModelID","DRUG_ID"])
    qq=q.merge(lookup.rename_axis("ModelID").reset_index()[["ModelID","SangerModelID","PatientID"]],left_on="SANGER_MODEL_ID",right_on="SangerModelID",validate="many_to_one")
    j=qq.merge(pp[["ModelID","DRUG_ID","auc"]],on=["ModelID","DRUG_ID"],validate="one_to_one")
    j=j[np.isfinite(j.auc)]
    r=robustness(j)
    old=c.evaluate(q,lookup,mm,g,p,meta,strict)
    if r["scored_pairs"]!=old["scored_pairs"] or r["matched_pairs"]!=old["matched_pairs"] or r["scored_compounds"]!=old["scored_compounds"] or not all(np.isclose(r["original_median_correlation"][k],old["median_spearman"][k],atol=1e-12,rtol=0) for k in COLS):
        raise ValueError("Historical score mismatch")
    return {**r,"input_fingerprints":required,"historical_source_blob":BASE_BLOB,"internal_predictions":len(q),"internal_pca_mae":internal["mae"]}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--data",required=True,type=Path);p.add_argument("--expression",type=Path);p.add_argument("--prism",type=Path)
    p.add_argument("--base",type=Path,default=Path("research/v0.10/cross_assay_validation.py"));p.add_argument("--frozen",type=Path,default=Path("research/v0.4/run_research.py"));p.add_argument("--out",required=True,type=Path)
    a=p.parse_args();c=load_base(a.base);paths={k:a.data/k for k in c.FINGERPRINTS if k!="CRISPRGeneEffect.csv"}
    for k,v in [("OmicsExpressionProteinCodingGenesTPMLogp1.csv",a.expression),("secondary-screen-dose-response-curve-parameters.csv",a.prism)]:
        if v is not None:paths[k]=v
    a.out.write_text(json.dumps(run(paths,a.base,a.frozen),indent=2)+"\n")

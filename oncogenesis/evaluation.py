"""Retrospective research evaluation. No clinical recommendations."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

def validate_table(frame, required, keys, numeric):
    if not set(required).issubset(frame.columns) or frame.empty:
        raise ValueError("Missing required columns or empty dataset")
    f=frame.copy()
    if f[list(keys)].isna().any().any() or f.duplicated(list(keys)).any():
        raise ValueError("Missing or duplicate experimental identifiers")
    for c in numeric:
        f[c]=pd.to_numeric(f[c],errors="raise")
        if not np.isfinite(f[c]).all(): raise ValueError("Non-finite measurement: "+c)
    return f

def external_rank_metrics(predictions, observed):
    """Score frozen predictions, exact audited compound/model IDs only.
    Inputs must already use aligned endpoint directions. No scale pooling."""
    keys=["model_id","compound_id"]
    p=validate_table(predictions,keys+["prediction"],keys,["prediction"])
    o=validate_table(observed,keys+["observed"],keys,["observed"])
    j=p.merge(o,on=keys,validate="one_to_one")
    rows=[]
    for compound,g in j.groupby("compound_id"):
        if len(g)>=3 and g.prediction.nunique()>1 and g.observed.nunique()>1:
            rows.append({"compound_id":compound,"n":len(g),
                         "spearman":float(spearmanr(g.prediction,g.observed).statistic)})
    return {"matched_pairs":len(j),"prediction_pairs":len(p),
            "observed_pairs":len(o),"scored_compounds":len(rows)},pd.DataFrame(rows)

def binary_mask_metrics(reference,predicted):
    """Pixel-level mask metrics, not instance-level cell detection."""
    a,b=np.asarray(reference),np.asarray(predicted)
    if a.shape!=b.shape or a.ndim!=2 or not a.size:
        raise ValueError("Require matching nonempty 2D masks")
    if not np.isin(a,[0,1]).all() or not np.isin(b,[0,1]).all():
        raise ValueError("Binary masks only")
    a,b=a.astype(bool),b.astype(bool)
    tp=int((a&b).sum()); fp=int((~a&b).sum()); fn=int((a&~b).sum())
    union=tp+fp+fn
    return {"tp":tp,"fp":fp,"fn":fn,"iou":tp/union if union else None,
            "dice":2*tp/(2*tp+fp+fn) if union else None}

def trajectory_coverage(frame):
    """Audit longitudinal records; summarize observed coverage without extrapolation."""
    keys=["experiment_id","replicate_id","hour"]
    f=validate_table(frame,keys+["cell_count"],keys,["hour","cell_count"])
    if (f[["hour","cell_count"]]<0).any().any(): raise ValueError("Negative observation")
    rows=[]
    for key,g in f.groupby(keys[:2]):
        g=g.sort_values("hour")
        if len(g)<3 or g.hour.iloc[0]!=0: raise ValueError("Require measured baseline and follow-ups")
        rows.append({"experiment_id":key[0],"replicate_id":key[1],
          "observations":len(g),"last_observed_hour":float(g.hour.iloc[-1]),
          "missing_intervals_unknown":True})
    return pd.DataFrame(rows)

def matched_context_coverage(frame):
    """Audit comparable malignant/nonmalignant observations, not patient safety."""
    keys=["study_id","condition_id","endpoint","model_id"]
    f=validate_table(frame,keys+["model_class","measurement"],keys,["measurement"])
    if not set(f.model_class).issubset({"malignant","nonmalignant"}):
        raise ValueError("Unknown model class")
    return f.groupby(keys[:3]).model_class.nunique().eq(2).rename("both_classes").reset_index()

def forecast_metrics(frame):
    """Evaluate externally generated predictions on held-out observations."""
    keys=["experiment_id","replicate_id","hour"]
    f=validate_table(frame,keys+["observed","predicted"],keys,["hour","observed","predicted"])
    if (f[["hour","observed","predicted"]]<0).any().any(): raise ValueError("Negative values")
    e=f.assign(error=abs(f.observed-f.predicted))
    per=e.groupby(keys[:2]).error.mean()
    return {"observations":len(f),"replicates":len(per),"replicate_macro_mae":float(per.mean())}

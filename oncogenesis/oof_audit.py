"""Research artifact integrity checks; not independent clinical validation."""
import numpy as np
import pandas as pd

def audit_predictions(frame, expected_samples=569, expected_folds=5):
    required={"sample_index","fold","malignant","logistic","prevalence_baseline"}
    if (type(expected_samples) is not int or type(expected_folds) is not int
        or expected_folds<2 or expected_samples<2*expected_folds):
        raise ValueError("Invalid expected sample or fold count")
    if not frame.columns.is_unique or not required.issubset(frame.columns) or len(frame)!=expected_samples:
        raise ValueError("Unexpected OOF prediction schema or sample count")
    if set(frame.sample_index)!=set(range(expected_samples)):
        raise ValueError("Missing or duplicate sample indices")
    if set(frame.fold)!=set(range(expected_folds)) or not frame.malignant.isin([0,1]).all():
        raise ValueError("Invalid fold or label")
    for col in ("logistic","prevalence_baseline"):
        p=frame[col].to_numpy(dtype=float)
        if not np.isfinite(p).all() or np.any((p<0)|(p>1)):
            raise ValueError("Invalid probability in "+col)
    for _,group in frame.groupby("fold"):
        if set(group.malignant)!={0,1}:
            raise ValueError("Every stratified fold must contain both classes")
    return {"samples":len(frame),"fold_sizes":{int(k):int(v) for k,v in frame.groupby("fold").size().items()},
            "malignant":int(frame.malignant.sum()),"scope":"export integrity only"}

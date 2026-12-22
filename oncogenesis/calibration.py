"""Descriptive calibration on held-out predictions, not clinical thresholds."""
import numpy as np

def reliability_bins(labels, probabilities, bins=10):
    y=np.asarray(labels,dtype=float); p=np.asarray(probabilities,dtype=float)
    if (isinstance(bins,bool) or not isinstance(bins,int) or not 2<=bins<=100
        or y.ndim!=1 or y.shape!=p.shape or not y.size or not np.isin(y,[0,1]).all()
        or not np.isfinite(p).all() or np.any((p<0)|(p>1))):
        raise ValueError("Expected paired binary labels and finite probabilities")
    indices=np.minimum((p*bins).astype(int),bins-1)
    rows=[]
    for i in range(bins):
        mask=indices==i
        n=int(mask.sum())
        rows.append({"lower":i/bins,"upper":(i+1)/bins,"count":n,
                     "mean_probability":float(p[mask].mean()) if n else None,
                     "observed_fraction":float(y[mask].mean()) if n else None})
    ece=sum(r["count"]*abs(r["mean_probability"]-r["observed_fraction"]) for r in rows if r["count"])/len(y)
    return {"bins":rows,"ece":ece,"samples":len(y)}

"""Fixed, leakage-resistant known-drug / unseen-cell-line benchmark."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge


def evaluate(response, features, folds=5, min_train=10):
    data = response.loc[response.cell_id.isin(features.index)].copy().reset_index(drop=True)
    if data.duplicated(['cell_id','drug_id']).any():
        raise ValueError('Aggregate replicate cell-drug measurements first')
    if data.cell_id.nunique() < folds:
        raise ValueError('Not enough distinct matched cell lines')
    predictions = []
    for fold, (tr, te) in enumerate(GroupKFold(n_splits=folds).split(data, groups=data.cell_id)):
        train, test = data.iloc[tr], data.iloc[te]
        assert not set(train.cell_id) & set(test.cell_id)
        for drug, test_d in test.groupby('drug_id'):
            train_d = train.loc[train.drug_id.eq(drug)]
            if len(train_d) < min_train:
                continue
            x = features.loc[train_d.cell_id]
            if not x.notna().any().any():
                continue
            model = make_pipeline(SimpleImputer(strategy='median', keep_empty_features=True), StandardScaler(), Ridge(alpha=10.0))
            model.fit(x, train_d.response)
            out = test_d.copy()
            out['fold'] = fold
            out['baseline'] = train_d.response.median()
            out['prediction'] = model.predict(features.loc[test_d.cell_id])
            predictions.append(out)
    if not predictions:
        raise ValueError('No drug has sufficient training measurements')
    return pd.concat(predictions, ignore_index=True)


def summarize(p, n_boot=1000, seed=42):
    q = p.assign(base_error=abs(p.response-p.baseline), model_error=abs(p.response-p.prediction))
    clusters = q.groupby('cell_id')[['base_error','model_error']].agg(['sum','count'])
    diff = (clusters[('base_error','sum')]-clusters[('model_error','sum')]).to_numpy()
    counts = clusters[('base_error','count')].to_numpy()
    rng = np.random.default_rng(seed)
    idx = rng.integers(0,len(diff),size=(n_boot,len(diff)))
    delta = diff[idx].sum(axis=1)/counts[idx].sum(axis=1)
    per_drug = []
    for drug, d in q.groupby('drug_id'):
        rho = spearmanr(d.response,d.prediction).statistic if len(d)>=3 and d.response.nunique()>1 and d.prediction.nunique()>1 else np.nan
        per_drug.append({'drug_id':drug,'n':len(d),'baseline_mae':float(d.base_error.mean()),'ridge_mae':float(d.model_error.mean()),'ridge_spearman':float(rho) if np.isfinite(rho) else None})
    metrics = {'n_predictions':len(p),'n_cells':p.cell_id.nunique(),'n_drugs':p.drug_id.nunique(),'baseline_mae':float(q.base_error.mean()),'ridge_mae':float(q.model_error.mean()),'mae_improvement':float(q.base_error.mean()-q.model_error.mean()),'approx_cell_cluster_bootstrap_95_ci':[float(v) for v in np.quantile(delta,[.025,.975])], 'ci_caveat':'Conditional on fitted out-of-fold predictions; not full training uncertainty.'}
    return metrics, pd.DataFrame(per_drug)

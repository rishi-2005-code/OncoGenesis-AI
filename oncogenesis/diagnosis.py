"""Reproducible research-only diagnostic benchmark on measured WDBC data."""
import argparse
import hashlib
import json
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.datasets import load_breast_cancer
from sklearn.dummy import DummyClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (accuracy_score, average_precision_score, balanced_accuracy_score,
                             brier_score_loss, confusion_matrix, roc_auc_score)
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


def run_benchmark(out):
    data = load_breast_cancer()
    x = np.asarray(data.data, dtype='<f8')
    y = (data.target == 0).astype('uint8')
    if x.shape != (569, 30) or y.sum() != 212 or not np.isfinite(x).all():
        raise ValueError('Unexpected WDBC data schema')
    folds = np.full(len(y), -1)
    scores = {name: np.full(len(y), np.nan) for name in ('logistic', 'prevalence_baseline')}
    for fold, (train, test) in enumerate(StratifiedKFold(5, shuffle=True, random_state=42).split(x, y)):
        models = {'logistic': make_pipeline(StandardScaler(), LogisticRegression(C=1, max_iter=2000)),
                  'prevalence_baseline': DummyClassifier(strategy='prior')}
        folds[test] = fold
        for name, model in models.items():
            model.fit(x[train], y[train])
            scores[name][test] = model.predict_proba(x[test])[:, 1]
    assert (folds >= 0).all()
    def measure(p):
        pred = p >= 0.5
        tn, fp, fn, tp = map(int, confusion_matrix(y, pred, labels=[0, 1]).ravel())
        return dict(roc_auc=float(roc_auc_score(y, p)), average_precision=float(average_precision_score(y,p)),
                    accuracy=float(accuracy_score(y,pred)), balanced_accuracy=float(balanced_accuracy_score(y,pred)),
                    sensitivity=tp/(tp+fn), specificity=tn/(tn+fp), brier=float(brier_score_loss(y,p)),
                    tn=tn, fp=fp, fn=fn, tp=tp)
    metrics = {'dataset': 'UCI Breast Cancer Wisconsin (Diagnostic)', 'doi': '10.24432/C5DW2B',
               'source': 'Real measured FNA-derived nuclear features, bundled sklearn copy',
               'license': 'CC BY 4.0 (UCI)', 'data_sha256': hashlib.sha256(x.tobytes()+y.tobytes()).hexdigest(),
               'samples': len(y), 'malignant': int(y.sum()), 'benign': int((1-y).sum()), 'features': x.shape[1],
               'validation': '5-fold stratified OOF; fixed models and threshold 0.5; internal only',
               'sklearn': version('scikit-learn'), 'models': {k: measure(v) for k,v in scores.items()},
               'limitations': 'Mass-level classification from engineered nuclear features; not individual cell detection, external validation, drug effectiveness or cure-time evidence.'}
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    (out/'metrics.json').write_text(json.dumps(metrics, indent=2, allow_nan=False)+'\n')
    pd.DataFrame({'sample_index':np.arange(len(y)), 'fold':folds, 'malignant':y, **scores}).to_csv(out/'out_of_fold_predictions.csv',index=False)
    return metrics

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=Path('results/diagnosis'))
    print(json.dumps(run_benchmark(parser.parse_args().out),indent=2))

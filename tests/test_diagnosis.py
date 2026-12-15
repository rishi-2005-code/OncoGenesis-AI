import pandas as pd
from oncogenesis.diagnosis import run_benchmark


def test_real_diagnostic_dataset(tmp_path):
    m = run_benchmark(tmp_path)
    assert m['samples'] == 569 and m['malignant'] == 212 and m['benign'] == 357
    p = pd.read_csv(tmp_path/'out_of_fold_predictions.csv')
    assert p.sample_index.is_unique and len(p) == 569 and p.fold.nunique() == 5
    assert p.logistic.between(0,1).all()
    cm = m['models']['logistic']
    assert sum(cm[k] for k in ['tn','fp','fn','tp']) == 569

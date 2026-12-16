"""Software-only tests; fixtures are not scientific data."""
import numpy as np
import pandas as pd
import pytest
from scipy.stats import spearmanr
from robustness import weighted_spearman,robustness,load_base

def test_weighted_ranks_match_replicated_scipy():
    values=np.array([[1,3,2],[2,1,2],[2,2,4],[4,2,1]],float)
    w=np.array([[1,2,1,3],[2,1,3,0]])
    result=weighted_spearman(values,w)
    for i,weight in enumerate(w):
        repeated=np.repeat(values,weight,axis=0)
        assert np.allclose(result[i],[spearmanr(repeated[:,0],repeated[:,k]).statistic for k in (1,2)])

def test_undefined_and_bad_weights():
    v=np.array([[1,3],[2,2],[3,1]])
    assert np.isnan(weighted_spearman(v,[[1,1,0]])).all()
    with pytest.raises(ValueError):weighted_spearman(v,[[1,-1,1]])
    with pytest.raises(ValueError):weighted_spearman(v,[[1,.5,1]])

def fixture():
    return pd.DataFrame({"DRUG_ID":[1]*6,"PatientID":list("abcdef"),"auc":[1,2,3,4,5,6],"pca5_ridge":[1,2,3,4,5,6],"median":[6,5,4,3,2,1],"LN_IC50":[1,3,2,4,6,5]})

def test_seed_and_accounting():
    d=fixture()
    r=robustness(d,100,42)
    assert r==robustness(d,100,42)
    assert r["valid_draws"]+r["undefined_draws"]==100
    assert r["original_median_correlation"]["pca5_ridge"]==pytest.approx(1)
    assert r["valid_deletion_checks"]==6

def test_duplicate_group_rejected():
    d=fixture()
    with pytest.raises(ValueError):robustness(pd.concat([d,d]))

def test_changed_base_rejected(tmp_path):
    p=tmp_path/"base.py";p.write_text("pass")
    with pytest.raises(ValueError,match="Historical evaluator changed"):load_base(p)

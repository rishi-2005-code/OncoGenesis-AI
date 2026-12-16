import numpy as np
import pytest
from evaluation import forecast_features, benchmark, gene_ids, read_matrix

def test_forecast_uses_past_only():
    t=np.arange(0,49,3)
    y=100+t
    s,dt,obs=forecast_features(t,y)
    y2=y.copy();y2[t>24]*=2
    s2,dt2,obs2=forecast_features(t,y2)
    assert s==s2 and np.array_equal(dt,dt2)
    assert np.allclose(obs2,2*obs)

def test_invalid_axis_and_missing():
    with pytest.raises(ValueError):forecast_features([0,0],[1,1])
    assert forecast_features([0,3],[1,2]) is None

def test_group_macro():
    a=(0.0,np.array([3,6,9]),np.ones(3))
    r=benchmark({"a":[a],"b":[a],"c":[a]})
    assert len(r["folds"])==3 and all(v==0 for v in r["macro_mae"].values())

def test_gene_ambiguity():
    ids,ambiguous=gene_ids(["A (1)","B (1)","C (2)"])
    assert ids==["1","1","2"] and ambiguous=={"1"}
    with pytest.raises(ValueError):gene_ids(["bad"])

def test_matrix_excludes_ambiguous_columns(tmp_path):
    p=tmp_path/"a.csv"
    p.write_text(",A (1),B (1),C (2)\\nx,1,2,3\\n".replace("\\n","\n"))
    d,n,c=read_matrix(p)
    assert n==1 and c==2 and list(d.columns)==["2"] and d.loc["x","2"]==3

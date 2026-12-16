import numpy as np
import pandas as pd
import pytest
from scipy.stats import spearmanr
from analysis_v015 import curve, score_trace, rank_stats, adjust, verify

def test_curve_at_anchor():
    assert curve([0],[.2,.4,.5])[0]==pytest.approx(1)

def test_future_not_used_for_calibration():
    t=np.arange(0,97,3)
    y=100*curve(t/24,[.5,.2,.3])
    a=score_trace(t,y,0)
    y[t>48]*=2
    b=score_trace(t,y,0)
    assert a[2]==b[2] and a[0]<b[0]

def test_invalid_axis():
    with pytest.raises(ValueError):score_trace([0,0],[1,1],0)

def test_rank_stats():
    a=pd.DataFrame({"x":[1,3,2,4,5],"y":[1,1,1,1,1]})
    b=pd.DataFrame({"x":[5,3,4,1,np.nan],"y":[1,2,3,4,5]})
    r,p=rank_stats(a,b,4)
    assert r[0]==pytest.approx(spearmanr(a.x[:4],b.x[:4]).statistic)
    assert np.isnan(r[1]) and np.isnan(p[1])

def test_adjustment():
    p=[.01,.04,.03,np.nan]
    assert np.allclose(adjust(p)[:3],[.03,.04,.04])
    assert np.allclose(adjust(p,"holm")[:3],[.03,.06,.06])
    assert np.isnan(adjust(p)[3])

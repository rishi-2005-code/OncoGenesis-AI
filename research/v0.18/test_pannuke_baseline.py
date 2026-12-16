import numpy as np
import pytest
from pannuke_baseline import validate_patch, histograms, metrics, choose_threshold

def fixture():
    x=np.full((256,256,3),220.)
    x[:128]=30
    m=np.zeros((256,256,6))
    m[:128,:,0]=1
    m[128:,:,5]=1
    return x,m

def test_histogram_and_threshold():
    x,m=fixture()
    h=histograms(x,m)
    assert h.sum()==256*256
    assert choose_threshold(h)==30
    assert metrics(h,30)==(1.,1.)
    assert metrics(h,255)==(2/3,0.5)

def test_background_rejected():
    x,m=fixture()
    m[0,0,5]=1
    with pytest.raises(ValueError,match="background"):
        validate_patch(x,m)

def test_union_retains_overlaps():
    x,m=fixture()
    m[0,0,1]=2
    assert validate_patch(x,m).sum()==128*256

def test_rgb_rejected():
    x,m=fixture()
    x[0,0,0]=256
    with pytest.raises(ValueError,match="RGB"):
        validate_patch(x,m)

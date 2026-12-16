import numpy as np
import pytest
from adjust_logits import objective, fit_offsets

def test_perfect_objective():
    assert objective(np.eye(6,dtype=int))==1

def test_offset_selection_non_decreasing():
    y=np.repeat(np.arange(6),10)
    z=np.zeros((len(y),6),np.float32)
    z[np.arange(len(y)),y]=1
    z[y==4,4]=-.25
    bias,h=fit_offsets(y,z)
    assert bias[0]==0
    assert all(a<=b for a,b in zip(h,h[1:]))
    assert h[-1]>h[0]

def test_invalid_input():
    with pytest.raises(ValueError):fit_offsets(np.array([0]),np.array([[0,0,0,0,0,np.nan]]))

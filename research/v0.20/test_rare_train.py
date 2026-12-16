import numpy as np
import torch
import pytest
from rare_train import pools, batch_indices, loss_fn, load_base, eligible

def test_target_sampling():
    y=np.zeros((4,3,3),np.uint8)
    y[1,0,0]=2;y[2,0,0]=4;y[3,0,0]=5
    idx=np.arange(4);g=pools(y,idx)
    b=batch_indices(np.random.default_rng(7),idx,g)
    assert len(b)==32
    assert (b==1).sum()>=5 and (b==2).sum()>=6 and (b==3).sum()>=5

def test_missing_category_rejected():
    with pytest.raises(ValueError):pools(np.zeros((2,3,3),np.uint8),np.arange(2))

def test_loss_mask_and_grad():
    z=torch.zeros((1,6,2,2),requires_grad=True)
    y=torch.tensor([[[2,4],[5,255]]])
    loss=loss_fn(z,y,torch.ones(6))
    loss.backward()
    assert torch.isfinite(loss) and torch.isfinite(z.grad).all()
    assert torch.all(z.grad[0,:,1,1]==0)
    assert torch.all(z.grad[0,[2,4,5],[0,0,1],[0,1,0]]<0)

def test_duplicate_and_invalid_excluded():
    d={"valid":np.array([True,True,False]),"hashes":np.array(["a","b","c"])}
    assert eligible(d,{"a":2,"b":1,"c":1}).tolist()==[1]

def test_base_fingerprint(tmp_path):
    p=tmp_path/"bad.py";p.write_text("pass")
    with pytest.raises(ValueError,match="Base source mismatch"):load_base(p)

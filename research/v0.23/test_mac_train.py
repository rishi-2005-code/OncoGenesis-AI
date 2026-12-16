import numpy as np
import torch
from mac_train import MultiHead, loss_fn, device_for

def test_cpu_forward_backward():
    torch.set_num_threads(2)
    model=MultiHead()
    x=torch.rand(1,3,32,32)
    y=torch.zeros((1,32,32),dtype=torch.long)
    y[:,8:16,8:16]=4;y[:,0,0]=255
    z,t=model(x)
    assert z.shape==(1,2,32,32) and t.shape==(1,6,32,32)
    loss=loss_fn(z,t,y,(y==4).byte(),torch.ones(6))
    loss.backward()
    assert torch.isfinite(loss) and all(torch.isfinite(v.grad).all() for v in model.parameters())

def test_ambiguous_pixel_gradient_zero():
    z=torch.zeros(1,2,2,2,requires_grad=True)
    t=torch.zeros(1,6,2,2,requires_grad=True)
    y=torch.tensor([[[0,1],[4,255]]])
    loss_fn(z,t,y,(y==4).byte(),torch.ones(6)).backward()
    assert torch.all(z.grad[:,:,1,1]==0) and torch.all(t.grad[:,:,1,1]==0)

def test_cpu_device():
    assert device_for("cpu").type=="cpu"

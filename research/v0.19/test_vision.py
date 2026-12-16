import numpy as np
import torch
from full_qc import labels
from train_unet import UNet, confusion, metrics
from instances import score, instance_maps

def test_overlap_ignored():
    m=np.zeros((2,2,6))
    m[0,0,0]=1;m[0,0,1]=2;m[0,1,4]=3
    y,o=labels(m)
    assert y.tolist()==[[255,5],[0,0]] and o.sum()==1

def test_unet_output():
    with torch.no_grad():
        assert UNet()(torch.zeros((2,3,64,64))).shape==(2,6,64,64)

def test_confusion_ignore_and_metrics():
    y=np.array([[0,1],[255,2]],np.uint8)
    p=np.array([[0,2],[5,2]],np.uint8)
    c=confusion(y,p)
    assert c.sum()==3
    assert metrics(c)["foreground_dice"]==1.
    assert metrics(c)["class_dice"]["neoplastic"]==0.
    assert metrics(c)["class_dice"]["dead"] is None

def test_exact_instance_match():
    x=np.array([[0,1],[2,0]],np.int32)
    assert score(x,x).tolist()==[2,0,0,2.]

def test_instance_merge_penalty():
    t=np.array([[1,2],[1,2]],np.int32)
    p=np.ones_like(t)
    assert score(t,p).tolist()==[0,1,2,0.]

def test_distinct_class_ids():
    m=np.zeros((256,256,6))
    m[2,2,0]=1;m[2,6,1]=1
    p=np.zeros((64,64),np.uint8);p[0,:2]=1
    t,pred=instance_maps(m,p)
    assert t.max()==2 and pred.max()==1

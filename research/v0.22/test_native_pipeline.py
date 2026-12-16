import numpy as np
import torch
from native_pipeline import reference,targets,decode,match,detect_metrics,SeedNet
from specialists import combine,choose

def test_reference_and_ambiguous():
    m=np.zeros((16,16,6),int)
    m[1:6,1:6,0]=1;m[4:9,4:9,3]=1
    m[:,:,5]=~(m[:,:,:5]>0).any(-1)
    lab,c,amb=reference(m)
    assert c.tolist()==[0,3] and amb.sum()==4
    assert np.all(lab[amb]==0)
    y=targets(lab)
    assert np.all(y[1]<=y[0]) and y[1].any()

def test_decode_separate_touching_instances():
    p=np.zeros((2,12,12))
    p[0,2:10,2:10]=1;p[1,4,4]=1;p[1,7,7]=1
    lab=decode(p)
    assert lab.max()==2 and (lab>0).sum()==64

def test_decode_fallback():
    p=np.zeros((2,12,12))
    p[0,1:4,1:4]=1;p[0,7:10,7:10]=1
    assert decode(p).max()==2

def test_match_and_ignore():
    a=np.array([[0,1,1],[0,2,2]])
    pairs,t,p=match(a,a,np.zeros(a.shape,bool))
    assert len(pairs)==2 and all(v==1 for _,_,v in pairs)
    assert detect_metrics([2,0,0,2])["pq"]==1
    pairs,t,p=match(a,np.zeros_like(a),np.zeros(a.shape,bool))
    assert not pairs and len(t)==2 and not len(p)

def test_native_forward():
    with torch.no_grad():assert SeedNet()(torch.zeros(1,3,256,256)).shape==(1,2,256,256)

def test_zero_specialist_weight_preserves_base():
    b=np.array([[.1,.2,.3,.1,.3],[.1,.1,.1,.6,.1]])
    s=np.array([[.99,.99],[.01,.01]])
    assert np.array_equal(combine(b,s,0,.5,.5),b.argmax(1))

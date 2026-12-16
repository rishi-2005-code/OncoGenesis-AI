import numpy as np
import pytest
from nucleus_classifier import region_features, patch_features, metrics

def fixture():
    im=np.full((256,256,3),220,np.uint8)
    im[10:14,20:25]=[80,45,110]
    m=np.zeros((256,256,6),np.uint8)
    m[10:14,20:25,0]=17
    m[:,:,5]=~(m[:,:,:5]>0).any(-1)
    return im,m

def test_features_do_not_use_class_identity():
    im,m=fixture()
    a,y,r=patch_features(im,m)
    m[:,:,4]=m[:,:,0];m[:,:,0]=0
    b,z,s=patch_features(im,m)
    assert y==[0] and z==[4] and r==s==0
    assert np.array_equal(a,b) and np.isfinite(a).all()

def test_reference_instance_ids_not_features():
    im,m=fixture()
    a,_,_=patch_features(im,m)
    m[:,:,0]*=2
    b,_,_=patch_features(im,m)
    assert np.array_equal(a,b)

def test_overlap_removed():
    im,m=fixture()
    m[:,:,1]=m[:,:,0]
    f,y,r=patch_features(im,m)
    assert not f and not y and r==2

def test_invalid_background():
    im,m=fixture();m[0,0,5]=0
    with pytest.raises(ValueError,match="Background"):patch_features(im,m)

def test_metrics_retain_absent_prediction_class():
    m=metrics(np.arange(5),np.zeros(5,int))
    assert m["support"]==[1]*5 and m["recall"]==[1.,0.,0.,0.,0.]
    assert m["minimum_f1"]==0 and m["accuracy"]==.2

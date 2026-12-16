import numpy as np
from selective import select_thresholds,assess

def test_abstain_when_precision_not_met():
    y=np.array([0,1,1,2,3,4])
    p=np.array([[.8,.05,.05,.05,.05]]*6)
    t,r=select_thresholds(y,p,target=.8,min_count=1)
    assert t==[None]*5
    assert assess(y,p,t)["accepted"]==0

def test_accept_correct_and_count_recall():
    y=np.arange(5)
    p=np.eye(5)*.8+.04
    t,r=select_thresholds(y,p,target=.8,min_count=1)
    a=assess(y,p,t)
    assert a["coverage"]==1 and a["accepted_accuracy"]==1
    assert all(c["recall_including_abstentions"]==1 for c in a["classes"])

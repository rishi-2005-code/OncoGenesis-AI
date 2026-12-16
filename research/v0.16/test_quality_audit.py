import numpy as np
import pytest
from quality_audit import scale_qc, summarize, label_summary, verify

def test_scale_flags():
    r=summarize([(0.5,20),(10,1)])
    assert r["eligible_traces"]==2 and r["anchor_below_one"]==1
    assert r["early_median_over_anchor_above_ten"]==1

def test_future_values_not_used_for_scale():
    t=np.arange(0,97,3)
    y=np.ones(len(t))*10
    a=scale_qc(t,y,0)
    y[t>48]*=100
    assert scale_qc(t,y,0)==a==(10,1)

def test_invalid_and_ineligible():
    with pytest.raises(ValueError):scale_qc([0,0],[1,2],0)
    assert scale_qc([0,3],[1,2],0) is None
    with pytest.raises(ValueError):summarize([(0,1)])

def test_label_conflict_preserved():
    r=label_summary([("50583-7","MCF10A"),("50057-3","SKBR3"),("50057-3","KBR3")])
    assert r["comparator_id_rows"]==1 and r["label_mismatches"]==1
    assert r["unexpected_labels"]==["KBR3"]

def test_bad_hash(tmp_path):
    p=tmp_path/"fixture";p.write_bytes(b"fixture")
    with pytest.raises(ValueError,match="Fingerprint mismatch"):verify(p,"0"*64)

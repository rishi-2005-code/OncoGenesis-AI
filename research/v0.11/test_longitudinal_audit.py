"""Software fixtures only."""
import numpy as np
import pytest
from longitudinal_audit import align, direct_matches, group_plan, verify

def test_alignment():
    assert align([0,3,6],[0,3.0000001,6]).tolist()==[0,1,2]
    with pytest.raises(ValueError): align([0,3,6],[0,4])
    with pytest.raises(ValueError): align([0,0,6],[0,6])

def test_point_agreement_not_whole():
    assert direct_matches([1,2],[[1,0],[0,2]])==(0,2)
    assert direct_matches([1,2],[[1,1],[2,2]])==(2,2)
    with pytest.raises(ValueError): direct_matches([np.nan],[[1]])

def test_split():
    p=group_plan({"a":2,"b":3,"c":4})
    assert len(p)==3
    assert all(r["held_out"] not in r["training_groups"] for r in p)
    assert all(r["held_out_trajectories"]+r["training_trajectories"]==9 for r in p)

def test_integrity(tmp_path):
    f=tmp_path/"x";f.write_bytes(b"fixture")
    with pytest.raises(ValueError): verify(f,"0"*64)

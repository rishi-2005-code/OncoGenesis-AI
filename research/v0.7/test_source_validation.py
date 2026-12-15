import numpy as np
import pytest
from source_validation import git_blob, nearest_matches, logistic, held_out_controls, prism_structure_inventory

def test_git_blob():
    assert git_blob(b"hello")=="b6fc4c620b67d95f953a5c1c1230aaab5db5a1b0"

def test_timestamps():
    assert nearest_matches([0,3,6],[0,3.0000001,7])==2
    with pytest.raises(ValueError): nearest_matches([0,0,6],[0,3])
    with pytest.raises(ValueError): nearest_matches([0,3,6],[0,float("nan")])

def test_logistic():
    assert logistic([0],.2,20)[0]==pytest.approx(1)
    assert logistic([1e6],.2,20)[0]==pytest.approx(20)

def test_group_holdout():
    # Deterministic software fixture, not experimental evidence.
    t=np.array([0,24,48,72,96])
    y=logistic(t,.5,10)
    groups={k:[(t,y)] for k in ["a","b","c"]}
    result=held_out_controls(groups)
    assert len(result["folds"])==3
    assert all(f["held_out"] not in f["training_groups"] for f in result["folds"])
    assert result["experiment_macro_logistic_mae"]<1e-5
    with pytest.raises(ValueError): held_out_controls({"a":[(t,y)]})

def test_structure_coverage(tmp_path):
    p=tmp_path/"fixture.csv"
    p.write_text("broad_id,smiles\na,C\na,C\nb,CC\nb,CCC\nc,\n")
    r=prism_structure_inventory(p)
    assert r["rows"]==5 and r["batch_ids"]==3
    assert r["single_string_batch_ids"]==1 and r["ambiguous_string_batch_ids"]==1
    assert r["missing_structure_rows"]==1

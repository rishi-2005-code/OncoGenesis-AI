import pandas as pd
import pytest
from structure_audit import resolve_field, identity_coverage, run

K="A"*14+"-"+"B"*10+"-C"
L="D"*14+"-"+"E"*10+"-F"

def key(s):
    return {"x":K,"y":K,"z":L}.get(s)

def test_repeated_and_conflicting_fields():
    assert resolve_field("x, y, x",key)==K
    assert resolve_field("x, z",key) is None
    assert resolve_field("x, bad",key) is None

def test_ambiguous_batches():
    a=pd.DataFrame({"DRUG_ID":["1","2"],"INCHI_KEY":[K,L]})
    p=pd.DataFrame({"broad_id":["a","b","c","c"],"smiles":["x","y","x","z"]})
    r=identity_coverage(a,p,key)
    assert r["resolved_batch_ids"]==2 and r["exact_key_pairs"]==2 and r["one_to_one_pairs"]==0

def test_missing_inputs(tmp_path):
    with pytest.raises(ValueError,match="quarantined"):
        run(tmp_path)

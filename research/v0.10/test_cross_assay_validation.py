"""Software-only fixtures; not experimental findings."""
import hashlib
import pandas as pd
import pytest
import cross_assay_validation as c

def test_integrity_failure(tmp_path,monkeypatch):
    p=tmp_path/"input";p.write_bytes(b"fixture")
    monkeypatch.setattr(c,"FINGERPRINTS",{"input":hashlib.sha256(b"fixture").hexdigest()})
    c.check_inputs({"input":p})
    p.write_bytes(b"changed")
    with pytest.raises(ValueError,match="fingerprint mismatch"):
        c.check_inputs({"input":p})

def test_structure_ambiguity():
    k="A"*14+"-"+"B"*10+"-C"
    l="D"*14+"-"+"E"*10+"-F"
    fn=lambda s:{"x":k,"y":k,"z":l}.get(s)
    assert c.resolve("x,y",fn)==k
    assert c.resolve("x,z",fn) is None
    a=pd.DataFrame({"DRUG_ID":[1,2],"INCHI_KEY":[k,l]})
    p=pd.DataFrame({"broad_id":["a","b","c","c"],"smiles":["x","y","x","z"]})
    result,stats=c.strict_crosswalk(a,p,fn)
    assert result.empty and stats["exact_key_pairs"]==2

def test_redo_and_duplicate_exclusion():
    p=pd.DataFrame({"id":["a","a","b","b","c"],"screen_id":["other","MTS010","MTS010","MTS010","other"]})
    r,n=c.prefer_redo(p,["id"])
    assert n==2 and set(r.id)=={"a","c"}
    assert r[r.id=="a"].screen_id.iloc[0]=="MTS010"

def test_row_validation(tmp_path):
    p=tmp_path/"fixture.csv";p.write_text(",gene\nx,1\ny,2\n")
    assert c.read_ids(p)==({"x","y"},1)
    p.write_text(",gene\nx,1\nx,2\n")
    with pytest.raises(ValueError,match="Invalid row"): c.read_ids(p)

import hashlib
import pandas as pd
import pytest
from integration_audit import audit_integrity,require_match,annotation_coverage,crispr_coverage

def test_quarantine(tmp_path):
    (tmp_path/"a").write_bytes(b"fixture")
    r=audit_integrity(tmp_path,{"a":hashlib.sha256(b"fixture").hexdigest(),"b":"0"*64})
    require_match(r,"a")
    with pytest.raises(ValueError,match="quarantined"): require_match(r,"b")

def test_annotation():
    a=pd.DataFrame({"DRUG_ID":["1","2"],"INCHI_KEY":["A"*14+"-"+"B"*10+"-C",None]})
    assert annotation_coverage(a)["valid_full_inchikeys"]==1
    with pytest.raises(ValueError): annotation_coverage(pd.concat([a,a]))

def test_crispr(tmp_path):
    p=tmp_path/"fixture.csv"
    p.write_text(",g1,g2\\na,0.1,\\nb,0.0,0.2\\n".replace("\\n","\n"))
    m=pd.DataFrame({"ModelID":["a","b"],"OncotreeLineage":["Breast","Lung"],"PatientID":["p","q"]})
    r=crispr_coverage(p,m)
    assert r["finite_entries"]==3 and r["missing_entries"]==1 and r["breast_models"]==1

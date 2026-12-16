import pytest
from provenance import audit

def fixture():
    return [dict(split=s,source="verified-source",patient_id=f"p{i}",slide_id=f"s{i}",image_sha256=str(i)*64) for i,s in enumerate(("train","validation","external"))]

def test_metadata_disjoint():
    assert audit(fixture())["status"]=="metadata_disjoint_only"

def test_unknown_slide_rejected():
    x=fixture();x[2]["slide_id"]="unknown"
    with pytest.raises(ValueError,match="Missing provenance"):audit(x)

def test_cross_split_patient_rejected():
    x=fixture();x[2]["patient_id"]=x[0]["patient_id"]
    with pytest.raises(ValueError,match="Cross-split patient_id"):audit(x)

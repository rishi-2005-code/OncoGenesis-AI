import csv,io,json,zipfile,hashlib
import numpy as np
import pandas as pd
import pytest
from oncogenesis.modules.core import Evidence,disjoint_groups
from oncogenesis.modules.data_intelligence import verify_file,verify_manifest
from oncogenesis.modules.oncovalidate import evaluate_external,evaluate_forecast
from oncogenesis.modules.oncotherapeutics import read_agreement
from oncogenesis.modules.oncodynamics import read_inventory,coverage
from oncogenesis.modules.oncoresistance import label_coverage
from oncogenesis.modules.oncogenomics import expression_coverage
from oncogenesis.modules.oncovision import evaluate_mask
from oncogenesis.modules.oncosafety import audit_comparison
from oncogenesis.modules.oncotwin import calibration_plan

E=Evidence("software_fixture","test","a"*64,"test only","not experimental data")

def test_integrity(tmp_path):
    (tmp_path/"x").write_bytes(b"test fixture")
    digest=hashlib.sha256(b"test fixture").hexdigest()
    assert verify_manifest(tmp_path,{"files":[{"filename":"x","sha256":digest,"bytes":12}]})==[tmp_path/"x"]
    with pytest.raises(ValueError): verify_file(tmp_path,"x","0"*64)
    with pytest.raises(ValueError): verify_file(tmp_path,"../x",digest)

def test_group_gate():
    assert disjoint_groups(["a"],["b"])["test_groups"]==1
    with pytest.raises(ValueError): disjoint_groups(["a"],["a"])

def test_therapeutics(tmp_path):
    f=pd.DataFrame({"model_id":["a","b","c"],"compound_id":["x"]*3,"prediction":[1,2,3]})
    o=f.rename(columns={"prediction":"observed"})
    with pytest.raises(ValueError): evaluate_external(f,o,E,identity_reviewed=False,endpoint_aligned=True)
    result,_=evaluate_external(f,o,E,identity_reviewed=True,endpoint_aligned=True)
    assert result["matched_pairs"]==3
    p=tmp_path/"r.json";p.write_text(json.dumps({"status":"wrong"}))
    with pytest.raises(ValueError): read_agreement(p)

def test_dynamics_resistance(tmp_path):
    keys="cell_line,experiment,replicate,observations,post_final_treatment_observations,first_hour,last_hour,internal_missing,negative,source_recovery_label"
    content=keys+"\nBT474,GH1950_1treat,1,4,3,0,12,0,0,1.0\nBT474,fixture,1,4,3,0,12,0,0,0.0\n"
    path=tmp_path/"audit.zip"
    with zipfile.ZipFile(path,"w") as z: z.writestr("trajectory_inventory.csv",content)
    kept,excluded=read_inventory(path)
    assert len(excluded)==1 and coverage(kept)["recorded_values"]==4
    assert label_coverage(kept)["by_cell_line"]["BT474"]["recovery_label_0"]==1

def test_genomics(tmp_path):
    m=tmp_path/"m.csv";x=tmp_path/"x.csv"
    m.write_text("ModelID,OncotreeLineage\na,Breast\nb,Lung\n")
    x.write_text(",gene1,gene2\na,1,2\n")
    assert expression_coverage(m,x)["breast_expression_profiles"]==1
    x.write_text(",gene1\na,1\na,2\n")
    with pytest.raises(ValueError): expression_coverage(m,x)

def test_vision():
    a=np.array([[1,0],[0,1]])
    assert evaluate_mask(a,a,E,["train"],["test"])["dice"]==1
    with pytest.raises(ValueError): evaluate_mask(a,a,E,["a"],["a"])

def test_safety():
    f=pd.DataFrame({"study_id":["s"]*2,"condition_id":["c"]*2,"endpoint":["x"]*2,"model_id":["m","n"],"model_class":["malignant","nonmalignant"],"measurement":[1,2]})
    with pytest.raises(ValueError): audit_comparison(f,E,conditions_reviewed=False)
    assert bool(audit_comparison(f,E,conditions_reviewed=True).both_classes.iloc[0])

def test_twin():
    assert calibration_plan(["a"],["b"],E)["status"]=="unfitted_calibration_plan"
    f=pd.DataFrame({"experiment_id":["b"],"replicate_id":["r"],"hour":[1],"observed":[3],"predicted":[2]})
    assert evaluate_forecast(f,["a"],["b"],E)["replicate_macro_mae"]==1
    with pytest.raises(ValueError): evaluate_forecast(f,["a"],["c"],E)

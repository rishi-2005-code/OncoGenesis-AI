"""Research-only input integrity and coverage audit. No efficacy or target inference."""
import csv, hashlib, json, re
from pathlib import Path
import numpy as np
import pandas as pd

EXPECTED = {
    "Model.csv": "a4cac376131b41aa10b60a075b11c80264bfa860a5509d22cde259c5e85867f8",
    "GDSC2_fitted_dose_response_27Oct23.xlsx": "0e99120a14a003dcbd3c27c020f1cfd35e38ee091067a2406f66c0d4dbc1c899",
    "OmicsExpressionProteinCodingGenesTPMLogp1.csv": "39eff342bbbbe0a40208545e93a69cc85a945899592f9d683f87e3b2bb121670",
    "secondary-screen-dose-response-curve-parameters.csv": "88d1013506e0cd6f191a51c5f3fdd3fb2be54f8afb4e19a5d1f8538e81fbfec8",
    "screened_compounds_rel_8.5_inchi.csv": "16fb779bf55a0171ef388d1764d074db28c12e3e28ddc74516816dfd2568061d",
    "CRISPRGeneEffect.csv": "d155149181308f8e16b6a4677cde3e5af1ddef68ada1947486ae8c0bcb231452",
}

def fingerprint(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def audit_integrity(root, expected=EXPECTED):
    report={}
    for name, digest in expected.items():
        p=Path(root)/name
        actual=fingerprint(p) if p.is_file() else None
        report[name]={"expected_sha256":digest,"actual_sha256":actual,
                      "bytes":p.stat().st_size if p.is_file() else None,
                      "status":"match" if actual==digest else "quarantine"}
    return report

def require_match(report, name):
    if report.get(name,{}).get("status")!="match":
        raise ValueError("Input quarantined: "+name)

def annotation_coverage(a):
    if a.DRUG_ID.isna().any() or not a.DRUG_ID.is_unique:
        raise ValueError("Invalid GDSC compound IDs")
    valid=a.INCHI_KEY.fillna("").str.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]")
    return {"compound_ids":len(a),"valid_full_inchikeys":int(valid.sum()),
            "missing_inchikeys":int(a.INCHI_KEY.isna().sum()),
            "invalid_nonmissing_inchikeys":int((~valid & a.INCHI_KEY.notna()).sum()),
            "distinct_valid_keys":int(a.loc[valid,"INCHI_KEY"].nunique())}

def crispr_coverage(path, metadata):
    with path.open(newline="",encoding="utf-8-sig") as f:
        header=next(csv.reader(f))
    if len(header)<2 or len(set(header[1:]))!=len(header)-1:
        raise ValueError("Invalid gene header")
    if metadata.ModelID.isna().any() or not metadata.ModelID.is_unique:
        raise ValueError("Invalid metadata model IDs")
    matrix=pd.read_csv(path,index_col=0,dtype={g:np.float32 for g in header[1:]})
    if matrix.empty or not matrix.index.is_unique or matrix.index.hasnans:
        raise ValueError("Invalid CRISPR matrix")
    if np.isinf(matrix.to_numpy()).any():
        raise ValueError("Infinite gene effect value")
    ids=set(matrix.index)
    breast=metadata[metadata.OncotreeLineage.eq("Breast") & metadata.ModelID.isin(ids)]
    subset=matrix.loc[matrix.index.isin(breast.ModelID)]
    return {"models":len(matrix),"genes":matrix.shape[1],"total_entries":int(matrix.size),
            "finite_entries":int(matrix.notna().sum().sum()),
            "missing_entries":int(matrix.isna().sum().sum()),
            "matched_metadata_models":len(ids & set(metadata.ModelID)),
            "breast_models":len(breast),"breast_patient_ids":int(breast.PatientID.nunique()),
            "breast_finite_entries":int(subset.notna().sum().sum()),
            "breast_total_entries":int(subset.size),
            "status":"coverage_only_not_dependency_inference"}

def run(root):
    root=Path(root)
    status=audit_integrity(root)
    for name in ("Model.csv","screened_compounds_rel_8.5_inchi.csv","CRISPRGeneEffect.csv"):
        require_match(status,name)
    metadata=pd.read_csv(root/"Model.csv",dtype=str)
    a=pd.read_csv(root/"screened_compounds_rel_8.5_inchi.csv",dtype=str)
    return {"integrity":status,"annotation":annotation_coverage(a),
            "crispr":crispr_coverage(root/"CRISPRGeneEffect.csv",metadata),
            "limitations":"Local hashes only for new files. Quarantined inputs excluded. No external response prediction scores or gene-level dependency conclusions."}

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--data",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    args=p.parse_args()
    args.out.write_text(json.dumps(run(args.data),indent=2)+"\n")

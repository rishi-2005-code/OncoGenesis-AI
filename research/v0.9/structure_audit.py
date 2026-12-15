"""Strict full-key identity audit; quarantined inputs cannot be scored."""
import json
from pathlib import Path
import pandas as pd
from integration_audit import audit_integrity, require_match, annotation_coverage

def rdkit_key(smiles):
    from rdkit import Chem
    from rdkit.Chem import inchi
    try:
        mol=Chem.MolFromSmiles(smiles)
        return inchi.MolToInchiKey(mol) or None if mol is not None else None
    except (ValueError, RuntimeError):
        return None

def resolve_field(field, key_fn):
    if not isinstance(field,str) or not field.strip():
        return None
    parts={part.strip() for part in field.split(",")}
    keys={key_fn(part) for part in parts}
    return next(iter(keys)) if len(keys)==1 and None not in keys and "" not in keys else None

def identity_coverage(annotation, prism, key_fn=rdkit_key):
    annotation_coverage(annotation)
    if prism.broad_id.isna().any():
        raise ValueError("Missing batch ID")
    p=prism[["broad_id","smiles"]].drop_duplicates().copy()
    p["key"]=p.smiles.map(lambda s: resolve_field(s,key_fn))
    keys=p.groupby("broad_id").key.agg(lambda x: x.iloc[0] if x.notna().all() and x.nunique()==1 else None)
    batches=keys.dropna().rename("key").reset_index()
    a=annotation[annotation.INCHI_KEY.fillna("").str.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]")][["DRUG_ID","INCHI_KEY"]].rename(columns={"INCHI_KEY":"key"})
    matches=a.merge(batches,on="key")
    strict=matches[~matches.DRUG_ID.duplicated(False)&~matches.broad_id.duplicated(False)]
    return {"batch_ids":len(keys),"resolved_batch_ids":len(batches),
            "exact_key_pairs":len(matches),"one_to_one_pairs":len(strict),
            "status":"structure_metadata_agreement_only",
            "limitations":"Exact full standard InChIKey equality is not an assay equivalence or batch purity guarantee."}

def run(root):
    root=Path(root)
    status=audit_integrity(root)
    for name in ("screened_compounds_rel_8.5_inchi.csv","secondary-screen-dose-response-curve-parameters.csv"):
        require_match(status,name)
    a=pd.read_csv(root/"screened_compounds_rel_8.5_inchi.csv",dtype=str)
    p=pd.read_csv(root/"secondary-screen-dose-response-curve-parameters.csv",usecols=["broad_id","smiles"],dtype=str)
    return identity_coverage(a,p)

if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--data",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    a.out.write_text(json.dumps(run(a.data),indent=2)+"\n")

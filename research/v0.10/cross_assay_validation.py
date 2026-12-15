"""Retrospective cross-assay benchmark; research only, not clinical predictions."""
import argparse, csv, hashlib, importlib.util, json, re, zipfile
from pathlib import Path
from xml.etree import ElementTree as ET
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

FINGERPRINTS={
 "GDSC2_fitted_dose_response_27Oct23.xlsx":"0e99120a14a003dcbd3c27c020f1cfd35e38ee091067a2406f66c0d4dbc1c899",
 "Model.csv":"a4cac376131b41aa10b60a075b11c80264bfa860a5509d22cde259c5e85867f8",
 "OmicsExpressionProteinCodingGenesTPMLogp1.csv":"39eff342bbbbe0a40208545e93a69cc85a945899592f9d683f87e3b2bb121670",
 "secondary-screen-dose-response-curve-parameters.csv":"88d1013506e0cd6f191a51c5f3fdd3fb2be54f8afb4e19a5d1f8538e81fbfec8",
 "secondary-screen-cell-line-info.csv":"b93436b5f4bcf5fd14589697be4ca8f99ffd99d639223080380bc514c3718d27",
 "secondary-screen-readme.txt":"ed453e2bbaecff26cf923d8a69290f2c18fd7488d5a7d6903821980e6d49c99d",
 "screened_compounds_rel_8.5_inchi.csv":"16fb779bf55a0171ef388d1764d074db28c12e3e28ddc74516816dfd2568061d",
 "CRISPRGeneEffect.csv":"d155149181308f8e16b6a4677cde3e5af1ddef68ada1947486ae8c0bcb231452",
}
FROZEN_BLOB="85e89a65c9739255c997185f1651fdf620b1f876"
NS="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"

def check_inputs(paths):
    for name,expected in FINGERPRINTS.items():
        with Path(paths[name]).open("rb") as f:
            if hashlib.file_digest(f,"sha256").hexdigest()!=expected:
                raise ValueError("Input fingerprint mismatch: "+name)

def read_gdsc(path):
    rows=[]
    with zipfile.ZipFile(path) as z,z.open("xl/worksheets/sheet1.xml") as f:
        for _,row in ET.iterparse(f,events=("end",)):
            if row.tag!=NS+"row": continue
            d={re.match(r"[A-Z]+",c.get("r")).group():"".join(c.itertext()) for c in row}
            if d.get("F")=="Breast Carcinoma":
                rows.append([d[k] for k in ("E","G","M","N")])
            row.clear()
    g=pd.DataFrame(rows,columns=["SANGER_MODEL_ID","DRUG_ID","LN_IC50","AUC"])
    g[["LN_IC50","AUC"]]=g[["LN_IC50","AUC"]].astype(float)
    g.DRUG_ID=g.DRUG_ID.astype(int)
    return g

def read_ids(path):
    with Path(path).open(newline="") as f:
        reader=csv.reader(f); header=next(reader); ids=set()
        if len(header)<2 or len(set(header[1:]))!=len(header)-1: raise ValueError("Invalid header")
        for r in reader:
            if len(r)!=len(header) or not r[0] or r[0] in ids: raise ValueError("Invalid row")
            ids.add(r[0])
    return ids,len(header)-1

def get_frozen(path):
    data=Path(path).read_bytes()
    if hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()!=FROZEN_BLOB:
        raise ValueError("Frozen benchmark source mismatch")
    spec=importlib.util.spec_from_file_location("frozen_v04",path)
    module=importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module

def model_predictions(g,m,expression,frozen):
    mm=m[["ModelID","PatientID","SangerModelID","CCLEName"]].dropna(subset=["ModelID","PatientID","SangerModelID"]).drop_duplicates()
    mm=mm[~mm.ModelID.duplicated(False)&~mm.SangerModelID.duplicated(False)]
    look=mm[mm.SangerModelID.isin(g.SANGER_MODEL_ID)].set_index("ModelID")
    with Path(expression).open(newline="") as f:
        rd=csv.reader(f); header=next(rd)
        selected={r[0]:np.array(r[1:],float) for r in rd if r[0] in look.index}
    x=pd.DataFrame.from_dict(selected,orient="index",columns=header[1:])
    lookup=look.loc[x.index]
    x.index=lookup.SangerModelID
    r=g.groupby(["SANGER_MODEL_ID","DRUG_ID"],as_index=False).LN_IC50.median()
    r=r[r.SANGER_MODEL_ID.isin(x.index)].reset_index(drop=True)
    groups=r.SANGER_MODEL_ID.map(lookup.set_index("SangerModelID").PatientID)
    q=frozen.fast_models(r,x,groups)
    frozen.validate(r,x,groups,q,lookup)
    return q,lookup,mm,frozen.summarize(q,lookup)["pca5_ridge"]

@lru_cache(None)
def rdkit_key(s):
    from rdkit import Chem
    from rdkit.Chem import inchi
    if not s: return None
    try:
        mol=Chem.MolFromSmiles(s)
        return (inchi.MolToInchiKey(mol) or None) if mol is not None else None
    except (ValueError,RuntimeError):
        return None

def resolve(s,key_fn=rdkit_key):
    if not isinstance(s,str): return None
    keys={key_fn(part.strip()) for part in s.split(",")}
    return next(iter(keys)) if len(keys)==1 and None not in keys and "" not in keys else None

def strict_crosswalk(a,p,key_fn=rdkit_key):
    if a.DRUG_ID.isna().any() or not a.DRUG_ID.is_unique or p.broad_id.isna().any():
        raise ValueError("Invalid compound IDs")
    b=p[["broad_id","smiles"]].drop_duplicates().copy()
    b["key"]=b.smiles.map(lambda s:resolve(s,key_fn))
    k=b.groupby("broad_id").key.agg(lambda x:x.iloc[0] if x.notna().all() and x.nunique()==1 else None).dropna().rename("key").reset_index()
    match=a[a.INCHI_KEY.fillna("").str.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]")][["DRUG_ID","INCHI_KEY"]].rename(columns={"INCHI_KEY":"key"}).merge(k,on="key")
    strict=match[~match.DRUG_ID.duplicated(False)&~match.broad_id.duplicated(False)]
    return strict,{"resolved_batches":len(k),"exact_key_pairs":len(match),"one_to_one_pairs":len(strict)}

def prefer_redo(p,keys):
    has=p.groupby(keys).screen_id.transform(lambda s:(s=="MTS010").any())
    p=p[(p.screen_id=="MTS010")|~has]
    duplicates=p.duplicated(keys,False)
    return p[~duplicates],int(duplicates.sum())

def norm(s): return s.str.strip().str.casefold()

def evaluate(q,lookup,mm,g,p,meta,strict):
    pm=meta[(meta.passed_str_profiling==True)&(meta.primary_tissue=="breast")][["depmap_id","ccle_name"]].dropna().drop_duplicates()
    pm=pm[~pm.depmap_id.duplicated(False)]
    cross=mm.merge(pm,left_on="ModelID",right_on="depmap_id",validate="one_to_one")
    cross=cross[(norm(cross.CCLEName)==norm(cross.ccle_name))&cross.SangerModelID.isin(g.SANGER_MODEL_ID)]
    pp=p[(p.passed_str_profiling==True)&p.depmap_id.isin(cross.ModelID)].merge(cross[["ModelID","CCLEName"]],left_on="depmap_id",right_on="ModelID",validate="many_to_one")
    pp=pp[norm(pp.ccle_name)==norm(pp.CCLEName)].merge(strict[["DRUG_ID","broad_id"]],on="broad_id",validate="many_to_one")
    keys=["ModelID","DRUG_ID"]
    pp,duplicates=prefer_redo(pp,keys)
    qq=q.merge(lookup.rename_axis("ModelID").reset_index()[["ModelID","SangerModelID","PatientID"]],left_on="SANGER_MODEL_ID",right_on="SangerModelID",validate="many_to_one")
    j=qq.merge(pp[["ModelID","DRUG_ID","auc"]],on=keys,validate="one_to_one")
    j=j[np.isfinite(j.auc)]
    cols=["pca5_ridge","median","LN_IC50"]
    rows=[]
    for _,d in j.groupby("DRUG_ID"):
        if len(d)<5 or any(d[c].nunique()<2 for c in ["auc"]+cols): continue
        rows.append({"n":len(d),**{c:float(spearmanr(d[c],d.auc).statistic) for c in cols}})
    st=pd.DataFrame(rows)
    if st.empty: raise ValueError("No comparable compounds")
    return {"matched_pairs":len(j),"models":int(j.ModelID.nunique()),"patient_groups":int(j.PatientID.nunique()),
            "matched_compound_ids":int(j.DRUG_ID.nunique()),"eligible_metadata_models":len(cross),
            "ambiguous_prism_rows_excluded":duplicates,"scored_compounds":len(st),"scored_pairs":int(st.n.sum()),
            "median_spearman":st[cols].median().to_dict(),"mean_spearman":st[cols].mean().to_dict(),
            "median_paired_delta_vs_fold_median":float((st.pca5_ridge-st["median"]).median()),
            "compounds_with_higher_correlation":int((st.pca5_ridge>st["median"]).sum())}

def run(paths,frozen_path):
    check_inputs(paths)
    frozen=get_frozen(frozen_path)
    g=read_gdsc(paths["GDSC2_fitted_dose_response_27Oct23.xlsx"])
    m=pd.read_csv(paths["Model.csv"],dtype=str)
    q,lookup,mm,internal=model_predictions(g,m,paths["OmicsExpressionProteinCodingGenesTPMLogp1.csv"],frozen)
    p=pd.read_csv(paths["secondary-screen-dose-response-curve-parameters.csv"],usecols=["broad_id","depmap_id","ccle_name","screen_id","auc","smiles","passed_str_profiling"])
    a=pd.read_csv(paths["screened_compounds_rel_8.5_inchi.csv"],dtype={"DRUG_ID":int})
    meta=pd.read_csv(paths["secondary-screen-cell-line-info.csv"])
    strict,structure=strict_crosswalk(a,p)
    external=evaluate(q,lookup,mm,g,p,meta,strict)
    ei,eg=read_ids(paths["OmicsExpressionProteinCodingGenesTPMLogp1.csv"])
    ci,cg=read_ids(paths["CRISPRGeneEffect.csv"])
    breast=set(m[m.OncotreeLineage=="Breast"].ModelID)
    return {"status":"exploratory_structure_matched_cross_assay_evaluation",
            "input_fingerprints":FINGERPRINTS,"frozen_blob":FROZEN_BLOB,
            "internal_predictions":len(q),"internal_pca_ridge":internal,
            "chemical_coverage":structure,"cross_assay":external,
            "genomic_coverage":{"expression_models":len(ei),"expression_genes":eg,"crispr_models":len(ci),"crispr_genes":cg,"shared_models":len(ei&ci),"shared_breast_models":len(ei&ci&breast)},
            "limitations":"Shared cell models, different response endpoints. Exploratory retrospective comparison, not independent patient validation. Fold-median scores vary by fold. No clinical inference or gene-level dependency inference."}

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--data",type=Path,required=True);p.add_argument("--expression",type=Path);p.add_argument("--prism",type=Path);p.add_argument("--crispr",type=Path)
    p.add_argument("--frozen",type=Path,default=Path("research/v0.4/run_research.py"));p.add_argument("--out",type=Path,required=True)
    a=p.parse_args(); paths={name:a.data/name for name in FINGERPRINTS}
    for name,override in [("OmicsExpressionProteinCodingGenesTPMLogp1.csv",a.expression),("secondary-screen-dose-response-curve-parameters.csv",a.prism),("CRISPRGeneEffect.csv",a.crispr)]:
        if override is not None: paths[name]=override
    a.out.write_text(json.dumps(run(paths,a.frozen),indent=2)+"\n")

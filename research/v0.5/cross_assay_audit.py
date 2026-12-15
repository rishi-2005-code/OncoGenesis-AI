"""Exploratory cross-assay agreement audit, not prediction validation."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from openpyxl import load_workbook

def norm(s):
    return s.str.strip().str.casefold()

def unique_map(frame, a, b):
    f=frame[[a,b]].dropna().drop_duplicates()
    return f[~f[a].duplicated(False)&~f[b].duplicated(False)]

def prefer_prism_screen(frame, keys):
    f=frame.copy()
    has_redo=f.groupby(keys).screen_id.transform(lambda x:(x=="MTS010").any())
    f=f[(f.screen_id=="MTS010")|~has_redo]
    excluded=int(f.duplicated(keys,False).sum())
    return f[~f.duplicated(keys,False)],excluded

def audit(g,p,m,meta):
    g=g[g.CANCER_TYPE=="Breast Carcinoma"].copy()
    mm=m[["ModelID","SangerModelID","CCLEName"]].dropna().drop_duplicates()
    mm=mm[~mm.ModelID.duplicated(False)&~mm.SangerModelID.duplicated(False)]
    pm=meta[(meta.passed_str_profiling==True)&(meta.primary_tissue=="breast")][["depmap_id","ccle_name"]].dropna().drop_duplicates()
    pm=pm[~pm.depmap_id.duplicated(False)]
    cross=mm.merge(pm,left_on="ModelID",right_on="depmap_id",validate="one_to_one")
    cross=cross[(norm(cross.CCLEName)==norm(cross.ccle_name))&cross.SangerModelID.isin(g.SANGER_MODEL_ID)]
    gg=g.merge(cross[["ModelID","SangerModelID"]],left_on="SANGER_MODEL_ID",right_on="SangerModelID",validate="many_to_one")
    pp=p[(p.passed_str_profiling==True)&p.depmap_id.isin(cross.ModelID)].copy()
    gg["key"]=norm(gg.DRUG_NAME); pp["key"]=norm(pp.name)
    gm=unique_map(g.assign(key=norm(g.DRUG_NAME)),"DRUG_ID","key")
    pm2=unique_map(p.assign(key=norm(p.name)),"broad_id","key")
    drug=gm.merge(pm2,on="key",validate="one_to_one")
    gg=gg.merge(drug,on=["DRUG_ID","key"],validate="many_to_one")
    pp=pp.merge(drug,on=["broad_id","key"],validate="many_to_one")
    pp=pp.merge(cross[["ModelID","CCLEName"]],left_on="depmap_id",right_on="ModelID",validate="many_to_one")
    pp=pp[norm(pp.ccle_name)==norm(pp.CCLEName)]
    keys=["ModelID","DRUG_ID"]
    pp,dup_p=prefer_prism_screen(pp,keys)
    dup_g=int(gg.duplicated(keys,False).sum())
    gg=gg[~gg.duplicated(keys,False)]
    j=gg.merge(pp,on=keys,validate="one_to_one")
    if not np.isfinite(j[["AUC","auc"]].to_numpy(float)).all():
        raise ValueError("Nonfinite matched AUC")
    rho=[float(spearmanr(t.AUC,t.auc).statistic) for _,t in j.groupby("DRUG_ID") if len(t)>=5 and t.AUC.nunique()>1 and t.auc.nunique()>1]
    return {"status":"exploratory_name_match_measurement_agreement_only",
        "eligible_metadata_models":len(cross),"candidate_name_mappings":len(drug),
        "excluded_ambiguous_gdsc_rows":dup_g,"excluded_ambiguous_prism_rows":dup_p,
        "matched_pairs":len(j),"matched_models":int(j.ModelID.nunique()),
        "matched_compounds":int(j.DRUG_ID.nunique()),"scored_compounds":len(rho),
        "median_spearman":float(np.median(rho)) if rho else None,
        "mean_spearman":float(np.mean(rho)) if rho else None,
        "limitations":"Names are not verified chemical identities. Shared cell lines are not independent patients. Assays differ. Not AI validation or clinical evidence."}

def run(root):
    root=Path(root)
    book=load_workbook(root/"GDSC2_fitted_dose_response_27Oct23.xlsx",read_only=True,data_only=True)
    try:
        it=book.worksheets[0].values
        header=next(it); idx={v:i for i,v in enumerate(header)}
        cols=["SANGER_MODEL_ID","CANCER_TYPE","DRUG_ID","DRUG_NAME","AUC","LN_IC50"]
        g=pd.DataFrame(([r[idx[c]] for c in cols] for r in it if r[idx["CANCER_TYPE"]]=="Breast Carcinoma"),columns=cols)
    finally:
        book.close()
    p=pd.read_csv(root/"secondary-screen-dose-response-curve-parameters.csv",usecols=["broad_id","depmap_id","ccle_name","screen_id","auc","name","passed_str_profiling"])
    m=pd.read_csv(root/"Model.csv",usecols=["ModelID","SangerModelID","CCLEName"],dtype=str)
    meta=pd.read_csv(root/"secondary-screen-cell-line-info.csv")
    return audit(g,p,m,meta)

if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("--data",required=True)
    parser.add_argument("--out",required=True,type=Path)
    args=parser.parse_args()
    args.out.write_text(json.dumps(run(args.data),indent=2)+"\n")

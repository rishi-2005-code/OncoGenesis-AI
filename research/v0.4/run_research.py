import argparse, hashlib, json, platform
from pathlib import Path
import numpy as np
import pandas as pd
import sklearn, scipy
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.linear_model import Ridge
from threadpoolctl import threadpool_limits

def fast_models(r,x,groups):
    out=[]
    with threadpool_limits(limits=1):
        for fold,(tr,te) in enumerate(GroupKFold(5).split(r,groups=groups)):
            train,test=r.iloc[tr],r.iloc[te]
            assert not set(groups.iloc[tr]) & set(groups.iloc[te])
            train_ids=train.SANGER_MODEL_ID.unique()
            scaler=StandardScaler().fit(x.loc[train_ids])
            allx=scaler.transform(x)
            ix={s:i for i,s in enumerate(x.index)}
            # Training-fold shared normalization, gram matrix and PCA
            gram=allx@allx.T
            pca=PCA(n_components=5,svd_solver='randomized',random_state=42).fit(allx[[ix[s] for s in train_ids]])
            pcs=pca.transform(allx)
            for drug,dt in test.groupby('DRUG_ID'):
                dr=train[train.DRUG_ID.eq(drug)]
                if len(dr)<10: continue
                a=np.array([ix[s] for s in dr.SANGER_MODEL_ID])
                z=np.array([ix[s] for s in dt.SANGER_MODEL_ID])
                y=dr.LN_IC50.to_numpy(float)
                K=gram[np.ix_(a,a)]
                Ktest=gram[np.ix_(z,a)]
                # centered kernel, intercept via training mean
                kc=K-K.mean(axis=0)-K.mean(axis=1,keepdims=True)+K.mean()
                kt=Ktest-K.mean(axis=0)-Ktest.mean(axis=1,keepdims=True)+K.mean()
                ridge=kt@np.linalg.solve(kc+10*np.eye(len(a)),y-y.mean())+y.mean()
                dist=gram[z,z][:,None]+gram[a,a][None,:]-2*Ktest
                nearest=np.argsort(dist,axis=1,kind='stable')[:,:5]
                d=dt.copy(); d['fold']=fold
                d['median']=np.median(y); d['ridge_fold_scaled']=ridge
                d['pca5_ridge']=Ridge(alpha=10).fit(pcs[a],y).predict(pcs[z])
                d['knn5']=y[nearest].mean(axis=1)
                out.append(d)
    return pd.concat(out,ignore_index=True)

def load(root):
    root=Path(root)
    g=pd.read_excel(root/'GDSC2_fitted_dose_response_27Oct23.xlsx',usecols=['SANGER_MODEL_ID','CANCER_TYPE','DRUG_ID','LN_IC50','AUC','PATHWAY_NAME'])
    b=g[g.CANCER_TYPE.str.contains('breast',case=False,na=False)].copy()
    m=pd.read_csv(root/'Model.csv',usecols=['ModelID','PatientID','SangerModelID'],dtype=str).dropna().drop_duplicates()
    m=m[~m.SangerModelID.duplicated(False)&~m.ModelID.duplicated(False)]
    look=m[m.SangerModelID.isin(b.SANGER_MODEL_ID)].set_index('ModelID')
    chunks=[]
    for ch in pd.read_csv(root/'OmicsExpressionProteinCodingGenesTPMLogp1.csv',index_col=0,chunksize=32):
        y=ch.loc[ch.index.isin(look.index)]
        if len(y): chunks.append(y)
    x=pd.concat(chunks)
    assert x.index.is_unique and np.isfinite(x.to_numpy()).all()
    lookup=look.loc[x.index]
    x.index=lookup.SangerModelID
    r=b.dropna(subset=['LN_IC50','SANGER_MODEL_ID','DRUG_ID']).groupby(['SANGER_MODEL_ID','DRUG_ID'],as_index=False).LN_IC50.median()
    r=r[r.SANGER_MODEL_ID.isin(x.index)].reset_index(drop=True)
    groups=r.SANGER_MODEL_ID.map(lookup.set_index('SangerModelID').PatientID)
    return g,b,r,x,groups,lookup

def summarize(q,lookup):
    q=q.copy()
    models=['median','ridge_fold_scaled','pca5_ridge','knn5']
    q['patient']=q.SANGER_MODEL_ID.map(lookup.set_index('SangerModelID').PatientID)
    errors=pd.DataFrame({k:abs(q.LN_IC50-q[k]) for k in models})
    errors['patient']=q.patient
    agg=errors.groupby('patient').sum()
    cnt=errors.groupby('patient').size()
    ix=np.random.default_rng(42).integers(0,len(agg),size=(2000,len(agg)))
    den=cnt.to_numpy()[ix].sum(axis=1)
    stats={}
    for k in models:
        diff=(agg['median']-agg[k]).to_numpy()
        stats[k]={'mae':float(errors[k].mean()),'delta_vs_median':float(errors['median'].mean()-errors[k].mean()),'conditional_cluster_ci95':np.quantile(diff[ix].sum(axis=1)/den,[.025,.975]).tolist()}
    return stats

def check_files(root, manifest):
    results=[]
    for e in manifest['files']:
        path=Path(root)/e['filename']
        h=hashlib.sha256()
        with path.open('rb') as f:
            for block in iter(lambda:f.read(1048576),b''): h.update(block)
        if h.hexdigest()!=e['sha256'] or path.stat().st_size!=e['bytes']:
            raise ValueError('File differs from prior audit: '+path.name)
        results.append(path.name)
    return results

def validate(r,x,groups,q,lookup):
    assert len(x)==47 and x.shape[1]==19193
    assert len(r)==12108 and not r.duplicated(['SANGER_MODEL_ID','DRUG_ID']).any()
    assert groups.notna().all() and groups.nunique()==47
    assert len(q)==12068 and q.DRUG_ID.nunique()==285
    assert q.groupby('SANGER_MODEL_ID').fold.nunique().max()==1
    patients=q.SANGER_MODEL_ID.map(lookup.set_index('SangerModelID').PatientID)
    assert q.assign(patient=patients).groupby('patient').fold.nunique().max()==1
    assert np.isfinite(q[['median','ridge_fold_scaled','pca5_ridge','knn5']].to_numpy()).all()
    return 7

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--data',required=True,type=Path)
    ap.add_argument('--out',required=True,type=Path)
    a=ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    manifest=json.loads((Path(__file__).parent/'dataset_manifest.json').read_text())
    checked=check_files(a.data,manifest)
    g,b,r,x,groups,lookup=load(a.data)
    q=fast_models(r,x,groups)
    validate(r,x,groups,q,lookup)
    metrics=summarize(q,lookup)
    (a.out/'metrics.json').write_text(json.dumps({'models':metrics,'evaluated_pairs':len(q),'data_files_checked':checked,'limitations':'Exploratory internal comparison. Not clinical evidence; publisher-side hashes not checked.'},indent=2))
    b.groupby('PATHWAY_NAME').agg(rows=('DRUG_ID','size'),drug_ids=('DRUG_ID','nunique')).sort_values('rows',ascending=False).to_csv(a.out/'pathway_coverage.csv')
if __name__=='__main__': main()

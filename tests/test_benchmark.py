import numpy as np
import pandas as pd
import pytest
from oncogenesis.data import synthetic, read_gdsc, read_features
from oncogenesis.benchmark import evaluate, summarize


def test_reproducibility_and_group_separation():
    r,x = synthetic()
    p = evaluate(r,x)
    pd.testing.assert_frame_equal(p,evaluate(r,x))
    assert p.groupby('cell_id').fold.nunique().max()==1
    assert len(p)==len(r)
    m,_=summarize(p, n_boot=100)
    assert m['ridge_mae'] < m['baseline_mae']


def test_held_out_labels_do_not_change_same_fold_predictions():
    r,x=synthetic()
    p=evaluate(r,x)
    held=set(p.loc[p.fold.eq(0),'cell_id'])
    changed=r.copy()
    changed.loc[changed.cell_id.isin(held),'response']+=1000
    q=evaluate(changed,x)
    np.testing.assert_allclose(p.loc[p.fold.eq(0),'prediction'],q.loc[q.fold.eq(0),'prediction'])
    np.testing.assert_allclose(p.loc[p.fold.eq(0),'baseline'],q.loc[q.fold.eq(0),'baseline'])


def test_adapter_filters_and_collapses(tmp_path):
    f=tmp_path/'gdsc.csv'
    pd.DataFrame({'COSMIC_ID':[1,1,2], 'DRUG_ID':[3,3,3], 'TCGA_DESC':['BRCA','BRCA','LUAD'], 'LN_IC50':[1,3,4]}).to_csv(f,index=False)
    r=read_gdsc(f)
    assert len(r)==1 and r.iloc[0].response==2


def test_duplicate_features_rejected(tmp_path):
    p=tmp_path/'features.csv'
    p.write_text('cell_id,gene_A\n1,1\n1,2\n')
    with pytest.raises(ValueError): read_features(p)


def test_response_derived_columns_rejected(tmp_path):
    p=tmp_path/'features.csv'
    p.write_text('cell_id,LN_IC50\n1,1\n')
    with pytest.raises(ValueError): read_features(p)

import numpy as np
import pandas as pd
import pytest
from oncogenesis.evaluation import (external_rank_metrics,binary_mask_metrics,
    trajectory_coverage,matched_context_coverage,forecast_metrics)

def test_rank_exact_join():
    p=pd.DataFrame({"model_id":["a","b","c","d"],"compound_id":["x"]*4,"prediction":[1,2,3,4]})
    o=p.iloc[:3].rename(columns={"prediction":"observed"})
    stats,rows=external_rank_metrics(p,o)
    assert stats["matched_pairs"]==3 and stats["prediction_pairs"]==4
    assert rows.spearman.iloc[0]==pytest.approx(1)
    with pytest.raises(ValueError): external_rank_metrics(p,pd.concat([o,o]))

def test_mask():
    a=np.array([[1,1],[0,0]])
    b=np.array([[1,0],[1,0]])
    assert binary_mask_metrics(a,b)["iou"]==pytest.approx(1/3)
    assert binary_mask_metrics(a,b)["dice"]==.5
    assert binary_mask_metrics(np.zeros((2,2)),np.zeros((2,2)))["iou"] is None

def test_trajectory():
    f=pd.DataFrame({"experiment_id":["a"]*3,"replicate_id":["r"]*3,"hour":[0,12,24],"cell_count":[4,3,2]})
    assert trajectory_coverage(f).last_observed_hour.iloc[0]==24
    with pytest.raises(ValueError): trajectory_coverage(f.iloc[1:])

def test_context():
    f=pd.DataFrame({"study_id":["a","a"],"condition_id":["x","x"],"endpoint":["z","z"],
        "model_id":["m","n"],"model_class":["malignant","nonmalignant"],"measurement":[1,2]})
    assert bool(matched_context_coverage(f).both_classes.iloc[0])
    assert not bool(matched_context_coverage(f.iloc[:1]).both_classes.iloc[0])

def test_forecast_macro():
    f=pd.DataFrame({"experiment_id":["a","a","a"],"replicate_id":["r","r","s"],
        "hour":[1,2,1],"observed":[1,1,1],"predicted":[2,2,4]})
    assert forecast_metrics(f)["replicate_macro_mae"]==2

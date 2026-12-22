import unittest
import pandas as pd
from oncogenesis.oof_audit import audit_predictions

class AuditTests(unittest.TestCase):
    def fixture(self):
        return pd.DataFrame(dict(sample_index=[0,1,2,3],fold=[0,0,1,1],malignant=[0,1,0,1],
                                 logistic=[.1,.8,.2,.9],prevalence_baseline=[.5]*4))
    def test_complete(self):
        self.assertEqual(audit_predictions(self.fixture(),4,2)["fold_sizes"],{0:2,1:2})
    def test_duplicate(self):
        df=self.fixture(); df.loc[3,"sample_index"]=2
        with self.assertRaises(ValueError):
            audit_predictions(df,4,2)
    def test_invalid_probability(self):
        df=self.fixture(); df.loc[0,"logistic"]=1.1
        with self.assertRaises(ValueError):
            audit_predictions(df,4,2)

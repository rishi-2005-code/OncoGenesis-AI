"""Inspect diagnostic benchmark exports for research quality assurance only."""
import argparse
import json
import pandas as pd
from .oof_audit import audit_predictions
from .calibration import reliability_bins

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("predictions_csv")
    args=parser.parse_args()
    frame=pd.read_csv(args.predictions_csv)
    result={"integrity":audit_predictions(frame),
            "calibration":{name:reliability_bins(frame["malignant"],frame[name])
                           for name in ("logistic","prevalence_baseline")},
            "scope":"Descriptive internal OOF evaluation; no external or clinical validation"}
    print(json.dumps(result,indent=2,allow_nan=False))

if __name__=="__main__":
    main()

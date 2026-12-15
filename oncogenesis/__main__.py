import argparse
import json
import platform
from importlib.metadata import version
from pathlib import Path
from .data import read_gdsc, read_features, synthetic, sha256
from .benchmark import evaluate, summarize


def main():
    parser = argparse.ArgumentParser(description='Research-only cancer drug response benchmark')
    parser.add_argument('--demo', action='store_true', help='Use synthetic data only')
    parser.add_argument('--gdsc', type=Path)
    parser.add_argument('--features', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    if args.demo and (args.gdsc or args.features):
        parser.error('Demo and real-data inputs cannot be mixed')
    if not args.demo and not (args.gdsc and args.features):
        parser.error('Provide both real files or use --demo')
    if args.demo:
        response, features = synthetic()
        source = {'type':'SYNTHETIC_ONLY','seed':42}
    else:
        response, features = read_gdsc(args.gdsc), read_features(args.features)
        source = {'type':'USER_PROVIDED_UNVERIFIED_RESEARCH_DATA','gdsc_sha256':sha256(args.gdsc),'features_sha256':sha256(args.features)}
    p = evaluate(response, features)
    metrics, per_drug = summarize(p)
    metrics.update({'source':source,'input_pairs':len(response),'matched_pairs':int(response.cell_id.isin(features.index).sum()),'coverage_all_input_pairs':len(p)/len(response),'folds':5,'ridge_alpha':10,'min_train_per_drug':10,'python':platform.python_version(),'packages':{x:version(x) for x in ['numpy','pandas','scipy','scikit-learn','openpyxl']},'intended_use':'Preclinical research only; no patient-specific inference or treatment recommendations.'})
    args.out.mkdir(parents=True, exist_ok=True)
    p.to_csv(args.out/'out_of_fold_predictions.csv',index=False)
    per_drug.to_csv(args.out/'per_drug_metrics.csv',index=False)
    (args.out/'metrics.json').write_text(json.dumps(metrics,indent=2,allow_nan=False)+'\n')
    print(json.dumps(metrics,indent=2))

if __name__ == '__main__':
    main()

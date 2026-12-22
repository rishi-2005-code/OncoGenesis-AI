# OncoGenesis AI — v0.2 research foundation

Research-only computational oncology platform. Priorities: identify malignant cells, investigate therapeutic effectiveness, and measure speed and durability of response using authentic, traceable data. Not a medical device or cancer cure.

## Run
Python 3.13:
```bash
python -m pip install -r requirements.txt
python -m pytest -q
python -m oncogenesis.diagnosis --out results/diagnosis
```
The benchmark uses genuine UCI Breast Cancer Wisconsin Diagnostic data (569 masses, 30 nuclear features, DOI 10.24432/C5DW2B). Internal cross-validation is not clinical validation or individual cell segmentation. Prior local metrics are in results/diagnosis/metrics.json; rerunning the benchmark generates individual out-of-fold predictions.

## Drug-response research
Download GDSC2 fitted dose response and independently measured cell-line expression from official sources. Audit COSMIC identifier mapping and data provenance; prepare a CSV with cell_id and numeric gene_ columns. Run:
```bash
python -m oncogenesis --gdsc data/gdsc2.xlsx --features data/features.csv --out results/real
```
Real drug-response training is pending. Synthetic fixtures are solely for software tests, never scientific evidence. See [mission](docs/mission.md) and [protocol](docs/protocol.md).

## Audit diagnostic exports

After reproducing the diagnostic benchmark, run:

```bash
python -m oncogenesis.audit_diagnosis results/diagnosis/out_of_fold_predictions.csv
```

The audit checks sample coverage, fold labels and valid probabilities, then reports fixed-bin descriptive calibration. It cannot prove absence of training leakage, independent cohort generalization, clinical calibration or suitability for treatment decisions. Synthetic unit-test fixtures are not scientific evidence.

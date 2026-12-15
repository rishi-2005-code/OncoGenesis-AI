# OncoGenesis AI — v0.2 research foundation

Research-only computational oncology platform. Our priorities are cancer identification, therapeutic effectiveness, and speed and durability of response using authentic, traceable data. This is not a medical device or a cancer cure.

## Run
Python 3.13:
```bash
python -m pip install -r requirements.txt
python -m pytest -q
python -m oncogenesis.diagnosis --out results/diagnosis
```
The diagnostic benchmark uses the genuine UCI Breast Cancer Wisconsin Diagnostic dataset (569 masses; 30 nuclear features; DOI 10.24432/C5DW2B). Internal cross-validation is not clinical validation or individual cell segmentation.

## Drug-response research
Download GDSC2 fitted dose response and independently measured cell-line expression from official sources. Audit COSMIC identifier mapping and data provenance; prepare a CSV with cell_id and numeric gene_ columns. Run:
```bash
python -m oncogenesis --gdsc data/gdsc2.xlsx --features data/features.csv --out results/real
```
Real drug-response training is pending. Synthetic fixtures are solely for software tests, never scientific evidence. See docs/mission.md and docs/protocol.md.

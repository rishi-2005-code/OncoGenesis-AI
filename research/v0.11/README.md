# v0.11 — longitudinal source correspondence

Research only. No new therapeutic model, patient prediction, treatment effectiveness or digital twin validation claims.

Both the original longitudinal archive and previous inventory matched recorded SHA-256 fingerprints. All 69 processed workbook time grids were aligned to the 12 original raw experiments within 1e-6 hours. Across 648 processed trajectories and 173,633 observations, none was an exact copy of a single raw well at all matched timestamps (absolute count tolerance 1e-6). 122,803 individual observations matched at least one raw well at the same timestamp; this does not establish well identity. The numerical preprocessing transformation remains unresolved. The original README documents processed column order and conditions alignment, but does not provide a complete well-to-column transformation map. Do not infer one from point equality.

The existing disputed GH1950_1treat workbook remains quarantined, leaving 636 trajectories in 12 original source experiment groups. The proposed leave-one-source-experiment-out plan holds all related workbooks together. Groups are original experiments, not independent patients. Plan not executed as a treatment model benchmark. No independent uncertainty interval can be inferred from aggregate historical metrics alone.

Reproduce from repository root with existing requirements:
```sh
python research/v0.11/longitudinal_audit.py --archive /path/to/Drug-Response-Dynamics-Model-Calibration-main.zip --inventory /path/to/OncoGenesis-v0.5-data-audit.zip --out report.json
python -m pytest -q research/v0.11/test_longitudinal_audit.py
```

Real-data audit ran locally; four fixture-only tests passed. No raw data published. Prior research remains unchanged. Full published model reproduction, independent uncertainty assessment, genomic inference and calibrated therapeutic digital twin remain incomplete.

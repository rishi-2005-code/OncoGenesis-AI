# v0.9 integration audit — 2026-12-15

Research-only, data acceptance milestone. No new treatment efficacy, genetic target, clinical safety or digital twin findings. Preserve prior results; do not silently replace their input manifests.

## Executed
- New GDSC compound annotation, 60,969 bytes, 621 unique IDs, 501 syntactically valid full InChIKeys (417 distinct), 120 missing. The matching response workbook has 295 unique drug IDs, all present in the annotation; 242 have full keys. 11,123 of 13,388 breast response rows are covered by these keys.
- New CRISPRGeneEffect.csv, 419,330,454 bytes, 1,150 model IDs, 18,443 genes, 20,443,404 finite entries, 766,046 missing, no infinities. All model IDs match Model.csv. Breast lineage: 51 models, 48 distinct nonmissing PatientID values, 908,979 finite of 940,593 entries. Missing values retained. These are coverage checks, not dependency findings.
- Official source catalogues: https://cellmodelpassports.sanger.ac.uk/downloads/gdsc and https://doi.org/10.25452/figshare.plus.25880521.v1. New files fingerprinted locally, publisher checksums not independently verified.
- Current expression and PRISM copies do not match prior fingerprints. The expression file is 167,362,560 bytes, 551 rows including one malformed short row, vs previous 460,868,099 bytes. Current PRISM 649,155 rows vs previously audited 701,004. Both quarantined from validated experiments; reason for change unknown. The earlier reports and manifests remain unchanged. Restore exact original files or authenticate new versions and document the differences before use.
- Exploratory structural parser QC on quarantined PRISM copy: RDKit 2025.09.4, split comma-separated SMILES, require all parsed full InChIKeys to agree for each batch ID, exclude any unresolved batch. 1,463 of 1,502 batches resolved; 273 candidate exact-key pairs, 116 unambiguous one-to-one pairs across full annotation. These are diagnostic counts on an integrity-failed copy, not an accepted chemical crosswalk. No drug identities, predictions or rankings published.

## Reproduce primary audit
```sh
python research/v0.9/integration_audit.py --data /path/to/original/files --out report.json
python -m pytest -q research/v0.9/test_integration_audit.py
```
Three local software tests passed. The code and test file Git blob IDs match the locally executed files. The audit records expected and actual hashes and rejects required mismatching files. The status for a newly uploaded file is local fingerprint continuity, not independent publisher authentication. Use require_match before any downstream use; legacy pipelines are not automatically changed by this additive module.
Raw data remain outside GitHub. Full cross-assay prediction evaluation, gene-level inference, and expression/CRISPR integration remain blocked by input recovery and verification. No claims of completed experimental validation.

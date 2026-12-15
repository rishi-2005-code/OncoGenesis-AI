# v0.8 — experimental reproducibility: LINCS inventory milestone

Research-only. No drug recommendations, new therapeutic-effect claims or validated digital twin.

## Executed
- FreeXL 2.0.0 successfully opened all seven original legacy XLS files. All seven matched the previously recorded SHA-256 fingerprints. Four worksheets per file; Data worksheets scanned for cell and compound IDs, cached GR values and explicit timepoint fields.
- 56,254 populated Data rows, all with finite numeric GR values; 2,782 lacked a cell or compound identifier as read (may include control rows; do not silently exclude or classify).
- LJP-8 through LJP-10 are replicate-level records, LJP-11 through LJP-14 summary-level records. Do not pool these as independent measurements. Six distinct complete cell IDs and 107 distinct complete compound-batch IDs per workbook. LJP-8 through LJP-13 explicitly record 72 hours; LJP-14 does not include a timepoint field.
- A second run reproduced the same inventory; three local software tests passed. No formula recalculation or raw-data publication. Dashboard renderer executed on the audit result and checked for expected counts.
- Three additional untreated-control conditions workbooks independently matched original Git blob fingerprints; see upstream_addendum.json. Total 22 selected upstream files authenticated across v0.7 and v0.8.

## Reproduce
Install the system FreeXL library (on Debian/Ubuntu: libfreexl1), then from the repo root:
```sh
python research/v0.8/lincs_inventory.py --data /path/to/original/files --manifest research/v0.4/dataset_manifest.json --out /path/to/inventory.json
python -m pytest -q research/v0.8/test_lincs_inventory.py
python research/v0.8/studio.py --report research/v0.8/lincs_inventory.json --out studio.html
```
The tests exercise error handling, numeric validation and manifest checks. Hosted fixture tests do not assert parsing of private real files. The real file read was executed locally.

## Scientific gates still open
- LINCS: review control/identifier semantics, assay-level metadata, overlaps and publisher-side checksums before harmonization.
- Raw reconciliation: the authors' README documents processed format and replicate alignment to conditions but not a complete well-to-column preprocessing crosswalk. Previous timestamp agreement remains valid; numerical reconciliation not completed.
- Published treated models and held-out evaluation: no new fits in this milestone; earlier control-only evaluation unchanged. Resolve source code review flags, replicate preprocessing and the conflicting conditions workbook before claiming reproduction.
- PRISM: require versioned GDSC Compound Annotation and independent structure identifier verification; no new prediction scores.
- OncoTwin: no new calibration; keep research-only evaluation contract and prior untreated baseline.
- Microscopy and genomic acquisition: official PanNuke source https://warwick.ac.uk/fac/sci/dcs/research/tia/data/pannuke/ and version-matched DepMap 24Q2 release https://doi.org/10.25452/figshare.plus.25880521.v1 (CRISPRGeneEffect.csv) identified, not downloaded or analyzed. GDSC Compound Annotation source https://cellmodelpassports.sanger.ac.uk/downloads/gdsc. HMS LINCS catalog https://lincs.hms.harvard.edu/db/datasets/.
- Independent review: review brief below; no external reviewer contacted or endorsement received.

## Independent reviewer brief
Request oncology, assay and biostatistics review of: source identities and licensing; control semantics and assay comparability; count preprocessing and experimental grouping; original model reproduction and leakage checks; effect estimates and uncertainty; explicit negative results; and limitations preventing patient-level claims. Supply public source citations, code revisions, aggregate audit reports and protocols, not private data unless authorized. Record reviewer comments and conflicts, and do not represent this checklist as peer review.

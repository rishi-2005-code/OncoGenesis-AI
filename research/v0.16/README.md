# v0.16 — measurement quality and independent validation preparation

Research-only. No clinical or therapeutic decisions. No outreach sent.

## Executed
Nine original files (archive, inventory, seven LINCS workbooks) match previous SHA-256 fingerprints. Reproduced v0.15 eligibility before fitting: 611 trajectories, including the three previously failed fits. GH1825: 47 eligible, 9 flagged by early median / anchor >10, one anchor below one; other groups: 564 eligible, zero flagged. Cached treatment time checked against date difference. Ratios use only the early observed window, but retrospective eligibility uses future coverage. Threshold selected after prior failure; descriptive, not a prospectively validated filter. Do not discard flagged traces or modify measurements without reviewing the original preprocessing record. No new fits, normalized correction, or causal attribution. GH1825 contributes 98.19% of the sum of v0.15 group curve MAEs; even the previous deletion summary excluding that group was negative.

LINCS: all seven Data sheets checked for exact cell-ID/label correspondence, 56,254 rows, 9,438 carrying the MCF10A comparator ID. One summary row has inconsistent KBR3 label for the ID usually labelled SKBR3. Flag, do not silently repair. Replicate and summary rows overlap; counts not independent. The published GRcalculator paper (https://pmc.ncbi.nlm.nih.gov/articles/PMC5655815/) describes the same seven datasets and nonmalignant breast epithelial comparison. Identity coverage is not assay equivalence or safety.

## Independent validation and acquisition gates
- Genomic association replication remains pending. Sanger documents separately processed institute-level CRISPR data at https://depmap.sanger.ac.uk/documentation/datasets/wg-crispr-knockout/ and expression at https://depmap.sanger.ac.uk/documentation/datasets/expression/. Use provenance and overlap checks before any independent-validation claim: merged Broad/Sanger resources are not independent by default. Require independent review of analysis scope, sample grouping, missingness, multiplicity and outcome definitions. No new genomic tests or target inference in this release.
- Annotated microscopy: official Warwick PanNuke source https://warwick.ac.uk/fac/cross_fac/tia/data/pannuke/ lists three folds and CC BY-NC-SA 4.0 research-only terms. Obtain images, masks, fold metadata, license and source fingerprint before intake; keep original folds intact, check overlap and report annotation limitations. Not downloaded or trained.
- Nonmalignant comparator: already present in original LINCS uploads, so do not require redundant downloads. Verify comparator annotation and source methodology before any comparison; no selectivity result.
- Preserve original workbooks and every historical report. Review the source preprocessing crosswalk and transformation provenance; do not silently repair labels, small denominators or conflicting conditions. Independent confirmation remains incomplete.

## Reproduce
Install root requirements and system FreeXL library. From repository root:
```sh
python research/v0.16/quality_audit.py --archive /path/to/archive.zip --inventory /path/to/inventory.zip --root /path/to/LINCS --out /tmp/qc.json
python -m pytest -q research/v0.16/test_quality_audit.py
node research/v0.16/render.mjs /tmp/studio.html
```
Five local fixture tests passed; local full input audit completed. The dashboard render was executed on committed aggregate reports in a JS runtime and six output checks passed; Node CLI and hosted checks still require verification. No browser end-to-end validation. The new software does not automatically change prior model pipelines. No raw files published.

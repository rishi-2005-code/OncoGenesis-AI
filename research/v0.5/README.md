# v0.5 experimental validation foundation

Research-only. v0.4 exploratory benchmark is preserved unchanged. No new scientific results are claimed in this release.

## Evidence gates

1. Main integration: v0.4 pull request #1 merged after hosted CI success.
2. Longitudinal data: acquire the authors' original data, pin source version, verify checksums and units, and document experimental replicate identities. Do not infer response timing from fixed endpoints.
3. LINCS: install research/v0.5/requirements.txt from the repository root, then run python -m oncogenesis.lincs_audit --data /path/to/original/files --out results/lincs_inventory.json. This inventories sheets after verifying the v0.4 manifest; it does not assign endpoint meaning or generate scientific results.
4. PRISM: freeze GDSC models before obtaining test outcomes; audit exact compound and cell identifiers, harmonize endpoint directions, report coverage and per-compound rank correlation. Shared cell lines are cross-assay validation, not an independent patient cohort.
5. Microscopy: acquire original PanNuke annotated folds. Avoid slide leakage; validate instance detection and classification with class-wise F1 and panoptic quality. Pixel-mask metrics are an initial software utility, not a trained detector.
6. Selectivity: verify comparable assay conditions and controls, retain both malignant and nonmalignant models and report missing comparisons. Cell-line measurements do not establish human safety.
7. Resistance/regrowth: require actual longitudinal observations, prespecified endpoints, independent replication and biological interpretation. Coverage audit alone does not establish mechanisms.
8. CRISPR: acquire a versioned DepMap release and review QC, missingness, provenance and model identity before any association analysis. No targets inferred from expression alone.
9. Digital twin: require real calibration measurements and disjoint held-out replicates; compare forecast error with a simple baseline. No treatment simulation or calibrated model is claimed.
10. Publication: document all exclusions, protocol versions, code/environment, uncertainty, multiplicity, negative findings, access permissions and external validation; obtain oncology/statistics review. No patient-level treatment recommendations or cure claims.

## Software
oncogenesis/evaluation.py contains exact-match external rank evaluation, pixel-mask scoring, longitudinal observation coverage, matched-context coverage and held-out forecast scoring. These are evaluation utilities, not completed scientific modules. Unit fixtures verify software only. Original data files remain outside GitHub.

# v0.10 — retrospective cross-assay validation

Research only; no clinical use. All eight inputs matched the recorded local SHA-256 fingerprints after explicit rematerialization of the original large uploads. This is continuity, not publisher-side authentication. The v0.4 predictor source is locked to its existing Git blob. Repeated v0.4 PCA-Ridge MAE: 1.0342039923653534 (12,068 held-out GDSC predictions).

## Executed method
Use exact, full InChIKey metadata matches, reject ambiguous one-to-many matches and inconsistent SMILES fields, match model IDs and CCLE names, require breast lineage in PRISM metadata and passing STR flags. Prefer MTS010 where available according to the original PRISM README; exclude unresolved duplicate pairs. Join patient-grouped out-of-fold GDSC predictions to PRISM AUC; no PRISM outcome was used to fit or tune the v0.4 predictor. Report per-compound Spearman correlations over the same nonconstant groups (minimum five models), aggregate across compounds, compare with fold-specific median and observed GDSC LN_IC50. This is a retrospective, exploratory comparison, not a preregistered confirmatory trial. Shared models are not independent patients; LN_IC50 and AUC are different assay endpoints. Fold-specific median is not a constant across folds; observed GDSC measurements are a reference, not a model. No confidence intervals or formal superiority claims for this cross-assay analysis.

859 matched pairs, 858 scored, 49 scored compound IDs, 20 shared models. Median correlation 0.10049 for PCA-Ridge, -0.02863 for fold median, 0.19549 for observed GDSC. Weak agreement; do not claim reliable external prediction. No compound-level ranks or raw data published.

Genomic CSV shape/identifier checks: 1,066 shared expression/CRISPR IDs, 47 shared breast-lineage IDs. No gene-effect inference or biological target ranking. Longitudinal therapeutic reproduction and digital twin calibration remain pending.

## Reproduce
Install the existing root requirements plus rdkit==2025.9.4. Local environment Python 3.13.5, numpy 2.3.5, pandas 2.2.3, scipy 1.17.0, scikit-learn 1.8.0. From repo root:
```sh
python research/v0.10/cross_assay_validation.py --data /path/to/original/files --out report.json
python -m pytest -q research/v0.10/test_cross_assay_validation.py
```
Optional --expression, --prism, --crispr accept alternative local filenames but still require original hashes. All eight checks precede use. Full local run and four software fixture tests passed. Hosted CI runs only fixture tests; no private files distributed.

# v0.14 — experimental evaluation

## Scope and reproduction

This release adds retrospective **short-window forecasting of processed cell-count measurements**, not a treatment model. It also aligns public expression and CRISPR measurements and reports missingness, without genetic target ranking or dependency inference. No clinical use. Prior results remain unchanged.

Run from the repository root with the existing pinned Python environment:

```bash
python research/v0.14/evaluation.py --archive /path/to/archive.zip --inventory /path/to/OncoGenesis-v0.5-data-audit.zip --expression /path/to/OmicsExpressionProteinCodingGenesTPMLogp1.csv --crispr /path/to/CRISPRGeneEffect.csv --metadata /path/to/Model.csv --out /tmp/evaluation.json
python -m pytest -q research/v0.14/test_evaluation.py
python research/v0.14/studio.py --current research/v0.14/results.json --previous research/v0.13/results.json --out /tmp/studio.html
```

Inputs must match the embedded SHA-256 fingerprints. Local execution checked five original files. The first 24 hours are used to construct the measurement forecasts; observations after 24 hours through 48 hours are used to score them. Values are normalized by the last observed count. The fixed window was chosen for this exploratory analysis, not prospectively registered. Twelve ambiguous-condition trajectories remain quarantined. Follow-up eligibility requires adequate observed future coverage; this is a retrospective inclusion rule, not a prospective prediction feature. All 636 remaining trajectories qualified. Leave-one-original-experiment-group-out scoring prevents the training median drift baseline from using held-out groups. Local linear extrapolation uses only the individual's observed history. Errors are averaged within trajectories, then within groups, then across groups equally. These are processed measurements, whose complete replicate-specific transformations have not been recovered. No mechanistic treatment model is fit or reproduced.

## Results and interpretation

- Persistence macro MAE 0.29114958; local linear 0.15016788; training median drift 0.13668646.
- Local linear improves over persistence in 11 of 12 original groups; deletion of one group summary at a time gives mean paired improvements from 0.12997499 to 0.15458734. This is sensitivity of fixed fold summaries, not a confidence interval or retraining.
- Joint genomic audit: 17 ambiguous Entrez identifiers in expression, all 34 corresponding columns excluded. 1,066 shared models, 18,404 unambiguous shared genes, 18,947,824 / 19,618,664 finite paired positions. Only 6 models have all shared measurements present. Breast-lineage subset: 47 models, 837,377 / 864,988 finite positions, one complete model. No missing-value imputation, target inference, or genetic dependency predictions.
- Cross-assay reliability investigation: literature comparison and interpretation of existing v0.13 summaries, not a new PRISM outcome run. The prior median correlation is 0.10049, compared with 0.19549 for measured GDSC reference. 200/2,000 resamples were undefined. Metric/endpoint differences, sample composition, overlapping biological models, and assay protocol differences are plausible limitations, not established explanations of the particular observed gap. No unconditional interval or direct comparative superiority claim.

## Published comparison

- Howard et al., *Quantification of long-term doxorubicin response dynamics in breast cancer cell lines to direct treatment schedules* (2022), https://doi.org/10.1371/journal.pcbi.1009104. Published study uses mechanistic population models and different experimental objectives. Our early-window normalized measurement error is not a reproduction of their model-selection or treatment-response results.
- Corsello et al., *Discovering the anti-cancer potential of non-oncology drugs by systematic viability profiling* (2020), https://pmc.ncbi.nlm.nih.gov/articles/PMC7328899/. Extended Data Fig. 5 uses Pearson correlations on matched dose-range AUC values across studies. Our historical analysis instead uses per-compound Spearman correlations for LN_IC50 and PRISM AUC on a smaller shared cohort. The reported correlations cannot be compared directly as like-for-like scores.
- *Reassessing pharmacogenomic cell sensitivity with multilevel statistical models*, https://pmc.ncbi.nlm.nih.gov/articles/PMC10583722/. Discusses measurement differences and prevalence of nonresponse as contributors to cross-study agreement. These are literature-supported hypotheses, not newly tested causes.

## Software verification and evidence limits

Five new local pytest checks passed for the analysis code; the Studio renderer was executed locally and its output checked for the expected aggregate values and table rows. Hosted CI is separate and must be checked. Browser end-to-end testing has not been performed. Dashboard displays current and historical evidence separately. No raw data are committed, no collaboration emails sent, no external review claimed. Future progress requires stronger independently specified evaluation and resolution of source preprocessing, not additional claims.

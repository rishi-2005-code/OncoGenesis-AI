# v0.15 — exploratory calibration and genomic association evaluation

Research-only retrospective analysis. No clinical use, treatment recommendations, optimization of treatment schedules, or biological target claims. Five input SHA-256 fingerprints verified; both data-backed analyses executed locally. The genomic originals were recovered from stored user uploads. Earlier reports remain unchanged.

## Longitudinal curve test

Reduced noninteracting two-component curve, not the full published mechanistic model. Origin is the first finite observation at or after the cached final-treatment time, within six hours. The cached elapsed time was checked against the treatment and first-image dates. Fit to available measurements in the next 48 hours; score later observations through 96 hours from the origin. The numerical bounds, windows and coverage criteria are exploratory choices, not published validated parameters. Per-trace calibration uses only the early observations and does not use source recovery labels. Later observations determine retrospective eligibility and are used only for scoring. No treatment variables or schedule comparisons. This is chronological within-trace evaluation, not independent experiment-group training/test separation. Macro-average errors equally across original experimental groups. Exclude 12 conflicting-condition trajectories, 18 untreated controls, 7 ineligible traces, and 3 numerical fit failures. The comparator is scored on the same 608 successfully fitted traces; performance on excluded/failed traces is not assessed.

Curve MAE 16.6901 vs persistence 2.8931; curve improves only 2/12 groups. GH1825 dominates the macro error, which is sensitive to normalization and large deviations; deleting each group summary in turn still leaves a negative mean improvement. Deletion range is descriptive, not a confidence interval. No model adoption or fitted parameter interpretation. The raw-to-processed transformation and full published-model reproduction remain incomplete. Do not use this reduced model for treatment prediction or inference about resistant cell populations.

## Genomic analysis

Exact cell-model and unambiguous Entrez IDs; exclude ambiguous gene columns. Among 47 shared breast-lineage cell models, retain one lexicographically first ModelID per patient identifier, yielding 45. Deterministic hash ordering with fixed prefix v015: splits 30 discovery and 15 evaluation identifiers; no identifier overlap. Same-gene expression and CRISPR effect associations use pairwise finite ranks with minimum 24 discovery and 12 evaluation observations. Two-sided approximate t-based rank-correlation tests; BH discovery adjustment at 0.05; Holm adjustment across the entire selected family in evaluation, treating undefined results as p=1 and requiring direction concordance. Of 17,505 discovery-testable genes, 10 meet the discovery criterion, 8 have matching direction, 3 meet the evaluation criterion. No individual gene names or effect estimates released. This is an exploratory split within one cell-line dataset, not independent external validation. Dependence across genes, subtype and other confounding, small samples, approximate p-values and retrospective design constrain interpretation. No causal genetic dependency, pathway mechanism, drug target or clinical inference established.

## Reproduce

Install existing pinned root requirements. From repo root:
```sh
python research/v0.15/analysis_v015.py --archive /path/to/Drug-Response-Dynamics-Model-Calibration-main.zip --inventory /path/to/OncoGenesis-v0.5-data-audit.zip --metadata /path/to/Model.csv --expression /path/to/OmicsExpressionProteinCodingGenesTPMLogp1.csv --crispr /path/to/CRISPRGeneEffect.csv --out /tmp/results.json
python -m pytest -q research/v0.15/test_analysis_v015.py
```
Five local software fixture tests passed; hosted CI tests software only. No raw data or collaboration emails sent. External review is still pending.

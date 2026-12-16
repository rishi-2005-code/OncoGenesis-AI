# v0.13 — statistical robustness and independent-review preparation

Research only. No clinical use, therapeutic rankings, new model selection or claims of superiority.

## Executed statistical work

Seven required inputs matched historical local SHA-256 hashes; the full original expression and PRISM inputs were recovered from stored uploads. CRISPR was not required for this analysis. The pinned v0.10 evaluator and v0.4 predictor were reused, with no PRISM outcome tuning. 12,068 historical predictions reproduced exactly. Reconstructed 859 matched pairs, 858 scored, 49 fixed eligible compounds, 20 shared patient identifiers.

Conditional sensitivity: resample the 20 identifiers jointly across compounds, with replacement (2,000 draws, seed 42). Weighted midrank correlation matches explicit replicated-row correlation. Fix the original eligible compound set and require at least three distinct observations and nonconstant ranks for every scored endpoint. 1,800 draws were valid; 200 undefined draws were excluded. Median PCA-Ridge correlation 0.1004902, central conditional quantiles 0.0123818 to 0.2435973. All 20 deletion checks defined; median PCA-Ridge correlations ranged 0.0363636 to 0.15. These are sensitivity analyses conditional on the fixed predictions and selected compound set, not confirmatory intervals or independent patient validation. Shared folds, assay endpoint differences, model selection, excluded resamples and unmodelled compound sampling limit inference. A qualified statistician should review any future confirmatory design before new outcomes are accessed.

Full data-backed run reproduced results exactly on repeat. Five software-only tests passed locally. Private paired data and raw inputs not published. Earlier reports unchanged.

## Reproduce

Install root requirements and rdkit==2025.9.4.
```sh
python research/v0.13/robustness.py --data /path/to/original/files --out report.json
python -m pytest -q research/v0.13/test_robustness.py
```
Optional --expression and --prism allow alternate local filenames, with unchanged hash requirements. No raw data in CI.

## Other review tasks

See preprocessing_review.md for a source-grounded review and remaining author questions. See collaboration.md for official contact channels, ready-to-send drafts and review tracking. No outreach sent, no independent review completed. Do not silently substitute internal review for external validation. No new longitudinal fits or preprocessing transformation claimed.

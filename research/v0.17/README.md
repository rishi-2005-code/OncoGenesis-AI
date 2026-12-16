# v0.17 — historical prediction scale sensitivity

Research only. No clinical use or therapeutic recommendations. This release reproduces the prior v0.15 reduced curve and persistence evaluation without changing fitting settings, data, exclusions or predictions. Both archive and inventory SHA-256 hashes were verified. All twelve prior group counts and MAEs matched exactly in the local replay. Four local fixture tests passed.

The new diagnostic re-expresses the same absolute prediction errors using the early-window median measurement as the denominator rather than the first measurement. This is a retrospective sensitivity analysis of the score, not model improvement. The two scales are not directly comparable. Under the original scale the curve and persistence macro MAEs are 16.690143352236486 and 2.8930908801299835. Under the alternative scale they are 0.5215173522585755 and 0.10167930400922208. GH1825 remains worse for the curve model (3.4964 vs 0.2266). In both analyses the curve wins only 2/12 groups. The model remains rejected for predictive use. No small counts corrected, no flagged traces discarded, no new therapeutic model fitted.

Reproduce from repository root with existing pinned requirements:

```sh
python research/v0.17/scale_sensitivity.py --archive /path/to/Drug-Response-Dynamics-Model-Calibration-main.zip --inventory /path/to/OncoGenesis-v0.5-data-audit.zip --out /tmp/scale-results.json
python -m pytest -q research/v0.17/test_scale_sensitivity.py
```

## External data

Official PanNuke page: https://warwick.ac.uk/fac/cross_fac/tia/data/pannuke/ . The official page lists all three fold ZIP links and research-only CC BY-NC-SA 4.0 terms. Direct download attempt in the working environment failed. No microscopy data acquired, trained or evaluated. Sanger's current CRISPR documentation distinguishes institute-specific and combined datasets; independence remains unverified. No new genomic validation and no outreach sent. No raw data published. Prior reports unchanged.

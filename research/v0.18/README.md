# v0.18 — OncoVision initial PanNuke foreground benchmark

Research only; not clinical diagnosis or treatment guidance.

## Data and provenance
All 21 uploaded ZIP wrappers were reconstructed in suffix order. The three resulting archives match the user-provided SHA-256 fingerprints exactly (700278966, 658846237 and 717973539 bytes). The hashes establish continuity with those local archives, not independent publisher authentication. Source: University of Warwick PanNuke, https://warwick.ac.uk/fac/cross_fac/tia/data/pannuke/ ; Gamper et al., PanNuke Dataset Extension, Insights and Baselines, https://arxiv.org/abs/2003.10778 . Dataset README specifies CC BY-NC-SA 4.0; retain attribution and research-only scope. No images, masks or derived model weights redistributed.

All three NPY array headers and declared payload lengths were inspected; 7901 patch records with 19 tissue categories, including 2351 breast patches. All tissue-label vectors read. Full image/mask payloads not scanned. The first 128 breast patches in each original fold were selected as a bounded exploratory sample. A total of 384 image-mask pairs read and inspected. 75 overlapping foreground-channel pixels across 9 sampled patches; background agreed with foreground union for all samples. No source annotations corrected. Exact RGB hashes distinct across all sampled patches; no patient or source-slide independence established.

## Baseline
Fit grayscale threshold by maximizing pooled binary foreground Dice on Fold 1 (threshold 146 in rounded mean RGB units). Fold 2 and Fold 3 evaluated without tuning. Foreground = union of the first five mask channels; overlap pixels retained, not classified. Fold 3 pooled Dice 0.7324076838857371, IoU 0.5777943543637862, mean patch Dice 0.7109627610178032. All-foreground comparator Dice 0.2873366421736263. No deep network, instance detection, cancer-cell classification, clinical accuracy or full-dataset generalization claim. Original folds separate, prefix sample not random or representative. The paper's instance panoptic quality is not directly comparable to this binary Dice score.

## Reproduce
From repository root, install existing pinned requirements, then:
```sh
python research/v0.18/pannuke_baseline.py --root /path/to/reconstructed/archives --out /tmp/pannuke.json
python -m pytest -q research/v0.18/test_pannuke_baseline.py
```
Expected local names: Fold 1.zip, Fold 2.zip, Fold 3.zip. Four local fixture tests passed. Hosted CI executes only software fixtures; no raw images in GitHub. Next steps: independently review overlap handling, full fold QC, slide-level leakage assessment, reproducible instance segmentation protocol and held-out evaluation. No outreach sent.

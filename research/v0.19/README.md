# v0.19 — full PanNuke QC and initial U-Net

Research only, not clinical diagnosis. All three reconstructed archives matched user-provided SHA-256 values; no new publisher authentication. PanNuke: Gamper et al., https://arxiv.org/abs/2003.10778 ; https://warwick.ac.uk/fac/cross_fac/tia/data/pannuke/ . Respect CC BY-NC-SA 4.0 and attribution. No raw images, derived arrays or weights committed.

## Real-data execution
All 7,901 original 256x256 image-mask pairs scanned. Full-resolution pixel validation found 4,318 overlapping class pixels across 575 patches and 162 background-inconsistent patches. Overlap labels are ignored for semantic metrics; background-invalid patches are excluded from the compact benchmark, not silently repaired. Exact RGB hashes unique across all three folds. No slide/patient identifiers in archive manifests; independent slide separation cannot be asserted. Original folds retained. Fold 3 was previously explored in v0.18 and is not a virgin external test.

The CPU-only U-Net uses 64x64 averaged RGB images and point-sampled masks, two epochs, seed 42, fixed architecture and weighted cross-entropy. Training 2,620 Fold 1 patches; evaluate Fold 2 (2,464) and Fold 3 (2,655), without using either for parameter updates. Test binary foreground Dice 0.629253, same-cohort same-resolution intensity reference 0.573591 (threshold fitted on Fold 1). Test neoplastic semantic Dice 0.413095; connective 0.071891; inflammatory, dead, epithelial zero. This weak multiclass model is not suitable for clinical or scientific inference about individual cells. All 19 tissues have foreground scores in the aggregate report. Tissue counts there are valid scored pixels, not independent samples.

Instance diagnostic: eligible first 128 breast patches of Fold 3, reduced 64px point-sampled original channel instance IDs, ambiguous pixels ignored, binary 4-connected components, IoU strictly above 0.5. Pooled binary PQ 0.155508 and detection F1 0.241100. This is not the official full-resolution PanNuke evaluation. Published HoVer-Net average mPQ 0.4629 and bPQ 0.6596 (Gamper et al., Table III); differences in resolution, subset, aggregation and protocol preclude direct numerical rankings. Original folds are not verified independent at slide level. No treatment or diagnostic effectiveness claims. No outreach sent.

## Reproduce
Use existing root dependencies plus CPU PyTorch 2.10.0 (local 2.10.0+cpu). Local Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0.

```bash
for i in 1 2 3; do
  python research/v0.19/full_qc.py --root /path/to/archives --out /path/to/work --fold "$i"
done
python research/v0.19/train_unet.py --root /path/to/work --epochs 2
python research/v0.19/instances.py --archive "/path/to/archives/Fold 3.zip" --compact /path/to/work
python research/v0.19/report.py --root /path/to/work
python research/v0.19/studio.py --report /path/to/work/results.json --out /path/to/work/studio.html
python -m pytest -q research/v0.19/test_vision.py
```

Six local software fixtures passed and the local dashboard rendered successfully with seven output checks. Hosted CI covers fixtures and aggregate dashboard rendering, not the licensed raw data or training. Next: obtain slide provenance, use higher resolution and adequately trained instance-aware baseline with independent review. Preserve historical reports.

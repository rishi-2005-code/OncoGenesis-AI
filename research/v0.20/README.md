# v0.20 — rare-category microscopy reliability

Research only, not for clinical use. This CPU experiment fine-tunes the v0.19 64×64 U-Net on the same locally prepared PanNuke cohort, preserving original folds and excluding the original 162 background-invalid patches. Existing compact arrays and initial weights were fingerprinted locally; the pinned v0.19 model source matched its Git blob. No new full-resolution archive scan, slide-level provenance or external dataset validation was performed. Earlier results remain unchanged.

## Method
Six fine-tuning epochs, 24 batches of 32 per epoch, seed 2020 plus epoch. Half the training batch is drawn uniformly; the other half is enriched for inflammatory (5), dead (6), and epithelial (5) labels. Sampling is with replacement. Weighted cross entropy plus foreground soft Dice, horizontal and vertical flips, ignore label 255. Only Fold 1 updates model weights. Fold 2 selects the checkpoint using the average of macro nuclear Dice and the target-class macro Dice. Checkpoint and optimizer state are saved atomically each epoch; resumption checks local input hashes and requested epoch count. Fold 3 is evaluated after checkpoint selection.

A second exploratory experiment adjusts relative class logits, not probabilities. On Fold 2, sample 256 pixels per eligible patch with seed 2021, exclude ignored labels, search a fixed offset grid with three coordinate passes. Selected offsets: +0.5 for inflammatory and dead; other categories unchanged. Evaluate this fixed adjustment on Fold 3. This is post-hoc development on a historically explored dataset, not a virgin test or clinical probability calibration.

## Results
All three previously zero-Dice target classes have nonzero Dice after adjustment: inflammatory 0.235742, dead 0.012515, epithelial 0.226856. Foreground Dice 0.680426 vs 0.629253 in v0.19. Five-category macro Dice 0.176345 vs approximately 0.0970. Unadjusted fine-tuned macro Dice 0.177236; adjustment trades connective/neoplastic performance for rare-category recall. Dead precision 0.009257 and recall 0.019312, so this remains an inadequate model. No claim of statistical superiority, reliable classification, instance improvement or biological inference. The confusion matrices in summary.json are actual aggregated measured counts; class order is explicitly recorded. Metrics are derived from these counts. No raw data or trained weights published.

## Reproduce
Install root requirements plus CPU torch==2.10.0 (as in existing research CI). Recreate v0.19 compact files and initial checkpoint with the pinned v0.19 commands. Then:
```sh
python research/v0.20/rare_train.py --root /path/to/v019/work --base research/v0.19/train_unet.py --checkpoint /path/to/v019/work/unet_local.pt --out /path/to/v020/work --epochs 6
python research/v0.20/adjust_logits.py --root /path/to/v019/work --base research/v0.19/train_unet.py --checkpoint /path/to/v020/work/best.pt --out /path/to/v020/work/adjustment.json
python -m pytest -q research/v0.20/test_rare_train.py research/v0.20/test_adjust_logits.py
```
Eight local software tests passed. The existing root CI includes the complete suite and installs pinned CPU PyTorch; no tests disabled or workflow duplicated. Hosted CI does not execute private/licensed training data. PanNuke license and attribution remain as documented in v0.19. Future work needs full-resolution training, rare-category annotation review and genuinely independent evaluation. No collaboration outreach sent.

# v0.22 — Native-resolution automatic nuclei detection and classification

Research only. Preserve v0.21 as the reference-boundary classifier. Neither new experiment is reliable enough for diagnostic use or to replace that baseline.

## Experiments actually executed
All three original PanNuke archive hashes matched the user-provided fingerprints. Native resolution 256x256: 123 training patches (including rare-category enrichment), 38 validation and 38 historically explored test patches; all 19 tissue categories in each fold. Reproducible sampled indices and measured aggregate counts are in summary.json. Two-head compact U-Net predicts foreground and instance seeds; watershed separates predicted instances. Two CPU epochs, 6 candidate threshold pairs per epoch selected only on Fold 2. Refitted v0.21 classifier applied to predicted boundaries. IoU strictly >0.5, ambiguous pixels ignored for matching. Fold 3 binary pooled PQ 0.192552, detection F1 0.265193; 288 TP, 847 FP, 749 FN. End-to-end category F1 0.075534, 0.284746, 0.168816, 0.025974, 0.119565 in neoplastic/inflammatory/connective/dead/epithelial order. Not official PanNuke reproduction; small tissue-stratified cohort, no patient/slide provenance, no independent test. No GPU available locally (CPU PyTorch 2.10.0); CUDA option is implemented but untested. Stronger learned classifier features and full-cohort GPU training remain future work.

Separate reference-boundary specialist experiment: v0.21 baseline confusion matrix reproduced exactly. Two binary HGB specialists trained on dead and epithelial classes, selection on Fold 2 only. Dead F1 0.459078 vs 0.444444; epithelial recall 0.637020 vs 0.573363, but epithelial F1 and overall accuracy declined. Do not replace v0.21. Results are summarized from actual aggregate counts; original local reports and detector checkpoint fingerprints recorded. No raw data or model weights published.

## External validation
Provenance gate checks supplied canonical patient and slide IDs and exact hashes for cross-split overlap; cannot establish independence by itself. Original PanNuke archives lack slide IDs. Lizard includes PanNuke-derived material (https://pmc.ncbi.nlm.nih.gov/articles/PMC10968356/); NuCLS includes TCGA breast images and may overlap PanNuke (https://huggingface.co/datasets/MedOtter/NuCLS/blame/main/README.md). Neither is accepted as an independent five-class test without source-level reconciliation and reviewed taxonomy mapping. No external data evaluated. Require independent provenance verification, near-duplicate audit and pathology label review.

## Reproduce
Use root dependencies (including scikit-image 0.26.0) and pinned CPU PyTorch 2.10.0, or compatible CUDA PyTorch for an untested GPU execution. From repo root (replace paths with local data):
```bash
ARGS=(--archives /path/to/pannuke --compact /path/to/v019 --features /path/to/v021 --previous research/v0.21/nucleus_classifier.py --out /path/to/v022)
python research/v0.22/native_pipeline.py "${ARGS[@]}" --fold 1 --per-tissue 4
python research/v0.22/native_pipeline.py "${ARGS[@]}" --fold 2 --per-tissue 2
python research/v0.22/native_pipeline.py "${ARGS[@]}" --fold 3 --per-tissue 2
python research/v0.22/native_pipeline.py "${ARGS[@]}" --epochs 2 --device cpu
python research/v0.22/specialists.py --features /path/to/v021 --previous research/v0.21/nucleus_classifier.py --out /path/to/v022/specialists.json
python -m pytest -q research/v0.22
```
Nine local software tests passed; existing root workflow executes them without disabling checks. Hosted CI verifies software only. PanNuke CC BY-NC-SA 4.0; retain attribution. No outreach sent.

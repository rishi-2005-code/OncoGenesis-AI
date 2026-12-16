# v0.21 Reference-boundary nucleus classification

Research experiment only. Not a diagnostic system, not an end-to-end detector. This is a different task from v0.20 semantic segmentation; comparing its instance F1 with pixel Dice as an improvement is invalid.

## Protocol and results
The verified original PanNuke archives and v0.19 compact eligibility manifests are used. Each supplied annotated nucleus boundary yields 43 geometric, colour and local image-context features; its type/instance ID is not a feature. Overlapping pixels are excluded from the instance region. Original folds: 63,218 training, 59,775 validation, 66,606 test instances. Three histogram gradient boosting candidates with weight exponents 0, 0.5 and 1 are trained on fold 1; selection maximizes minimum class F1, then macro F1 on fold 2. Selected exponent: 0.5. Fold 3 has been examined in previous experiments and is not an untouched external set.

Test accuracy 70.2534%, macro F1 63.2335%, minimum class F1 44.4444%. Majority reference accuracy 42.6838%, macro F1 11.9660%. The fixed-prediction patch bootstrap is descriptive, not patient/slide-level inference.

The selective experiment independently refits the chosen classifier, verifies the complete test confusion matrix reproduces, and selects class-specific score thresholds on validation only. It targets empirical 80% validation precision with at least 50 accepted predictions per class. On fold 3 it accepts 45,938/66,606 predictions (68.9698%) at 81.2748% accepted accuracy. Dead category accepted precision is 69.2771% and recall including abstentions is 10.8798%. The target does not transfer to every class; reliability is NOT established. Raw model scores are not calibrated probabilities.

## Reproduce
Use the existing pinned root dependencies. Preserve original archive names, and regenerate or retain verified compact manifests from v0.19. From this directory:
```bash
for f in 1 2 3; do
  python nucleus_classifier.py --archives /path/to/original/archives --compact /path/to/v019/work --out /path/to/v021/work --fold "$f"
done
python nucleus_classifier.py --out /path/to/v021/work --fit
python selective.py --root /path/to/v021/work
python -m pytest -q test_nucleus_classifier.py test_selective.py
```
The JSON reports are actual measured aggregate results, compact-serialized without changing values. Seven local software tests passed. CI exercises software fixtures, not the full research experiment. No raw data, extracted feature arrays or model weights are redistributed. Respect PanNuke CC BY-NC-SA 4.0 and original attribution. Future work: full-resolution instance-aware detection and independently reviewed, slide-separated external evaluation. No clinical use or treatment guidance.

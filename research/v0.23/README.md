# v0.23 — memory-bounded native-resolution Mac/CUDA trainer

Research only. A new residual multi-head network predicts foreground, seeds and six pixel types (background plus five nuclear classes), then combines watershed instances with learned type scores. It is not HoVer-Net or CellViT. 410,408 trainable parameters. Group normalization for small batches, class-weighted loss, rare-patch enrichment, overlap ignore, Fold 2-only checkpoint selection by end-to-end class macro F1. All original folds preserved, no external/slide-level validation.

## Verified and unverified
Three CPU software tests passed. A local CPU smoke step on the first two actual v0.22 Fold 1 sample patches (not an independent test) produced finite loss 3.1315290927886963, completed one optimizer update and instance evaluation. This is an execution check only; no full-data model training, accuracy improvement or Mac/CUDA execution claimed. GPU unavailable in local runtime. Full cache preparation not executed in this release. Existing historical results remain unchanged.

## Apple Silicon setup
Use a native arm64 Python 3.13 environment on a compatible macOS (check official PyTorch MPS support https://docs.pytorch.org/docs/stable/notes/mps.html). Install dependencies from repository root:
```sh
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pip install torch==2.10.0
python research/v0.23/mac_train.py smoke --device mps
```
If MPS unavailable or smoke fails, stop and diagnose; CPU and CUDA are explicit alternatives. Do not disable memory safeguards. CUDA requires a compatible PyTorch installation. Original archives must be named Fold 1.zip, Fold 2.zip, Fold 3.zip, as in the verified user originals. If absent, recover from backup or official PanNuke source. No raw data or trained weights published.

Prepare original-resolution arrays using streaming decompression and memory-mapped cache (~3.6 GB decimal across three folds, plus archives and environment). Allow at least 15 GB free disk as a planning allowance. Use external SSD for data if needed. Archive SHA-256 checked and original image hashes recorded; invalid background patches excluded and ambiguous pixels masked. No original annotations changed. Do not delete archives.

```sh
for f in 1 2 3; do
  python research/v0.23/mac_train.py prepare --archives "$HOME/Downloads" --cache "$HOME/OncoVision-cache" --fold "$f" || break
done
caffeinate -i python research/v0.23/mac_train.py train --cache "$HOME/OncoVision-cache" --out "$HOME/OncoVision-run" --device mps --epochs 10 --batch-size 2
```
Start with batch size 1 instead if needed (before training begins). Resume uses exact same device, epoch count, batch size, PyTorch version and data manifests; rerun the same training command. An incomplete preparation directory is never treated as complete. Epoch-level checkpoints preserve the current and selected models atomically. Keep local results.json, best.pt, resume.pt and logs. A new experiment needs a new output directory; do not select further hyperparameters based on Fold 3. Training time and memory depend on hardware, thermals and operators; MPS support is unverified until the user's smoke test succeeds.

Software checks: python -m pytest -q research/v0.23 . Root CI retains CPU PyTorch and all historical tests. No clinical use. PanNuke CC BY-NC-SA 4.0 and attribution retained.

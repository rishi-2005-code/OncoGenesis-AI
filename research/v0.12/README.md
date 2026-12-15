# v0.12 — aggregate evidence reliability

Research only. The seven input reports are pinned by Git blob IDs in manifest.json. The audit was executed against the actual committed JSON reports retrieved from the repository. All 15 checks passed; five intentionally corrupted copies were rejected in a JavaScript execution environment. No original experimental observations were reprocessed in this release. No new predictions, treatment models or clinical conclusions.

## Findings

- The previously reported internal PCA-Ridge relative MAE reduction is 2.129%, with a conditional difference interval crossing zero.
- The three untreated-control group summaries have baseline-minus-logistic MAE differences of 7.1045, -5.7558 and 8.4752. Two of three groups improve. The mean is 3.2746. Removing one existing fold summary at a time yields means between 0.6743 and 7.7898. This is descriptive sensitivity, not new fitting, independent validation or a confidence interval.
- The cross-assay result contains 858 scored pairs across 49 compounds and 20 models. PCA-Ridge median Spearman correlation is 0.10049. A valid dependence-aware uncertainty interval cannot be recovered from these aggregate summaries. The report explicitly records null instead of inventing one.
- The historical reports agree on expression coverage, restored fingerprints, chemical metadata counts and longitudinal split accounting. LINCS has 56,254 recorded rows, of which 2,782 lack identifiers as read. Replicate and summary rows are not independent.

## Run

Requires Node.js 22. No external packages or private data.
```sh
node research/v0.12/run.mjs
node --test research/v0.12/evidence.test.mjs
```

The runner checks exact Git blob hashes of all seven historical reports before analysis. The committed test suite includes reproduction of the aggregate result and five negative tests. The command-line runner and hosted tests are separate from the executed JavaScript audit; check CI for their status. No previous scientific files are overwritten.

## Remaining evidence requirements

The most urgent next scientific step is independent review of the raw-to-processed longitudinal transformation and a pre-specified, grouped validation protocol. The cross-assay benchmark requires access to its paired observations and a justified dependence-aware uncertainty method before inferential conclusions. Existing data coverage does not demonstrate therapeutic efficacy, safety, resistance mechanisms, genetic dependencies or a calibrated digital twin.

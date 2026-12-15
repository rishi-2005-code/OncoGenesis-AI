# Data acceptance audit — 2026-12-15

Research-only; no therapeutic or clinical conclusions.

## Longitudinal source
Howard et al., PLOS Computational Biology (2022), https://doi.org/10.1371/journal.pcbi.1009104.
Authors' repository: https://github.com/brocklab/Drug-Response-Dynamics-Model-Calibration.
User-uploaded archive SHA-256: 446f953856e17e21998fb49d55a413ed7f22b142956b4488115a4f50946e4fff.
Archive CRC check passed. 387 non-metadata files, 190 distinct content hashes; 151 XLSX files, 227 MATLAB scripts, 6 MAT files, 2 READMEs and 1 gitignore. All 64 earlier individual MATLAB/longitudinal uploads matched archive members byte-for-byte. The source publication identifies the authors' repository; upstream revision and per-file checksums have not yet been matched independently.

| Cell line | Workbook pairs | Replicate trajectories | Recorded numeric values |
|---|---:|---:|---:|
| BT474 | 24 | 228 | 65886 |
| MCF7 | 24 | 228 | 54854 |
| MDA-MB-231 | 21 | 192 | 52893 |
| Total | 69 | 648 | 173633 |

141245 values at or after the final-treatment time recorded in the standard conditions workbook. No negative counts, internal missing values, invalid recovery labels, non-increasing time axes or unexpected numeric replicate columns detected in the selected pairs. The alternative GH1950_1treat_conditions_v2.xlsx was not used and requires review. First-sheet cached numeric values were read; condition formulas were not recalculated. Counts are processed measurements/estimates, not necessarily individually enumerated cells. Raw-to-processed reconciliation remains pending.

## PRISM secondary screen
Uploaded metadata: 588 rows. Uploaded dose-response parameters: 701004 rows, 481 distinct depmap_id field values, 1502 distinct broad_id field values, all 701004 AUC values finite. HTS002 602495; MTS010 64203; MTS006 33472; MTS005 834. STR-pass breast subset: 31703 response rows across 22 response model identifiers, all with finite AUC. Metadata includes 26 STR-pass breast identifiers. These are raw row counts before repeat-screen or drug-batch resolution, not unique compounds or independent tests. Cross-assay identifier mapping and endpoint harmonization are pending; no external prediction performance claimed.

## Boundaries
No raw spreadsheets, MATLAB source or other original data republished here. No synthetic data used in reported counts. No newly fitted models, confirmed response-speed or selectivity findings, trained microscopy detector, or clinical claims. This is a data acceptance milestone, not final scientific validation. The detailed local audit package includes per-file SHA-256 and inventories. 

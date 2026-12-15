# Longitudinal preprocessing — source review (internal, not independent)

Primary source: Howard et al., PLOS Computational Biology 18(3), e1009104, published 2022-03-31. https://doi.org/10.1371/journal.pcbi.1009104
Pinned authors' repository: https://github.com/brocklab/Drug-Response-Dynamics-Model-Calibration/tree/d854c6524c0a65d705924bc2f9ff69e1c3fee1b8

## Source-supported findings

The paper's Image analysis and Data normalization sections describe experiment-specific image analysis settings, quality-based truncation and corrections for certain media-handling discontinuities. The README documents processed column order and conditions alignment. This updates the earlier internal characterization: a published normalization methodology exists, but the exact per-replicate provenance needed to reproduce every processed series is not established by our audit.

The v0.11 numerical audit found 0/648 complete trajectories directly equal to a single raw-well series; that is compatible with preprocessing and does not prove incorrect data. All 69 workbook time grids matched raw timestamps. These are prior findings, not a new reanalysis of the archive.

## Source code review

At the pinned revision, Leave_One_Out_Validation_vary_t_r.m (blob c74b3f169bcc838fc5658d366c1c387857af4421):
- Line 23 uses worksheet 4 for the first death-only parameter array; commented predecessor at line 14 uses worksheet 8. Ask authors to confirm intended sheet.
- Line 262 stores a Model 3 delay summary in the Model 2 parameter array. Ask authors to confirm intended assignment.
Neither issue was patched or experimentally verified as an error. Source author clarification is needed.

## Independent review request

Request the raw-well-to-processed-column crosswalk, replicate-specific exclusions and normalization records, and the intended authoritative source revision for the disputed conditions workbook. Request clarification on the two script lines and whether original validation inputs include information available only after observation. Do not infer missing transformations or treat recovery labels as prospective inputs.

Reviewer should record source revision, inspected artifacts, findings, unresolved issues, conflicts of interest, and whether claims are reproducible. Independent review and author response are pending; no endorsement or external communication has occurred.

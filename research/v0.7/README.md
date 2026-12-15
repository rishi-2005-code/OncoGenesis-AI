# v0.7 — source verification and control-only validation

Research-only, retrospective. No clinical or treatment efficacy claims. This release is additive; prior modules and reports are unchanged.

## Reproduce
From repository root, install requirements.txt and execute:
```sh
python research/v0.7/source_validation.py --archive /path/to/Drug-Response-Dynamics-Model-Calibration-main.zip --manifest research/v0.7/upstream_manifest.json --prism /path/to/secondary-screen-dose-response-curve-parameters.csv --out /path/to/report.json
python -m pytest -q research/v0.7/test_source_validation.py
```
Original data not redistributed. Upstream blob fingerprints were fetched from the authors' official GitHub at the pinned revision in the manifest and matched to 19 archive members; other archive members and databases are not independently authenticated. The original publication (Howard et al., PLOS Computational Biology, 2022, https://doi.org/10.1371/journal.pcbi.1009104) identifies that repository.

## Observed results
12 raw experiment time axes matched all 17,797 processed timestamp entries in 69 workbooks at 1e-6 hour tolerance. Raw counts were not reconciled numerically: the processed counts include transforms requiring review. First-sheet cached XML values, no recalculation. The disputed GH1950_1treat condition remains quarantined from model fitting.

Untreated control baseline only: three authenticated control workbooks (18 trajectories), leave-one-source-experiment-out, fit a shared continuous normalized logistic model on the other two groups; compare to persistence of the initial count. The 230 hour common window was selected based on follow-up availability. Equal replicate contribution to training objective; equal replicate and experiment weighting for MAE. Only test initial counts used to normalize, later observations used for scoring. Results are exploratory and not the original MATLAB Euler model or full published treatment-response analysis. Three groups are insufficient for robust uncertainty or clinical inference. One fold is worse than persistence. No simulated data reported as experimental results.

## Blockers and source review
- MATLAB and Octave unavailable locally. Original authenticated Leave_One_Out_Validation_vary_t_r.m line 23 reads model_1_death_only_parameters from sheet 4, apparently inconsistent with calibration workbook order; line 262 assigns a model 3 recovery-delay mean to the model 2 array. These are review flags, not verified corrected reproductions. The script also uses recovery labels to stratify, which requires care when evaluating unseen outcomes.
- LINCS: xlrd 2.0.1 installation failed, original seven workbooks not parsed. Existing inventory interface retained. Official dataset index https://lincs.hms.harvard.edu/db/ confirms the file names.
- PRISM: 701,004 rows, 1,502 batch IDs, each has one consistent nonempty SMILES string. String consistency is not structure validation. GDSC fitted spreadsheet does not provide an equivalent structure ID, so external prediction scoring is blocked pending a versioned, reviewed chemical crosswalk. Official PRISM https://depmap.org/repurposing/.
- DepMap release identity https://doi.org/10.25452/figshare.plus.25880521.v1 and Sanger https://cellmodelpassports.sanger.ac.uk/downloads/gdsc confirmed as sources; publisher checksums unavailable in this run.
- OncoTwin: retain disjoint group scoring and calibration contract; the control-only baseline tests one component, not a calibrated therapeutic digital twin.

Five local software tests passed; repeated archive analysis identical. Tests use clearly marked fixtures only. Hosted CI uses no private data; it tests software, not scientific validity.

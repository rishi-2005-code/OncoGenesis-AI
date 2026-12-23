# Grouped split audit

Define the independent experimental unit before fitting: patient for patient-derived images; cell line for drug-response experiments intended to generalize to unseen lines. Assign all observations of a unit to one partition before augmentation or preprocessing fitted on data.

Audit overlap of group identifiers across training, validation and test sets. Fit imputation, scaling, feature selection and calibration only on training data inside each fold. Preserve dataset version, identifier mapping and random seed; record unmatched identifiers separately rather than silently dropping them.

For unseen-drug evaluation, use a separate drug-grouped protocol. Repeated cell-line/drug pairs require explicit handling. A zero-overlap check is necessary but does not establish clinical generalization.

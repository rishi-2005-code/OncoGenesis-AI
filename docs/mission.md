# Core research mission

1. Identify and characterize malignant cells and masses using authentic measured data. The WDBC benchmark is mass-level classification, not individual cell segmentation. Future pathology work requires annotated cell images and external validation.
2. Evaluate therapeutic effectiveness: measured cell viability, dose response, selectivity relative to nonmalignant controls and independent replication. GDSC/DepMap/PRISM are preclinical sources; in vitro sensitivity is not patient efficacy.
3. Investigate speed and durability: distinguish laboratory time-to-effect measured in longitudinal assays, clinical time to documented response (with treatment initiation, assessment schedule, censoring and response criteria), and sustained remission/recurrence. A fixed-time IC50 cannot establish time to kill or time to cure. Never infer cure from short-term response.

Only authentic, traceable datasets are allowed for scientific findings. Synthetic fixtures may test software behavior only; exclude them from scientific reports. Freeze data releases and protocol, audit leakage, report uncertainty and negative findings, validate on independent cohorts, and seek oncology and biostatistics review. Do not make treatment or dosing recommendations. Research use only.

## Dataset registry

- UCI WDBC, DOI https://doi.org/10.24432/C5DW2B, Wolberg, Mangasarian, Street and Street; CC BY 4.0, authentic measurements via scikit-learn bundled copy; 569 samples. Executed locally.
- Sanger GDSC: https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/ — fixed-time dose-response experiments; download pending.
- Broad DepMap and PRISM: https://depmap.org/portal/data_page/ and https://depmap.org/repurposing/ — molecular profiles and preclinical drug screening; access and mapping pending.
- NCI GDC: https://gdc.cancer.gov/clinical-data-table — clinical follow-up and treatment fields; verify completeness, permissions, endpoint definitions and cohort eligibility before modelling. Not yet acquired.

# Research protocol draft — freeze before real-data modelling

## Question
Does fixed per-drug transcriptomic ridge regression improve held-out breast cancer cell-line ln(IC50) prediction versus the training-only drug median? This is a known-compound, unseen-cell-line prediction task, not new-drug discovery or patient response prediction.

## Sources
- GDSC2 release 8.5, 27 Oct 2023: https://cog.sanger.ac.uk/cancerrxgene/GDSC_release8.5/GDSC2_fitted_dose_response_27Oct23.xlsx
- GDSC documentation: https://depmap.sanger.ac.uk/documentation/datasets/drug-sensitivity/
- DepMap: https://depmap.org/portal/data_page/
- PRISM: https://depmap.org/repurposing/
- Prior literature: https://doi.org/10.1038/s41467-025-56827-5 and https://pmc.ncbi.nlm.nih.gov/articles/PMC7862690/

## Primary analysis
Filter GDSC2 to breast cancer, use fitted LN_IC50, aggregate duplicate COSMIC ID and GDSC drug ID pairs with the median. Audit unmatched IDs, aliases, exclusions and assay coverage. Use molecular features sourced independently of drug responses. Five-fold GroupKFold by cell ID; median imputation and standardization fit only on training data. Audit related cell lines and group by family if required. Fixed Ridge alpha=10, at least 10 training pairs per drug in each fold. Primary metric paired pooled MAE improvement; secondary per-drug MAE and Spearman correlation. Cell-cluster bootstrap conditional on fixed OOF predictions excludes training uncertainty. Report coverage, negative findings and training variation before publication.

## External validation (pending)
Freeze models and inclusion criteria before accessing validation responses. Audit cell and compound mapping; keep external-only families where possible. GDSC ln(IC50) and PRISM viability/AUC differ in assay protocols and scales. Do not pool raw labels. Assess prespecified per-compound rank correlations and direction concordance; report selection bias. Novel compound prediction needs a separate leave-compound-out model. Selectivity, clinical exposure, mechanism, safety and independent lab validation are required before therapeutic claims.

## Publication gate
Audit provenance and permissions; freeze protocol; use real data; compare stronger baselines; report uncertainty, null and negative findings; establish novelty against prior work; seek oncology and biostatistics review. Do not infer cure from preclinical predictions. No patient data without relevant ethics and privacy approvals.

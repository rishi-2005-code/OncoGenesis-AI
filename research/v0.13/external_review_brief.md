# OncoGenesis AI — external methodology review brief

Prepared 2026-12-16. Review snapshot: [95a10f6](https://github.com/rishi-2005-code/OncoGenesis-AI/tree/95a10f6c35550255e61fc434183a56ac41af7343). Research-only student project; no clinical use or validated treatment recommendations. No external reviewer has agreed to participate.

## Evidence for review

| Analysis | Observed result | Important limitation |
|---|---|---|
| Longitudinal correspondence | 69 processed workbooks aligned to 12 original experiment groups; 0/648 trajectories exactly match a single raw well | Published preprocessing exists; per-replicate mapping remains unresolved |
| Group separation | 636 eligible trajectories, proposed 12 source-group folds | Plan only; no new treatment-model fitting |
| GDSC/PRISM retrospective benchmark | 858 scored pairs, 49 compound identifiers, 20 patient identifiers; median Spearman 0.10049 | Weak agreement; shared cell models and distinct assay endpoints |
| Fixed-prediction robustness | 1,800/2,000 valid resamples; conditional central quantiles 0.01238–0.24360; all 20 deletion checks valid | Not a confirmatory confidence interval; incomplete draws excluded, retraining and compound uncertainty not addressed |

All nine post-merge software CI workflows at the review snapshot passed as checked on 2026-12-16. Software testing is not scientific validation.

## Questions for reviewers

1. Source authors: Is the raw-well-to-processed-column mapping and per-replicate normalization/exclusion record available? Please clarify the authoritative conditions file and the apparent worksheet and array-assignment discrepancies at lines 23 and 262 of the pinned original validation script.
2. Independent cancer systems biology reviewer: Are the existing experimental endpoints and grouping scientifically appropriate for the narrow research questions? What assumptions or interpretations must change before proceeding?
3. Independent biostatistician: Please assess the conditional resampling design, missing/undefined resamples, dependence across shared cell models and compounds, and propose an independent confirmatory design. Please specify the necessary evidence and analysis restrictions before new outcomes are examined.

## Reproducibility materials

- [Preprocessing source review](https://github.com/rishi-2005-code/OncoGenesis-AI/blob/95a10f6c35550255e61fc434183a56ac41af7343/research/v0.13/preprocessing_review.md)
- [Longitudinal audit and limitations](https://github.com/rishi-2005-code/OncoGenesis-AI/tree/95a10f6c35550255e61fc434183a56ac41af7343/research/v0.11)
- [Cross-assay evaluation](https://github.com/rishi-2005-code/OncoGenesis-AI/tree/95a10f6c35550255e61fc434183a56ac41af7343/research/v0.10)
- [Statistical robustness and reproduction instructions](https://github.com/rishi-2005-code/OncoGenesis-AI/tree/95a10f6c35550255e61fc434183a56ac41af7343/research/v0.13)
- Original source: Howard et al. (2022), https://doi.org/10.1371/journal.pcbi.1009104. Original repository revision d854c6524c0a65d705924bc2f9ff69e1c3fee1b8.

## Review status

| Workstream | Status | Required next evidence |
|---|---|---|
| Original-source clarification | Draft prepared; not sent | Author response or documented source artifact |
| Independent oncology methodology review | Draft prepared; not sent | Consenting reviewer, dated feedback and reviewed revision |
| Statistical review | Referral requested in draft only; not sent | Consenting qualified reviewer and written methodological assessment |

Record review scope, reviewer consent, reviewed commit, conflicts of interest, findings and action items. Do not publish private correspondence without permission. No claim of institutional collaboration, independent validation, or endorsement until supported by evidence. Do not distribute raw data without appropriate rights.

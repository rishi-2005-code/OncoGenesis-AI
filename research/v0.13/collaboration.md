# Collaboration and review packet

Status: prepared; no researcher contacted, no agreement or endorsement obtained.

## Official contacts

- Original-source clarification: Prof. Amy Brock, University of Texas at Austin. amy.brock@utexas.edu — https://experts.utexas.edu/amy_brock
- Independent cancer systems biology review: Cancer Systems Biology Laboratory, IISc Bengaluru. mkjolly@iisc.ac.in — https://be.iisc.ac.in/~mkjolly/contact/
- Independent computational oncology review: ACTREC, Tata Memorial Centre, Department of Digital and Computational Oncology. digitalcomputonco.dept@actrec.gov.in — https://actrec.gov.in/departments/digital-and-computational-oncology
- Request referral to a biostatistician through the independent departments; no reviewer assigned.

## Draft message to original authors

Subject: Clarification of longitudinal cell-count preprocessing for reproducibility research

Dear Professor Brock,

I am working on a student-led, research-only computational oncology project, OncoGenesis AI. I am reviewing the data and code accompanying Howard et al. (2022), DOI 10.1371/journal.pcbi.1009104. Our audit matched all 69 processed workbook time grids to the raw experiments, but we have not established exact replicate-level count transformations.

Would you be willing to clarify whether a raw-well-to-processed-column mapping and per-replicate preprocessing records are available? We also noticed two apparent discrepancies at lines 23 and 262 in Leave_One_Out_Validation_vary_t_r.m at revision d854c65, and would appreciate confirmation of the intended version. We have not modified the original code or claimed full reproduction.

The project is at https://github.com/rishi-2005-code/OncoGenesis-AI. Thank you for making your research resources available.

Kind regards,
Risheet Nath Jha

## Draft message to independent reviewers

Subject: Request for scientific methodology review — student computational oncology project

Dear Research Team,

I am developing OncoGenesis AI, a student-led research-only software project using publicly available preclinical cancer datasets. The project includes provenance checks and retrospective drug-response benchmarks; it does not provide clinical recommendations. Our current cross-assay prediction correlation is weak, and longitudinal preprocessing reconciliation remains incomplete.

Would your group be open to a brief methodological review, or able to refer me to a computational oncology researcher and biostatistician? I would value feedback on experimental grouping, endpoint comparability, uncertainty, reproducibility and appropriate scientific claims.

Repository: https://github.com/rishi-2005-code/OncoGenesis-AI

I can provide a concise reproducibility packet and aggregate results. No patient records or private raw files would be shared without authorization.

Kind regards,
Risheet Nath Jha

## Review tracking

Record each reviewer role, contact/consent status, reviewed commit, requested changes, evidence and final disposition. Require separate source-author clarification and independent scientific review. Do not label a draft or submitted request as peer review.

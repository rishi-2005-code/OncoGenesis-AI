# v0.6 modular architecture

Research only. No new efficacy, clinical safety, cell detection, genetic dependency, or calibrated digital twin claims.

The new APIs live in oncogenesis/modules; existing package entry points, earlier research files and CI are unchanged. Shared data intelligence checks file identity against local manifests; publisher-side authentication remains separate. Evidence objects document source, version, endpoint, fingerprint and limitations. A caller's identity-review flag records an assertion, not independent chemistry verification.

- OncoTherapeutics: read the preserved measurement-agreement result and expose external rank evaluation with review gates.
- OncoDynamics: validate prior audited trajectory inventory and quarantine BT474 GH1950_1treat; no raw-to-processed reconciliation or model fitting.
- OncoResistance: count author recovery annotations only; these are not resistance-mechanism findings.
- OncoGenomics: stream expression and metadata coverage; no CRISPR dependency inference.
- OncoVision and OncoSafety: evaluation/coverage interfaces with evidence gates; required additional source datasets unavailable.
- OncoTwin: disjoint-experiment calibration plan and held-out forecast scoring, not a fitted model.
- OncoValidate: shared evaluation gates; no new externally validated model.
- Modular CI: software-only fixtures, separate from existing CI. No fixture is experimental evidence.

Local data coverage checks performed independently against the uploaded original metadata/expression files and previous longitudinal inventory; see coverage.json. Original input files and audit ZIP remain private. No new scientific benchmark or efficacy claim. Raw data, prior results, and repository history remain unchanged.

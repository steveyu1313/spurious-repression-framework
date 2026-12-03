# Changelog

## v1.1.0 (2026-12-03)

Corrections applied during journal-revision QC of the manuscript. All changes
affect reported statistics, figures or reporting assets; none changes the
direction of the main findings.

### Fixed
- **Discovery-cohort BCR Cox (Fig. 6D / Table S10):** re-run with the actual
  diagnostic four-gene panel (AMACR, PCA3, HOXC6, HPN); HR 0.56
  (95% CI 0.21–1.49), P = 0.25. The previous T34 table scored an older
  exploratory panel and has been **removed**; see `T52_BCR_cox_v4.csv`.
- **Stockholm (GSE70770) survival analysis (Table S15):** event and censoring
  times are now used as deposited, in months (the GEO field is already in
  months; the earlier x12 conversion of event times was a unit error).
  `82_external_validation.R` patched; corrected results in
  `T53_external_cox_v4.csv` (HR 0.83, 0.49–1.42, P = 0.50; LRT vs
  PSA+Gleason P = 0.52). `T44_external_cox.csv` **removed** (superseded).
- **Fig. S5:** rebuilt as a genuine loess smoothing (span 0.75) of the
  observed class labels in GSE69223 (`T54_loess_curve_v4.csv`,
  `T54b_gse69223_calib_points_v4.csv`; script `117`). The earlier figure was
  generated from refitted-logistic parameters while labelled "loess".

### Added
- **2x2 confusion matrices** at the pre-specified zero-parameter threshold
  (score > 0): Cambridge external (sensitivity 78.4%, specificity 97.3%,
  accuracy 85.4%) and GSE69223 internal (73.3% / 93.3% / 83.3%).
  `T55_cambridge_scores_v4.csv`, `T56_confusion_matrix_v4.csv`;
  scripts `123`, `126`.
- **STARD-style participant/sample flow diagram** (`FigS6_stard_flow.png`;
  counts in `T57_sample_flow_v4.csv`; script `124`; supplementary PDF rebuilt
  by `125`).
- **STARD 2015 + TRIPOD+AI completed checklists** (submission asset;
  script `127`, item texts quoted from the official checklists).
- **Regenerated graphical abstract** (`Graphical_abstract_v4.png`, script
  `116`) and corrected Fig. 6 (`Fig6_validation.png`, script `114`).

### Changed
- README: script map extended (sections 11-12), Zenodo versioning note,
  "What's new" section.

## v1.0.1
- Initial public release (concept DOI 10.5281/zenodo.23778393;
  version DOI 10.5281/zenodo.23778516).

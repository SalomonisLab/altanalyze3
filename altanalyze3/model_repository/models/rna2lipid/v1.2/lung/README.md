# rna2lipid/lung/v1.2

Status: candidate-held.

Object class: **lung_single_cell_CPTT**.

RNA input: **log2(CP10k + 1)**.

Use: Default lung single-cell model in AltAnalyze3 and scALABLE.

Recorded method, training scope and authorization are in [model.json](model.json).

Download artifacts:

- [bundle: rna2lipid_hs_lung_CPTT_v1_2_20261126_bundle.pkl](https://raw.githubusercontent.com/SalomonisLab/scalable-models/main/artifacts/sha256/4753b09db27ccb4f628751aa35427641e0e012e854ee6a650596070c840158ad/rna2lipid_hs_lung_CPTT_v1_2_20261126_bundle.pkl)
- [Stored bundle: rna2lipid_hs_lung_CPTT_v1_2_20261126_bundle.pkl](../../../../artifacts/sha256/4753b09db27ccb4f628751aa35427641e0e012e854ee6a650596070c840158ad/rna2lipid_hs_lung_CPTT_v1_2_20261126_bundle.pkl); SHA-256 `4753b09db27ccb4f628751aa35427641e0e012e854ee6a650596070c840158ad`

Immutable hashes and inference-code versions: [model.json](model.json).

Exact artifact is stored in the repository at `artifacts/sha256/4753b09db27ccb4f628751aa35427641e0e012e854ee6a650596070c840158ad/rna2lipid_hs_lung_CPTT_v1_2_20261126_bundle.pkl`.

[Independent IPF performance and methods](evaluations/IPF/IPF_V12_REPORT.md). [All thresholds](evaluations/IPF/all_360_threshold_results.csv).

This release changes RNA training representation to CPTT; it preserves the complete panel and original ElasticNetCV procedure. The fitted lipid target remains native relative log2 z. Delivered expression is positive log2(1 + 2**z), stored in float64 with inverse abundance = expm1(expression * ln(2)). Folds are ratios of arithmetic mean abundances; subtracting delivered expression is incorrect. Original statistical tests use the decoded fitted target scale. Activation remains held while extreme out-of-domain predictions are investigated.

[Actual pre-today database versus candidate fold magnitudes, including QC failures](evaluations/CellRef2/Natri_AT2_fold_magnitude/NATRI_AT2_FOLD_MAGNITUDE_REPORT.md).

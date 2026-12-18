> CPTT v1.2 is configured locally but activation/publication remain held: candidate Natri AT2-prolif fold magnitudes include extreme outliers. Public expression uses positive log2(1+abundance); group folds require its exact inverse.

# Lung lipid model objects

| Object class | Version | RNA input | Use |
| --- | --- | --- | --- |
| lung_single_cell_CPTT | v1.2 | log2(CP10k + 1) | Standard AltAnalyze3 lung/scALABLE single-cell default |
| lung_bulk_CPM_evaluation | v1.1 | log2(CPM + 1) | Internal bulk evaluations only |

Use `load_bundle()` for CPTT and `load_bulk_evaluation_bundle()` for CPM. scALABLE rejects the bulk object. These are separate Python classes and registry objects, with distinct fitted scalers and coefficients.

Each version card names its exact stored pickle and SHA-256, full ordered rosters, input/output scales, training source hashes, inference-code hashes and evaluation files. `deployment_events.json` records observed changes and scope. `snapshots/` retains prior catalogs; `default_history.json` retains previously reconstructed Git intervals. Per-run model_provenance records the actual artifact and inference identity used; old outputs are never relabeled with the current model. Model-repository publication is authorized separately from application deployment. This release performs no online application deployment. Historical activation dates without evidence remain unknown.
